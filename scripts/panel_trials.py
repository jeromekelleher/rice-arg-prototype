"""Evaluate phased masked queries, then test incremental threading on a fixed panel."""

import argparse
import concurrent.futures
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import score_maps
import tskit
import tsls

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import impute
import model
import thread


def load_panel(job, inputs):
    assert (job / "validation.json").is_file()
    ts = tskit.load(job / "result.trees")
    with np.load(inputs) as data:
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        data = dict(data)
    assert np.all(data["queries"][:, :, ~data["typed"]] == -1)
    return ts, data


def posterior(job, inputs, out, rate, error, copying):
    label = f"{copying}-{rate:g}-{error:g}"
    output = out / f"{label}.json"
    if output.exists():
        return json.loads(output.read_text())
    ts, data = load_panel(job, inputs)
    engine = model.Model(ts, data["alleles"], rate, error, model=copying)
    start = time.monotonic()
    predictions = np.empty(data["queries"].shape, dtype=np.float32)
    for i, pair in enumerate(data["queries"]):
        for j, hap in enumerate(pair):
            if j == 1 and np.array_equal(pair[0], hap):
                predictions[i, j] = predictions[i, 0]
            else:
                predictions[i, j], _ = engine.probabilities(hap)
        if i % 10 == 0:
            print(label, i + 1, "of", len(predictions), flush=True)
    stats = score_maps.metrics(data["truth"], predictions.sum(axis=1), data["typed"])
    stats.update(
        label=label,
        rate=rate,
        error=error,
        model=copying,
        seconds=time.monotonic() - start,
        tsls=tsls.__version__,
    )
    np.save(out / f"{label}.npy", predictions)
    output.write_text(json.dumps(stats, indent=2))
    print(stats, flush=True)
    return stats


def ranked(rows, path):
    rows = sorted(rows, key=lambda row: (row["dosage_rmse"], row["label"]))
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows[0]


def grid(job, inputs, out, workers):
    settings = [
        (r, e, "tree_nodes") for r in [1e-7, 1e-6, 1e-5] for e in [0.001, 0.005, 0.03]
    ]
    settings.extend(
        [(*impute.parameters(), "all_nodes"), (*impute.parameters(), "conserving")]
    )
    with concurrent.futures.ProcessPoolExecutor(workers) as pool:
        tasks = [pool.submit(posterior, job, inputs, out, *args) for args in settings]
        rows = [task.result() for task in tasks]
    return ranked(rows, out / "settings.csv")


def compare_maps(root):
    rows = []
    for label in ["default", "uniform", "nam-0.1", "nam-1", "nam-10"]:
        job = root / label
        assert (job / "validation.json").exists()
        row = json.loads((job / "scores/fixed.json").read_text())
        assert row["tsls"] == "0.1.0a2"
        rows.append(dict(row, label=label))
    return ranked(rows, root / "ranking.csv")["label"]


def threading_trial(job, inputs, out, best, mode, seed):
    label = f"{mode}-{seed}"
    result = out / f"{label}.json"
    if result.exists():
        return json.loads(result.read_text())
    ts, data = load_panel(job, inputs)
    settings = (best["rate"], best["error"], best["model"])
    haps = data["queries"]
    probabilities = np.load(out / f"{best['label']}.npy", mmap_mode="r")
    names = [f"masked-{i}" for i in range(len(haps))]
    order = np.random.default_rng(seed).permutation(len(haps))
    batches = [order] if mode == "frozen" else np.array_split(order, 5)
    current = ts
    predicted = np.empty_like(data["truth"])
    logs = []
    start = time.monotonic()
    for batch, ids in enumerate(batches):
        current, calls, stats = thread.thread_batch(
            current,
            ts,
            ids,
            names,
            haps,
            data["alleles"],
            -batch - 1,
            settings,
            mode,
            hap_p=probabilities,
            frozen=mode == "frozen",
        )
        assert stats["untyped_corrections"] == 0
        predicted[ids] = calls.reshape(len(ids), 2, -1).sum(axis=1)
        logs.append(stats)
        print(label, batch, stats, flush=True)
    stats = score_maps.metrics(data["truth"], predicted, data["typed"])
    stats.update(
        label=label,
        seconds=time.monotonic() - start,
        segments=sum(b["segments"] for b in logs),
        peer_segments=sum(b["peer_segments"] for b in logs),
        corrections=sum(b["corrections"] for b in logs),
    )
    current.dump(out / f"{label}.trees")
    (out / f"{label}-batches.json").write_text(json.dumps(logs, indent=2))
    result.write_text(json.dumps(stats, indent=2))
    return stats


def compare_threads(job, inputs, out, best, workers):
    trials = [("frozen", 42)]
    trials.extend(
        (mode, seed) for mode in ["online", "guided"] for seed in [42, 43, 44]
    )
    with concurrent.futures.ProcessPoolExecutor(workers) as pool:
        tasks = [
            pool.submit(threading_trial, job, inputs, out, best, *args)
            for args in trials
        ]
        rows = [task.result() for task in tasks]
    ranked(rows, out / "threading.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("inputs", type=Path, nargs="?")
    parser.add_argument("out", type=Path, nargs="?")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--fixed", action="store_true")
    parser.add_argument("--thread", action="store_true")
    parser.add_argument("--rank", action="store_true")
    args = parser.parse_args()
    assert tsls.__version__ == "0.1.0a2"
    if args.rank:
        print(compare_maps(args.job))
    else:
        args.out.mkdir(exist_ok=True, parents=True)
        if args.fixed:
            stats = posterior(
                args.job, args.inputs, args.out, *impute.parameters(), "tree_nodes"
            )
            (args.out / "fixed.json").write_text(json.dumps(stats, indent=2))
        else:
            best = grid(args.job, args.inputs, args.out, args.workers)
            if args.thread:
                compare_threads(args.job, args.inputs, args.out, best, args.workers)
