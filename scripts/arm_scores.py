"""Measure masked-marker transfer on the same phased queries in two validated panels."""

import argparse
import concurrent.futures
import csv
import json
import tomllib
from pathlib import Path

import map_trials
import numpy as np
import score_maps
import tskit
import tsls
import zarr


def queries(base, job):
    cfg = tomllib.loads((job / "run.toml").read_text())
    source = cfg["source"][0]
    chrom = int(source["regions"].split(":")[0])
    store = zarr.open_group(source["path"], mode="r")
    rows = np.load(job / "site_to_vcz.npy")
    positions = store["variant_position"][:][rows]
    alleles = store["variant_allele"][:][rows].astype(object).astype(str)
    typed = map_trials.marker_mask(
        base / "tuning/markers.tar.gz", positions, alleles, chrom
    )
    ids = list(store["sample_id"][:])
    panel = json.loads((base / "panel.json").read_text())
    columns = [ids.index(name) for name in panel["masked"]]
    assert set(panel["masked"]).isdisjoint(panel["paired"])
    assert 0 < typed.sum() < len(rows)
    calls = np.empty((len(columns), 2, len(rows)), dtype=np.int8)
    gt = store["call_genotype"]
    width = gt.chunks[0]
    for start in range(rows[0] // width * width, rows[-1] + 1, width):
        i, j = np.searchsorted(rows, [start, start + width])
        if i < j:
            block = gt[start : start + width]
            calls[:, :, i:j] = block[rows[i:j] - start][:, columns].transpose(1, 2, 0)
    assert np.all((calls == 0) | (calls == 1))
    truth = calls.sum(axis=1, dtype=np.int8)
    calls[:, :, ~typed] = -1
    return {
        "pos": positions,
        "alleles": alleles,
        "typed": typed,
        "queries": calls,
        "truth": truth,
    }


def evaluate(job, data, settings, out, workers):
    assert (job / "validation.json").exists()
    ts = tskit.load(job / "result.trees")
    np.testing.assert_array_equal(ts.sites_position, data["pos"])
    index = tsls.Index(ts, alleles=data["alleles"])
    r = -np.expm1(
        -float(settings["rate"]) * np.diff(data["pos"].astype(float), prepend=0)
    )
    error = float(settings["error"])
    out.mkdir(exist_ok=True, parents=True)
    predicted = np.empty(data["truth"].shape, dtype=np.float32)

    def impute(i):
        path = out / f"{i}.npy"
        if not path.exists():
            engine = tsls.AlleleProbabilities(index, model=settings["model"])
            pair = data["queries"][i]
            dosage = np.zeros(ts.num_sites)
            for h in pair:
                p, _ = engine.run(h, r, error)
                np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-6)
                dosage += np.clip(p[:, 1], 0, 1)
            tmp = out / f"{i}.partial.npy"
            np.save(tmp, dosage.astype(np.float32))
            tmp.replace(path)
        predicted[i] = np.load(path)
        print(job.name, out.name, i, flush=True)

    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(impute, range(len(predicted))))
    result = score_maps.metrics(data["truth"], predicted, data["typed"])
    result.update(tsls=tsls.__version__, setting=settings["label"], panel=str(job))
    (out / "metrics.json").write_text(json.dumps(result, indent=2))
    return result


def compare(base, job, rematched, settings, out, workers):
    np.testing.assert_array_equal(
        np.load(job / "site_to_vcz.npy"), np.load(rematched / "site_to_vcz.npy")
    )
    data = queries(base, job)
    results = {}
    for label, source in [("baseline", job), ("rematched", rematched)]:
        results[label] = evaluate(source, data, settings, out / label, workers)
    (out / "comparison.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("arm")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    assert tsls.__version__ == "0.1.0a2"
    root = args.base / "tuning/a2"
    with (root / "ranking.csv").open() as f:
        winner = next(csv.DictReader(f))["label"]
    with (root / "selected-grid/settings.csv").open() as f:
        settings = next(csv.DictReader(f))
    rematched = root / "arms" / winner / args.arm
    compare(
        args.base,
        args.base / args.arm,
        rematched,
        settings,
        rematched / "assessment" / settings["label"],
        args.workers,
    )
