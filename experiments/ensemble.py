"""Multiple imputation via complete posterior path draws in sequentially threaded ARGs."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import tskit
import tsls
from model import Model, phase_pairs
from impute import parameters
from thread import thread_batch


def phase_distribution(original, q, settings):
    engine = Model(original, q["alleles"], *settings)
    distributions = []
    for obs in q["doses"]:
        phases = list(phase_pairs(obs, q["ids"], original.num_sites))
        if len(phases) == 1:
            distributions.append((phases, np.ones(1)))
            continue
        logw = []
        for h, k in phases:
            logw.append(sum(engine.probabilities(x)[1] for x in (h, k)))
        p = np.exp(logw - np.max(logw))
        p /= p.sum()
        distributions.append((phases, p))
    return distributions


def run_draws(first, stop):
    w = Path("work")
    out = w / "ensemble"
    out.mkdir(exist_ok=True)
    q = dict(np.load(w / "queries.npz"))
    original = tskit.load(w / "panel.trees")
    settings = parameters()
    dist = phase_distribution(original, q, settings)
    for draw in range(first, stop):
        final = out / f"draw-{draw}.trees"
        result = out / f"draw-{draw}.npz"
        if not (final.exists() and result.exists()):
            ts = original
            tick = time.monotonic()
            phase_rng = np.random.default_rng([913, draw])
            phase = np.stack(
                [options[phase_rng.choice(len(p), p=p)] for options, p in dist]
            )
            ds = np.empty((len(phase), original.num_sites), dtype="u1")
            npeer = nseg = 0
            for b, start in enumerate(range(0, len(phase), 10)):
                group = range(start, min(start + 10, len(phase)))
                sampler = tsls.PathSampler(
                    tsls.Index(ts, alleles=q["alleles"]), model="tree_nodes"
                )
                r = -np.expm1(-settings[0] * np.diff(ts.sites_position, prepend=0))
                paths = {}
                for i in group:
                    paths[i] = []
                    for j, h in enumerate(phase[i]):
                        seed = int(
                            np.random.SeedSequence([3258, draw, i, j]).generate_state(
                                1
                            )[0]
                        )
                        path, _ = sampler.run(h, r, settings[1], seed=seed)
                        paths[i].append(path)
                ts, gt, stats = thread_batch(
                    ts,
                    original,
                    group,
                    q["names"],
                    phase,
                    q["alleles"],
                    -float(b + 1),
                    settings,
                    "viterbi",
                    precomputed=paths,
                )
                ds[group] = gt.reshape(len(group), 2, -1).sum(axis=1)
                npeer += stats["peer_segments"]
                nseg += stats["segments"]
                print(f"draw {draw + 1} completed batch {b + 1}", flush=True)
            tree_tmp = final.with_suffix(".partial.trees")
            score_tmp = result.with_suffix(".partial.npz")
            ts.dump(tree_tmp)
            np.savez_compressed(
                score_tmp,
                ds=ds,
                seconds=time.monotonic() - tick,
                peer=npeer,
                segments=nseg,
            )
            tree_tmp.replace(final)
            score_tmp.replace(result)


def summarize(n_draws):
    w = Path("work")
    q = np.load(w / "queries.npz")
    totals = np.zeros((len(q["names"]), len(q["pos"]), 3), dtype="u2")
    rows = []
    for draw in range(n_draws):
        result = w / "ensemble" / f"draw-{draw}.npz"
        with np.load(result) as d:
            ds = d["ds"]
            totals += ds[..., None] == np.arange(3)
            rows.append(
                dict(
                    draw=draw,
                    seconds=float(d["seconds"]),
                    peer=int(d["peer"]),
                    segments=int(d["segments"]),
                )
            )
        if draw + 1 in (1, 2, 4, 8, 16, n_draws):
            np.savez_compressed(
                w / f"ensemble-{draw + 1}.npz", gp=(totals / (draw + 1)).astype("f4")
            )
    Path("results/posterior-path-draws.json").write_text(
        json.dumps(rows, indent=2) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--draws", type=int, default=32)
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--stop", type=int)
    p.add_argument("--summarize-only", action="store_true")
    args = p.parse_args()
    if args.summarize_only:
        summarize(args.draws)
    else:
        run_draws(args.first, args.stop or args.draws)
        if args.first == 0 and args.stop is None:
            summarize(args.draws)
