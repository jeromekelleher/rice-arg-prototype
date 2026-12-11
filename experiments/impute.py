"""Predict WGS dosages and retain uncertainty separately from threaded tree sequences."""

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import threading
import time

import numpy as np
import tskit
from model import Model, borrow


def parameters():
    with open("results/calibration.csv") as f:
        best = min(csv.DictReader(f), key=lambda row: float(row["masked_array_mse"]))
    return float(best["rate_per_bp"]), float(best["emission_error"])


def observations(q, scenario):
    c = np.load("work/cohort.npz")
    d = c["doses"].copy()
    if scenario.startswith("thin"):
        # Independent assay dropout per line; fixed masks shared by all methods.
        rng = np.random.default_rng(763)
        d[rng.random(d.shape) < 0.5] = -1
    raw = d[c["targets"]].copy()
    if scenario.endswith("borrow"):
        # Each focal target is excluded by borrow(), using observed calls only.
        d = borrow(d)
    return raw, d[c["targets"]]


def run(scenario, workers):
    q = np.load("work/queries.npz")
    ids, alleles = q["ids"], q["alleles"]
    ts = tskit.load("work/panel.trees")
    rate, error = parameters()
    raw, doses = observations(q, scenario)
    local = threading.local()

    def one(i):
        if not hasattr(local, "engine"):
            local.engine = Model(ts, alleles, rate, error)
        engine = local.engine
        gp, phase = engine.diploid(doses[i], ids)
        h, k = phase
        path = engine.path(h)
        path2 = path if np.array_equal(h, k) else engine.path(k)
        hard = path.matched_haplotype + path2.matched_haplotype
        return gp.astype("f4"), np.stack(phase), hard

    before = time.monotonic()
    with ThreadPoolExecutor(workers) as pool:
        gp, phase, hard = map(np.stack, zip(*pool.map(one, range(len(doses)))))
    np.savez_compressed(
        f"work/{scenario}.npz", gp=gp, phase=phase, hard=hard, obs=raw, augmented=doses
    )
    summary = dict(
        seconds=time.monotonic() - before,
        workers=workers,
        rate=rate,
        error=error,
        borrowed=int(((raw < 0) & (doses >= 0)).sum()),
        targets=len(doses),
    )
    Path(f"results/{scenario}-run.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(scenario, summary, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "scenario", choices=["observed", "observed-borrow", "thin", "thin-borrow"]
    )
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    run(args.scenario, args.workers)
