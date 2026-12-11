"""Retain the online edges and resolve dosage against WGS donors after all batches arrive."""

import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tskit
import tsls

from full_thread import audit_reference
from impute import parameters
from retrospective import project


def main():
    w = Path("work")
    q = dict(np.load(w / "queries.npz"))
    with np.load(w / "retrospective-sidecar.npz") as a:
        names, raw, updated = a["names"], a["observed_phase"], a["updated_phase"]
    ts = tskit.load(w / "full-cohort.trees")
    base = tskit.load(w / "panel.trees")
    labels = {
        i.metadata["array_id"]: i.nodes
        for i in ts.individuals()
        if "array_id" in i.metadata
    }
    nodes = np.stack([labels[s] for s in names])
    targets = [list(names).index(s) for s in q["names"]]
    # Refit every distinct observed haplotype once. Include the 50 no-message controls.
    obs = np.concatenate(
        [updated.reshape(-1, len(q["ids"])), raw[targets].reshape(-1, len(q["ids"]))]
    )
    unique, inverse = np.unique(obs, axis=0, return_inverse=True)
    index = tsls.Index(base, alleles=q["alleles"])
    rate, error = parameters()
    r = -np.expm1(-rate * np.diff(q["pos"], prepend=0))
    local = threading.local()

    def one(h):
        if not hasattr(local, "engine"):
            local.engine = tsls.AlleleProbabilities(index, model="tree_nodes")
        query = np.full(base.num_sites, -1, dtype="i1")
        query[q["ids"]] = h
        p, _ = local.engine.run(query, r, error)
        assert np.isfinite(p).all() and np.max(np.abs(p.sum(axis=1) - 1)) < 1e-6
        return np.clip(p[:, 1], 0, 1).astype("f2")

    tick = time.monotonic()
    with ThreadPoolExecutor(2) as pool:
        estimates = np.stack(list(pool.map(one, unique)))
    all_p = estimates[inverse[: len(names) * 2]].reshape(len(names), 2, -1)
    ctrl = estimates[inverse[len(names) * 2 :]].reshape(len(targets), 2, -1)
    np.save(w / "frozen-refit-control.npy", ctrl.astype("f4").sum(axis=1))
    np.save(w / "frozen-refit-dosage.npy", all_p[targets].astype("f4").sum(axis=1))
    np.savez_compressed(
        w / "resolved-frozen.npz",
        names=names,
        pos=q["pos"],
        alleles=q["alleles"],
        contig="2",
        ids=q["ids"],
        observed_phase=raw,
        updated_phase=updated,
        alt_probability=all_p,
    )
    resolved, hard, stats = project(
        base, ts, nodes, raw, q["ids"], all_p, q["alleles"], 0.0
    )
    resolved.dump(w / "resolved-frozen.trees")
    audit_reference(base, tskit.load(w / "resolved-frozen.trees"))
    np.save(w / "frozen-refit-hard.npy", hard[targets])
    stats.update(
        distinct_haplotypes=len(unique),
        targets=len(names),
        seconds=time.monotonic() - tick,
        workers=2,
    )
    Path("results/frozen-refit.json").write_text(json.dumps(stats, indent=2) + "\n")


if __name__ == "__main__":
    main()
