"""Measure Monte Carlo genotype error and donor uncertainty across complete ARG draws."""

import argparse
import json
from pathlib import Path

import numpy as np
import tskit
from evaluate import write_csv
from thread import decode


def main(count):
    w = Path("work")
    q = dict(np.load(w / "queries.npz"))
    truth = np.load(w / "truth.npy")
    base = tskit.load(w / "panel.trees")
    held = np.ones(base.num_sites, dtype=bool)
    held[q["ids"]] = False
    positions = np.quantile(q["pos"], [0.025, 0.25, 0.5, 0.75, 0.975])
    genotypes = []
    promoted = []
    immediate = []
    for rep in range(count):
        ts = tskit.load(w / "ensemble" / f"draw-{rep}.trees")
        lookup = {
            i.metadata["array_id"]: i.nodes
            for i in ts.individuals()
            if "array_id" in i.metadata
        }
        nodes = np.concatenate([lookup[s] for s in q["names"]])
        gt = decode(ts, nodes, q["alleles"]).reshape(len(q["names"]), 2, -1).sum(axis=1)
        with np.load(w / "ensemble" / f"draw-{rep}.npz") as a:
            np.testing.assert_array_equal(gt, a["ds"])
        genotypes.append(gt[:, held].astype("u1"))
        now = []
        donors = []
        for pos in positions:
            parent = ts.at(pos).parent_array
            u = parent[nodes].copy()
            now.append(u.copy())
            while np.any(u >= base.num_nodes):
                peer = u >= base.num_nodes
                u[peer] = parent[u[peer]]
            assert np.all(u >= 0)
            donors.append(u)
        immediate.append(now)
        promoted.append(donors)
    paths = np.stack(genotypes)
    y = truth[:, held]
    rows = []
    running = 1
    variance = float(paths.var(axis=0, ddof=1).mean())
    bias_squared = float(np.mean((paths.mean(axis=0) - y) ** 2) - variance / count)
    while running <= count:
        batch_rmse = []
        for first in range(0, count - running + 1, running):
            ds = paths[first : first + running].mean(axis=0)
            batch_rmse.append(float(np.sqrt(np.mean((ds - y) ** 2))))
        rows.append(
            dict(
                draws=running,
                groups=len(batch_rmse),
                first_rmse=batch_rmse[0],
                mean_rmse=np.mean(batch_rmse),
                min_rmse=min(batch_rmse),
                max_rmse=max(batch_rmse),
                fitted_rmse=np.sqrt(max(0.0, bias_squared + variance / running)),
            )
        )
        running *= 2
    write_csv("ensemble-convergence.csv", rows)
    stats = []
    for label, items in (
        ("immediate parent", immediate),
        ("first WGS ancestor", promoted),
    ):
        a = np.moveaxis(np.stack(items), 0, -1).reshape(-1, count)
        proportions = []
        unique = []
        pair_same = []
        for parents in a:
            _, n = np.unique(parents, return_counts=True)
            unique.append(len(n))
            proportions.append(n.max() / count)
            pair_same.append(np.sum(n * (n - 1)) / (count * (count - 1)))
        stats.append(
            dict(
                state=label,
                draws=count,
                locations=len(positions),
                haplotypes=2 * len(q["names"]),
                median_distinct=float(np.median(unique)),
                median_top_fraction=float(np.median(proportions)),
                same_parent_probability=float(np.mean(pair_same)),
            )
        )
    write_csv("copying-uncertainty.csv", stats)
    result = dict(
        draws=count,
        mean_dosage_draw_variance=variance,
        estimated_limiting_rmse=float(np.sqrt(max(bias_squared, 0.0))),
        segregating_across_draws=int((paths.max(axis=0) != paths.min(axis=0)).sum()),
        scored_genotypes=y.size,
    )
    Path("results/ensemble-variance.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--draws", type=int, default=32)
    main(p.parse_args().draws)
