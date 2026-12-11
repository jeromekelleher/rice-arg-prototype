"""Test homolog dependence in inbred accessions while preserving marginal allele dosages."""

import csv
import json
from pathlib import Path

import numpy as np
import tskit
from model import Model, phase_pairs, dosage
from impute import parameters


def distributions(engine, obs, ids):
    indep = []
    coupled = []
    logs = []
    for h, k in phase_pairs(obs, ids, engine.index.ts.num_sites):
        p, lp = engine.probabilities(h)
        q, lq = (p, lp) if h is k else engine.probabilities(k)
        indep.append(np.stack([(1 - p) * (1 - q), p + q - 2 * p * q, p * q], axis=-1))
        coupled.append(
            np.stack([1 - np.maximum(p, q), np.abs(p - q), np.minimum(p, q)], axis=-1)
        )
        logs.append(lp + lq)
    weights = np.exp(logs - np.max(logs))
    weights /= weights.sum()
    a = np.einsum("i,ijk->jk", weights, indep)
    b = np.einsum("i,ijk->jk", weights, coupled)
    np.testing.assert_allclose(dosage(a), dosage(b), atol=1e-10)
    return a, b


def main():
    q = dict(np.load("work/queries.npz"))
    ts = tskit.load("work/panel.trees")
    engine = Model(ts, q["alleles"], *parameters())
    rng = np.random.default_rng(1907)
    people = rng.choice(len(q["names"]), 12, replace=False)
    masks = [
        rng.choice(np.flatnonzero(q["doses"][i] >= 0), 32, replace=False)
        for i in people
    ]
    a = []
    b = []
    y = []
    for i, m in zip(people, masks):
        obs = q["doses"][i].copy()
        y.extend(obs[m])
        obs[m] = -1
        x, z = distributions(engine, obs, q["ids"])
        a.extend(x[q["ids"][m]])
        b.extend(z[q["ids"][m]])
    a = np.array(a)
    b = np.array(b)
    truth = np.eye(3)[y]
    grid = np.linspace(0, 1, 11)
    losses = [
        np.mean(np.sum(((1 - f) * a + f * b - truth) ** 2, axis=-1)) for f in grid
    ]
    weight = grid[np.argmin(losses)]
    with open("results/heterozygosity-calibration.csv", "w") as f:
        out = csv.writer(f)
        out.writerow(["coupling_weight", "masked_array_brier"])
        out.writerows(zip(grid, losses))
    gp = []
    for obs in q["doses"]:
        x, z = distributions(engine, obs, q["ids"])
        gp.append((1 - weight) * x + weight * z)
    gp = np.array(gp, dtype="f4")
    ref = np.load("work/observed.npz")["gp"]
    np.testing.assert_allclose(dosage(gp), dosage(ref), atol=3e-7)
    np.savez_compressed("work/coupled.npz", gp=gp)
    truth = np.load("work/truth.npy")
    mask = np.ones(len(q["pos"]), dtype=bool)
    mask[q["ids"]] = False
    stats = dict(
        coupling=float(weight),
        actual_heterozygotes=int((truth[:, mask] == 1).sum()),
        independent_predicted=int((ref[:, mask].argmax(axis=-1) == 1).sum()),
        coupled_predicted=int((gp[:, mask].argmax(axis=-1) == 1).sum()),
    )
    Path("results/heterozygosity.json").write_text(json.dumps(stats, indent=2) + "\n")


if __name__ == "__main__":
    main()
