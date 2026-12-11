"""Choose copying parameters using only masked array observations."""

import csv
import itertools
from pathlib import Path

import numpy as np
import tskit
from model import Model, dosage

w = Path("work")
q = np.load(w / "queries.npz")
ts = tskit.load(w / "panel.trees")
rng = np.random.default_rng(1907)
targets = rng.choice(len(q["names"]), 12, replace=False)
masks = [
    rng.choice(np.flatnonzero(q["doses"][i] >= 0), 32, replace=False) for i in targets
]
rows = []
for rate, error in itertools.product([1e-6, 1e-5, 1e-4], [0.005, 0.03]):
    engine = Model(ts, q["alleles"], rate, error)
    losses = []
    for t, mask in zip(targets, masks):
        obs = q["doses"][t].copy()
        truth = obs[mask].copy()
        obs[mask] = -1
        # Tune using homozygote evidence; all held-out calls contribute to loss.
        obs[obs == 1] = -1
        gp, _ = engine.diploid(obs, q["ids"])
        losses.extend((dosage(gp)[q["ids"][mask]] - truth) ** 2)
    rows.append((rate, error, np.mean(losses)))
    print(rows[-1], flush=True)
with open("results/calibration.csv", "w") as f:
    out = csv.writer(f)
    out.writerow(["rate_per_bp", "emission_error", "masked_array_mse"])
    out.writerows(rows)
