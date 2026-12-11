"""Sensitivity analysis excluding WGS donors nearly identical on observed array markers."""

import csv
import json
import time
from pathlib import Path
import numpy as np
import tskit
from model import Model
from impute import parameters

w = Path("work")
q = dict(np.load(w / "queries.npz"))
base = tskit.load(w / "panel.trees")
g = q["donor_alt"].reshape(len(q["ids"]), -1, 2).sum(axis=2)
exclude = np.zeros(g.shape[1], dtype=bool)
stats = []
for name, d in zip(q["names"], q["doses"]):
    called = d >= 0
    discord = np.count_nonzero(g[called] != d[called, None], axis=0)
    close = discord <= 1
    exclude |= close
    stats.append(
        dict(
            sample=name,
            called=int(called.sum()),
            min_differences=int(discord.min()),
            exact=int((discord == 0).sum()),
            within_one=int(close.sum()),
        )
    )
with open("results/nearest-donors.csv", "w") as f:
    writer = csv.DictWriter(f, fieldnames=list(stats[0]))
    writer.writeheader()
    writer.writerows(stats)
tips = base.samples().reshape(-1, 2)[~exclude]
individuals = [
    base.individual(base.node(n).individual).metadata["variant_data_sample_id"]
    for n in tips[:, 0]
]
(w / "distant.txt").write_text("\n".join(individuals) + "\n")
panel = base.simplify(tips.ravel(), filter_sites=False)
np.testing.assert_array_equal(panel.sites_position, q["pos"])
engine = Model(panel, q["alleles"], *parameters())
t = time.monotonic()
gp = np.stack([engine.diploid(row, q["ids"])[0] for row in q["doses"]]).astype("f4")
np.savez_compressed(w / "distant-posterior.npz", gp=gp)
Path("results/distant.json").write_text(
    json.dumps(
        dict(
            excluded=int(exclude.sum()),
            retained=len(individuals),
            tsls_seconds=time.monotonic() - t,
        ),
        indent=2,
    )
    + "\n"
)
