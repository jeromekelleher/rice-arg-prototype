"""Generate the report figure from the paired results; interval lengths differ across panels."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

root = Path("results")
with (root / "matched-output-comparisons.csv").open() as f:
    rows = list(csv.DictReader(f))
labels = [
    "Posterior dosage",
    "Sequential Viterbi",
    "Posterior-guided path",
    "Posterior genotype on path",
]
names = {
    "primary": [
        "posterior",
        "viterbi-observed-forward-10",
        "guided-observed-borrow-forward-10-0.04",
        "patch-observed-borrow-forward-10",
    ],
    "second": ["posterior", "thread-viterbi", "thread-guided", "thread-patch"],
}
fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained", sharey=True)
for ax, (key, n) in zip(axes, names.items()):
    byname = {r["method"]: r for r in rows if r["locus"] == key}
    for i, method in enumerate(n):
        r = byname[method]
        d, lo, hi = [float(r[k]) for k in ("delta", "boot_lower", "boot_upper")]
        ax.errorbar(
            d,
            i,
            xerr=[[d - lo], [hi - d]],
            fmt="o",
            markersize=6,
            capsize=3,
            color="#164d65",
        )
    ax.axvline(0, color="#9a523c", lw=1.2, ls="--")
    ax.grid(axis="x", alpha=0.2)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title(
        "Chr 2, 364–147,132 bp"
        if key == "primary"
        else "Chr 2, 1,000,019–1,019,985 bp",
        fontsize=11,
    )
    ax.set_xlabel("RMSE difference from Beagle")
axes[0].set_yticks(np.arange(len(labels)), labels)
axes[0].invert_yaxis()
fig.savefig(root / "paired-rmse.png", dpi=180, bbox_inches="tight")
