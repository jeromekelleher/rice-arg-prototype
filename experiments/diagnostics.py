"""Characterise heterogeneity across accessions, physical gaps, and posterior confidence."""

import csv
from pathlib import Path
import numpy as np
from evaluate import beagle, metrics, write_csv
from model import dosage

w = Path("work")
q = dict(np.load(w / "queries.npz"))
y = np.load(w / "truth.npy")
held = np.ones(len(q["pos"]), dtype=bool)
held[q["ids"]] = False
common = (
    np.minimum(
        dosage(np.load(w / "frequencies.npy")) / 2,
        1 - dosage(np.load(w / "frequencies.npy")) / 2,
    )
    >= 0.05
)
pairs = list(csv.DictReader(open("provenance/hdra/truth-pairs.tsv"), delimiter="\t"))
assert list(q["names"]) == [r["sample_id"] for r in pairs]
sub = np.array([r["subpopulation"] for r in pairs])
positions = q["pos"]
typed = positions[q["ids"]]
distance = np.min(np.abs(positions[:, None] - typed), axis=1)
models = {"beagle": beagle(w / "beagle-full-10000.vcf.gz", q)}
for name in ("observed", "observed-borrow", "coupled"):
    if (w / f"{name}.npz").exists():
        gp = np.load(w / f"{name}.npz")["gp"]
        models[name] = (dosage(gp), gp.argmax(axis=-1), gp)
for name in (
    "guided-observed-borrow-forward-10-0.04",
    "patch-observed-borrow-forward-10",
    "retrospective-hard-0.0",
):
    if (w / f"{name}.npy").exists():
        hard = np.load(w / f"{name}.npy")
        models[name] = (hard, hard, None)
by_group = []
by_gap = []
cal = []
by_block = []
for name, (ds, gt, gp) in models.items():
    for group in np.unique(sub):
        s = sub == group
        by_group.append(
            dict(
                method=name,
                subpopulation=group,
                samples=int(s.sum()),
                rmse=np.sqrt(np.mean((ds[s][:, held] - y[s][:, held]) ** 2)),
                concordance=np.mean(gt[s][:, held] == y[s][:, held]),
            )
        )
    for lo, hi in ((0, 250), (250, 1000), (1000, np.inf)):
        mask = held & (distance > lo) & (distance <= hi)
        by_gap.append(
            dict(
                method=name,
                lower_bp=lo,
                upper_bp=hi,
                **metrics(y[:, mask], ds[:, mask], gt[:, mask]),
            )
        )
    for lo, hi in zip(np.linspace(0, 147133, 6)[:-1], np.linspace(0, 147133, 6)[1:]):
        mask = held & (positions >= lo) & (positions < hi)
        by_block.append(
            dict(
                method=name,
                left=round(lo),
                right=round(hi),
                **metrics(y[:, mask], ds[:, mask], gt[:, mask]),
            )
        )
    if gp is not None:
        probs = gp[:, held]
        probs = probs / probs.sum(axis=-1, keepdims=True)
        conf = probs.max(axis=-1)
        correct = probs.argmax(axis=-1) == y[:, held]
        for lo, hi in ((0, 0.75), (0.75, 0.9), (0.9, 0.99), (0.99, 1.00001)):
            subset = (conf >= lo) & (conf < hi)
            if subset.any():
                cal.append(
                    dict(
                        method=name,
                        lower=lo,
                        upper=min(hi, 1),
                        n=int(subset.sum()),
                        confidence=np.mean(conf[subset]),
                        accuracy=np.mean(correct[subset]),
                    )
                )
write_csv("subpopulation.csv", by_group)
write_csv("chip-distance.csv", by_gap)
write_csv("confidence.csv", cal)
write_csv("genomic-blocks.csv", by_block)
