"""Contrast peer evidence and reference choice on the same published 50 paired lines."""

from pathlib import Path

import numpy as np
from evaluate import write_csv


def probabilities(p):
    a, b = p[:, 0].astype("f4"), p[:, 1].astype("f4")
    return np.stack([(1 - a) * (1 - b), a * (1 - b) + b * (1 - a), a * b], axis=-1)


def main():
    w = Path("work")
    q = dict(np.load(w / "queries.npz"))
    held = np.ones(len(q["pos"]), dtype=bool)
    held[q["ids"]] = False
    y = np.load(w / "truth.npy")[:, held]
    target = set(q["names"])
    initial = {}
    birth = {}
    for batch, path in enumerate(sorted((w / "full-cohort").glob("batch-*.npz"))):
        with np.load(path) as a:
            names = list(a["names"])
            p = a["alt_probability"]
            initial.update({s: p[i] for i, s in enumerate(names) if s in target})
            birth.update({s: batch for s in names if s in target})
    p = np.stack([initial[s] for s in q["names"]])
    base_hard = probabilities(p).argmax(axis=-1)[:, held]
    first_dosage = p.astype("f4").sum(axis=1)[:, held]
    old_hard = np.load(w / "cohort-thread-hard.npy")[:, held]
    updated_hard = np.load(w / "retrospective-hard-0.0.npy")[:, held]
    updated_dosage = np.load(w / "retrospective-dosage.npy")[:, held]
    fixed_hard = np.load(w / "frozen-refit-hard.npy")[:, held]
    fixed_raw = np.load(w / "frozen-refit-control.npy")[:, held]
    fixed_updated = np.load(w / "frozen-refit-dosage.npy")[:, held]
    boot = np.random.default_rng(1850).integers(0, len(y), size=(2000, len(y)))
    rows = []
    for action, kind, old, new in [
        ("project first-pass posterior on same edges", "hard", old_hard, base_hard),
        ("add later votes to online posterior modes", "hard", base_hard, updated_hard),
        ("add later votes to online posterior", "dosage", first_dosage, updated_dosage),
        ("add later votes to WGS-only posterior", "dosage", fixed_raw, fixed_updated),
        (
            "refit updated queries against WGS donors",
            "dosage",
            updated_dosage,
            fixed_updated,
        ),
        ("refit updated queries against WGS donors", "hard", updated_hard, fixed_hard),
    ]:
        before = ((old.astype(float) - y) ** 2).mean(axis=1)
        after = ((new.astype(float) - y) ** 2).mean(axis=1)
        lo, hi = np.quantile(
            np.sqrt(after[boot].mean(axis=1)) - np.sqrt(before[boot].mean(axis=1)),
            [0.025, 0.975],
        )
        rows.append(
            dict(
                change=action,
                output=kind,
                orig_rmse=np.sqrt(before.mean()),
                updated_rmse=np.sqrt(after.mean()),
                delta=np.sqrt(after.mean()) - np.sqrt(before.mean()),
                lower=lo,
                upper=hi,
                accessions_better=int((after < before).sum()),
                accessions_worse=int((after > before).sum()),
                genotypes_corrected=int(((old != y) & (new == y)).sum())
                if kind == "hard"
                else "",
                genotypes_made_incorrect=int(((old == y) & (new != y)).sum())
                if kind == "hard"
                else "",
            )
        )
    write_csv("batch-effects.csv", rows)
    # Compare the identical focal queries before any later observations are supplied.
    arrival = np.array([birth[s] for s in q["names"]])
    groups = []
    for start in range(0, max(birth.values()) + 1, 4):
        select = (arrival >= start) & (arrival < start + 4)
        old = ((first_dosage[select].astype(float) - y[select]) ** 2).mean(axis=1)
        fixed = ((fixed_raw[select].astype(float) - y[select]) ** 2).mean(axis=1)
        groups.append(
            dict(
                first_batch=start + 1,
                last_batch=start + 4,
                accessions=int(select.sum()),
                online_rmse=np.sqrt(old.mean()),
                wgs_only_rmse=np.sqrt(fixed.mean()),
                fixed_better=int((old > fixed).sum()),
                ties=int((old == fixed).sum()),
            )
        )
    write_csv("arrival-performance.csv", groups)


if __name__ == "__main__":
    main()
