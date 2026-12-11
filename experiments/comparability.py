"""Paired Beagle comparisons on matched output types for both existing ARG intervals."""

from pathlib import Path
import numpy as np
import tskit
from evaluate import beagle, write_csv
from model import dosage
from thread import decode


def rows_for_locus(label, q, truth, comparison, models):
    mask = np.ones(len(q["pos"]), dtype=bool)
    mask[q["ids"]] = False
    y = truth[:, mask]
    bds, bgt, _ = comparison
    references = {"dosage": bds[:, mask], "hard": bgt[:, mask]}
    rows = []
    confusion = []
    boot = np.random.default_rng(1850).integers(0, len(y), (2000, len(y)))
    for method, kind, pred in models:
        p = pred[:, mask]
        reference = references[kind]
        err = ((p - y) ** 2).mean(axis=1)
        err_ref = ((reference - y) ** 2).mean(axis=1)
        diff = np.sqrt(err[boot].mean(axis=1)) - np.sqrt(err_ref[boot].mean(axis=1))
        lo, hi = np.quantile(diff, [0.025, 0.975])
        rows.append(
            dict(
                locus=label,
                method=method,
                prediction=kind,
                rmse=np.sqrt(err.mean()),
                beagle_rmse=np.sqrt(err_ref.mean()),
                delta=np.sqrt(err.mean()) - np.sqrt(err_ref.mean()),
                boot_lower=lo,
                boot_upper=hi,
                accessions_better=int((err < err_ref).sum()),
                ties=int((err == err_ref).sum()),
            )
        )
        if kind == "hard":
            for true in range(3):
                for call in range(3):
                    confusion.append(
                        dict(
                            locus=label,
                            method=method,
                            wgs=true,
                            called=call,
                            count=int(((y == true) & (p == call)).sum()),
                        )
                    )
    return rows, confusion


def main():
    w = Path("work")
    rows = []
    confusion = []
    for label in ("primary", "second"):
        if label == "primary":
            q = dict(np.load(w / "queries.npz"))
            y = np.load(w / "truth.npy")
            bg = beagle(w / "beagle-full-10000.vcf.gz", q)
            gp = np.load(w / "observed.npz")["gp"]
            models = [
                ("posterior", "dosage", dosage(gp)),
                ("posterior-mode", "hard", gp.argmax(axis=-1)),
            ]
            for f in (
                "viterbi-observed-forward-10",
                "guided-observed-borrow-forward-10-0.04",
                "patch-observed-borrow-forward-10",
                "cohort-thread-hard",
                "guided-cohort-hard",
                "retrospective-hard-0.0",
                "frozen-refit-hard",
            ):
                if (w / f"{f}.npy").exists():
                    models.append((f, "hard", np.load(w / f"{f}.npy")))
            for f in (
                "full-cohort-posterior",
                "retrospective-dosage",
                "frozen-refit-dosage",
            ):
                if (w / f"{f}.npy").exists():
                    models.append((f, "dosage", np.load(w / f"{f}.npy")))
            if (w / "beagle-full-10000-cohort.vcf.gz").exists():
                full_bg = beagle(w / "beagle-full-10000-cohort.vcf.gz", q)
                full_models = [
                    item
                    for item in models
                    if item[0].startswith(
                        (
                            "cohort-",
                            "guided-cohort-",
                            "full-cohort-",
                            "retrospective-",
                            "frozen-refit-",
                        )
                    )
                ]
                if full_models:
                    full_models.append(("beagle", "hard", full_bg[1]))
                    r, c = rows_for_locus(
                        "primary-full-cohort", q, y, full_bg, full_models
                    )
                    rows.extend(r)
                    confusion.extend(c)
        else:
            root = w / "second-locus"
            q = dict(np.load(root / "query.npz"))
            y = np.load(root / "truth.npy")
            bg = beagle(root / "second-locus-beagle.vcf.gz", q)
            gp = np.load(root / "predictions.npz")["gp"]
            models = [
                ("posterior", "dosage", dosage(gp)),
                ("posterior-mode", "hard", gp.argmax(axis=-1)),
            ]
            for mode in ("viterbi", "guided", "patch"):
                ts = tskit.load(root / f"{mode}.trees")
                lookup = {
                    i.metadata["array_id"]: i.nodes
                    for i in ts.individuals()
                    if "array_id" in i.metadata
                }
                gt = decode(
                    ts, np.concatenate([lookup[s] for s in q["names"]]), q["alleles"]
                )
                models.append(
                    (f"thread-{mode}", "hard", gt.reshape(len(y), 2, -1).sum(axis=1))
                )
        models.append(("beagle", "hard", bg[1]))
        r, c = rows_for_locus(label, q, y, bg, models)
        rows.extend(r)
        confusion.extend(c)
    write_csv("matched-output-comparisons.csv", rows)
    write_csv("genotype-confusion.csv", confusion)


if __name__ == "__main__":
    main()
