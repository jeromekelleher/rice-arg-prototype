"""Score only non-array WGS sites. Read genotypes and dosages from each actual output."""

import csv
import gzip
from pathlib import Path

import numpy as np
import tskit
from model import dosage

W = Path("work")
RESULT = Path("results")


def beagle(path, q):
    cache = W / (path.stem.split(".vcf")[0] + "-scores.npz")
    if cache.exists() and cache.stat().st_mtime >= path.stat().st_mtime:
        with np.load(cache) as d:
            return d["ds"], d["gt"], d["gp"]
    with gzip.open(path, "rt") as f:
        header = next(row for row in f if row.startswith("#CHROM")).split()
        columns = [header.index(s) for s in q["names"]]
        gt = np.empty((len(columns), len(q["pos"])), dtype="i1")
        ds = np.empty(gt.shape, dtype="f4")
        gp = np.empty(gt.shape + (3,), dtype="f4")
        for j, row in enumerate(f):
            fields = row.split()
            assert fields[0] == "2" and int(fields[1]) == q["pos"][j]
            assert fields[3:5] == list(q["alleles"][j])
            fmt = fields[8].split(":")
            gi, di, pi = [fmt.index(k) for k in ("GT", "DS", "GP")]
            for t, col in enumerate(columns):
                vals = fields[col].split(":")
                gt[t, j] = sum(int(a) for a in vals[gi].split("|"))
                ds[t, j] = float(vals[di])
                gp[t, j] = [float(p) for p in vals[pi].split(",")]
        assert j + 1 == gt.shape[1]
    np.savez_compressed(cache, ds=ds, gt=gt, gp=gp)
    return ds, gt, gp


def freq_baseline(q):
    cache = W / "frequencies.npy"
    if cache.exists():
        return np.load(cache)
    ts = tskit.load(W / "panel.trees")
    bases = ("A", "C", "G", "T")
    freq = []
    for v, alt in zip(ts.variants(alleles=bases), q["alleles"][:, 1], strict=True):
        assert np.all(v.genotypes >= 0)
        # simplify preserved the diploid donor tip order passed by prepare.py
        dose = (v.genotypes == bases.index(alt)).reshape(-1, 2).sum(axis=1)
        freq.append(np.bincount(dose, minlength=3) / len(dose))
    np.save(cache, freq)
    return np.asarray(freq)


def metrics(y, ds, gt, gp=None):
    ds = np.asarray(ds, dtype=float)
    truth = y - y.mean(axis=0)
    prediction = ds - ds.mean(axis=0)
    yy = (truth**2).sum(axis=0)
    pp = (prediction**2).sum(axis=0)
    yp = (truth * prediction).sum(axis=0)
    informative = yy > 0
    each = np.divide(yp**2, pp * yy, out=np.zeros_like(yp), where=pp * yy > 1e-14)
    pooled = (
        (yp.sum() ** 2) / (yy.sum() * pp.sum())
        if pp.sum() > 1e-10 and yy.sum() > 0
        else 0.0
    )
    err = ds - y
    out = dict(
        sites=y.shape[1],
        target_variable=int(informative.sum()),
        concordance=float(np.mean(gt == y)),
        alt_carrier_concordance=float(np.mean(gt[y > 0] == y[y > 0])),
        rmse=float(np.sqrt(np.mean(err**2))),
        within_site_r2=float(pooled),
        mean_site_r2=float(each[informative].mean()) if informative.any() else np.nan,
    )
    if gp is not None:
        # Beagle rounds decimal fields. Normalise each triplet before proper scoring.
        gp = np.maximum(0, gp)
        gp = gp / gp.sum(axis=-1, keepdims=True)
        actual = np.take_along_axis(gp, y[..., None], axis=-1)[..., 0]
        out["brier"] = float(np.mean((gp**2).sum(axis=-1) - 2 * actual + 1))
    return out


def write_csv(name, rows):
    with (RESULT / name).open("w") as f:
        out = csv.DictWriter(
            f, fieldnames=list(dict.fromkeys(k for r in rows for k in r))
        )
        out.writeheader()
        out.writerows(rows)


def main():
    with np.load(W / "queries.npz") as a:
        q = dict(a)
    y = np.load(W / "truth.npy")
    held = np.ones(len(q["pos"]), dtype=bool)
    held[q["ids"]] = False
    f = freq_baseline(q)
    maf = np.minimum(dosage(f) / 2, 1 - dosage(f) / 2)
    bins = {
        "all": held,
        "rare (<1%)": held & (maf < 0.01),
        "1-5%": held & (maf >= 0.01) & (maf < 0.05),
        "common (>=5%)": held & (maf >= 0.05),
    }
    rows = []
    individual = []
    profiles = {}

    def add(label, ds, gt, gp=None):
        assert (
            ds.shape == gt.shape == y.shape
            and np.isfinite(ds).all()
            and ((gt >= 0) & (gt <= 2)).all()
        )
        assert label not in profiles, f"Duplicate method entry: {label}"
        for group, mask in bins.items():
            rows.append(
                dict(
                    method=label,
                    group=group,
                    **metrics(
                        y[:, mask],
                        ds[:, mask],
                        gt[:, mask],
                        None if gp is None else gp[:, mask],
                    ),
                )
            )
        mse = ((y[:, held] - ds[:, held]) ** 2).mean(axis=1)
        profiles[label] = mse
        for i, s in enumerate(q["names"]):
            individual.append(
                dict(
                    method=label,
                    sample=s,
                    rmse=np.sqrt(mse[i]),
                    concordance=np.mean(y[i, held] == gt[i, held]),
                )
            )

    base = np.broadcast_to(f, (*y.shape, 3))
    add("frequency", dosage(base), base.argmax(axis=-1), base)
    for p in sorted(W.glob("beagle-*.vcf.gz")):
        if p.name == "beagle-calibration-input.vcf.gz":
            continue
        add(p.name.removesuffix(".vcf.gz"), *beagle(p, q))
    for s in ("observed", "observed-borrow", "thin", "thin-borrow"):
        if (W / f"{s}.npz").exists():
            with np.load(W / f"{s}.npz") as d:
                gp = d["gp"]
                add("posterior-" + s, dosage(gp), gp.argmax(axis=-1), gp)
                add("direct-" + s, d["hard"], d["hard"])
    if (W / "distant-posterior.npz").exists():
        gp = np.load(W / "distant-posterior.npz")["gp"]
        add("posterior-distant", dosage(gp), gp.argmax(axis=-1), gp)
    if (W / "coupled.npz").exists():
        gp = np.load(W / "coupled.npz")["gp"]
        add("coupled", dosage(gp), gp.argmax(axis=-1), gp)
    for p in sorted(
        [*W.glob("donor-*.npz"), *W.glob("soft-*.npz"), *W.glob("emission-*.npz")]
    ):
        gp = np.load(p)["gp"]
        add(p.stem, dosage(gp), gp.argmax(axis=-1), gp)
    for p in sorted(W.glob("ensemble-*.npz")):
        gp = np.load(p)["gp"]
        add(p.stem, dosage(gp), gp.argmax(axis=-1), gp)
    for name in (
        "full-cohort-posterior",
        "retrospective-dosage",
        "frozen-refit-control",
        "frozen-refit-dosage",
    ):
        if (W / f"{name}.npy").exists():
            dose = np.load(W / f"{name}.npy")
            add(name, dose, np.rint(dose).astype(int))
    for p in sorted(W.glob("*.npy")):
        if p.name.startswith(
            (
                "viterbi-",
                "frozen-observed-",
                "guided-",
                "patch-",
                "cohort-thread-",
                "retrospective-hard-",
                "frozen-refit-hard",
            )
        ):
            hard = np.load(p)
            add(p.stem, hard, np.rint(hard).astype(int))
    write_csv("accuracy.csv", rows)
    write_csv("by-accession.csv", individual)
    # Paired accessions are the resampling units. Genomic sites in this one region are linked.
    rng = np.random.default_rng(8327)
    idx = rng.integers(0, len(y), size=(2000, len(y)))
    intervals = []
    for method, x in profiles.items():
        baseline = "beagle-full-10000"
        if "thin" in method:
            baseline += "-thin"
        if "distant" in method:
            baseline = "beagle-distant-10000"
        if baseline not in profiles:
            continue
        delta = np.sqrt(x[idx].mean(axis=1)) - np.sqrt(
            profiles[baseline][idx].mean(axis=1)
        )
        lo, hi = np.quantile(delta, [0.025, 0.975])
        intervals.append(
            dict(
                method=method,
                comparator=baseline,
                rmse_difference=np.sqrt(x.mean()) - np.sqrt(profiles[baseline].mean()),
                lower=lo,
                upper=hi,
            )
        )
    if "beagle-tuned" in profiles:
        for method, x in profiles.items():
            if "thin" in method or "distant" in method:
                continue
            diff = np.sqrt(x[idx].mean(axis=1)) - np.sqrt(
                profiles["beagle-tuned"][idx].mean(axis=1)
            )
            lo, hi = np.quantile(diff, [0.025, 0.975])
            intervals.append(
                dict(
                    method=method,
                    comparator="beagle-tuned",
                    rmse_difference=np.sqrt(x.mean())
                    - np.sqrt(profiles["beagle-tuned"].mean()),
                    lower=lo,
                    upper=hi,
                )
            )
    write_csv("paired-bootstrap.csv", intervals)
    for r in rows:
        if r["group"] == "all":
            print(r["method"], round(r["rmse"], 4), round(r["within_site_r2"], 4))


if __name__ == "__main__":
    main()
