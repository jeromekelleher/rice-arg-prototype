"""Cross-fit chip measurement likelihoods for an inbred (single latent haplotype) model."""

import argparse
import csv
from pathlib import Path
import numpy as np

W = Path("work")


def get_signal():
    import zarr

    q = dict(np.load(W / "queries.npz"))
    with open("provenance/hdra/arg-markers.tsv") as f:
        rows = [
            int(r["array_row"])
            for r in csv.DictReader(f, delimiter="\t")
            if r["status"] == "exact"
        ]
    h = zarr.open_consolidated("../rice-data/hdra/GSE71553.vcz")
    samples = list(h["sample_id"][:])
    values = h["call_Signal"].oindex[rows, [samples.index(n) for n in q["names"]]].T
    np.save(W / "signal.npy", values)


def fit():
    import tskit
    from impute import parameters
    from model import Model
    from evaluate import write_csv

    q = dict(np.load(W / "queries.npz"))
    ids = q["ids"]
    obs = q["doses"]
    truth = np.load(W / "truth.npy")[:, ids]
    signal = np.load(W / "signal.npy")
    bin_id = np.digitize(signal, [5, 10, 20])
    report = []
    for g in range(3):
        for b in range(4):
            mask = (obs == g) & (bin_id == b)
            report.append(
                dict(
                    array_dose=g,
                    signal_bin=["<5", "5-10", "10-20", ">=20"][b],
                    n=int(mask.sum()),
                    wgs_ref=int((truth[mask] == 0).sum()),
                    wgs_het=int((truth[mask] == 1).sum()),
                    wgs_alt=int((truth[mask] == 2).sum()),
                )
            )
    write_csv("signal-audit.csv", report)
    engine = Model(tskit.load(W / "panel.trees"), q["alleles"], *parameters())
    splits = np.array_split(np.random.default_rng(12359).permutation(len(obs)), 5)
    for method in ("mask-heterozygotes", "crossfit-call", "crossfit-signal"):
        gp = np.empty((len(obs), len(q["pos"]), 3), dtype="f4")
        for test in splits:
            train = np.ones(len(obs), dtype=bool)
            train[test] = False
            bins = 4 if method == "crossfit-signal" else 1
            z = obs * bins + (bin_id if bins == 4 else 0)
            # Called data only. For each truly homozygous state, estimate the distribution
            # of the observed call category and quality, with a symmetric half-count prior.
            counts = []
            for true_state in (0, 2):
                valid = train[:, None] & (truth == true_state) & (obs >= 0)
                counts.append(np.bincount(z[valid], minlength=3 * bins) + 0.5)
            likelihood = np.stack(counts)
            likelihood /= likelihood.sum(axis=1, keepdims=True)
            for i in test:
                keep = obs[i] >= 0
                if method == "mask-heterozygotes":
                    keep = keep & (obs[i] != 1)
                    logodds = (obs[i, keep] - 1) * np.log(
                        (1 - engine.error) / engine.error
                    )
                else:
                    cat = z[i, keep]
                    logodds = np.log(likelihood[1, cat] / likelihood[0, cat])
                h = np.full(engine.index.ts.num_sites, -1, dtype="i1")
                h[ids[keep]] = (logodds > 0).astype("i1")
                mu = np.full(len(h), engine.error)
                mu[ids[keep]] = 1 / (1 + np.exp(abs(logodds)))
                pr, _ = engine.posterior.run(h, engine.r, mu)
                p = np.clip(pr[:, 1], 0, 1)
                # An explicitly autozygous working model leaves comparable continuous dosages.
                gp[i] = np.stack([1 - p, np.zeros_like(p), p], axis=-1)
        np.savez_compressed(W / f"emission-{method}.npz", gp=gp)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["extract", "fit"])
    if parser.parse_args().stage == "extract":
        get_signal()
    else:
        fit()
