"""An independent target-cohort control using WGS pseudo-arrays at the same marker positions."""

import csv
import gzip
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import tskit
from evaluate import metrics, beagle
from full_thread import donor_phase
from impute import parameters
from model import Model, dosage


def truth_from_bcf(names, path, q):
    namefile = path / "pseudo-targets.txt"
    namefile.write_text("\n".join(names) + "\n")
    cmd = [
        "bcftools",
        "query",
        "-H",
        "-S",
        str(namefile),
        "-r",
        "2:364-147132",
        "-f",
        r"%POS\t%REF\t%ALT[\t%GT]\n",
        "../rice-data/chr_2.conca.bcf",
    ]
    output = subprocess.check_output(cmd, text=True).splitlines()
    ordered = re.findall(r"\[\d+\]([^\s]+):GT", output[0])
    assert set(ordered) == set(names)
    rows = []
    for j, line in enumerate(output[1:]):
        pos, ref, alt, *gt = line.split()
        assert int(pos) == q["pos"][j] and [ref, alt] == list(q["alleles"][j])
        rows.append([sum(map(int, x.split("|"))) for x in gt])
    return np.asarray(rows, dtype="i1").T[[ordered.index(s) for s in names]]


def main():
    w = Path("work")
    q = dict(np.load(w / "queries.npz"))
    base = tskit.load(w / "panel.trees")
    rng = np.random.default_rng(18249)
    sample = sorted(rng.choice(base.num_individuals, 96, replace=False))
    ref = [i for i in base.individuals() if i.id not in sample]
    names = [base.individual(i).metadata["variant_data_sample_id"] for i in sample]
    assert set(names).isdisjoint(q["ers"])
    tips = np.concatenate([i.nodes for i in ref])
    panel = base.simplify(tips, filter_sites=False)
    y = truth_from_bcf(names, w, q)
    held = np.ones(y.shape[1], dtype=bool)
    held[q["ids"]] = False
    truth50 = np.load(w / "truth.npy")[:, q["ids"]]
    empirical = np.array(
        [np.bincount(q["doses"][truth50 == x] + 1, minlength=4) for x in (0, 1, 2)]
    )
    clean = y[:, q["ids"]].copy()
    noisy = clean.copy()
    for x, counts in enumerate(empirical):
        noisy[clean == x] = rng.choice(
            [-1, 0, 1, 2], size=(clean == x).sum(), p=counts / counts.sum()
        )
    keep = np.ones(base.num_samples, dtype=bool)
    keep[np.concatenate([base.individual(i).nodes for i in sample])] = False
    donor = q["donor_alt"][:, keep]
    donor = donor[:, rng.permutation(donor.shape[1])]
    engine = Model(panel, q["alleles"], *parameters())
    co = w / "pseudo-control"
    co.mkdir(exist_ok=True)
    rf = co / "donors.txt"
    rf.write_text("\n".join(i.metadata["variant_data_sample_id"] for i in ref) + "\n")
    refvcf = co / "reference.vcf.gz"
    if not refvcf.exists():
        with subprocess.Popen(
            [
                "bcftools",
                "view",
                "-r",
                "2:364-147132",
                "-S",
                str(rf),
                "-Ou",
                "../rice-data/chr_2.conca.bcf",
            ],
            stdout=subprocess.PIPE,
        ) as v:
            subprocess.run(
                [
                    "bcftools",
                    "annotate",
                    "-x",
                    "INFO,^FORMAT/GT",
                    "-Oz",
                    "-o",
                    str(refvcf),
                ],
                stdin=v.stdout,
                check=True,
            )
            assert v.wait() == 0
    rows = []
    for tag, d in (("clean", clean), ("noisy", noisy)):
        gps = []
        approx = 0
        for o in d:
            if (o == 1).sum() <= 4:
                gp, _ = engine.diploid(o, q["ids"])
            else:
                approx += 1
                h, k = donor_phase(o, q["ids"], panel.num_sites, donor)
                a = engine.probabilities(h)[0]
                b = engine.probabilities(k)[0]
                gp = np.stack(
                    [(1 - a) * (1 - b), a * (1 - b) + (1 - a) * b, a * b], axis=-1
                )
            gps.append(gp.astype("f4"))
        gp = np.stack(gps)
        rows.append(
            dict(
                method="tsls",
                scenario=tag,
                approx_phase=approx,
                **metrics(
                    y[:, held],
                    dosage(gp)[:, held],
                    gp[:, held].argmax(axis=-1),
                    gp[:, held],
                ),
            )
        )
        gt = co / f"{tag}-targets.vcf.gz"
        with (
            gzip.open(w / "targets.vcf.gz", "rt") as origin,
            gzip.open(gt, "wt") as out,
        ):
            for line in origin:
                if line.startswith("##"):
                    out.write(line)
                else:
                    break
            out.write(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(names)
                + "\n"
            )
            for j, s in enumerate(q["ids"]):
                fields = [
                    "2",
                    str(q["pos"][s]),
                    ".",
                    *q["alleles"][s],
                    ".",
                    ".",
                    ".",
                    "GT",
                ]
                out.write(
                    "\t".join(
                        fields + [["0/0", "0/1", "1/1", "./."][x] for x in d[:, j]]
                    )
                    + "\n"
                )
        prefix = co / f"pseudo-{tag}"
        with (co / f"{tag}.stdout").open("w") as log:
            subprocess.run(
                [
                    "java",
                    "-Xmx4g",
                    "-jar",
                    str(w / "beagle.jar"),
                    f"gt={gt}",
                    f"ref={refvcf}",
                    "ne=10000",
                    "seed=73",
                    "gp=true",
                    "nthreads=2",
                    f"out={prefix}",
                ],
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        ds, gt, gp = beagle(Path(str(prefix) + ".vcf.gz"), dict(q, names=names))
        rows.append(
            dict(
                method="beagle",
                scenario=tag,
                approx_phase="",
                **metrics(y[:, held], ds[:, held], gt[:, held], gp[:, held]),
            )
        )
        print(rows[-2:], flush=True)
    with open("results/pseudo-array-control.csv", "w") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    Path("results/pseudo-array-design.json").write_text(
        json.dumps(
            dict(
                targets=len(names),
                seed=18249,
                donors=len(ref),
                emission_counts=empirical.tolist(),
                missing_noisy=int((noisy < 0).sum()),
                input_discordant=int(((noisy >= 0) & (noisy != clean)).sum()),
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
