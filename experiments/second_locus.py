"""Replicate on the disjoint, pre-existing 20 kb pilot ARG, with frozen primary settings."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import tskit

W = Path("work/second-locus")


def prepare():
    import zarr

    W.mkdir(exist_ok=True, parents=True)
    source = Path("../rice-data/run/pilot/test.trees")
    ts = tskit.load(source)
    g = zarr.open_group("../rice-data/run/pilot/test.vcz", mode="r")
    h = zarr.open_consolidated("../rice-data/hdra/GSE71553.vcz")
    q = dict(np.load("work/queries.npz"))
    pos = g["variant_position"][:]
    alleles = g["variant_allele"][:].astype(str)
    np.testing.assert_array_equal(pos, ts.sites_position)
    c = list(h["contig_id"][:]).index("2")
    hp = h["variant_position"][:]
    rows = np.flatnonzero(
        (h["variant_contig"][:] == c) & (hp >= pos[0]) & (hp <= pos[-1])
    )
    bypos = {p: j for j, p in enumerate(pos)}
    selected = []
    ids = []
    for row, pair in zip(rows, h["variant_allele"].oindex[rows, :], strict=True):
        s = bypos.get(hp[row])
        if s is not None and list(pair) == list(alleles[s]):
            selected.append(row)
            ids.append(s)
    assert ids and len(ids) == len(set(ids))
    samples = list(h["sample_id"][:])
    gt = h["call_genotype"].oindex[selected, [samples.index(n) for n in q["names"]], :]
    dose = gt.sum(axis=-1).T.astype("i1")
    dose[np.any(gt < 0, axis=-1).T] = -1
    individuals = list(g["sample_id"][:])
    truth = (
        g["call_genotype"]
        .oindex[:, [individuals.index(n) for n in q["ers"]], :]
        .sum(axis=2)
        .T
    )
    assert np.min(truth) >= 0
    forbidden = set(q["ers"])
    donors = np.concatenate(
        [
            i.nodes
            for i in ts.individuals()
            if i.metadata["variant_data_sample_id"] not in forbidden
        ]
    )
    panel = ts.simplify(donors, filter_sites=False)
    panel.dump(W / "panel.trees")
    np.savez(
        W / "query.npz", ids=ids, pos=pos, alleles=alleles, names=q["names"], dose=dose
    )
    np.save(W / "truth.npy", truth)
    with (
        gzip.open("work/targets.vcf.gz", "rt") as old,
        gzip.open(W / "targets.vcf.gz", "wt") as f,
    ):
        for line in old:
            if line.startswith("#"):
                f.write(line)
            else:
                break
        code = np.array(["0/0", "0/1", "1/1", "./."])
        for j, s in enumerate(ids):
            fields = [
                "2",
                str(pos[s]),
                ".",
                *alleles[s],
                ".",
                ".",
                ".",
                "GT",
                *code[dose[:, j]],
            ]
            f.write("\t".join(fields) + "\n")
    with subprocess.Popen(
        [
            "bcftools",
            "view",
            "-r",
            f"2:{pos[0]}-{pos[-1]}",
            "-S",
            "^work/exclude.txt",
            "-Ou",
            "../rice-data/chr_2.conca.bcf",
        ],
        stdout=subprocess.PIPE,
    ) as proc:
        subprocess.run(
            [
                "bcftools",
                "annotate",
                "-x",
                "INFO,^FORMAT/GT",
                "-Oz",
                "-o",
                str(W / "ref.vcf.gz"),
            ],
            stdin=proc.stdout,
            check=True,
        )
        assert proc.wait() == 0
    Path("results/second-locus-design.json").write_text(
        json.dumps(
            dict(
                sites=len(pos),
                typed=len(ids),
                interval=[int(pos[0]), int(pos[-1])],
                donor_haplotypes=panel.num_samples,
                original_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                input_concordance=float(
                    (dose[dose >= 0] == truth[:, ids][dose >= 0]).mean()
                ),
            ),
            indent=2,
        )
        + "\n"
    )


def benchmark():
    from evaluate import beagle, metrics, write_csv
    from model import Model, dosage
    from impute import parameters
    from thread import thread_batch

    q = dict(np.load(W / "query.npz"))
    ts = tskit.load(W / "panel.trees")
    eng = Model(ts, q["alleles"], *parameters())
    post = []
    ph = []
    hp = []
    direct = []
    for row in q["dose"]:
        gp, (h, k) = eng.diploid(row, q["ids"])
        post.append(gp)
        ph.append([h, k])
        p = eng.probabilities(h)[0]
        hp.append([p, p if np.array_equal(h, k) else eng.probabilities(k)[0]])
        a = eng.path(h)
        b = a if np.array_equal(h, k) else eng.path(k)
        direct.append(a.matched_haplotype + b.matched_haplotype)
    post = np.array(post)
    direct = np.array(direct)
    ph = np.array(ph)
    hp = np.array(hp)
    np.savez_compressed(W / "predictions.npz", gp=post, direct=direct)
    methods = {
        "tsls-posterior": (dosage(post), post.argmax(axis=-1), post),
        "direct-viterbi": (direct, direct, None),
    }
    for mode in ("viterbi", "guided", "patch"):
        cur = ts
        hard = np.empty_like(direct)
        for start in range(0, len(hard), 10):
            batch = range(start, min(start + 10, len(hard)))
            cur, gt, _ = thread_batch(
                cur,
                ts,
                batch,
                q["names"],
                ph,
                q["alleles"],
                -float(start // 10 + 1),
                parameters(),
                mode,
                hp,
                post.argmax(axis=-1),
            )
            hard[batch] = gt.reshape(len(batch), 2, -1).sum(axis=1)
        cur.dump(W / f"{mode}.trees")
        methods["thread-" + mode] = (hard, hard, None)
    with (W / "beagle.stdout").open("w") as f:
        subprocess.run(
            [
                "java",
                "-Xmx4g",
                "-jar",
                "work/beagle.jar",
                f"gt={W}/targets.vcf.gz",
                f"ref={W}/ref.vcf.gz",
                f"out={W}/second-locus-beagle",
                "gp=true",
                "nthreads=2",
                "ne=10000",
                "seed=73",
            ],
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True,
        )
    methods["beagle"] = beagle(W / "second-locus-beagle.vcf.gz", q)
    mask = np.ones(len(q["pos"]), dtype=bool)
    mask[q["ids"]] = False
    truth = np.load(W / "truth.npy")
    results = [
        dict(
            method=k,
            **metrics(
                truth[:, mask],
                ds[:, mask],
                gt[:, mask],
                None if gp is None else gp[:, mask],
            ),
        )
        for k, (ds, gt, gp) in methods.items()
    ]
    write_csv("second-locus.csv", results)
    print(results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["prepare", "benchmark"])
    if p.parse_args().stage == "prepare":
        prepare()
    else:
        benchmark()
