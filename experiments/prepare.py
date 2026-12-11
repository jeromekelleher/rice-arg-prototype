"""Extract actual array queries and separate WGS truth; prune target tips from the ARG."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import tskit
import zarr


def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("../rice-data"))
    ap.add_argument("--work", type=Path, default=Path("work"))
    a = ap.parse_args()
    a.work.mkdir(exist_ok=True, parents=True)
    w = zarr.open_group(str(a.data / "chr2_first_10k.vcz"), mode="r")
    h = zarr.open_consolidated(str(a.data / "hdra/GSE71553.vcz"))
    pair = read_rows(a.data / "hdra/truth-pairs.tsv")
    marks = [
        r for r in read_rows(a.data / "hdra/arg-markers.tsv") if r["status"] == "exact"
    ]
    targ = [r["ena_sample"] for r in pair]
    arr = [r["sample_id"] for r in pair]
    ts_path = a.data / "chr2_first_10k.trees"
    ts = tskit.load(ts_path)
    positions = w["variant_position"][:]
    alleles = w["variant_allele"][:].astype(str)
    np.testing.assert_array_equal(positions, ts.sites_position)
    ids = np.array([int(r["arg_site_id"]) for r in marks])
    np.testing.assert_array_equal(alleles[ids], [[r["ref"], r["alt"]] for r in marks])
    hi = list(h["sample_id"][:])
    gt = h["call_genotype"].oindex[
        [int(r["array_row"]) for r in marks], [hi.index(s) for s in arr], :
    ]
    dose = gt.sum(axis=2).T.astype("i1")
    dose[(gt < 0).any(axis=2).T] = -1
    wi = list(w["sample_id"][:])
    truth = (
        w["call_genotype"]
        .oindex[:, [wi.index(s) for s in targ], :]
        .sum(axis=2)
        .T.astype("i1")
    )
    assert len(set(targ)) == len(targ) == 50 and truth.min() >= 0
    donors = [
        i for i in ts.individuals() if i.metadata["variant_data_sample_id"] not in targ
    ]
    tips = np.concatenate([i.nodes for i in donors])
    panel = ts.simplify(tips, filter_sites=False)
    np.testing.assert_array_equal(panel.sites_position, positions)
    assert panel.num_samples == ts.num_samples - len(targ) * 2
    assert not set(targ).intersection(
        i.metadata["variant_data_sample_id"] for i in panel.individuals()
    )
    panel.dump(a.work / "panel.trees")
    # The input donor genotypes used for phasing are decoded only at assayed sites.
    typed = np.zeros(ts.num_sites, dtype=bool)
    typed[ids] = True
    donor_calls = np.stack(
        [
            v.genotypes.copy()
            for v in panel.variants(alleles=("A", "C", "G", "T"))
            if typed[v.site.id]
        ]
    )
    alt = np.array([("A", "C", "G", "T").index(s) for s in alleles[ids, 1]])
    assert np.all(donor_calls >= 0)
    np.savez_compressed(
        a.work / "queries.npz",
        ids=ids,
        pos=positions,
        alleles=alleles,
        doses=dose,
        donor_alt=(donor_calls == alt[:, None]),
        names=arr,
        ers=targ,
    )
    np.save(a.work / "truth.npy", truth)
    (a.work / "exclude.txt").write_text("\n".join(targ) + "\n")
    with gzip.open(a.work / "targets.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=2,length=35937250>\n")
        f.write(
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Unphased array genotype">\n'
        )
        f.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(arr)
            + "\n"
        )
        for col, site in enumerate(ids):
            fields = [
                "2",
                str(positions[site]),
                ".",
                *alleles[site],
                ".",
                ".",
                ".",
                "GT",
            ]
            calls = [{0: "0/0", 1: "0/1", 2: "1/1", -1: "./."}[x] for x in dose[:, col]]
            f.write("\t".join(fields + calls) + "\n")
    print(
        json.dumps(
            dict(
                original_sha256=hashlib.sha256(ts_path.read_bytes()).hexdigest(),
                donors=len(donors),
                haplotypes=panel.num_samples,
                sites=panel.num_sites,
                nodes=panel.num_nodes,
                typed=len(ids),
                heterozygotes=int((dose == 1).sum()),
                missing=int((dose < 0).sum()),
            )
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
