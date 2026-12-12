"""Audit donor identities, coordinates and all called alleles against the raw VCZ."""

import argparse
import json
import tomllib
from pathlib import Path

import numpy as np
import tskit
import zarr


def donor_columns(ts, ids, excluded, output):
    index = {name: j for j, name in enumerate(ids)}
    expected = set(ids) - excluded
    observed = [i.metadata["sample_id"] for i in ts.individuals()]
    assert len(observed) == len(expected) and set(observed) == expected
    columns = []
    with output.open("w") as f:
        print("sample_id", "column", "individual", "node", "phase", sep="\t", file=f)
        for u in ts.samples():
            node = ts.node(u)
            md = node.metadata
            name = md["sample_id"]
            phase = md["ploidy_index"]
            assert md["source"] == "rice" and name in expected
            assert node.individual >= 0 and observed[node.individual] == name
            assert phase in (0, 1)
            columns.append(2 * index[name] + phase)
            print(name, index[name], node.individual, u, phase, sep="\t", file=f)
    assert len(columns) == len(set(columns)) == 2 * len(expected)
    return np.array(columns)


def eligible_rows(pos, alleles, aa, intervals):
    snps = np.isin(alleles[:, :2], list("ACGT")).all(axis=1)
    snps &= (alleles[:, 2:] == "").all(axis=1)
    rows = np.flatnonzero(snps)
    _, inverse, counts = np.unique(pos[rows], return_inverse=True, return_counts=True)
    rows = rows[counts[inverse] == 1]
    known = (aa[rows, None] == alleles[rows, :2]).any(axis=1)
    covered = np.zeros(len(rows), dtype=bool)
    for left, right in intervals:
        covered |= (pos[rows] >= left) & (pos[rows] < right)
    return rows[known & covered]


def validate(out, panel):
    cfg = tomllib.loads((out / "run.toml").read_text())
    source = cfg["source"][0]
    store = zarr.open_group(source["path"], mode="r")
    ts = tskit.load(out / "result.trees")
    assert ts.sequence_length == store["contig_length"][0]
    excluded = set(panel["paired"] + panel["masked"])
    assert set(source["samples"].removeprefix("^").split(",")) == excluded
    columns = donor_columns(ts, store["sample_id"][:], excluded, out / "samples.tsv")
    intervals = ts.metadata["sequence_intervals"]
    start, end = map(int, source["regions"].split(":")[1].split("-"))
    for left, right in intervals:
        assert start <= left < right <= end + 1
    pos = store["variant_position"][:]
    n = np.searchsorted(pos, end, side="right")
    alleles = store["variant_allele"][:n].astype(object)
    aa = store["variant_AA"][:n].astype(object)
    rows = eligible_rows(pos[:n], alleles, aa, intervals)
    np.testing.assert_array_equal(ts.sites_position, pos[rows])
    np.save(out / "site_to_vcz.npy", rows)
    gt = store["call_genotype"]
    width = gt.chunks[0]
    block = -1
    checked = 0
    for row, variant in zip(rows, ts.variants(), strict=True):
        if row // width != block:
            block = row // width
            calls = gt[block * width : (block + 1) * width]
        assert variant.site.ancestral_state == aa[row]
        expected = calls[row % width].ravel()[columns]
        codes = np.array(
            [
                0 if a == alleles[row, 0] else 1 if a == alleles[row, 1] else -1
                for a in variant.alleles
            ]
        )
        actual = codes[variant.genotypes]
        errors = (expected >= 0) & (actual != expected)
        if errors.any():
            raise ValueError(f"{errors.sum()} discrepancies at {pos[row]}")
        checked += int((expected >= 0).sum())
    report = {
        "sites": ts.num_sites,
        "trees": ts.num_trees,
        "donors": ts.num_individuals,
        "samples": ts.num_samples,
        "intervals": intervals,
        "checked": checked,
        "nodes": ts.num_nodes,
        "edges": ts.num_edges,
        "mutations": ts.num_mutations,
    }
    (out / "validation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("panel", type=Path)
    args = parser.parse_args()
    validate(args.out, json.loads(args.panel.read_text()))
