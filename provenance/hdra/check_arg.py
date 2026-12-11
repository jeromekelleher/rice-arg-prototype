"""Find array markers usable with the local ARG and compare published sample pairs."""
import csv
import gzip
import re
from collections import Counter
from pathlib import Path

import numpy as np
import tskit
import zarr

root = Path(__file__).resolve().parent
hdra = zarr.open_consolidated(str(root / "GSE71553.vcz"))
wgs = zarr.open_group(str(root.parent / "chr2_first_10k.vcz"), mode="r")
ts = tskit.load(root.parent / "chr2_first_10k.trees")
positions = wgs["variant_position"][:]
alleles = wgs["variant_allele"][:]
np.testing.assert_array_equal(positions, ts.sites_position)
assert list(wgs["contig_id"][:]) == ["2"]
with gzip.open(root / "GCF_001433935.1_IRGSP-1.0_genomic.fna.gz", "rb") as fasta:
    seq = bytearray()
    for line in fasta:
        if line.startswith(b">"):
            if seq:
                break
            on_chr2 = re.search(rb"chromosome 2, IRGSP-1.0", line) is not None
        elif on_chr2:
            seq.extend(line.rstrip().upper())
assert len(seq) == wgs["contig_length"][0]
assert all(seq[p-1:p-1+len(ref)].decode() == ref for p, (ref, _) in zip(positions, alleles))

with (root / "truth-pairs.tsv").open() as f:
    pairs = list(csv.DictReader(f, delimiter="\t"))
individuals = {i.metadata["variant_data_sample_id"]: i for i in ts.individuals()}
nodes = np.concatenate([individuals[p["ena_sample"]].nodes for p in pairs])
assert len(set(nodes)) == 2 * len(pairs)
samples = list(hdra["sample_id"][:])
sample_indices = [samples.index(p["sample_id"]) for p in pairs]
chrom = list(hdra["contig_id"][:]).index("2")
pos = hdra["variant_position"][:]
within = np.flatnonzero((hdra["variant_contig"][:] == chrom) &
                        (pos >= positions[0]) & (pos <= positions[-1]))
region = slice(within[0], within[-1] + 1)
ref_alts = hdra["variant_allele"][region]
markers = hdra["variant_id"][region]
calls = hdra["call_genotype"].oindex[region, sample_indices, :]
site_for_pos = {int(p): i for i, p in enumerate(positions)}
wanted = set(pos[within])
variants = {int(v.site.position): v for v in ts.variants(samples=nodes, copy=True)
            if v.site.position in wanted}
status_counts = Counter()
same = compared = 0
loci = set()
with (root / "arg-markers.tsv").open("w") as out:
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["array_row", "marker_id", "chrom", "pos", "ref", "alt", "arg_site_id",
                     "arg_ancestral_state", "status"])
    for k, row in enumerate(within):
        p = int(pos[row])
        ref, alt = ref_alts[k]
        sid = site_for_pos.get(p)
        state = ""
        if sid is None:
            status = "no_arg_site"
        else:
            v = variants[p]
            state = v.site.ancestral_state
            if list(alleles[sid]) != [ref, alt]:
                status = "allele_mismatch"
            elif not {ref, alt}.issubset(v.alleles):
                status = "allele_absent_in_tree"
            else:
                status = "exact"
                assert p not in loci, "Handle duplicate exact assays before scoring"
                loci.add(p)
                vgs = v.genotypes.reshape(-1, 2)
                valid = (vgs >= 0).all(axis=1) & (calls[k] >= 0).all(axis=1)
                ts_dosage = (vgs == v.alleles.index(alt)).sum(axis=1)
                same += int(np.sum(valid & (ts_dosage == calls[k].sum(axis=1))))
                compared += int(valid.sum())
        status_counts[status] += 1
        writer.writerow([row, markers[k], 2, p, ref, alt, "" if sid is None else sid,
                         state, status])
print(f"{len(within)} assays in span; {dict(status_counts)}")
print(f"{len(pairs)} paired individuals, {same}/{compared} observed diploid calls agree")
