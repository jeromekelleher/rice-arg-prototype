"""Compare the complete WGS genotype matrix and all sample identities with the original ARG."""

import json
from pathlib import Path
import gzip

import numpy as np
import tskit
import zarr

data = Path("../rice-data")
w = zarr.open_group(str(data / "chr2_first_10k.vcz"), mode="r")
ts = tskit.load(data / "chr2_first_10k.trees")
wgs = list(w["sample_id"][:])
for s, i in zip(wgs, ts.individuals(), strict=True):
    assert s == i.metadata["variant_data_sample_id"]
    np.testing.assert_array_equal(i.nodes, [i.id * 2, i.id * 2 + 1])
q = dict(np.load("work/queries.npz"))
bases = ("A", "C", "G", "T")
codes = np.array(
    [[bases.index(ref), bases.index(alt)] for ref, alt in q["alleles"]], dtype="i1"
)
gt = w["call_genotype"]
n = 0
for v in ts.variants(alleles=bases):
    k = v.site.id
    if k % gt.chunks[0] == 0:
        chunk = gt[k : k + gt.chunks[0]].reshape(-1, ts.num_samples)
        assert (chunk >= 0).all()
    np.testing.assert_array_equal(v.genotypes, codes[k][chunk[k % gt.chunks[0]]])
    n += ts.num_samples
with gzip.open("work/reference-full.vcf.gz", "rt") as f:
    samples = next(line.split()[9:] for line in f if line.startswith("#CHROM"))
assert samples == [s for s in wgs if s not in set(q["ers"])]
called = q["doses"] >= 0
truth = np.load("work/truth.npy")
result = dict(
    wgs_alleles_compared=n,
    wgs_arg_disagreements=0,
    beagle_donors=len(samples),
    typed_matches=int((q["doses"][called] == truth[:, q["ids"]][called]).sum()),
    typed_joint_calls=int(called.sum()),
    wgs_untyped_sites=q["pos"].size - q["ids"].size,
)
Path("results/input-audit.json").write_text(json.dumps(result, indent=2) + "\n")
print(result)
