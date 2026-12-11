"""Infer the arm or the pilot with the pinned tsinfer environment."""
import argparse
import gzip
import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess
import shutil
import tempfile

import numpy as np
import tsinfer
import tskit
import zarr

parser = argparse.ArgumentParser()
parser.add_argument("--pilot", action="store_true")
parser.add_argument("--first-100k", action="store_true")
parser.add_argument("--first-10k", action="store_true")
args = parser.parse_args()
subset = args.first_10k or args.first_100k
pilot = args.pilot
root = Path(__file__).resolve().parent.parent
work = root / ("run/pilot" if pilot else "run")
store = work / "test.vcz" if pilot else root / "chr2_short_arm.vcz"
bcf = work / ("test.bcf" if pilot else "arm.bcf")
output = work / "test.trees" if pilot else root / "chr2_short_arm.trees"
length = 1020001 if pilot else 13600001
if subset:
    size = "10k" if args.first_10k else "100k"
    count = int(size[:-1]) * 1000
    work = root / "run" / size
    store = root / f"chr2_first_{size}.vcz"
    bcf = root / "run/arm.bcf"
    output = root / f"chr2_first_{size}.trees"
    length = 147_133 if args.first_10k else 1_526_532
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
assert tsinfer.__version__ == "0.5.1"
g = zarr.open_group(str(store), mode="r")
positions = g["variant_position"][:]
alleles = g["variant_allele"][:].astype(str)
raw = g["variant_AA"][:].astype(str)
valid = np.any(alleles == raw[:, None], axis=1) & ~np.isin(raw, ["", ".", "N"])
aa = np.where(valid, raw, "N")
if subset:
    original = zarr.open_group(str(root / "chr2_short_arm.vcz"), mode="r")
    for field in ("variant_position", "variant_allele", "ancestral_state"):
        np.testing.assert_array_equal(g[field][:], original[field][:count])
elif not pilot:
    source_qc = json.loads((work / "source-qc.json").read_text())
    digest = hashlib.sha256()
    for pos, (ref, alt), call in zip(positions, alleles, raw, strict=True):
        digest.update(f"{pos}\t{ref}\t{alt}\t{call or '.'}\n".encode())
    assert digest.hexdigest() == source_qc["position_ref_alt_aa_sha256"]
samples = subprocess.check_output(["bcftools", "query", "-l", bcf], text=True).splitlines()
assert samples == list(g["sample_id"][:]) and len(samples) == 19035
assert len(positions) == (count if subset else 1694 if pilot else 1001156)
assert np.all(np.diff(positions) > 0) and positions[-1] < length
probes = set(np.linspace(0, len(positions)-1, 15, dtype=int))
alt_ancestral = np.flatnonzero(valid & (aa != alleles[:, 0]))
if len(alt_ancestral):
    probes.update(alt_ancestral[np.linspace(0, len(alt_ancestral)-1, 5, dtype=int)])
probes = sorted(probes)
probe_aa = dict()
for i in probes:
    pos = positions[i]
    fields = subprocess.check_output(["bcftools","query","-r",f"2:{pos}-{pos}",
        "-f",r"%POS\t%REF\t%ALT\t%AA[\t%GT]\n",bcf],text=True).strip().split("\t")
    assert int(fields[0]) == pos and [fields[1], *fields[2].split(",")] == list(filter(None, alleles[i]))
    assert fields[3] == raw[i] or (fields[3] == "." and not valid[i])
    calls = np.fromstring(" ".join(fields[4:]).replace("|"," ").replace("/"," ").replace(".","-1"), sep=" ",dtype=int)
    np.testing.assert_array_equal(calls, g["call_genotype"][i].ravel())
    probe_aa[int(pos)] = fields[3]
with gzip.open(next(root.glob("AA_*.tsv.gz")), "rt") as f:
    for line in f:
        chrom, p, allele, _ = line.split("\t",3)
        if chrom == "2":
            pos = int(p)
            if pos in probe_aa:
                assert probe_aa.pop(pos) == allele
            if not probe_aa or pos > positions[probes[-1]]:
                break
assert all(v == "." for v in probe_aa.values())
logging.info("AA known %d, missing %d, incompatible %d, ALT ancestral %d",valid.sum(),np.isin(raw,["",".","N"]).sum(),(~valid & ~np.isin(raw,["",".","N"])).sum(),len(alt_ancestral))
phased = g["call_genotype_phased"]
for start in range(0,len(positions),phased.chunks[0]):
    sl = slice(start,start+phased.chunks[0])
    flags = phased[sl]
    if not np.all(flags):
        calls = g["call_genotype"][sl][~flags]
        if np.any(calls[:,0] != calls[:,1]):
            raise ValueError("Unphased heterozygous or partially called genotypes")
one_bit = alleles.shape[1] == 2 and np.all(g["variant_AN"][:] == len(samples)*2)
if not pilot and not subset:
    # A string array in the store allows each partition to reopen the same input.
    writable = zarr.open_group(str(store),mode="a")
    a = writable.require_dataset("ancestral_state",shape=aa.shape,dtype=aa.dtype,chunks=g["variant_AA"].chunks)
    a[:] = aa
    a.attrs["_ARRAY_DIMENSIONS"] = ["variants"]
    zarr.consolidate_metadata(str(store))
v = tsinfer.VariantData(str(store), ancestral_state=aa, sequence_length=length)
anc_path = work / "arm.ancestors"
if not anc_path.exists():
    with tempfile.TemporaryDirectory(prefix="rice-ancestors-") as scratch:
        local = str(Path(scratch) / "arm.ancestors")
        anc = tsinfer.generate_ancestors(v, path=local, num_threads=3, progress_monitor=subset,
            genotype_encoding=tsinfer.GenotypeEncoding.ONE_BIT if one_bit else tsinfer.GenotypeEncoding.EIGHT_BIT,
            mmap_temp_dir=scratch, chunk_size=128)
        anc.close()
        shutil.copyfile(local, str(anc_path)+".partial")
        os.replace(str(anc_path)+".partial",anc_path)
anc_ts_path = work / "ancestors.trees"
if not anc_ts_path.exists():
    anc = tsinfer.load(str(anc_path))
    ats = tsinfer.match_ancestors(v,anc,num_threads=3,progress_monitor=subset)
    ats.dump(str(anc_ts_path)+".partial")
    os.replace(str(anc_ts_path)+".partial",anc_ts_path)
    anc.close()
ats = tskit.load(anc_ts_path)
if pilot or subset:
    ts = tsinfer.match_samples(v,ats,num_threads=3,progress_monitor=subset)
else:
    batch = work / "sample_batches"
    if not (batch / "metadata.json").exists():
        tsinfer.match_samples_batch_init(batch,str(store),"ancestral_state",str(anc_ts_path),
            2000*len(positions),sequence_length=length)
    count = json.loads((batch / "metadata.json").read_text())["num_partitions"]
    for part in range(count):
        marker = batch / f"complete-{part}"
        if not marker.exists():
            tsinfer.match_samples_batch_partition(batch,part)
            marker.touch()
    ts = tsinfer.match_samples_batch_finalise(batch)
tmp = str(output)+".partial"
ts.dump(tmp)
ts = tskit.load(tmp)
assert ts.num_samples == v.num_samples and ts.sequence_length == length
np.testing.assert_array_equal(ts.sites_position,positions)
for i in probes:
    variant = tskit.Variant(ts)
    variant.decode(i)
    expected = g["call_genotype"][i].ravel()
    called = expected >= 0
    np.testing.assert_array_equal(np.array(variant.alleles)[variant.genotypes[called]],alleles[i][expected[called]])
os.replace(tmp,output)
print(f"Validated {output}, {ts.num_trees} trees, {ts.num_sites} sites",flush=True)
