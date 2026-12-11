"""Convert the GEO HDRA matrix using the authors' versioned, one-based SNP map."""
import gzip
import hashlib
import json
import re
import tarfile
import tempfile
from pathlib import Path

import numcodecs
import numpy as np
import zarr

ROOT = Path(__file__).resolve().parent
MAP = "HDRA-G6-4-SNP-MAP/HDRA-G6-4-final-snp-map.tsv"
CHUNK = 1024
GT = {b"AA": 0, b"AB": 1, b"BB": 2, b"NoCall": 3}
ALLELE_PAIRS = np.array([[0, 0], [0, 1], [1, 1], [-1, -1]], dtype="i1")


def read_map():
    chrom = {}
    with gzip.open(ROOT / "GCF_001433935.1_IRGSP-1.0_genomic.fna.gz", "rb") as fasta:
        for line in fasta:
            if line.startswith(b">"):
                match = re.search(rb"chromosome (\d+), IRGSP-1.0", line)
                seq = bytearray()
                if match:
                    chrom[int(match[1])] = seq
            else:
                seq.extend(line.rstrip().upper())
    with tarfile.open(ROOT / "HDRA-G6-4-SNP-MAP.tar.gz") as archive:
        digest = hashlib.md5()
        records = []
        for line in archive.extractfile(MAP):
            digest.update(line)
            marker, contig, pos, ref, alt, _ = line.split()
            c, p = int(contig[3:]), int(pos)
            if chrom[c][p-1:p] != ref or alt not in (b"A", b"C", b"G", b"T") or alt == ref:
                raise ValueError(f"Allele mismatch for {marker!r}")
            records.append((c, p, marker, ref.decode(), alt.decode()))
        expected = archive.extractfile("HDRA-G6-4-SNP-MAP/md5").readline().split()[0]
        assert digest.hexdigest() == expected.decode()
    # Preserve publisher ordering of distinct assays sharing a coordinate.
    records.sort(key=lambda v: v[:2])
    lengths = [len(chrom[c]) for c in range(1, 13)]
    return records, lengths


def stage_matrix(matrix, records, scratch):
    lookup = {r[2]: i for i, r in enumerate(records)}
    assert len(lookup) == len(records)
    seen = np.zeros(len(records), dtype=bool)
    header = next(matrix).rstrip().split(b",")
    samples = [s.decode() for s in header[1::2]]
    assert header[0] == b"ID_REF" and len(set(samples)) == len(samples)
    assert header[2::2] == [b"Signal"] * len(samples)
    shape = (len(records), len(samples))
    calls = np.memmap(scratch / "calls", dtype="u1", mode="w+", shape=shape)
    signals = np.memmap(scratch / "signals", dtype="f4", mode="w+", shape=shape)
    for number, line in enumerate(matrix, 1):
        fields = line.rstrip().split(b",")
        row = lookup[fields[0]]
        if seen[row] or len(fields) != len(header):
            raise ValueError(f"Repeated assay or malformed row: {fields[0]!r}")
        calls[row] = np.frombuffer(bytes(map(GT.__getitem__, fields[1::2])), dtype="u1")
        signals[row] = fields[2::2]
        seen[row] = True
        if number % 100000 == 0:
            print(f"Read {number:,} source rows", flush=True)
    assert np.all(seen), f"{np.sum(~seen)} missing assay rows"
    return samples, calls, signals


def write_store(path, records, lengths, samples, calls, signals):
    g = zarr.open_group(str(path), mode="w-")
    g.attrs.update(vcf_zarr_version="0.5", source="HDRA matrix converter 1.0",
                   vcf_meta_information=[["fileformat", "VCFv4.3"],
                                         ["reference", "IRGSP-1.0"],
                                         ["source", "GEO_GSE71553"]])
    n, m = calls.shape
    sizes = dict(variants=n, samples=m, ploidy=2, alleles=2, filters=1, contigs=12)
    chunk = dict(variants=CHUNK, samples=256)

    def array(name, dims, dtype, data=None, description="", **kwargs):
        if dtype == object:
            kwargs["object_codec"] = numcodecs.VLenUTF8()
        a = g.create_dataset(name, shape=tuple(sizes[d] for d in dims),
                             chunks=tuple(chunk.get(d, sizes[d]) for d in dims),
                             dtype=dtype, compressor=numcodecs.Blosc(cname="zstd", clevel=3),
                             fill_value=None, **kwargs)
        a.attrs.update(_ARRAY_DIMENSIONS=dims, description=description)
        if data is not None:
            a[:] = np.asarray(data, dtype=dtype)
        return a

    contigs = np.array([r[0]-1 for r in records], dtype="i1")
    pos = np.array([r[1] for r in records], dtype="i4")
    array("contig_id", ["contigs"], object, list(map(str, range(1, 13))))
    array("contig_length", ["contigs"], "i4", lengths)
    array("filter_id", ["filters"], object, ["PASS"])
    array("filter_description", ["filters"], object, ["All filters passed"])
    array("sample_id", ["samples"], object, samples)
    array("variant_contig", ["variants"], "i1", contigs)
    array("variant_position", ["variants"], "i4", pos)
    array("variant_id", ["variants"], object, [r[2].decode() for r in records])
    array("variant_allele", ["variants", "alleles"], object, [r[3:] for r in records])
    array("variant_length", ["variants"], "i4", np.ones(n, dtype="i4"))
    array("variant_filter", ["variants", "filters"], bool, np.zeros((n, 1), dtype=bool))
    array("variant_quality", ["variants"], "f4", np.full(n, 0x7f800001, dtype="u4").view("f4"))
    dims = ["variants", "samples"]
    geno = array("call_genotype", dims + ["ploidy"], "i1", description="Unphased array genotype")
    mask = array("call_genotype_mask", dims + ["ploidy"], bool)
    phased = array("call_genotype_phased", dims, bool)
    signal = array("call_Signal", dims, "f4", description="GEO matrix Signal (array call quality)")
    counts = np.zeros(4, dtype="i8")
    polymorphic = common = 0
    index = []
    for start in range(0, n, CHUNK):
        rows = slice(start, min(start + CHUNK, n))
        codes = calls[rows]
        mapped = ALLELE_PAIRS[codes]
        geno[rows] = mapped
        mask[rows] = mapped < 0
        phased[rows] = np.zeros(codes.shape, dtype=bool)
        if not np.isfinite(signals[rows]).all():
            raise ValueError(f"Unexpected non-finite Signal in chunk at {start}")
        signal[rows] = signals[rows]
        counts += np.bincount(codes.ravel(), minlength=4)
        an = 2 * (codes != 3).sum(axis=1)
        ac = (codes == 1).sum(axis=1) + 2 * (codes == 2).sum(axis=1)
        minor = np.minimum(ac, an - ac)
        polymorphic += int((minor > 0).sum())
        common += int((20 * minor > an).sum())
        for c in np.unique(contigs[rows]):
            p = pos[rows][contigs[rows] == c]
            index.append([start // CHUNK, c, p[0], p[-1], p[-1], len(p)])
    sizes.update(region_index_values=len(index), region_index_fields=6)
    array("region_index", ["region_index_values", "region_index_fields"], "i4", index)
    zarr.consolidate_metadata(str(path))
    # Read every chunk back and compare against the parsed rows in source sample order.
    store = zarr.open_consolidated(str(path))
    np.testing.assert_array_equal(store["sample_id"][:], samples)
    for start in range(0, n, CHUNK):
        rows = slice(start, min(start + CHUNK, n))
        pairs = ALLELE_PAIRS[calls[rows]]
        np.testing.assert_array_equal(store["call_genotype"][rows], pairs)
        np.testing.assert_array_equal(store["call_genotype_mask"][rows], pairs < 0)
        assert not store["call_genotype_phased"][rows].any()
        np.testing.assert_array_equal(store["call_Signal"][rows], signals[rows])
    return dict(assays=n, samples=m, calls=dict(zip(["AA", "AB", "BB", "NoCall"],
                map(int, counts))), polymorphic_assays=polymorphic, maf_gt_0_05=common)


def main():
    final = ROOT / "GSE71553.vcz"
    if final.exists():
        raise FileExistsError(final)
    records, lengths = read_map()
    with tempfile.TemporaryDirectory() as stage, tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        scratch = Path(tmp)
        with gzip.open(ROOT / "GSE71553_Matrix.csv.gz", "rb") as matrix:
            samples, calls, signals = stage_matrix(matrix, records, Path(stage))
        print("Writing and verifying VCF Zarr", flush=True)
        output = scratch / final.name
        qc = write_store(output, records, lengths, samples, calls, signals)
        output.rename(final)
    (ROOT / "matrix-qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print(qc, flush=True)


if __name__ == "__main__":
    main()
