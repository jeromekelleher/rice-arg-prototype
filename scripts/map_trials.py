"""Prepare recombination treatments and identical masked WGS queries for each."""

import argparse
import hashlib
import json
import tarfile
import tomllib
from pathlib import Path

import numpy as np
import zarr

PILOT = "chr2-100000-t12"
HDRA = "HDRA-G6-4-SNP-MAP/HDRA-G6-4-final-snp-map.tsv"
LENGTH = 35_937_250
TOTAL_CM = 151.9


def check_digest(path, expected):
    with path.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == expected


def write_map(path, events, scale, chrom=2):
    length, total_cm = {2: (LENGTH, TOTAL_CM), 3: (36_413_819, 166.8)}[chrom]
    edges = np.append(np.arange(0, length, 300_000), length)
    counts = np.histogram(events, edges)[0]
    assert counts.sum() == len(events) and counts.min() > 0
    cm = np.r_[0, counts.cumsum()] * (scale * total_cm / len(events))
    rates = np.r_[np.diff(cm) * 1e6 / np.diff(edges), 0]
    table = np.column_stack((np.full(len(edges), chrom), edges, rates, cm))
    np.savetxt(
        path,
        table,
        fmt=["%d", "%d", "%.10f", "%.12f"],
        header="chromosome position_bp rate_cM_Mb map_cM",
        comments="",
    )


def marker_mask(path, pos, alleles, chromosome=2):
    contig = f"Chr{chromosome}".encode()
    markers = set()
    with tarfile.open(path) as archive:
        for line in archive.extractfile(HDRA):
            _, chrom, bp, ref, alt, _ = line.split()
            if chrom == contig and int(bp) <= pos[-1]:
                markers.add((int(bp), ref.decode(), alt.decode()))
    return np.array(
        [(p, ref, alt) in markers for p, (ref, alt) in zip(pos, alleles, strict=True)]
    )


def prepare(base):
    tune = base / "tuning"
    pilot = base / PILOT
    assert "complete exit=0" in (pilot / "status").read_text()
    events = tune / "recombination_samples.txt"
    markers = tune / "markers.tar.gz"
    check_digest(
        events, "4e496322a4eeafd6c1c17a150415018097f64b9655b84d91326a6ef2ea2c09b7"
    )
    check_digest(
        markers, "859195c823d69a47d6b2febe8e1b92cc73e948b7926cd250fd9290667c047a57"
    )
    chrom, bp = np.loadtxt(events, skiprows=1, usecols=(0, 1), dtype=int, unpack=True)
    for scale in [0.1, 1, 10]:
        write_map(tune / f"nam-{scale}.map", bp[chrom == 2], scale)

    cfg = tomllib.loads((pilot / "run.toml").read_text())
    store = zarr.open_group(cfg["source"][0]["path"], mode="r")
    panel = json.loads((base / "panel.json").read_text())
    ids = list(store["sample_id"][:])
    columns = [ids.index(name) for name in panel["masked"]]
    rows = np.load(pilot / "site_to_vcz.npy")
    positions = store["variant_position"][:100000][rows]
    alleles = store["variant_allele"][:100000].astype(object).astype(str)[rows]
    typed = marker_mask(markers, positions, alleles)
    assert 0 < typed.sum() < len(rows)
    calls = store["call_genotype"].oindex[:100000, columns, :][rows]
    assert np.all((calls == 0) | (calls == 1))
    inputs = calls.copy()
    inputs[~typed] = -1
    np.savez_compressed(
        tune / "queries.npz",
        pos=positions,
        alleles=alleles,
        typed=typed,
        queries=inputs.transpose(1, 2, 0),
        truth=calls.sum(axis=2).T,
    )
    print(
        f"{len(columns)} masked diploids, {typed.sum()} typed, {(~typed).sum()} scored"
    )


def configure(base, treatment):
    tune = base / "tuning"
    pilot = base / PILOT
    out = tune / treatment
    out.mkdir()
    text = (pilot / "run.toml").read_text()
    # Reuse the donor ancestors. All matching outputs and checkpoints are separate.
    for name in ("matched.trees", "checkpoints"):
        text = text.replace(str(pilot / name), str(out / name))
    if treatment == "uniform":
        rate = TOTAL_CM / 100 / LENGTH
    else:
        rate = json.dumps(str(tune / f"{treatment}.map"))
    for source in ["ancestors", "rice"]:
        section = f"[match.sources.{source}]"
        text = text.replace(section, f"{section}\nrecombination_rate = {rate}")
    cfg = tomllib.loads(text)
    assert Path(cfg["match"]["workdir"]) == out / "checkpoints"
    assert Path(cfg["match"]["output"]) == out / "matched.trees"
    (out / "run.toml").write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument(
        "--treatment", choices=["uniform", "nam-0.1", "nam-1", "nam-10"]
    )
    args = parser.parse_args()
    if args.treatment is None:
        prepare(args.base.resolve())
    else:
        configure(args.base.resolve(), args.treatment)
