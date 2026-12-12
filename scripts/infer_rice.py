"""Configure donor-only tsinfer runs from the complete chromosome VCZ."""

import argparse
import json
from pathlib import Path

import numpy as np
import zarr


def configure(store_path, panel_path, out, count):
    store = zarr.open_group(store_path, mode="r")
    panel = json.loads(panel_path.read_text())
    excluded = panel["paired"] + panel["masked"]
    ids = list(store["sample_id"][:])
    assert len(set(ids)) == len(ids) == 19035
    assert len(set(excluded)) == len(excluded) == 100
    assert set(excluded) <= set(ids)
    pos = store["variant_position"]
    if count is None:
        count = len(pos)
    last = int(pos[count - 1])
    chrom = store["contig_id"][0]
    region = f"{chrom}:1-{last}"
    selection = f"""path = "{store_path.resolve()}"
regions = "{region}"
include = 'TYPE="snp" & N_ALT=1'
"""
    config = f"""[[source]]
name = "rice"
samples = "^{",".join(excluded)}"
{selection}
[ancestral_state]
field = "variant_AA"
{selection}
[[ancestors]]
name = "ancestors"
path = "{out}/ancestors.vcz"
sources = ["rice"]

[match]
output = "{out}/matched.trees"
workdir = "{out}/checkpoints"

[match.sources.ancestors]
node_flags = 0
create_individuals = false

[match.sources.rice]

[post_process]

[augment_sites]
sources = ["rice"]
"""
    print(region, count, "records", flush=True)
    (out / "run.toml").write_text(config)
    complete = np.all(store["variant_AN"][:count] == 2 * len(ids))
    for start in range(0, count, 1000):
        sl = slice(start, min(start + 1000, count))
        flags = store["call_genotype_phased"][sl]
        if not flags.all():
            calls = store["call_genotype"][sl][~flags]
            if np.any(calls[:, 0] != calls[:, 1]):
                raise ValueError(f"Unphased calls in block starting at {start}")
    encoding = "one-bit" if complete else "eight-bit"
    (out / "encoding").write_text(encoding + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("store", type=Path)
    parser.add_argument("panel", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--count", type=int)
    args = parser.parse_args()
    configure(args.store, args.panel, args.out.resolve(), args.count)


if __name__ == "__main__":
    main()
