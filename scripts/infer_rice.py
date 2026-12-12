"""Configure donor-only tsinfer runs from the complete chromosome VCZ."""

import argparse
import json
from pathlib import Path

import numpy as np
import zarr

CENTROMERES = {"2": 13_600_000, "3": 19_400_000}


def arm_bounds(chrom, length, arm):
    split = CENTROMERES[chrom]
    if arm == "left":
        return slice(1, split + 1)
    return slice(split + 1, length + 1)


def configure(store_path, panel_path, out, count, arm=None):
    store = zarr.open_group(store_path, mode="r")
    panel = json.loads(panel_path.read_text())
    excluded = panel["paired"] + panel["masked"]
    ids = list(store["sample_id"][:])
    assert len(set(ids)) == len(ids) == 19035
    assert len(set(excluded)) == len(excluded) == 100
    assert set(excluded) <= set(ids)
    pos = store["variant_position"]
    chrom = str(store["contig_id"][0])
    first = 1
    offset = 0
    if arm is not None:
        bounds = arm_bounds(chrom, int(store["contig_length"][0]), arm)
        first = bounds.start
        last = bounds.stop - 1
        offset, stop = np.searchsorted(pos[:], [first, bounds.stop])
        count = stop - offset
    elif count is None:
        count = len(pos)
    if arm is None:
        last = int(pos[count - 1])
    region = f"{chrom}:{first}-{last}"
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
    complete = np.all(store["variant_AN"][offset : offset + count] == 2 * len(ids))
    for start in range(offset, offset + count, 1000):
        sl = slice(start, min(start + 1000, offset + count))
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
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--count", type=int)
    selection.add_argument("--arm", choices=["left", "right"])
    args = parser.parse_args()
    configure(args.store, args.panel, args.out.resolve(), args.count, args.arm)


if __name__ == "__main__":
    main()
