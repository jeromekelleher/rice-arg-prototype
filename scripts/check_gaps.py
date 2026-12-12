"""Upper bound inference gaps using sites polymorphic after any 100 removals."""

import argparse

import numpy as np
import zarr
from check_rice import eligible_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("store")
    args = parser.parse_args()
    store = zarr.open_group(args.store, mode="r")
    pos = store["variant_position"][:].astype(np.int64)
    length = int(store["contig_length"][0])
    alleles = store["variant_allele"][:].astype(object)
    aa = store["variant_AA"][:].astype(object)
    rows = eligible_rows(pos, alleles, aa, [[1, length + 1]])
    alt = store["variant_AC"][:, 0][rows]
    ref = store["variant_AN"][:][rows] - alt
    retained = rows[(ref > 200) & (alt > 200)]
    anchors = np.concatenate(([0], pos[retained], [length]))
    gaps = np.diff(anchors)
    i = np.argmax(gaps)
    print(f"{len(rows)} eligible SNPs, {len(retained)} anchors")
    print(f"Maximum gap {gaps[i]} bp between {anchors[i]} and {anchors[i + 1]}")


if __name__ == "__main__":
    main()
