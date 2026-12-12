"""Choose the shared WGS evaluation panel without modifying the VCZ."""

import argparse
import csv
import json
import random
import re
from collections import Counter
from pathlib import Path

import numpy as np
import zarr


def fingerprints(store):
    # Sample common markers from distributed chunks, avoiding a whole-genome read.
    gt = store["call_genotype"]
    width = gt.chunks[0]
    blocks = []
    for chunk in np.linspace(0, gt.shape[0] // width - 1, 32, dtype=int):
        calls = gt[chunk * width : (chunk + 1) * width]
        dosage = calls.sum(axis=2, dtype=np.int8)
        freq = dosage.mean(axis=1) / 2
        common = (freq > 0.1) & (freq < 0.9) & (calls.min(axis=(1, 2)) >= 0)
        markers = dosage[common]
        if len(markers):
            indices = np.linspace(0, len(markers) - 1, min(32, len(markers)), dtype=int)
            blocks.append(markers[indices])
    return np.ascontiguousarray(np.vstack(blocks).T)


def choose(ids, paired, markers, count=50):
    rng = random.Random(42)
    columns = {name: j for j, name in enumerate(ids)}
    groups = {}
    for name in sorted(set(ids) - set(paired)):
        prefix = re.match("[A-Za-z]+", name).group()
        groups.setdefault(prefix, []).append(name)
    total = sum(map(len, groups.values()))
    quotas = {k: len(v) * count / total for k, v in groups.items()}
    sizes = {k: int(q) for k, q in quotas.items()}
    order = sorted(groups, key=lambda k: sizes[k] - quotas[k])
    for key in order[: count - sum(sizes.values())]:
        sizes[key] += 1

    def neighbours(name):
        diff = np.count_nonzero(markers != markers[columns[name]], axis=1)
        return [
            ids[i]
            for i in np.flatnonzero(diff <= 0.01 * markers.shape[1])
            if ids[i] != name
        ]

    matches = {name: neighbours(name) for name in paired}
    extra = []
    for key, names in groups.items():
        rng.shuffle(names)
        for _ in range(sizes[key]):
            name = names.pop()
            while neighbours(name):
                name = names.pop()
            extra.append(name)
    return {
        "paired": paired,
        "masked": extra,
        "marker_count": markers.shape[1],
        "strata": sizes,
        "paired_neighbours": matches,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("store")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    store = zarr.open_group(args.store, mode="r")
    ids = list(store["sample_id"][:])
    path = Path(__file__).resolve().parents[1] / "provenance/hdra/truth-pairs.tsv"
    with path.open() as f:
        paired = [r["ena_sample"] for r in csv.DictReader(f, delimiter="\t")]
    assert len(set(paired)) == len(paired) == 50
    panel = choose(ids, paired, fingerprints(store))
    with args.output.open("x") as f:
        json.dump(panel, f, indent=2)
    print(panel["marker_count"], panel["strata"])
    print(
        "Paired neighbour counts",
        Counter(map(len, panel["paired_neighbours"].values())),
    )


if __name__ == "__main__":
    main()
