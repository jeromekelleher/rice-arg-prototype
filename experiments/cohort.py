"""Extract the nucleotide-aligned array observations for transductive matching."""

import csv
from pathlib import Path
import numpy as np
import zarr


def extract(data=Path("../rice-data")):
    q = np.load("work/queries.npz")
    with open(data / "hdra/arg-markers.tsv") as f:
        rows = [
            int(r["array_row"])
            for r in csv.DictReader(f, delimiter="\t")
            if r["status"] == "exact"
        ]
    h = zarr.open_consolidated(str(data / "hdra/GSE71553.vcz"))
    raw = h["call_genotype"].oindex[rows, :, :]
    d = raw.sum(axis=2).T.astype("i1")
    d[(raw < 0).any(axis=2).T] = -1
    names = h["sample_id"][:].astype(str)
    targets = np.array([list(names).index(s) for s in q["names"]])
    np.testing.assert_array_equal(d[targets], q["doses"])
    np.savez_compressed("work/cohort.npz", names=names, doses=d, targets=targets)


if __name__ == "__main__":
    extract()
