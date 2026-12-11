"""Mask the same 384 array calls as tsls calibration and select a Beagle setting."""

import csv
import gzip
from pathlib import Path
import subprocess
import time

import numpy as np

w = Path("work")
q = dict(np.load(w / "queries.npz"))
rng = np.random.default_rng(1907)
targets = rng.choice(len(q["names"]), 12, replace=False)
masks = [
    rng.choice(np.flatnonzero(q["doses"][i] >= 0), 32, replace=False) for i in targets
]
ids = q["ids"]
target = q["doses"].copy()
truth = target.copy()
for i, m in zip(targets, masks):
    target[i, m] = -1
with (
    gzip.open(w / "targets.vcf.gz", "rt") as f,
    gzip.open(w / "beagle-calibration-input.vcf.gz", "wt") as out,
):
    j = 0
    for line in f:
        if line.startswith("#"):
            out.write(line)
        else:
            fields = line.split()
            fields[9:] = [["0/0", "0/1", "1/1", "./."][g] for g in target[:, j]]
            out.write("\t".join(fields) + "\n")
            j += 1


def fit(tag, settings, infile):
    prefix = w / tag
    cmd = [
        "java",
        "-Xmx4g",
        "-jar",
        str(w / "beagle.jar"),
        f"ref={w}/reference-full.vcf.gz",
        f"gt={infile}",
        f"out={prefix}",
        "nthreads=2",
        "seed=73",
        "gp=true",
        *settings,
    ]
    with open(str(prefix) + ".stdout", "w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    return Path(str(prefix) + ".vcf.gz")


def typed_dose(path):
    lookup = {pos: j for j, pos in enumerate(q["pos"][ids])}
    ds = np.full(truth.shape, np.nan)
    with gzip.open(path, "rt") as f:
        header = next(line for line in f if line.startswith("#CHROM")).split()
        assert header[9:] == list(q["names"])
        for row in f:
            fields = row.split()
            j = lookup.get(int(fields[1]))
            if j is not None:
                k = fields[8].split(":").index("DS")
                ds[:, j] = [float(call.split(":")[k]) for call in fields[9:]]
    return ds


grid = {
    "auto": ["ne=10000"],
    **{
        f"fixed-{n}": [f"ne={n}", "em=false"]
        for n in (10000, 100000, 1000000, 10000000)
    },
}
results = []
for tag, params in grid.items():
    path = fit("cv-" + tag, params, w / "beagle-calibration-input.vcf.gz")
    ds = typed_dose(path)
    loss = np.concatenate(
        [(ds[i, m] - truth[i, m]) ** 2 for i, m in zip(targets, masks)]
    )
    assert np.isfinite(loss).all()
    results.append((tag, float(loss.mean())))
best = min(results, key=lambda x: x[1])[0]
with open("results/beagle-calibration.csv", "w") as f:
    writer = csv.writer(f)
    writer.writerow(["setting", "masked_array_mse"])
    writer.writerows(results)
t = time.monotonic()
fit("beagle-tuned", grid[best], w / "targets.vcf.gz")
Path("results/beagle-tuned.txt").write_text(
    f"{best}\n{time.monotonic() - t:.2f} seconds\n"
)
