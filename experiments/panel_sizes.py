"""Compare accuracy and resource use on nested donor panels at fixed parameters."""

from pathlib import Path
from time import perf_counter, process_time
import subprocess

import numpy as np
import tskit
from model import Model, dosage
from impute import parameters
from evaluate import beagle, metrics, write_csv

w = Path("work")
base = tskit.load(w / "panel.trees")
q = dict(np.load(w / "queries.npz"))
truth = np.load(w / "truth.npy")
held = np.ones(len(q["pos"]), dtype=bool)
held[q["ids"]] = False
perm = np.random.default_rng(875).permutation(base.num_individuals)
rows = []
for count in (128, 1024, 8192):
    take = sorted(perm[:count])
    inds = [base.individual(i) for i in take]
    panel = base.simplify(np.concatenate([i.nodes for i in inds]), filter_sites=False)
    name = f"panel{count}"
    (w / f"{name}.txt").write_text(
        "\n".join(i.metadata["variant_data_sample_id"] for i in inds) + "\n"
    )
    wall = perf_counter()
    cpu = process_time()
    engine = Model(panel, q["alleles"], *parameters())
    gp = np.array([engine.diploid(o, q["ids"])[0] for o in q["doses"]], dtype="f4")
    rows.append(
        dict(
            method="tsls",
            donors=count,
            wall_s=perf_counter() - wall,
            cpu_s=process_time() - cpu,
            **metrics(
                truth[:, held],
                dosage(gp)[:, held],
                gp.argmax(axis=-1)[:, held],
                gp[:, held],
            ),
        )
    )
    with (w / f"beagle-{name}.stdout").open("w") as f:
        subprocess.run(
            ["scripts/beagle.sh", name], stdout=f, stderr=subprocess.STDOUT, check=True
        )
    timing = (w / f"beagle-{name}-10000.time").read_text()
    user = float(timing.split("User time (seconds): ")[1].splitlines()[0])
    system = float(timing.split("System time (seconds): ")[1].splitlines()[0])
    elapsed = timing.split("time (h:mm:ss or m:ss): ")[1].splitlines()[0]
    seconds = 0.0
    for component in elapsed.split(":"):
        seconds = seconds * 60 + float(component)
    ds, gt, bg = beagle(w / f"beagle-{name}-10000.vcf.gz", q)
    rows.append(
        dict(
            method="beagle",
            donors=count,
            wall_s=seconds,
            cpu_s=user + system,
            **metrics(truth[:, held], ds[:, held], gt[:, held], bg[:, held]),
        )
    )
    print(rows[-2:], flush=True)
write_csv("panel-sizes.csv", rows)
