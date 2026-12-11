"""Sensitivity to eligible copying states and to the transition model on changing trees."""

import json
from pathlib import Path
import time
import numpy as np
import tskit
from model import Model
from thread import eligible_view
from impute import parameters

w = Path("work")
q = dict(np.load(w / "queries.npz"))
ts = tskit.load(w / "panel.trees")
results = []
for donors, kind in (
    ("full", "conserving"),
    ("full", "all_nodes"),
    ("ancestors", "tree_nodes"),
    ("ancestors", "conserving"),
):
    panel = ts if donors == "full" else eligible_view(ts, 0)[0]
    t = time.monotonic()
    engine = Model(panel, q["alleles"], *parameters(), model=kind)
    gp = np.array([engine.diploid(o, q["ids"])[0] for o in q["doses"]], dtype="f4")
    np.savez_compressed(w / f"donor-{donors}-{kind}.npz", gp=gp)
    results.append(
        dict(
            donors=donors,
            transition=kind,
            nodes=panel.num_nodes,
            minimum_node_time=float(panel.nodes_time.min()),
            min_states=int(engine.index.num_tree_nodes.min()),
            max_states=int(engine.index.num_tree_nodes.max()),
            seconds=time.monotonic() - t,
        )
    )
    print(results[-1], flush=True)
Path("results/donor-models.json").write_text(json.dumps(results, indent=2) + "\n")
