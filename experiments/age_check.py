"""Exercise a late-arriving older accession against an ARG that already contains younger tips."""

import json
from pathlib import Path
import numpy as np
import tskit
from thread import eligible_view, thread_batch, time_older_than
from impute import parameters

q = np.load("work/queries.npz")
predictions = np.load("work/observed.npz")
base = tskit.load("work/panel.trees")
existing = tskit.load("work/viterbi-observed-forward-10.trees")
# Synthetic threshold half the youngest positive ancestor time in these uncalibrated units.
age = float(np.min(base.nodes_time[base.nodes_time > 0]) / 2)
descendants = [
    base.individual(0).metadata["variant_data_sample_id"],
    str(q["names"][0]),
]
floor = time_older_than(existing, -6.0, descendants)
assert 0 < floor <= age
age = time_older_than(existing, age, descendants)
old, mapping = eligible_view(existing, age)
assert np.min(existing.nodes_time[mapping]) > age
assert not np.intersect1d(mapping, existing.samples()).size
names = np.array(["chronology-control"])
ts, encoded, stats = thread_batch(
    existing,
    base,
    [0],
    names,
    predictions["phase"][:1],
    q["alleles"],
    age,
    parameters(),
    "viterbi",
)
added = ts.samples()[-2:]
parents = ts.edges_parent[np.isin(ts.edges_child, added)]
assert len(parents) > 0 and np.min(ts.nodes_time[parents]) > age
assert not np.intersect1d(parents, existing.samples()).size
try:
    eligible_view(existing, existing.nodes_time.max() + 1)
except ValueError as e:
    assert "No eligible" in str(e)
else:
    raise AssertionError("Impossible chronology must fail")
out = dict(
    synthetic_time=age,
    hypothetical_descendants=descendants,
    latest_allowed_time_floor=floor,
    eligible_nodes=len(mapping),
    total_nodes=existing.num_nodes,
    excluded_younger_samples=existing.num_samples,
    minimum_chosen_parent_time=float(ts.nodes_time[parents].min()),
    segments=len(parents),
    no_donor_control="rejected",
    **{"typed_corrections": stats["corrections"]},
)
Path("results/age-control.json").write_text(json.dumps(out, indent=2) + "\n")
print(out)
