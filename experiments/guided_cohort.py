"""Revisit all array paths using final WGS probabilities, with mutations only for measured data."""

import json
from pathlib import Path
import time

import numpy as np
import tskit
from full_thread import audit_reference
from impute import parameters
from thread import thread_batch


def main():
    w = Path("work")
    q = dict(np.load(w / "queries.npz"))
    with np.load(w / "resolved-frozen.npz") as saved:
        names = saved["names"]
        raw = saved["observed_phase"]
        probs = saved["alt_probability"]
    rate, error = parameters()
    strength = 0.04  # Same setting as the initial 50-target guided-path experiment.
    base = tskit.load(w / "panel.trees")
    ts = base
    rows = []
    hard = {}
    offset = 0
    for b, path in enumerate(sorted((w / "full-cohort").glob("batch-*.npz"))):
        with np.load(path) as saved:
            group = saved["names"]
        end = offset + len(group)
        np.testing.assert_array_equal(names[offset:end], group)
        phase = np.full((len(group), 2, ts.num_sites), -1, dtype="i1")
        phase[:, :, q["ids"]] = raw[offset:end]
        tick = time.monotonic()
        ts, gt, stats = thread_batch(
            ts,
            base,
            range(len(group)),
            group,
            phase,
            q["alleles"],
            -float(b + 1),
            (rate, error),
            "guided",
            hap_p=probs[offset:end].astype("f4"),
            strength=strength,
        )
        assert stats["untyped_corrections"] == 0
        hard.update(zip(group, gt.reshape(len(group), 2, -1).sum(axis=1), strict=True))
        rows.append(dict(batch=b, seconds=time.monotonic() - tick, **stats))
        print("Revised batch", b + 1, stats["segments"], flush=True)
        offset = end
    assert offset == len(names)
    audit_reference(base, ts)
    ts.dump(w / "revised-paths-cohort.trees")
    np.save(w / "guided-cohort-hard.npy", np.stack([hard[s] for s in q["names"]]))
    Path("results/revised-cohort-paths.json").write_text(
        json.dumps(rows, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
