"""Score masked WGS haplotypes using the prototype's fixed posterior model."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import tskit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from impute import parameters
from model import Model


def metrics(truth, predicted, typed):
    untyped = ~typed
    variable = untyped & (np.ptp(truth, axis=0) > 0)
    error = predicted - truth
    return {
        "dosage_rmse": float(np.sqrt(np.mean(error[:, untyped] ** 2))),
        "variable_rmse": float(np.sqrt(np.mean(error[:, variable] ** 2))),
        "typed_sites": int(typed.sum()),
        "scored_sites": int(untyped.sum()),
        "variable_sites": int(variable.sum()),
        "individuals": len(truth),
    }


def score(tune, label, job):
    assert (job / "validation.json").is_file()
    ts = tskit.load(job / "result.trees")
    with np.load(tune / "queries.npz") as data:
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        typed = data["typed"]
        queries = data["queries"]
        assert np.all(queries[:, :, ~typed] == -1)
        truth = data["truth"]
        engine = Model(ts, data["alleles"], *parameters())

    predicted = np.empty(truth.shape, dtype=float)
    for i, (left, right) in enumerate(queries):
        first, _ = engine.probabilities(left)
        second, _ = engine.probabilities(right)
        predicted[i] = first + second
        print(label, i + 1, "of", len(queries), flush=True)
    stats = metrics(truth, predicted, typed)
    print(label, stats, flush=True)
    (tune / f"{label}.json").write_text(json.dumps(stats, indent=2) + "\n")
    scores = []
    for name in ["default", "uniform", "nam-1", "nam-0.1", "nam-10"]:
        path = tune / f"{name}.json"
        if path.exists():
            scores.append({"treatment": name, **json.loads(path.read_text())})
    scores.sort(key=lambda row: row["dosage_rmse"])
    with (tune / "ranking.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(scores[0]))
        writer.writeheader()
        writer.writerows(scores)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tune", type=Path)
    parser.add_argument("label")
    parser.add_argument("job", type=Path)
    args = parser.parse_args()
    score(args.tune, args.label, args.job)
