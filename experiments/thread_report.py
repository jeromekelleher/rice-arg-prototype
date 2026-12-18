"""Summarise matched runs, keeping panels as the replication unit."""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np


def runs(root):
    for path in sorted(root.glob("*.jsonl")):
        tag = path.stem.split("-")[0]
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        expected = 26 if tag.startswith("sim") else 14 if tag == "rice" else 3
        assert len(rows) == expected, path
        for row in rows:
            for outcome in ["scores", "without3"]:
                if outcome not in row:
                    continue
                scores = row[outcome]
                yield {
                    "study": tag if outcome == "scores" else tag + "-without3",
                    "panel": row["args"]["panel"],
                    "rep": row["rep"],
                    "method": row["mode"],
                    "batch": row["batch"],
                    "order": row["direction"],
                    **scores["joint"],
                    **{"shuffled_" + k: v for k, v in scores["independent"].items()},
                    "rmse": scores["rmse"],
                    "links": scores["links"],
                    "switches": scores["switches"],
                    **{
                        k: row[k]
                        for k in [
                            "min_ess",
                            "max_weight",
                            "resamples",
                            "roots",
                            "seconds",
                            "bytes_per_draw",
                        ]
                    },
                    **row["profile"],
                }


def write(path, rows):
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: round(v, 8) if isinstance(v, float) else v for k, v in row.items()}
            )


def summary(rows):
    groups = defaultdict(list)
    for row in rows:
        study = row["study"]
        if study.startswith("sim"):
            study = "sim"
        groups[study, row["method"], row["batch"]].append(row)
    for (study, method, batch), group in sorted(groups.items()):
        result = {"study": study, "method": method, "batch": batch}
        for key in [
            "pair",
            "group",
            "rmse",
            "variance",
            "coverage",
            "sharing",
            "tract",
            "shuffled_pair",
            "shuffled_group",
            "min_ess",
            "roots",
            "seconds",
        ]:
            result[key] = np.mean([r[key] for r in group])
        links = sum(r["links"] for r in group)
        result["switches"] = (
            sum(r["links"] * (r["switches"] or 0) for r in group) / links
            if links
            else None
        )
        for key in ["pair", "group"]:

            def means(data, key=key):
                return np.array(
                    [
                        np.mean([r[key] for r in data if r["panel"] == p])
                        for p in range(4)
                    ]
                )

            for ref in ["frozen", "online"]:
                if method == "cohort":
                    control = groups[
                        study, ref, batch if ref == "online" else groups_width(study)
                    ]
                    delta = means(group) - means(control)
                    result[f"{key}_minus_{ref}"] = delta.mean()
                    result[f"{key}_se_{ref}"] = delta.std(ddof=1) / 2
                else:
                    result[f"{key}_minus_{ref}"] = None
                    result[f"{key}_se_{ref}"] = None
        yield result


def groups_width(study):
    if study == "sim":
        return 12
    return 4 if study.startswith("rice") else 50


if __name__ == "__main__":
    output = Path("results/threading")
    output.mkdir(exist_ok=True, parents=True)
    data = list(runs(Path("work/threading")))
    write(output / "runs.csv", data)
    write(output / "summary.csv", list(summary(data)))
