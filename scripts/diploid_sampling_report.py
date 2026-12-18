"""Summarise the paired sampler checkpoints without loading any path arrays."""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median


def ratio(a, b):
    return a / b if b else None


def aggregate(rows):
    valid = [r for r in rows if r.get("failed") != "True"]
    weighted = [r for r in valid if r.get("ess")]

    def total(field):
        return sum(float(r[field]) for r in valid if r.get(field))

    cpu = sum(float(r["cpu"]) for r in rows)
    stats = dict(
        queries=len(rows),
        failed=len(rows) - len(valid),
        cpu=cpu,
        rmse=math.sqrt(total("sse") / total("hidden")) if valid else None,
        links1=int(total("links1")),
        brier1=ratio(total("brier_sum1"), total("links1")),
        links4=int(total("links4")),
        brier4=ratio(total("brier_sum4"), total("links4")),
    )
    if weighted:
        stats.update(
            median_ess=median(float(r["ess"]) for r in weighted),
            worst_weight=max(float(r["largest"]) for r in weighted),
            ess_per_cpu=ratio(total("ess"), cpu),
            flagged=sum(
                float(r["ess"]) < 8 or float(r["largest"]) > 0.25 for r in weighted
            )
            if rows[0]["draws"] == "32"
            else None,
        )
    return stats


def strata(row):
    h = int(row["hets"])
    if row["tree"] == "rice":
        yield "rice-3" if row["target"] == "3" else "rice-other"
    else:
        yield row["tree"] + "-" + row["typed"]
        yield "human"
    if h >= 2:
        yield row["tree"] + "-H" + ("2-4" if h <= 4 else "5-12" if h <= 12 else "13+")
        yield row["tree"] + "-paired"


def report(source, dest):
    groups = defaultdict(list)
    with source.open() as file:
        for row in csv.DictReader(file):
            if row["draws"] in ("0", "8", "32"):
                for group in strata(row):
                    groups[group, row["repeat"], row["draws"], row["method"]].append(
                        row
                    )
    summary = []
    for (group, repeat, draws, method), rows in sorted(groups.items()):
        summary.append(
            dict(
                group=group,
                repeat=repeat,
                draws=draws,
                method=method,
                **aggregate(rows),
            )
        )
    tmp = dest.with_suffix(".tmp")
    with tmp.open("w") as file:
        fields = list(dict.fromkeys(k for row in summary for k in row))
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(summary)
    tmp.replace(dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?", default=Path("work/sampling"))
    folder = parser.parse_args().folder
    report(folder / "scores.csv", folder / "summary.csv")
