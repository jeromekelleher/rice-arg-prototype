"""Branch the final rice sample group from an immutable ancestor checkpoint."""

import argparse
import json
import tomllib
from pathlib import Path

import map_trials
import numpy as np

TREATMENTS = ["default", "uniform", "nam-1", "nam-0.1", "nam-10"]


def configure(source, saved, group, out, treatment, tune):
    text = (source / "run.toml").read_text()
    cfg = tomllib.loads(text)
    chrom = int(cfg["source"][0]["regions"].split(":")[0])
    out.mkdir(parents=True, exist_ok=True)
    checkpoints = out / "checkpoints"
    checkpoints.mkdir(exist_ok=True)
    for name in ("match-jobs.json", f"group_{group}.trees"):
        target = checkpoints / name
        if (
            not (out / "matched.trees").exists()
            and not (checkpoints / f"group_{group + 1}.trees").exists()
        ):
            if not target.exists():
                target.hardlink_to(saved / name)
            assert target.samefile(saved / name)
    for key, path in [("output", out / "matched.trees"), ("workdir", checkpoints)]:
        text = text.replace(cfg["match"][key], str(path))
    if treatment != "default":
        if treatment == "uniform":
            length, cm = {
                2: (map_trials.LENGTH, map_trials.TOTAL_CM),
                3: (36_413_819, 166.8),
            }[chrom]
            rate = cm / 100 / length
        else:
            events = tune / "recombination_samples.txt"
            map_trials.check_digest(
                events,
                "4e496322a4eeafd6c1c17a150415018097f64b9655b84d91326a6ef2ea2c09b7",
            )
            c, bp = np.loadtxt(
                events, skiprows=1, usecols=(0, 1), dtype=int, unpack=True
            )
            path = out / f"chr{chrom}-{treatment}.map"
            map_trials.write_map(
                path, bp[c == chrom], float(treatment.split("-")[1]), chrom
            )
            rate = json.dumps(str(path))
        section = "[match.sources.rice]"
        text = text.replace(section, f"{section}\nrecombination_rate = {rate}")
    revised = tomllib.loads(text)
    assert (
        revised["match"]["sources"]["ancestors"] == cfg["match"]["sources"]["ancestors"]
    )
    assert Path(revised["match"]["workdir"]) == checkpoints
    assert Path(revised["match"]["output"]) == out / "matched.trees"
    assert ("recombination_rate" in revised["match"]["sources"]["rice"]) == (
        treatment != "default"
    )
    config = out / "run.toml"
    if config.exists():
        assert config.read_text() == text
    else:
        config.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("saved", type=Path)
    parser.add_argument("group", type=int)
    parser.add_argument("out", type=Path)
    parser.add_argument("treatment", choices=TREATMENTS)
    parser.add_argument("tune", type=Path)
    args = parser.parse_args()
    configure(
        args.source.resolve(),
        args.saved.resolve(),
        args.group,
        args.out.resolve(),
        args.treatment,
        args.tune.resolve(),
    )
