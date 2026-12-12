"""Estimate wall time from matched donor pilots and choose the next region."""

import argparse
import math
import sys
from pathlib import Path


def seconds(path):
    for line in path.read_text().splitlines():
        if "Elapsed (wall clock)" in line:
            elapsed = 0.0
            for field in line.split()[-1].split(":"):
                elapsed = 60 * elapsed + float(field)
            return elapsed
    raise ValueError(f"No elapsed time in {path}")


def estimate(small, large, ratio):
    # A two-point extrapolation is only useful as a rough scheduling signal.
    exponent = max(1, math.log10(large / small))
    return large * ratio**exponent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("--hours", type=float, default=48)
    args = parser.parse_args()
    small = args.base / "chr2-10000-t12"
    large = args.base / "chr2-100000-t12"
    for job in [small, large]:
        if "complete exit=0" not in (job / "status").read_text():
            raise ValueError(f"Unvalidated pilot {job}")
    timings = []
    for stage in ["configure", "ancestors", "match", "post", "augment", "validate"]:
        a = seconds(small / f"{stage}.time")
        b = seconds(large / f"{stage}.time")
        timings.append((a, b))
    for label, ratio in [("full", 26.91), ("500000", 5), ("250000", 2.5)]:
        total = sum(estimate(a, b, ratio) for a, b in timings)
        print(f"{label} rough projection {total / 3600:.1f} h", file=sys.stderr)
        if total <= args.hours * 3600:
            print(label)
            return
    print("100000")


if __name__ == "__main__":
    main()
