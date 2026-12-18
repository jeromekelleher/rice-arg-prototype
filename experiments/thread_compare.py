"""Paired cohort comparisons on held-out complementary and common masks."""

import json
import time

import numpy as np
from cohort_thread import sample
from thread_bench import score, simulation


def compare():
    for panel, seed in enumerate([751, 753, 754, 755]):
        for complementary in [False, True]:
            base, d = simulation(seed, True, False, complementary)
            order = np.arange(12)
            orders = [order, order[::-1], np.random.default_rng(576).permutation(order)]
            for direction, perm in enumerate(orders):
                for mode, proposal in [
                    ("frozen", "native"),
                    ("online", "native"),
                    ("cohort", "native"),
                    ("cohort", "merges"),
                    ("cohort", "links"),
                ]:
                    if mode == "frozen" and direction > 0:
                        continue
                    start = time.perf_counter()
                    e = sample(
                        base,
                        d["calls"],
                        d["alleles"],
                        d["rho"],
                        0.04,
                        particles=64,
                        seed=924 + panel,
                        order=perm,
                        mode=mode,
                        proposal=proposal,
                    )
                    seconds = time.perf_counter() - start
                    s = score(base, d, e, seed)
                    yield {
                        "panel": panel,
                        "complementary": complementary,
                        "order": direction,
                        "mode": mode,
                        "proposal": proposal,
                        "seconds": seconds,
                        "ess": 1 / (e.weights @ e.weights),
                        "roots": e.history[-1]["roots"],
                        "min_ess": min(x["ess"] for x in e.history),
                        "pair": s["joint"]["pair"],
                        "group": s["joint"]["group"],
                        "rmse": s["rmse"],
                    }


if __name__ == "__main__":
    for row in compare():
        print(json.dumps(row), flush=True)
