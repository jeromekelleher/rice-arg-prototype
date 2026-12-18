"""Measure mixing, phase importance weights and resampling on simulated windows."""

import json
from collections import Counter

import numpy as np
from cohort_thread import Snapshot, sample
from scipy.special import logsumexp
from thread_bench import score, simulation


def diagnostics():
    base, d = simulation(321, True, False, True)
    panel = Snapshot(base, 0, d["alleles"], d["rho"], 0.04, Counter())
    # Stress phase ambiguity with eight heterozygotes and four missing calls.
    g = np.array([1, 1, -1] * 4, dtype="i1")
    dist = panel.prepare(g, "exact")
    first = np.array(dist.phases)[:, 0, g == 1]
    result = {
        "exact_endpoint_agreement": float(
            dist.probabilities @ (first[:, 0] == first[:, -1])
        ),
        "exact_log_evidence": float(dist.log_evidence),
        "chains": [],
        "cohort": [],
    }
    for seed in range(4):
        for method in ["exact", "links", "gibbs"]:
            rng = np.random.default_rng(seed)
            if method == "gibbs":
                draws = list(panel.gibbs(g, rng, 1152))[128:]
                w = np.full(len(draws), 1 / len(draws))
                log_evidence = None
                ess = None
            else:
                draws = [panel.draw(g, rng, method) for _ in range(1024)]
                logw = np.array([draw.log_weight for draw in draws])
                w = np.exp(logw - logsumexp(logw))
                log_evidence = float(logsumexp(logw) - np.log(len(draws)))
                ess = float(1 / (w @ w))
            same = [draw.phase[0, 0] == draw.phase[0, -2] for draw in draws]
            share = [
                draw.paths[0].parent[-1] == draw.paths[1].parent[-1] for draw in draws
            ]
            result["chains"].append(
                {
                    "seed": seed,
                    "method": method,
                    "endpoint": float(w @ same),
                    "donor_match": float(w @ share),
                    "log_evidence": log_evidence,
                    "ess": ess,
                }
            )
    # Follow up the lowest effective sample size from the 16-particle screen.
    base, d = simulation(322, True, True, True)
    for seed in range(4):
        for threshold in [0, 0.5]:
            e = sample(
                base,
                d["calls"],
                d["alleles"],
                d["rho"],
                0.04,
                particles=64,
                seed=seed,
                threshold=threshold,
            )
            result["cohort"].append(
                {
                    "seed": seed,
                    "threshold": threshold,
                    "min_ess": min(x["ess"] for x in e.history),
                    "resamples": sum(x["resampled"] for x in e.history),
                    "roots": e.history[-1]["roots"],
                    "scores": score(base, d, e, seed),
                }
            )
    return result


if __name__ == "__main__":
    print(json.dumps(diagnostics(), indent=2))
