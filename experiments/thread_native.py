"""Measure repeated path and phase draws on the existing threading panels."""

import argparse
import json
import resource
import time
from pathlib import Path

import numpy as np
import tskit
import tsls
from scipy.special import logsumexp
from thread_bench import simulation


def measure(f):
    cpu = time.process_time()
    start = time.perf_counter()
    result = f()
    return {
        "cpu": time.process_time() - cpu,
        "wall": time.perf_counter() - start,
        "rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "value": result,
    }


def run(panel, baseline):
    root = Path("work/threading")
    ts = tskit.load(root / f"{panel}.trees")
    d = np.load(root / f"{panel}.npz")
    index = tsls.Index(ts, alleles=d["alleles"])
    sampler = tsls.PathSampler(index, model="conserving")
    score = None if baseline else tsls.LogLikelihood(index, model="conserving")
    rho = d["rho"]

    def emit(**kw):
        print(
            json.dumps(
                dict(
                    panel=panel,
                    sites=ts.num_sites,
                    trees=ts.num_trees,
                    nodes=ts.num_nodes,
                    baseline=baseline,
                    **kw,
                )
            ),
            flush=True,
        )

    for mask in ["array", "dense"]:
        h = d["phase"][3, 0].copy()
        if mask == "dense":
            h = np.minimum(d["truth"][3], 1).astype("i1")
        mu = np.where(h < 0, 0, 0.04)

        def likelihood(h=h, mu=mu):
            if baseline:
                return sum(
                    sampler.run(h, rho, mu, seed=i).log_likelihood for i in range(16)
                )
            return sum(score.run(h, rho, mu) for _ in range(16))

        emit(mask=mask, operation="score", draws=16, **measure(likelihood))

        def paths(n, h=h, mu=mu):
            if baseline:
                draws = [sampler.run(h, rho, mu, seed=i).path for i in range(n)]
            else:
                draws = sampler.run_many(h, rho, mu, num_draws=n, seed=0).paths
            return sum(
                p.matched_haplotype.nbytes
                + p.parent.nbytes
                + p.left.nbytes
                + p.right.nbytes
                for p in draws
            )

        for count in [1, 4, 16, 64]:
            emit(
                mask=mask,
                operation="paths",
                draws=count,
                **measure(lambda n=count: paths(n)),
            )


def phase():
    for p, seed in enumerate([321, 322, 325, 324]):
        base, d = simulation(seed, False, False, False)
        sampler = tsls.DiploidPathSampler(
            tsls.Index(base, alleles=d["alleles"]), model="conserving"
        )
        for hets in [4, 8, 12]:
            g = np.full(12, -1, dtype="i1")
            g[:hets] = 1
            mu = np.where(g < 0, 0, 0.04)
            exact = sampler.run(g, d["rho"], mu, seed=0).log_likelihood
            for method in ["links", "merges"]:
                for rank in [1, 2, 4, 8]:
                    for rep in range(2):
                        start = time.perf_counter()
                        w = np.array(
                            [
                                sampler.propose(
                                    g,
                                    d["rho"],
                                    mu,
                                    seed=rep * 256 + i,
                                    method=method,
                                    rank=rank,
                                ).log_importance_weight
                                for i in range(256)
                            ]
                        )
                        seconds = time.perf_counter() - start
                        log_sum = logsumexp(w)
                        q = np.exp(w - log_sum)
                        print(
                            json.dumps(
                                {
                                    "panel": p,
                                    "method": method,
                                    "rank": rank,
                                    "hets": hets,
                                    "rep": rep,
                                    "ess": 1 / (q @ q),
                                    "largest": q.max(),
                                    "seconds": seconds,
                                    "ratio": np.exp(log_sum - np.log(len(w)) - exact),
                                }
                            ),
                            flush=True,
                        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", action="store_true")
    parser.add_argument("--phase", action="store_true")
    args = parser.parse_args()
    if args.phase:
        phase()
    else:
        for i in range(4):
            run(i, args.baseline)
