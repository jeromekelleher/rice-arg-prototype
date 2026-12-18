"""Small-panel comparisons of whole-graph predictions."""

import argparse
import itertools
import json
import time
from pathlib import Path

import msprime
import numpy as np
import tsinfer
import tskit
from cohort_thread import sample, systematic
from thread import decode


def simulation(seed, related, inferred, complementary):
    ts = msprime.sim_ancestry(
        16,
        population_size=1000,
        sequence_length=5000,
        recombination_rate=2e-7,
        random_seed=seed,
    )
    ts = msprime.sim_mutations(ts, rate=4e-7, model="binary", random_seed=seed + 1)
    g = ts.genotype_matrix()
    good = np.flatnonzero((g[:, :8].sum(axis=1) > 0) & (g[:, :8].sum(axis=1) < 8))
    sites = good[:12]
    if len(sites) < 12:
        raise ValueError("Too few donor variants")
    selected = ts.delete_sites(np.setdiff1d(np.arange(ts.num_sites), sites))
    base = selected.simplify(np.arange(8), filter_sites=False)
    if inferred:
        with tsinfer.SampleData(sequence_length=base.sequence_length) as data:
            for site, row in zip(base.sites(), g[sites, :8], strict=True):
                data.add_site(site.position, row, alleles=["0", "1"])
        base = tsinfer.infer(data)
        base = base.simplify(filter_sites=False, keep_unary=True)
        tables = base.dump_tables()
        tables.nodes.individual = np.full(base.num_nodes, -1, dtype="i4")
        tables.individuals.clear()
        base = tables.tree_sequence()
        np.testing.assert_array_equal(base.genotype_matrix(), g[sites, :8])
    phase = g[sites, 8:].T.reshape(12, 2, -1).copy()
    if related:
        # Positive control: adjacent pairs share one complete haplotype.
        phase[1::2, 0] = phase[::2, 0]
    truth = phase.sum(axis=1)
    mask = np.broadcast_to(np.arange(12) % 3 == 0, truth.shape).copy()
    if complementary:
        mask[1::2] = np.arange(12) % 3 == 1
    x = base.sites_position * 0.0001
    return base, {
        "calls": np.where(mask, truth, -1),
        "truth": truth,
        "phase": phase,
        "alleles": np.tile(["0", "1"], (12, 1)),
        "rho": -np.expm1(-np.diff(x, prepend=x[0])),
    }


def first_donors(graph, base, nodes):
    """Trace through earlier targets, stopping on entry to the donor backbone."""
    parent = {}
    pos = graph.sites_position
    for u in range(base.num_nodes, graph.num_nodes):
        row = np.full(len(pos), -1, dtype=int)
        for e in np.flatnonzero(graph.edges_child == u):
            left, right = np.searchsorted(
                pos, [graph.edges_left[e], graph.edges_right[e]]
            )
            v = graph.edges_parent[e]
            row[left:right] = v if v < base.num_nodes else parent[v][left:right]
        assert np.all(row >= 0)
        parent[u] = row
    return np.array([parent[u] for u in nodes])


def brier(values, truth, weights, k):
    p = np.stack([weights @ (values == j) for j in range(k)])
    return np.square(p - (np.arange(k)[:, None] == truth)).sum(axis=0).mean()


def score(base, d, ensemble, seed, subset=None):
    n, m = d["truth"].shape
    order = np.argsort(ensemble.settings["order"])
    nodes = (
        np.arange(base.num_nodes, base.num_nodes + 2 * n).reshape(n, 2)[order].ravel()
    )
    genotypes = []
    ancestors = []
    for graph in ensemble.graphs:
        if graph is not None:
            genotypes.append(decode(graph, nodes, d["alleles"]).reshape(n, 2, m))
            ancestors.append(first_donors(graph, base, nodes).reshape(n, 2, m))
    w = ensemble.weights[[g is not None for g in ensemble.graphs]]
    h = np.array(genotypes)
    a = np.array(ancestors)
    if subset is None:
        subset = np.arange(n)
    truth = d["truth"][subset]
    calls = d["calls"][subset]
    a = a[:, subset]
    h = h[:, subset]
    y = h.sum(axis=2)
    hidden = calls == -1
    np.testing.assert_array_equal(
        y[:, ~hidden], np.broadcast_to(calls[~hidden], y[:, ~hidden].shape)
    )
    errors = w @ y[:, hidden] - truth[hidden]
    switches = []
    for i, person in enumerate(subset):
        het = calls[i] == 1
        real = np.diff(d["phase"][person, 0, het]) == 0
        prob = w @ (np.diff(h[:, i, 0][:, het], axis=1) == 0)
        switches.extend(np.where(np.isclose(prob, 0.5), 0.5, (prob > 0.5) != real))
    common = hidden.all(axis=0)
    count = truth[:, common].sum(axis=0)
    rng = np.random.default_rng(seed)
    # Independent weighted draws preserve each accession's distribution in expectation.
    indices = np.column_stack([rng.permutation(systematic(w, rng)) for _ in subset])
    independent = y[indices, np.arange(len(subset))]
    independent_a = a[indices, np.arange(len(subset))]
    lengths = np.diff(np.r_[0, base.sites_position[1:], base.sequence_length])

    def joint(z, donors, weights):
        counts = z[:, :, common].sum(axis=1)
        p = np.stack([weights @ (counts <= j) for j in range(2 * len(subset) + 1)])
        lo, hi = [(p >= q).argmax(axis=0) for q in (0.05, 0.95)]
        scores = []
        sharing = []
        longest = []
        for i, j in itertools.combinations(range(len(subset)), 2):
            mask = hidden[i] & hidden[j]
            scores.append(
                brier(
                    3 * z[:, i, mask] + z[:, j, mask],
                    3 * truth[i, mask] + truth[j, mask],
                    weights,
                    9,
                )
            )
            same = (donors[:, i, :, None, :] == donors[:, j, None, :, :]).any(
                axis=(1, 2)
            )
            sharing.append(weights @ same.mean(axis=1))
            end = np.cumsum(lengths)
            start = np.maximum.accumulate(np.where(same, 0, end), axis=1)
            longest.append(weights @ (end - start).max(axis=1))
        return {
            "pair": float(np.mean(scores)),
            "group": brier(counts, count, weights, len(p)),
            "coverage": np.mean((lo <= count) & (count <= hi)),
            "variance": np.mean(weights @ np.square(counts - weights @ counts)),
            "sharing": float(np.mean(sharing)),
            "tract": float(np.mean(longest)),
        }

    return {
        "rmse": float(np.sqrt(np.mean(errors**2))),
        "links": len(switches),
        "switches": float(np.mean(switches)) if switches else None,
        "joint": joint(y, a, w),
        "independent": joint(independent, independent_a, np.full(len(w), 1 / len(w))),
    }


def run(args):
    if args.rice:
        root = Path("work/threading")
        base = tskit.load(root / f"{args.panel}.trees")
        d = dict(np.load(root / f"{args.panel}.npz"))
        for key in ["truth", "calls", "phase"]:
            d[key] = d[key][: args.people]
    else:
        base, d = simulation(
            [321, 322, 325, 324][args.panel],
            args.related,
            args.inferred,
            args.complementary,
        )
    n = len(d["truth"])
    order = np.arange(n)
    orders = {
        "forward": order,
        "reverse": order[::-1],
        "shuffle": np.random.default_rng(576).permutation(n),
    }
    for rep in range(args.repeats):
        seed = 924 + rep + 100 * args.panel
        for direction, perm in orders.items():
            for batch, mode in [
                (n, "frozen"),
                (1, "online"),
                (1, "cohort"),
                (10, "online"),
                (10, "cohort"),
            ]:
                if args.screen and (direction != "forward" or batch == 1):
                    continue
                if batch >= n and mode != "frozen":
                    continue
                if mode == "frozen" and direction != "forward":
                    continue
                tick = time.perf_counter()
                e = sample(
                    base,
                    d["calls"],
                    d["alleles"],
                    d["rho"],
                    0.04,
                    particles=args.particles,
                    mode=mode,
                    batch_size=batch,
                    seed=seed,
                    order=perm,
                )
                elapsed = time.perf_counter() - tick
                row = {
                    "args": vars(args),
                    "rep": rep,
                    "mode": mode,
                    "batch": batch,
                    "direction": direction,
                    "seconds": elapsed,
                    "profile": e.profile,
                    "resamples": sum(s["resampled"] for s in e.history),
                    "min_ess": min(s["ess"] for s in e.history),
                    "max_weight": max(s["largest"] for s in e.history),
                    "roots": e.history[-1]["roots"],
                    "bytes_per_draw": len(json.dumps(e.history)) / args.particles,
                    "scores": score(base, d, e, seed),
                }
                if args.rice:
                    row["without3"] = score(base, d, e, seed, np.delete(order, 3))
                print(json.dumps(row), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for flag in ["rice", "related", "inferred", "complementary"]:
        parser.add_argument("--" + flag, action="store_true")
    parser.add_argument(
        "--screen",
        action="store_true",
        help="Only forward order and batches of ten against frozen",
    )
    parser.add_argument("--panel", type=int, default=0)
    parser.add_argument("--particles", type=int, default=32)
    parser.add_argument("--people", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=2)
    run(parser.parse_args())
