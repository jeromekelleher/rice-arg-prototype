"""Exhaustive ordered copying probabilities for tiny test cases only."""

import itertools
from collections import Counter

import numpy as np


def states(ts, alleles):
    """Enumerate incident nodes and read alleles by walking up each local tree."""
    active = []
    values = []
    continuous = []
    previous = 0
    for site in ts.sites():
        tree = ts.at(site.position)
        nodes = {
            u
            for u in range(ts.num_nodes)
            if tree.parent(u) != -1 or tree.num_children(u)
        }
        stay = nodes.copy()
        for interval in ts.trees():
            if (
                interval.interval.right > previous
                and interval.interval.left <= site.position
            ):
                stay = {
                    u
                    for u in stay
                    if interval.parent(u) != -1 or interval.num_children(u)
                }
        previous = site.position
        mutations = {mut.node: mut.derived_state for mut in site.mutations}
        row = {}
        for u in nodes:
            v = u
            while v != -1 and v not in mutations:
                v = tree.parent(v)
            row[u] = list(alleles[site.id]).index(
                mutations.get(v, site.ancestral_state)
            )
        active.append(nodes)
        continuous.append(stay)
        values.append(row)
    return active, continuous, values


def enumerate_graphs(ts, alleles, calls, rho, mu):
    """Return unnormalised mass keyed by labelled (donor path, realised alleles) pairs."""
    active, continuous, values = states(ts, alleles)
    mass = Counter()
    rho = np.broadcast_to(rho, (len(active),))
    mu = np.broadcast_to(mu, (len(active),))

    def visit(history, prob):
        i = len(history)
        if i == len(calls):
            mass[history] += prob
            return
        added = {
            ts.num_nodes + j: h for j, (_, h) in enumerate(itertools.chain(*history))
        }
        options = [nodes.union(added) for nodes in active]
        paths = []
        for path in itertools.product(*options):
            p = 1 / len(options[0])
            copied = []
            for j, u in enumerate(path):
                copied.append(added[u][j] if u in added else values[j][u])
                if j:
                    old = path[j - 1]
                    r = rho[j] if old in continuous[j] or old in added else 1
                    p *= r / len(options[j]) + (1 - r) * (old == u)
            if p > 0:
                paths.append((path, copied, p))
        for (a, x, pa), (b, y, pb) in itertools.product(paths, repeat=2):
            phases = []
            for j, g in enumerate(calls[i]):
                if g == -1:
                    phases.append([(x[j], y[j], 1)])
                else:
                    possibilities = []
                    for h, k in itertools.product([0, 1], repeat=2):
                        if h + k == g:
                            p = (1 - mu[j] if h == x[j] else mu[j]) * (
                                1 - mu[j] if k == y[j] else mu[j]
                            )
                            if p > 0:
                                possibilities.append((h, k, p))
                    phases.append(possibilities)
            for phase in itertools.product(*phases):
                h, k, p = zip(*phase)
                visit(history + (((a, h), (b, k)),), prob * pa * pb * np.prod(p))

    visit((), 1)
    return mass
