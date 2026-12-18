"""Extract small donor-only windows without copying the full arm tables."""

from pathlib import Path

import numpy as np
import tskit


def extract(ts, samples, start, stop):
    left = ts.sites_position[start]
    right = ts.sites_position[stop]
    tables = tskit.TableCollection(right - left)
    ids = {}

    def add(u):
        if u not in ids:
            ids[u] = tables.nodes.add_row(
                time=ts.nodes_time[u], flags=ts.nodes_flags[u] & 1
            )
        return ids[u]

    for u in samples:
        add(u)
    tree = ts.at(left)
    while True:
        a, b = tree.interval
        active = set()
        for u in samples:
            while u != -1 and u not in active:
                active.add(u)
                v = tree.parent(u)
                if v != -1:
                    tables.edges.add_row(
                        max(a, left) - left, min(b, right) - left, add(v), add(u)
                    )
                u = v
        for site in tree.sites():
            if start <= site.id < stop:
                j = tables.sites.add_row(site.position - left, site.ancestral_state)
                for mut in site.mutations:
                    if mut.node in active:
                        tables.mutations.add_row(j, ids[mut.node], mut.derived_state)
        if b >= right:
            break
        tree.next()
    tables.sort()
    tables.edges.squash()
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    return tables.tree_sequence()


def main():
    arm = "chr3-right-t30"
    base = Path("../rice-data/run/dev")
    out = Path("work/threading")
    out.mkdir(exist_ok=True, parents=True)
    data = np.load(f"work/weights/{arm}.npz")
    ts = tskit.load(base / arm / "result.trees")
    pos = data["pos"]
    np.testing.assert_array_equal(pos, ts.sites_position)
    samples = np.random.default_rng(312).choice(ts.samples(), 128, replace=False)
    typed = data["typed"]
    bp, cm = np.loadtxt(
        base / "tuning/beagle" / arm / "nam-1.hapmap", skiprows=1, usecols=(1, 3)
    ).T
    truth = data["truth"]
    phase = data["queries"]
    alleles = data["alleles"]
    for i, marker in enumerate([100, 5000, 10000, 15000]):
        start, stop = np.flatnonzero(typed)[[marker, marker + 8]]
        window = extract(ts, samples, start, stop)
        sl = slice(start, stop)
        np.testing.assert_array_equal(window.sites_position, pos[sl] - pos[start])
        originals = ts.variants(left=pos[start], right=pos[stop], samples=samples)
        for variant, original in zip(window.variants(), originals, strict=True):
            np.testing.assert_array_equal(variant.states(), original.states())
        window.dump(out / f"{i}.trees")
        x = np.interp(pos[sl], bp, cm) * (3 * 0.04 * 3e6 / 37870)
        np.savez(
            out / f"{i}.npz",
            calls=np.where(typed[sl], truth[:, sl], -1),
            phase=phase[:, :, sl],
            truth=truth[:, sl],
            alleles=alleles[sl],
            rho=-np.expm1(-np.diff(x, prepend=x[0])),
            samples=samples,
            position=pos[sl],
        )
        print(i, window.num_sites, window.num_nodes, flush=True)


if __name__ == "__main__":
    main()
