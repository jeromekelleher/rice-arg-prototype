"""Revisit older array haplotypes using later observations on shared copying segments."""

import json
import re
import time
from pathlib import Path

import numpy as np
import tskit
from full_thread import audit_reference
from impute import parameters
from model import Model
from thread import decode


def attachment_groups(ts, nodes, typed_pos, base_nodes):
    """First WGS copying ancestor of each array haplotype at each array site."""
    groups = np.empty((len(nodes), 2, len(typed_pos)), dtype="i4")
    for j, pos in enumerate(typed_pos):
        tree = ts.at(pos)
        p = tree.parent_array[nodes].copy()
        while np.any(p >= base_nodes):
            peer = p >= base_nodes
            p[peer] = tree.parent_array[p[peer]]
        assert np.all(p >= 0)
        groups[:, :, j] = p
    return groups


def messages(groups, birth, obs, phase, stock_ids):
    """Two unanimous distinct lines, at least one later batch; only measured homozygotes vote."""
    new = phase.copy()
    for j in range(obs.shape[1]):
        labels = groups[:, :, j]
        for root in np.unique(labels):
            individuals, homologs = np.nonzero(labels == root)
            voters = np.unique(individuals)
            voters = voters[(obs[voters, j] == 0) | (obs[voters, j] == 2)]
            if len(voters) < 2:
                continue
            missing = obs[individuals, j] < 0
            for focal, hap in zip(individuals[missing], homologs[missing]):
                others = voters[stock_ids[voters] != stock_ids[focal]]
                if (
                    len(np.unique(stock_ids[others])) < 2
                    or birth[others].max() <= birth[focal]
                ):
                    continue
                calls = obs[others, j]
                if np.all(calls == calls[0]):
                    new[focal, hap, j] = calls[0] // 2
    return new


def project(base, ts, nodes, phase, ids, p, alleles, threshold):
    """Keep all copying edges. Set each new diploid call top-down and encode residuals."""
    tables = ts.dump_tables()
    tables.mutations.replace_with(base.tables.mutations)
    positions = ts.sites_position
    # Accessions are in chronological order; the two nodes for each follow the original panel.
    np.testing.assert_array_equal(
        nodes.ravel(), np.arange(base.num_nodes, ts.num_nodes)
    )
    grouped = [[] for _ in nodes.ravel()]
    wgs = set()
    for e in ts.edges():
        if e.child >= base.num_nodes:
            grouped[e.child - base.num_nodes].append(
                (
                    np.searchsorted(positions, e.left),
                    np.searchsorted(positions, e.right),
                    e.parent,
                )
            )
            if e.parent < base.num_nodes:
                wgs.add(e.parent)
    wgs = sorted(wgs)
    genotype = dict(zip(wgs, decode(base, wgs, alleles, isolated_as_missing=False)))
    hard = np.empty((len(nodes), 2, ts.num_sites), dtype="i1")
    changes = chip_changes = 0
    is_chip = np.zeros(ts.num_sites, dtype=bool)
    is_chip[ids] = True
    for i, (u, v) in enumerate(nodes):
        inherited = np.empty((2, ts.num_sites), dtype="i1")
        for j, node in enumerate((u, v)):
            for left, right, parent in grouped[node - base.num_nodes]:
                inherited[j, left:right] = genotype[parent][left:right]
        a, b = p[i].astype("f4")
        gp = np.stack([(1 - a) * (1 - b), a * (1 - b) + (1 - a) * b, a * b])
        want = gp.argmax(axis=0)
        inherited_dose = inherited.sum(axis=0)
        improvement = (
            gp.max(axis=0) - np.take_along_axis(gp, inherited_dose[None, :], axis=0)[0]
        )
        revise = (want != inherited_dose) & (improvement >= threshold)
        h = inherited.copy()
        hom = revise & (want != 1)
        h[:, hom] = want[hom] // 2
        het = revise & (want == 1)
        h[0, het] = a[het] > b[het]
        h[1, het] = 1 - h[0, het]
        # Respect actual chip evidence. The retrospective votes enter only through p.
        for j in range(2):
            observed = phase[i, j] >= 0
            h[j, ids[observed]] = phase[i, j, observed]
        for j, k in zip(*np.nonzero(h != inherited)):
            tables.mutations.add_row(
                site=k, node=nodes[i, j], derived_state=alleles[k, h[j, k]]
            )
            changes += 1
            chip_changes += int(is_chip[k])
        hard[i] = h
        genotype[u], genotype[v] = hard[i]
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    result = tables.tree_sequence()
    np.testing.assert_array_equal(result.edges_parent, ts.edges_parent)
    np.testing.assert_array_equal(result.edges_child, ts.edges_child)
    np.testing.assert_array_equal(result.edges_left, ts.edges_left)
    np.testing.assert_array_equal(result.edges_right, ts.edges_right)
    np.testing.assert_array_equal(
        decode(result, nodes.ravel(), alleles), hard.reshape(-1, ts.num_sites)
    )
    return (
        result,
        hard.sum(axis=1),
        dict(target_mutations=changes, off_array_mutations=changes - chip_changes),
    )


def main():
    w = Path("work")
    root = w / "full-cohort"
    q = dict(np.load(w / "queries.npz"))
    c = dict(np.load(w / "cohort.npz"))
    ts = tskit.load(w / "full-cohort.trees")
    base = tskit.load(w / "panel.trees")
    ids, alleles = q["ids"], q["alleles"]
    names = []
    phases = []
    probs = []
    birth = []
    for b, path in enumerate(sorted(root.glob("batch-*.npz"))):
        with np.load(path) as d:
            names.extend(d["names"])
            phases.extend(d["phase"])
            probs.extend(d["alt_probability"])
            birth.extend([b] * len(d["names"]))
    phase = np.array(phases)
    p = np.array(probs)
    birth = np.array(birth)
    source_names = list(c["names"])
    obs = c["doses"][[source_names.index(s) for s in names]]
    labels = {
        i.metadata["array_id"]: i.nodes
        for i in ts.individuals()
        if "array_id" in i.metadata
    }
    nodes = np.array([labels[s] for s in names])
    targets = [names.index(s) for s in q["names"]]
    groups = attachment_groups(ts, nodes, q["pos"][ids], base.num_nodes)
    stock_ids = np.array([re.sub(r"_rep[0-9]+$", "", name) for name in names])
    new = messages(groups, birth, obs, phase, stock_ids)
    changed = new != phase
    assert np.all((new == phase) | (phase < 0))
    tick = time.monotonic()
    for b in np.unique(birth):
        inds = np.flatnonzero((birth == b) & changed.any(axis=(1, 2)))
        if not len(inds):
            continue
        donor_ts = base if b == 0 else tskit.load(root / f"batch-{b - 1:03d}.trees")
        engine = Model(donor_ts, alleles, *parameters())
        for i in inds:
            for h in range(2):
                if changed[i, h].any():
                    if (
                        h == 1
                        and changed[i, 0].any()
                        and np.array_equal(new[i, 0], new[i, 1])
                    ):
                        p[i, h] = p[i, 0]
                    else:
                        query = np.full(ts.num_sites, -1, dtype="i1")
                        query[ids] = new[i, h]
                        p[i, h] = engine.probabilities(query)[0].astype("f2")
        print("resolved batch", b, "updated accessions", len(inds), flush=True)
    np.savez_compressed(
        w / "retrospective-sidecar.npz",
        names=names,
        pos=q["pos"],
        alt_probability=p,
        observed_phase=phase,
        updated_phase=new,
        ids=ids,
    )
    ds = p[targets].astype("f4").sum(axis=1)
    np.save(w / "retrospective-dosage.npy", ds)
    out = dict(
        added_haploid_observations=int(changed.sum()),
        updated_accessions=int(changed.any(axis=(1, 2)).sum()),
        paired_new_haploid_observations=int(changed[targets].sum()),
        paired_updated_accessions=int(changed[targets].any(axis=(1, 2)).sum()),
        refit_seconds=time.monotonic() - tick,
        projections=[],
    )
    for threshold in (0.0, 0.5):
        result, hard, stats = project(
            base, ts, nodes, phase, ids, p, alleles, threshold
        )
        path = w / f"retrospective-{threshold}.trees"
        result.dump(path)
        audit_reference(base, tskit.load(path))
        np.save(w / f"retrospective-hard-{threshold}.npy", hard[targets])
        out["projections"].append(
            dict(threshold=threshold, bytes=path.stat().st_size, **stats)
        )
    Path("results/retrospective.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
