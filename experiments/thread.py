"""Append array haplotypes in frozen batches and validate the encoded genotypes."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import tskit
from impute import parameters
from model import Model


def time_older_than(ts, proposed_time, descendant_ids):
    """Honor a partial order in uncalibrated tree time before selecting donor states.

    A negative proposed time represents the ordinary arrival rank. A named
    descendant raises the floor. Both WGS and previously added array identifiers
    are accepted; the resulting placement asserts a time constraint only.
    """
    if not descendant_ids:
        return proposed_time
    wanted = set(descendant_ids)
    times = {}
    for individual in ts.individuals():
        metadata = individual.metadata
        label = metadata.get("array_id", metadata.get("variant_data_sample_id"))
        if label in wanted:
            if label in times:
                raise ValueError(f"Ambiguous descendant ID {label}")
            times[label] = max(ts.nodes_time[individual.nodes])
    if wanted != times.keys():
        raise ValueError(f"Unknown descendant IDs: {sorted(wanted - times.keys())}")
    return max(proposed_time, float(np.nextafter(max(times.values()), np.inf)))


def eligible_view(ts, child_time):
    """Restrict copying to nodes strictly older than the query; preserve node IDs via a map."""
    if np.min(ts.nodes_time) > child_time:
        return ts, np.arange(ts.num_nodes)
    # Retain eligible internal nodes as possible copying states even if all tips are younger.
    candidates = np.flatnonzero(ts.nodes_time > child_time)
    if not len(candidates):
        raise ValueError("No eligible older donors")
    view, old_to_new = ts.simplify(
        candidates,
        map_nodes=True,
        filter_sites=False,
        keep_unary=True,
        keep_input_roots=True,
    )
    new_to_old = np.flatnonzero(old_to_new >= 0)[
        np.argsort(old_to_new[old_to_new >= 0])
    ]
    assert np.all(ts.nodes_time[new_to_old] > child_time)
    return view, new_to_old


def edit_time(ts, site, child_time):
    """Preserve the site-specific known or unknown mutation time convention."""
    mutations = ts.site(int(site)).mutations
    if mutations and not tskit.is_unknown_time(mutations[0].time):
        return child_time
    return tskit.UNKNOWN_TIME


def thread_batch(
    ts,
    original,
    subset,
    names,
    phase,
    alleles,
    child_time,
    settings,
    mode,
    hap_p=None,
    desired=None,
    frozen=False,
    strength=0.04,
    precomputed=None,
    tie_seed=None,
):
    donors, mapping = eligible_view(original if frozen else ts, child_time)
    engine = Model(donors, alleles, *settings) if precomputed is None else None
    tables = ts.dump_tables()
    expectations, added = [], []
    stats = dict(
        segments=0,
        peer_segments=0,
        peer_span=0.0,
        corrections=0,
        untyped_corrections=0,
        child_time=child_time,
    )
    for i in subset:
        ind = tables.individuals.add_row(
            metadata={"array_id": str(names[i]), "thread_time": child_time}
        )
        hard = []
        previous = None
        for hap in range(2):
            h = phase[i][hap]
            # Two homologs can have identical array evidence in these inbred lines.
            if precomputed is not None:
                path = precomputed[i][hap]
            elif (
                hap
                and np.array_equal(h, phase[i][0])
                and (mode != "guided" or np.array_equal(hap_p[i, 0], hap_p[i, 1]))
            ):
                path = previous
            elif mode == "guided":
                p = hap_p[i, hap]
                query = np.where(h < 0, p >= 0.5, h).astype("i1")
                # Maximising expected allele agreements gives per-site log odds
                # strength * |2p-1|. Retain the original likelihood at assayed sites.
                mu = np.where(
                    h < 0, 1 / (1 + np.exp(strength * np.abs(2 * p - 1))), engine.error
                )
                path = engine.viterbi.run(query, engine.r, mu)
            else:
                if tie_seed is None:
                    path = engine.path(h)
                else:
                    seed = int(
                        np.random.SeedSequence([tie_seed, i, hap]).generate_state(1)[0]
                    )
                    path = engine.viterbi.run(h, engine.r, engine.error, seed=seed)
            previous = path
            u = tables.nodes.add_row(
                flags=tskit.NODE_IS_SAMPLE, time=child_time, individual=ind
            )
            added.append(u)
            for left, right, donor in zip(
                path.left, path.right, path.parent, strict=True
            ):
                parent = mapping[donor]
                assert ts.nodes_time[parent] > child_time
                tables.edges.add_row(left, right, parent, u)
                stats["segments"] += 1
                if parent >= original.num_nodes:
                    stats["peer_segments"] += 1
                    stats["peer_span"] += right - left
            hard.append(path.matched_haplotype.copy())
        inherited = np.array(hard)
        target = inherited.copy()
        if mode == "patch":
            # Smallest number of allele edits that realizes the posterior modal diploid genotype.
            want = desired[i]
            for site in np.flatnonzero(target.sum(axis=0) != want):
                if want[site] == 1:
                    target[0, site], target[1, site] = (
                        (0, 1) if hap_p[i, 0, site] <= hap_p[i, 1, site] else (1, 0)
                    )
                else:
                    target[:, site] = want[site] // 2
        observed = phase[i] >= 0
        target[observed] = phase[i][observed]
        for hap, site in zip(*np.nonzero(target != inherited)):
            tables.mutations.add_row(
                site=site,
                node=added[-2 + hap],
                time=edit_time(ts, site, child_time),
                derived_state=alleles[site, target[hap, site]],
            )
            stats["corrections"] += 1
            stats["untyped_corrections"] += int(not observed[hap, site])
        expectations.extend(target)
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    new = tables.tree_sequence()
    # Decode from actual edges and mutations. A bookkeeping-only append would fail this test.
    decoded = decode(new, added, alleles)
    np.testing.assert_array_equal(decoded, expectations)
    return new, decoded, stats


def decode(ts, nodes, alleles, *, isolated_as_missing=True):
    bases = tuple(np.unique(alleles))
    alt = np.array([bases.index(x) for x in alleles[:, 1]])
    g = ts.genotype_matrix(
        samples=nodes, alleles=bases, isolated_as_missing=isolated_as_missing
    )
    assert not (g < 0).any()
    return (g == alt[:, None]).T.astype("i1")


def run(mode, scenario, order, size, strength, tie_seed=None):
    w = Path("work")
    q = np.load(w / "queries.npz")
    data = np.load(w / f"{scenario}.npz")
    ts = original = tskit.load(w / "panel.trees")
    phase, alleles, names = data["phase"], q["alleles"], q["names"]
    settings = parameters()
    engine = Model(original, alleles, *settings)
    label = f"{mode}-{scenario}-{order}-{size}"
    if mode == "guided":
        label += f"-{strength}"
    if tie_seed is not None:
        label += f"-ties-{tie_seed}"
    started = time.monotonic()
    hp = None
    if mode in ("guided", "patch"):
        # Condition on the max-weight phase configuration for an oriented pair.
        cache = w / f"hap-prob-{scenario}.npy"
        if cache.exists():
            hp = np.load(cache)
        else:
            hp = np.empty(phase.shape, dtype="f4")
            for i, (h, k) in enumerate(phase):
                hp[i, 0] = engine.probabilities(h)[0]
                hp[i, 1] = (
                    hp[i, 0] if np.array_equal(h, k) else engine.probabilities(k)[0]
                )
            np.save(cache, hp)
    indices = np.arange(len(names))
    if order == "reverse":
        indices = indices[::-1]
    elif order == "shuffle":
        np.random.default_rng(3109).shuffle(indices)
    all_stats = []
    output = np.empty((len(names), ts.num_sites), dtype="i1")
    for b, start in enumerate(range(0, len(names), size)):
        batch = indices[start : start + size]
        ts, gt, stats = thread_batch(
            ts,
            original,
            batch,
            names,
            phase,
            alleles,
            -float(b + 1),
            settings,
            mode,
            hp,
            data["gp"].argmax(axis=-1),
            frozen=mode == "frozen",
            strength=strength,
            tie_seed=tie_seed,
        )
        output[batch] = gt.reshape(len(batch), 2, -1).sum(axis=1)
        all_stats.append(stats)
    treefile = w / f"{label}.trees"
    ts.dump(treefile)
    ts = tskit.load(treefile)
    threaded = {
        i.metadata["array_id"]: i.nodes
        for i in ts.individuals()
        if "array_id" in i.metadata
    }
    decoded = decode(ts, np.concatenate([threaded[n] for n in names]), alleles)
    np.testing.assert_array_equal(
        decoded.reshape(len(names), 2, -1).sum(axis=1), output
    )
    assert ts.num_samples == original.num_samples + 2 * len(names)
    np.save(w / f"{label}.npy", output)
    result = dict(
        label=label,
        seconds=time.monotonic() - started,
        batches=all_stats,
        target_haplotypes=2 * len(names),
        bytes=treefile.stat().st_size,
    )
    Path(f"results/{label}.json").write_text(json.dumps(result, indent=2) + "\n")
    print(
        label,
        time.monotonic() - started,
        "peer segments",
        sum(r["peer_segments"] for r in all_stats),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["viterbi", "frozen", "guided", "patch"])
    p.add_argument("--scenario", default="observed")
    p.add_argument(
        "--order", choices=["forward", "reverse", "shuffle"], default="forward"
    )
    p.add_argument("--batch", type=int, default=10)
    p.add_argument("--strength", type=float, default=0.04)
    p.add_argument("--tie-seed", type=int)
    args = p.parse_args()
    if args.batch < 1:
        p.error("batch size must be positive")
    run(args.mode, args.scenario, args.order, args.batch, args.strength, args.tie_seed)
