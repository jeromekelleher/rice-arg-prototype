"""Transplant the locked array placements onto the unchanged original WGS backbone."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import tskit
from full_thread import audit_reference
from thread import decode


def main(paths_only=False, data=Path("../rice-data")):
    if paths_only:
        chosen_name = "revised-paths-cohort.trees"
        product = "rice-arg-hdra-paths"
        check_calls = "guided-cohort-hard.npy"
        result_name = "restored-paths.json"
        operation = "append revised posterior-guided paths and reconcile observed array genotypes"
    else:
        chosen_name = "resolved-frozen.trees"
        product = "rice-arg-hdra"
        check_calls = "frozen-refit-hard.npy"
        result_name = "restored-backbone.json"
        operation = "append locked HDRA copy paths and reconcile observed and posterior genotype calls"
    w = Path("work")
    q = dict(np.load(w / "queries.npz"))
    source = data / "chr2_first_10k.trees"
    original = tskit.load(source)
    benchmark = tskit.load(w / "panel.trees")
    target_ids = set(q["ers"])
    keep = np.concatenate(
        [
            i.nodes
            for i in original.individuals()
            if i.metadata["variant_data_sample_id"] not in target_ids
        ]
    )
    check, old_to_new = original.simplify(keep, map_nodes=True, filter_sites=False)
    assert check.tables.equals(benchmark.tables, ignore_provenance=True)
    node_map = np.full(benchmark.num_nodes, -1, dtype="i4")
    old_ids = np.flatnonzero(old_to_new >= 0)
    node_map[old_to_new[old_ids]] = old_ids
    chosen = tskit.load(w / chosen_name)
    # All target alleles and copying decisions are locked before reintroducing the 50 WGS samples.
    array_nodes = np.arange(benchmark.num_nodes, chosen.num_nodes)
    desired = decode(chosen, array_nodes, q["alleles"])
    tables = original.dump_tables()
    new_ids = []
    with np.load(w / "resolved-frozen.npz") as sidecar:
        raw_call = {
            name: phase
            for name, phase in zip(
                sidecar["names"], sidecar["observed_phase"], strict=True
            )
        }
        chip_index = {int(site): k for k, site in enumerate(sidecar["ids"])}
    observed = []
    for individual in chosen.individuals():
        if "array_id" in individual.metadata:
            ind = tables.individuals.add_row(metadata=individual.metadata)
            observed.extend(raw_call[individual.metadata["array_id"]])
            for u in individual.nodes:
                row = chosen.node(u)
                new_ids.append(
                    tables.nodes.add_row(
                        flags=row.flags,
                        time=row.time,
                        individual=ind,
                        metadata=row.metadata,
                    )
                )
    assert list(new_ids) == list(
        range(original.num_nodes, original.num_nodes + len(array_nodes))
    )
    mapping = np.concatenate([node_map, new_ids])
    attachments = [[] for _ in array_nodes]
    parents = set()
    for e in chosen.edges():
        if e.child < benchmark.num_nodes:
            continue
        parent = mapping[e.parent]
        tables.edges.add_row(e.left, e.right, parent, mapping[e.child])
        attachments[e.child - benchmark.num_nodes].append(
            (
                np.searchsorted(q["pos"], e.left),
                np.searchsorted(q["pos"], e.right),
                parent,
            )
        )
        if e.parent < benchmark.num_nodes:
            parents.add(parent)
    parents = sorted(parents)
    genotypes = dict(
        zip(parents, decode(original, parents, q["alleles"], isolated_as_missing=False))
    )
    nm = 0
    observed_mutations = 0
    for node, want, pieces, phase in zip(
        new_ids, desired, attachments, observed, strict=True
    ):
        current = np.full(original.num_sites, -1, dtype="i1")
        for left, right, parent in pieces:
            current[left:right] = genotypes[parent][left:right]
        assert np.all(current >= 0)
        for s in np.flatnonzero(current != want):
            j = chip_index.get(int(s))
            measured = j is not None and phase[j] >= 0
            tag = (
                b'{"evidence":"array_genotype"}'
                if measured
                else b'{"evidence":"imputed"}'
            )
            tables.mutations.add_row(
                site=s, node=node, derived_state=q["alleles"][s, want[s]], metadata=tag
            )
            nm += 1
            observed_mutations += int(measured)
        genotypes[node] = want
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    tables.provenances.add_row(
        record=json.dumps(
            dict(
                schema_version="1.0.0",
                software=dict(name="rice-arg-prototype", version="1"),
                parameters=dict(
                    operation=operation,
                    source_tree_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                    rate_units="synthetic batch order in uncalibrated tree time",
                    conditional_probabilities="resolved-frozen.npz",
                ),
            )
        )
    )
    tmp = w / f"{product}.partial.trees"
    final = w / f"{product}.trees"
    tables.tree_sequence().dump(tmp)
    result = tskit.load(tmp)
    assert result.num_samples == original.num_samples + len(new_ids)
    backbone = result.edges_child < original.num_nodes
    for col in ("edges_left", "edges_right", "edges_child", "edges_parent"):
        np.testing.assert_array_equal(
            getattr(result, col)[backbone], getattr(original, col)
        )
    np.testing.assert_array_equal(
        result.nodes_time[: original.num_nodes], original.nodes_time
    )
    audit_reference(original, result)
    decoded = decode(result, new_ids, q["alleles"])
    np.testing.assert_array_equal(decoded, desired)
    names = [
        i.metadata["array_id"] for i in result.individuals() if "array_id" in i.metadata
    ]
    doses = decoded.reshape(len(names), 2, original.num_sites).sum(axis=1)
    # Independently compare the final tree with the original array input in accession order.
    with np.load(w / "cohort.npz") as cohort:
        lookup = {s: j for j, s in enumerate(cohort["names"])}
        observed_dose = cohort["doses"][[lookup[s] for s in names]]
    called = observed_dose >= 0
    np.testing.assert_array_equal(doses[:, q["ids"]][called], observed_dose[called])
    paired = [names.index(s) for s in q["names"]]
    np.testing.assert_array_equal(doses[paired], np.load(w / check_calls))
    tmp.replace(final)
    with (w / f"{product}-samples.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["array_id", "individual_id", "node_0", "node_1"])
        for i in result.individuals():
            if "array_id" in i.metadata:
                writer.writerow([i.metadata["array_id"], i.id, *i.nodes])
    summary = dict(
        original_individuals=original.num_individuals,
        array_individuals=len(names),
        verified_array_genotypes=int(called.sum()),
        verified_paired_output_genotypes=len(paired) * original.num_sites,
        original_haplotypes=original.num_samples,
        array_haplotypes=len(new_ids),
        original_edges=original.num_edges,
        added_edges=result.num_edges - original.num_edges,
        new_mutations=nm,
        corrections_at_called_array_sites=observed_mutations,
        corrections_at_imputed_genotypes=nm - observed_mutations,
        verified_wgs_sites=original.num_sites,
        bytes=final.stat().st_size,
        sha256=hashlib.sha256(final.read_bytes()).hexdigest(),
    )
    (Path("results") / result_name).write_text(json.dumps(summary, indent=2) + "\n")
    print(summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paths-only", action="store_true")
    main(parser.parse_args().paths_only)
