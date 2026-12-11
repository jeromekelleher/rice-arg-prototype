"""Use later chip observations as bounded, soft likelihoods on the frozen WGS panel."""

import json
import re
from pathlib import Path

import numpy as np
import tskit
from impute import parameters
from model import Model
from retrospective import attachment_groups


def log_evidence(labels, measured, names, batch, targets):
    stocks = np.array([re.sub(r"_rep[0-9]+$", "", s) for s in names])
    evidence = np.zeros((len(targets), 2, measured.shape[1]))
    for t, i in enumerate(targets):
        later = (batch > batch[i]) & (stocks != stocks[i])
        for j in range(measured.shape[1]):
            for h in range(2):
                same_root = (labels[:, :, j] == labels[i, h, j]).any(axis=1)
                peer = np.flatnonzero(
                    later & same_root & np.isin(measured[:, j], [0, 2])
                )
                if len(peer) < 2:
                    continue
                # One vote per named stock; conflicting replicate measurements abstain.
                uniq, ix = np.unique(stocks[peer], return_index=True)
                votes = measured[peer[ix], j].copy()
                for k, stock in enumerate(uniq):
                    if np.any(measured[peer[stocks[peer] == stock], j] != votes[k]):
                        votes[k] = -1
                ref = np.sum(votes == 0)
                alt = np.sum(votes == 2)
                if ref + alt >= 2:
                    evidence[t, h, j] = np.clip(np.log((1 + alt) / (1 + ref)), -3, 3)
    return evidence


def main():
    w = Path("work")
    q = dict(np.load(w / "queries.npz"))
    c = dict(np.load(w / "cohort.npz"))
    ts = tskit.load(w / "full-cohort.trees")
    base = tskit.load(w / "panel.trees")
    raw = []
    names = []
    batch = []
    for b, file in enumerate(sorted((w / "full-cohort").glob("batch-*.npz"))):
        with np.load(file) as state:
            raw.extend(state["phase"])
            names.extend(state["names"])
            batch.extend([b] * len(state["names"]))
    raw = np.array(raw)
    batch = np.array(batch)
    source = list(c["names"])
    measured = c["doses"][[source.index(s) for s in names]]
    targets = [names.index(s) for s in q["names"]]
    id_to_nodes = {
        i.metadata["array_id"]: i.nodes
        for i in ts.individuals()
        if "array_id" in i.metadata
    }
    groups = attachment_groups(
        ts,
        np.array([id_to_nodes[s] for s in names]),
        q["pos"][q["ids"]],
        base.num_nodes,
    )
    engine = Model(base, q["alleles"], *parameters())
    log_odds = np.log((1 - engine.error) / engine.error)
    records = []
    for name in ("shared", "permuted"):
        labels = groups.copy()
        if name == "permuted":
            # Shuffle membership only among non-benchmark samples; retain focal labels.
            others = np.setdiff1d(np.arange(len(names)), targets)
            labels[others] = groups[np.random.default_rng(544).permutation(others)]
        evidence = log_evidence(labels, measured, names, batch, targets)
        for weight in [0, 0.5, 1.0] if name == "shared" else [0.5]:
            gp = []
            count = 0
            for t, i in enumerate(targets):
                p = []
                for h, obs in enumerate(raw[i]):
                    own = np.where(obs < 0, 0, 2 * obs - 1) * log_odds
                    total = own + weight * evidence[t, h]
                    selected = np.abs(total) > 1e-12
                    query = np.full(base.num_sites, -1, dtype="i1")
                    query[q["ids"][selected]] = (total[selected] > 0).astype("i1")
                    mu = np.full(base.num_sites, engine.error)
                    mu[q["ids"][selected]] = 1 / (1 + np.exp(np.abs(total[selected])))
                    prob, _ = engine.posterior.run(query, engine.r, mu)
                    p.append(np.clip(prob[:, 1], 0, 1))
                    count += int(
                        np.sum(
                            (obs >= 0) & (np.sign(own) * np.sign(evidence[t, h]) < 0)
                        )
                    )
                a, b = p
                gp.append(
                    np.stack(
                        [(1 - a) * (1 - b), a * (1 - b) + (1 - a) * b, a * b], axis=-1
                    )
                )
            tag = f"soft-{name}-{weight}"
            np.savez_compressed(w / f"{tag}.npz", gp=np.array(gp, dtype="f4"))
            records.append(
                dict(
                    method=tag,
                    nonzero_peer_log_odds=int((evidence != 0).sum()),
                    conflict_with_observed=count,
                )
            )
    Path("results/soft-evidence.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
