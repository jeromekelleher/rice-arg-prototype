"""Thread all 1,568 accessions and retain conditional haplotype probabilities per batch."""

import argparse
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tskit
import tsls
from impute import parameters
from thread import thread_batch, decode


def donor_phase(dose, ids, nsites, donor):
    """Fit a diploid donor pair on the observed chip. Only its heterozygote orientation is used."""
    h = np.full((2, nsites), -1, dtype="i1")
    hom = (dose == 0) | (dose == 2)
    h[:, ids[hom]] = dose[hom] // 2
    het = np.flatnonzero(dose == 1)
    if not len(het):
        return h
    # With real inbred lines, homozygotes first narrow the donor panel.
    # Break exact ties reproducibly using a fixed donor permutation assembled by the caller.
    score = np.count_nonzero(donor[hom] != (dose[hom, None] // 2), axis=0)
    ix = np.argsort(score, kind="stable")[:128]
    short = donor[het][:, ix].astype("i2")
    # A pair violates a heterozygote exactly where its two alleles agree.
    mismatch = (short.T @ short) + ((1 - short).T @ (1 - short))
    cost = score[ix, None] + score[None, ix] + mismatch
    i, j = np.unravel_index(np.argmin(cost), cost.shape)
    h[0, ids[het]] = short[:, i]
    h[1, ids[het]] = 1 - short[:, i]
    return h


def audit_reference(base, ts):
    assert np.array_equal(base.sites_position, ts.sites_position)
    alphabet = ("A", "C", "G", "T")
    for a, b in zip(
        base.variants(alleles=alphabet),
        ts.variants(samples=base.samples(), alleles=alphabet),
        strict=True,
    ):
        np.testing.assert_array_equal(a.genotypes, b.genotypes)


def main(batch_size, workers):
    w = Path("work")
    root = w / "full-cohort"
    root.mkdir(exist_ok=True)
    q = np.load(w / "queries.npz")
    c = np.load(w / "cohort.npz")
    names, obs = c["names"], c["doses"]
    ids, alleles = q["ids"], q["alleles"]
    rng = np.random.default_rng(2731)
    order = rng.permutation(len(obs))
    donor = q["donor_alt"]
    donor = donor[:, rng.permutation(donor.shape[1])]
    base = tskit.load(w / "panel.trees")
    ts = base
    rate, error = parameters()
    records = []
    for b, start in enumerate(range(0, len(order), batch_size)):
        group = order[start : start + batch_size]
        keys = names[group]
        checkpoint = root / f"batch-{b:03d}.trees"
        ledger = root / f"batch-{b:03d}.json"
        soft = root / f"batch-{b:03d}.npz"
        if checkpoint.exists() and ledger.exists() and soft.exists():
            with np.load(soft) as saved:
                np.testing.assert_array_equal(saved["names"], keys)
            rec = json.loads(ledger.read_text())
            assert (rec["batch_size"], rec["rate"], rec["error"]) == (
                batch_size,
                rate,
                error,
            )
            ts = tskit.load(checkpoint)
            records.append(rec)
            continue
        tick = time.monotonic()
        phase = np.array(
            [donor_phase(obs[i], ids, base.num_sites, donor) for i in group]
        )
        index = tsls.Index(ts, alleles=alleles)
        r = -np.expm1(-rate * np.diff(ts.sites_position, prepend=0))
        local = threading.local()

        def match(i):
            if not hasattr(local, "posterior"):
                local.posterior = tsls.AlleleProbabilities(index, model="tree_nodes")
                local.hard = tsls.Viterbi(index, model="tree_nodes")
            paths = []
            prob = []
            for j, h in enumerate(phase[i]):
                if j == 1 and np.array_equal(h, phase[i, 0]):
                    paths.append(paths[0])
                    prob.append(prob[0])
                else:
                    paths.append(local.hard.run(h, r, error))
                    p, _ = local.posterior.run(h, r, error)
                    assert (
                        np.isfinite(p).all()
                        and np.max(np.abs(p.sum(axis=1) - 1)) < 1e-6
                    )
                    prob.append(np.clip(p[:, 1], 0, 1).astype("f2"))
            return paths, prob

        with ThreadPoolExecutor(workers) as pool:
            paths, prob = zip(*pool.map(match, range(len(group))))
        ts, hard, stats = thread_batch(
            ts,
            base,
            range(len(group)),
            keys,
            phase,
            alleles,
            -float(b + 1),
            (rate, error),
            "viterbi",
            precomputed=paths,
        )
        hard = hard.reshape(len(group), 2, -1).sum(axis=1)
        gold = obs[group]
        called = gold >= 0
        np.testing.assert_array_equal(hard[:, ids][called], gold[called])
        rec = dict(
            batch=b,
            batch_size=batch_size,
            workers=workers,
            rate=rate,
            error=error,
            accessions=len(group),
            seconds=time.monotonic() - tick,
            **stats,
        )
        np.savez_compressed(
            soft,
            names=keys,
            alt_probability=np.asarray(prob),
            phase=phase[:, :, ids],
            ids=ids,
            position=q["pos"],
            hard_dose=hard,
        )
        ts.dump(str(checkpoint) + ".part")
        Path(str(checkpoint) + ".part").replace(checkpoint)
        ledger.write_text(json.dumps(rec, indent=2) + "\n")
        records.append(rec)
        print(json.dumps(rec), flush=True)
    assert ts.num_samples == base.num_samples + 2 * len(names)
    audit_reference(base, ts)
    ts.dump(w / "full-cohort.trees")
    # Record the actual threaded calls for the published pairs independently of query order.
    lookup = {
        i.metadata["array_id"]: i.nodes
        for i in ts.individuals()
        if "array_id" in i.metadata
    }
    gt = decode(ts, np.concatenate([lookup[s] for s in q["names"]]), alleles)
    np.save(
        w / "cohort-thread-hard.npy", gt.reshape(len(q["names"]), 2, -1).sum(axis=1)
    )
    pp = {}
    for path in sorted(root.glob("batch-*.npz")):
        with np.load(path) as a:
            pp.update(zip(a["names"], a["alt_probability"].astype("f4").sum(axis=1)))
    np.save(w / "full-cohort-posterior.npy", np.stack([pp[s] for s in q["names"]]))
    Path("results/full-cohort.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--batch-size", type=int, default=100)
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    main(args.batch_size, args.workers)
