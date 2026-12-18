"""Weighted draws of complete ordered copying graphs for unphased samples."""

import json
import time
from collections import Counter
from dataclasses import dataclass

import numpy as np
import tskit
import tsls
from model import phase_pairs
from scipy.special import logsumexp
from thread import edit_time, thread_batch


@dataclass
class Draw:
    snapshot: int
    phase: np.ndarray
    paths: list[tsls.Path]
    log_weight: float | None


@dataclass
class PhaseDistribution:
    phases: list
    probabilities: np.ndarray
    log_evidence: float


class Snapshot:
    """One immutable panel, shared by all proposals from this history."""

    def __init__(self, ts, key, alleles, rho, mu, profile):
        start = time.perf_counter()
        self.key = key
        self.rho = rho
        self.mu = mu
        self.profile = profile
        index = tsls.Index(ts, alleles=alleles)
        self.sampler = tsls.PathSampler(index, model="conserving")
        self.score = tsls.LogLikelihood(index, model="conserving")
        self.paired = tsls.DiploidPathSampler(index, model="conserving")
        self.diploid = tsls.Diploid(index, model="conserving")
        self.cache = {}
        profile["index"] += time.perf_counter() - start

    def path(self, h, rng):
        seed = int(rng.integers(2**62))
        return self.sampler.run(h, self.rho, np.where(h < 0, 0.0, self.mu), seed=seed)

    def prepare(self, g, proposal):
        # tsls charges the match factor even for missing observations.
        mu = np.where(g < 0, 0.0, self.mu)
        if proposal == "links":
            result = self.diploid.run(g, self.rho, mu, rank=4)
            return 0.99 * result.same_phase + 0.005
        phases = []
        log_mass = []
        for pair in phase_pairs(g, np.arange(len(g)), len(g)):
            try:
                # Log-space scores preserve exact zeros.
                ll = sum(self.score.run(h, self.rho, mu) for h in pair)
            except tsls.MatchImpossible:
                continue
            phases.append(pair)
            log_mass.append(ll)
        if not phases:
            raise tsls.MatchImpossible("No compatible phase")
        z = logsumexp(log_mass)
        if np.any(g == 1):
            multiplicity = np.log(2)
        else:
            multiplicity = 0
        return PhaseDistribution(phases, np.exp(log_mass - z), z + multiplicity)

    def draw(self, g, rng, proposal="exact"):
        if proposal in ("native", "merges"):
            start = time.perf_counter()
            mu = np.where(g < 0, 0.0, self.mu)
            seed = int(rng.integers(2**62))
            if proposal == "native":
                result = self.paired.run(g, self.rho, mu, seed=seed)
                weight = result.log_likelihood
            else:
                result = self.paired.propose(g, self.rho, mu, seed=seed)
                if result.paths is None:
                    raise tsls.MatchImpossible("Zero-weight phase proposal")
                weight = result.log_importance_weight
            self.profile["paired"] += time.perf_counter() - start
            return Draw(self.key, result.haplotypes, list(result.paths), weight)
        key = (proposal, g.tobytes())
        if key not in self.cache:
            start = time.perf_counter()
            self.cache[key] = self.prepare(g, proposal)
            self.profile["likelihood"] += time.perf_counter() - start
        params = self.cache[key]
        start = time.perf_counter()
        het = g == 1
        if proposal == "exact":
            weight = params.log_evidence
            index = rng.choice(len(params.phases), p=params.probabilities)
            phase = np.array(params.phases[index])
            if rng.integers(2):
                phase = phase[::-1]
        else:
            phase = np.stack([g // 2, g // 2])
            weight = 0.0
            if het.any():
                same = rng.random(len(params)) < params
                first = rng.integers(2)
                phase[0, het] = np.cumsum(np.r_[first, ~same]) % 2
                phase[1, het] = 1 - phase[0, het]
                weight = np.log(2) - np.log(np.where(same, params, 1 - params)).sum()
        paths = []
        for h in phase:
            result = self.path(h, rng)
            paths.append(result.path)
            if proposal == "links":
                weight += result.log_likelihood
        self.profile["traceback"] += time.perf_counter() - start
        return Draw(self.key, phase, paths, float(weight))

    def gibbs(self, g, rng, iterations):
        """Yield paired paths and resampled phase, without an evidence estimate."""
        het = g == 1
        phase = np.stack([g // 2, g // 2])
        phase[0, het] = rng.integers(2, size=het.sum())
        phase[1, het] = 1 - phase[0, het]
        for _ in range(iterations):
            paths = [self.path(h, rng).path for h in phase]
            p, q = [
                np.where(path.matched_haplotype == 1, 1 - self.mu, self.mu)[het]
                for path in paths
            ]
            w = p * (1 - q)
            phase[0, het] = rng.random(len(w)) < w / (w + (1 - p) * q)
            phase[1, het] = 1 - phase[0, het]
            yield Draw(self.key, phase.copy(), paths, None)


def record(draw):
    copies = []
    for h, path in zip(draw.phase, draw.paths, strict=True):
        edits = np.flatnonzero((h >= 0) & (h != path.matched_haplotype))
        copies.append(
            {
                "segments": np.column_stack(
                    [path.left, path.right, path.parent]
                ).tolist(),
                "observed": h[h >= 0].tolist(),
                "edits": edits.tolist(),
            }
        )
    return {"snapshot": draw.snapshot, "log_weight": draw.log_weight, "copies": copies}


@dataclass
class Ensemble:
    base: tskit.TreeSequence
    graphs: list[tskit.TreeSequence | None]
    weights: np.ndarray
    history: list
    profile: Counter
    log_evidence: float | None
    settings: dict

    def save(self, folder):
        folder.mkdir(parents=True, exist_ok=True)
        self.base.dump(folder / "base.trees")
        data = {
            "settings": self.settings,
            "history": self.history,
            "weights": self.weights.tolist(),
            "log_evidence": self.log_evidence,
            "profile": self.profile,
        }
        (folder / "draws.json").write_text(json.dumps(data, allow_nan=False))


def replay(folder, particle):
    """Follow resampling ancestry back from one final particle and replay its deltas."""
    data = json.loads((folder / "draws.json").read_text())
    settings = data["settings"]
    batches = []
    for step in reversed(data["history"]):
        if step["particles"][particle] is None:
            raise ValueError("Particle has no compatible path")
        batches.append(step["particles"][particle])
        particle = step["parents"][particle]
    base = tskit.load(folder / "base.trees")
    tables = base.dump_tables()
    for b, batch in enumerate(reversed(batches)):
        child_time = settings["time"] - b
        start = b * settings["batch_size"]
        for i in settings["order"][start : start + len(batch)]:
            draw = batch[str(i)]
            label = settings["names"][int(i)]
            ind = tables.individuals.add_row(
                metadata={"array_id": label, "thread_time": child_time}
            )
            sites = np.flatnonzero(np.array(settings["calls"][int(i)]) >= 0)
            for copy in draw["copies"]:
                u = tables.nodes.add_row(flags=1, time=child_time, individual=ind)
                for left, right, parent in copy["segments"]:
                    tables.edges.add_row(left, right, int(parent), u)
                obs = dict(zip(sites, copy["observed"], strict=True))
                for site in copy["edits"]:
                    tables.mutations.add_row(
                        site,
                        u,
                        settings["alleles"][site][obs[site]],
                        time=edit_time(base, site, child_time),
                    )
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    return tables.tree_sequence()


def systematic(weights, rng):
    points = (np.arange(len(weights)) + rng.random()) / len(weights)
    cdf = np.cumsum(weights)
    cdf[-1] = 1
    return np.searchsorted(cdf, points, side="right")


def sample(
    base,
    calls,
    alleles,
    rho,
    mu,
    *,
    particles,
    seed,
    batch_size=1,
    order=None,
    mode="cohort",
    proposal="exact",
    threshold=0.5,
    names=None,
):
    """Sample an ordered graph. Weights refer to whole graphs, including both homologs."""
    calls = np.asarray(calls)
    n, m = calls.shape
    alleles = np.asarray(alleles)
    if n == 0 or particles < 1 or batch_size < 1 or not 0 <= threshold <= 1:
        raise ValueError("Invalid cohort size, particle count, batch size or threshold")
    if mode not in ("frozen", "online", "cohort") or proposal not in (
        "links",
        "exact",
        "merges",
        "native",
    ):
        raise ValueError("Unknown sampling method")
    if mode == "online" and proposal not in ("exact", "native"):
        raise ValueError("Online draws require the exact conditional proposal")
    if m != base.num_sites or not np.isin(calls, [-1, 0, 1, 2]).all():
        raise ValueError("Expected one biallelic count per site")
    calls = calls.astype("i1")
    if mode == "frozen":
        batch_size = n
    if order is None:
        order = np.arange(n)
    order = np.asarray(order)
    if not np.array_equal(np.sort(order), np.arange(n)):
        raise ValueError("Order must be a permutation")
    if names is None:
        names = list(map(str, range(n)))
    names = list(map(str, names))
    if len(set(names)) != n or len(names) != n:
        raise ValueError("Expected distinct accession IDs")
    if base.tables.individuals.metadata_schema.schema is None:
        tables = base.dump_tables()
        if tables.individuals.metadata.nbytes:
            raise ValueError("Supply a JSON schema for existing individual metadata")
        tables.individuals.metadata_schema = tskit.MetadataSchema.permissive_json()
        base = tables.tree_sequence()
    first_time = float(base.nodes_time.min() - 1)
    settings = {
        "calls": calls.tolist(),
        "alleles": alleles.tolist(),
        "rho": np.asarray(rho).tolist(),
        "mu": np.asarray(mu).tolist(),
        "order": order.tolist(),
        "names": names,
        "seed": seed,
        "batch_size": batch_size,
        "mode": mode,
        "proposal": proposal,
        "threshold": threshold,
        "time": first_time,
        "tsls": tsls.__version__,
    }
    history = []
    profile = Counter()
    graphs = [base] * particles
    ids = np.zeros(particles, dtype=int)
    roots = np.arange(particles)
    logw = np.full(particles, -np.log(particles))
    evidence = 0.0
    resample = False
    for b, start in enumerate(range(0, n, batch_size)):
        group = order[start : start + batch_size].tolist()
        parents = np.arange(particles)
        if resample:
            parents = systematic(np.exp(logw), np.random.default_rng([seed, b, 0]))
            logw.fill(-np.log(particles))
        roots = roots[parents]
        updated = []
        snapshots = {}
        remaining = Counter(parents)
        records = []
        for j, parent in enumerate(parents):
            graph = graphs[parent]
            key = int(ids[parent])
            if graph is None:
                updated.append(None)
                records.append(None)
                continue
            if key not in snapshots:
                snapshots[key] = Snapshot(graph, key, alleles, rho, mu, profile)
            rng = np.random.default_rng([seed, b, j + 1])
            try:
                draws = {i: snapshots[key].draw(calls[i], rng, proposal) for i in group}
            except tsls.MatchImpossible:
                logw[j] = -np.inf
                updated.append(None)
                records.append(None)
                continue
            remaining[parent] -= 1
            if remaining[parent] == 0:
                del snapshots[key]
            if mode != "online":
                logw[j] += sum(draw.log_weight for draw in draws.values())
            phase = {i: d.phase for i, d in draws.items()}
            paths = {i: d.paths for i, d in draws.items()}
            tick = time.perf_counter()
            ts, _, stats = thread_batch(
                graph,
                base,
                group,
                names,
                phase,
                alleles,
                first_time - b,
                None,
                "viterbi",
                precomputed=paths,
            )
            profile["append"] += time.perf_counter() - tick
            assert stats["untyped_corrections"] == 0
            updated.append(ts)
            records.append({str(i): record(d) for i, d in draws.items()})
        graphs = updated
        ids = np.arange(particles) + 1 + b * particles
        norm = logsumexp(logw)
        if not np.isfinite(norm):
            raise ValueError(f"No surviving particles in batch {b}")
        logw -= norm
        evidence += norm
        w = np.exp(logw)
        ess = float(1 / (w @ w))
        history.append(
            {
                "parents": parents.tolist(),
                "particles": records,
                "weights": w.tolist(),
                "ess": ess,
                "largest": float(w.max()),
                "roots": len(set(roots[w > 0])),
                "resampled": resample,
            }
        )
        resample = ess < threshold * particles
    return Ensemble(
        base,
        graphs,
        w,
        history,
        profile,
        float(evidence) if mode != "online" else None,
        settings,
    )
