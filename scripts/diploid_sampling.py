"""Overnight single-target evaluation. See diploid/SAMPLING.md."""

import argparse
import concurrent.futures
import csv
import hashlib
import itertools
import resource
import time
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import an_data
import diploid_sampling_report
import numpy as np
import tskit
import tsls

RICE = ("pilot", "distal")
BATCH = 8


@dataclass(frozen=True)
class Query:
    panel: str
    tree: str
    markers: int
    target: int

    @property
    def rice(self):
        return self.panel in RICE

    @property
    def priority(self):
        return self.target == 3 if self.rice else self.panel.endswith("70")

    @property
    def key(self):
        return f"{self.panel}-{self.tree}-{self.markers}-{self.target}"


def queries():
    rice = [Query(p, "rice", 0, t) for t in (3, 2, 4, 7, 0, 1, 5, 6) for p in RICE]
    human = [
        Query(f"{d}-{i}", tree, n, t)
        for i, d, n, t, tree in itertools.product(
            (70, 71), ("pan", "split", "mix"), (100, 25), (0, 6), ("true", "inferred")
        )
    ]
    return rice[:2] + human[:2] + human[2:24] + rice[2:] + human[24:]


@dataclass
class Panel:
    index: tsls.Index
    phase: np.ndarray
    counts: np.ndarray
    typed: np.ndarray
    hazard: np.ndarray
    mismatch: float


@lru_cache(maxsize=2)
def rice_panel(name):
    a = an_data.load(name, 10000)
    return Panel(
        tsls.Index(a.ts, alleles=a.alleles), a.q, a.truth, a.typed, 3 * a.x, 0.04
    )


@lru_cache(maxsize=4)
def human_panel(name, tree, n):
    design, i = name.split("-")
    folder = Path("work/joint/panels") / design / i
    ts = tskit.load(folder / f"{tree}.trees")
    with np.load(folder / "queries.npz") as data:
        phase = data["truth"]
        typed = np.zeros(ts.num_sites, dtype=bool)
        typed[data["markers"][:n]] = True
    assert ts.num_samples == 128 and typed.sum() == n
    hazard = ts.sites_position * ((1 if n == 25 else 4) * 4e-4 / 128)
    return Panel(
        tsls.Index(ts, alleles=["0", "1"]),
        phase,
        phase[::2] + phase[1::2],
        typed,
        hazard,
        0.0005,
    )


def same(phase, lag):
    return phase[..., lag:] == phase[..., :-lag]


def normalise(logw):
    if np.isneginf(logw).all():
        return None
    w = np.exp(logw - np.max(logw))
    return w / w.sum()


def scores(y, phase, dosage, adjacent, distant=None):
    row = dict(hidden=len(y), sse=float(np.sum((dosage - y) ** 2)))
    for lag, p in ((1, adjacent), (4, distant)):
        if p is not None:
            truth = same(phase, lag)
            row[f"links{lag}"] = len(truth)
            row[f"brier_sum{lag}"] = float(np.sum((p - truth) ** 2))
    return row


def summarise(y, phase, logw, dosage, orientation):
    w = normalise(logw)
    if w is None:
        return dict(ess=0, failed=True)
    stats = scores(
        y, phase, w @ dosage, w @ same(orientation, 1), w @ same(orientation, 4)
    )
    return dict(ess=float(1 / (w @ w)), largest=float(w.max()), failed=False, **stats)


def methods(h):
    if h < 2:
        return ["exact"]
    return ["merges", "links"] + (["exact"] if h <= 4 else [])


def draw_batch(sampler, args, method, seed):
    if method == "exact":
        draws = sampler.run_many(*args, num_draws=BATCH, seed=seed)
    else:
        draws = [
            sampler.propose(*args, rank=4, method=method, seed=seed + i)
            for i in range(BATCH)
        ]
    g = args[0]
    dosage = np.zeros((BATCH, np.sum(g < 0)), dtype=np.int8)
    orientation = np.empty((BATCH, np.sum(g == 1)), dtype=np.int8)
    logw = np.zeros(BATCH)
    for i, draw in enumerate(draws):
        h, k = draw.haplotypes
        assert np.array_equal((h + k)[g >= 0], g[g >= 0])
        orientation[i] = h[g == 1]
        if method != "exact":
            logw[i] = draw.log_importance_weight
        if draw.paths is None:
            assert logw[i] == -np.inf
        else:
            a, b = draw.paths
            dosage[i] = (a.matched_haplotype + b.matched_haplotype)[g < 0]
    return dict(logw=logw, dosage=dosage, orientation=orientation)


def checkpoint(path, function, *args):
    if not path.exists():
        start = time.perf_counter()
        cpu = time.process_time()
        data = function(*args)
        data["cpu"] = time.process_time() - cpu
        data["wall"] = time.perf_counter() - start
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, **data)
        tmp.replace(path)
    with np.load(path) as file:
        return dict(file)


def smooth(index, args):
    p = tsls.Diploid(index, model="conserving").run(*args, rank=4)
    return dict(dosage=p.dosage[args[0] < 0], adjacent=p.same_phase)


def evaluate(folder, q, batch, repeat):
    p = rice_panel(q.panel) if q.rice else human_panel(q.panel, q.tree, q.markers)
    y = p.counts[q.target]
    pair = p.phase[2 * q.target : 2 * q.target + 2]
    assert np.array_equal(pair.sum(axis=0)[p.typed], y[p.typed])
    g = np.where(p.typed, y, -1).astype(np.int32)
    phase = pair[0, g == 1]
    truth = y[~p.typed]
    r = -np.expm1(-np.diff(p.hazard, prepend=p.hazard[0]))
    args = (g, r, np.where(p.typed, p.mismatch, 0.0))
    meta = dict(
        panel=q.panel,
        tree=q.tree,
        typed=int(p.typed.sum()),
        target=q.target,
        hets=len(phase),
        repeat=repeat,
    )
    if batch == 0 and repeat == 0:
        ref = checkpoint(folder / f"{q.key}.npz", smooth, p.index, args)
        yield dict(
            **meta,
            method="smooth",
            draws=0,
            cpu=float(ref["cpu"]),
            wall=float(ref["wall"]),
            **scores(truth, phase, ref["dosage"], ref["adjacent"]),
        )
    sampler = tsls.DiploidPathSampler(p.index, model="conserving")
    for method in methods(len(phase)):
        chunks = []
        for j in range(batch + 1):
            key = f"{q.key}-{method}-{repeat}-{j}"
            seed = int.from_bytes(hashlib.sha256(key.encode()).digest()[:7], "big")
            chunks.append(
                checkpoint(
                    folder / f"{key}.npz", draw_batch, sampler, args, method, seed
                )
            )
        arrays = {
            k: np.concatenate([c[k] for c in chunks])
            for k in ("logw", "dosage", "orientation")
        }
        timing = {k: float(sum(c[k] for c in chunks)) for k in ("wall", "cpu")}
        yield dict(
            **meta,
            method=method,
            draws=len(chunks) * BATCH,
            **timing,
            **summarise(truth, phase, **arrays),
        )


def run_query(folder, query, batch, repeat):
    rows = list(evaluate(folder, query, batch, repeat))
    return rows, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def save(rows, path):
    columns = list(dict.fromkeys(k for row in rows for k in row))
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def limit_memory():
    size = 2800 * 1024**2
    resource.setrlimit(resource.RLIMIT_AS, (size, size))


def stages():
    jobs = queries()
    yield jobs[:4], 0, 0
    yield jobs[4:], 0, 0
    for repeat in range(2):
        subset = sorted(jobs, key=lambda q: not q.priority)
        if repeat:
            subset = [q for q in subset if q.priority]
        for batch in range(1 - repeat, 4):
            yield subset, batch, repeat


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", type=Path, default=Path("work/sampling"))
    parser.add_argument("--hours", type=float, default=7)
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=4)
    args = parser.parse_args()
    start = time.monotonic()
    deadline = start + args.hours * 3600
    args.folder.mkdir(parents=True, exist_ok=True)
    results = []
    peak = 0
    with concurrent.futures.ProcessPoolExecutor(
        args.workers, initializer=limit_memory
    ) as pool:
        for group, batch, repeat in stages():
            pending = {}
            todo = iter(group)
            while True:
                while len(pending) < args.workers and time.monotonic() < deadline:
                    q = next(todo, None)
                    if q is None:
                        break
                    future = pool.submit(run_query, args.folder, q, batch, repeat)
                    pending[future] = q
                if not pending:
                    break
                future = next(concurrent.futures.as_completed(pending))
                q = pending.pop(future)
                rows, rss = future.result()
                peak = max(peak, rss)
                results.extend(rows)
                save(results, args.folder / "scores.csv")
                diploid_sampling_report.report(
                    args.folder / "scores.csv", args.folder / "summary.csv"
                )
                print(
                    f"{time.monotonic() - start:.1f}s {q.key} repeat={repeat} batch={batch} "
                    f"peak_worker_kib={peak}",
                    flush=True,
                )
            if time.monotonic() >= deadline:
                print("Sampling deadline reached")
                break


if __name__ == "__main__":
    main()
