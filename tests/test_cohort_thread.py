import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path("experiments").resolve()))
import cohort_thread as ct
from thread_reference import enumerate_graphs


@pytest.fixture
def panel():
    t = tskit.TableCollection(2)
    t.nodes.add_row(flags=1, time=0)
    t.nodes.add_row(flags=1, time=1)
    t.edges.add_row(0, 2, 1, 0)
    t.sites.add_row(0.5, "0")
    t.mutations.add_row(0, 0, "1", time=0.25)
    return t.tree_sequence()


@pytest.fixture
def changing(panel):
    t = panel.dump_tables()
    t.nodes.add_row(flags=1, time=0)
    t.edges.clear()
    t.edges.add_row(0, 1, 1, 0)
    t.edges.add_row(1, 2, 1, 2)
    t.sites.add_row(1.5, "0")
    t.mutations.add_row(1, 2, "1")
    return t.tree_sequence()


def run(ts, calls, n=32, **kwargs):
    return ct.sample(
        ts,
        calls,
        np.tile(["0", "1"], (ts.num_sites, 1)),
        0.2,
        kwargs.pop("mu", 0),
        particles=n,
        seed=182,
        **kwargs,
    )


class TestPosterior:
    def test_backward_information(self, panel):
        calls = [[-1], [2]]
        mass = enumerate_graphs(panel, [["0", "1"]], calls, 0.2, 0)
        counts = np.zeros(3)
        for (a, b), p in mass.items():
            counts[sum(h[0] for _, h in a)] += p
        np.testing.assert_allclose(counts, np.array([1, 8, 9]) / 64)
        for mode, expected in [("cohort", 13 / 9), ("online", 1), ("frozen", 1)]:
            e = run(panel, calls, n=384, mode=mode)
            k = [ts.genotype_matrix(samples=[2, 3]).sum() for ts in e.graphs]
            assert e.weights @ k == pytest.approx(expected, abs=0.09)
            if mode == "cohort":
                assert np.exp(e.log_evidence) == pytest.approx(18 / 64, abs=0.035)

    @pytest.mark.parametrize("proposal", ["exact", "links", "native", "merges"])
    def test_paths(self, changing, proposal):
        alleles = np.tile(["0", "1"], (2, 1))
        g = np.array([1, -1], dtype="i1")
        mass = enumerate_graphs(changing, alleles, [g], 0.2, 0.1)
        panel = ct.Snapshot(changing, 0, alleles, 0.2, 0.1, Counter())
        rng = np.random.default_rng(426)
        seen = Counter()
        for _ in range(3000):
            draw = panel.draw(g, rng, proposal)
            pair = []
            for phase, path in zip(draw.phase, draw.paths, strict=True):
                parents = tuple(
                    path.parent[(path.left <= s) & (path.right > s)][0]
                    for s in changing.sites_position
                )
                pair.append(
                    (
                        parents,
                        tuple(np.where(phase == -1, path.matched_haplotype, phase)),
                    )
                )
            seen[(tuple(pair),)] += np.exp(draw.log_weight) / 3000
        assert set(seen) <= set(mass)
        assert sum(seen.values()) == pytest.approx(sum(mass.values()), abs=1e-8)
        assert max(abs(seen[k] - p) for k, p in mass.items()) < 0.015

    def test_joint_enumeration(self, changing):
        calls = [[1, -1], [-1, 2]]
        mass = enumerate_graphs(changing, np.tile(["0", "1"], (2, 1)), calls, 0.2, 0.1)
        expected = np.zeros((3, 3, 2))
        for (a, b), p in mass.items():
            same = bool({x[0][0] for x in a} & {x[0][0] for x in b})
            expected[sum(x[1][1] for x in a), sum(x[1][0] for x in b), int(same)] += p
        e = run(changing, calls, mu=0.1, n=768)
        actual = np.zeros_like(expected)
        for ts, w in zip(e.graphs, e.weights, strict=True):
            gt = ts.genotype_matrix(samples=[3, 4, 5, 6])
            tree = ts.first()
            same = bool(
                {tree.parent(3), tree.parent(4)} & {tree.parent(5), tree.parent(6)}
            )
            actual[gt[1, :2].sum(), gt[0, 2:].sum(), int(same)] += w
        assert np.exp(e.log_evidence) == pytest.approx(expected.sum(), abs=0.01)
        np.testing.assert_allclose(actual, expected / expected.sum(), atol=0.045)

    def test_zero_probability(self, panel):
        t = panel.dump_tables()
        t.mutations.clear()
        with pytest.raises(ValueError, match="No surviving"):
            run(t.tree_sequence(), [[2]])

    def test_many_hets(self, panel):
        t = panel.dump_tables()
        for x in np.linspace(0.6, 1.9, 13):
            site = t.sites.add_row(x, "0")
            t.mutations.add_row(site, 0, "1")
        ts = t.tree_sequence()
        e = run(ts, [[1] * 14], n=8, proposal="links", mu=0.04)
        assert np.isclose(e.weights.sum(), 1)
        for graph in e.graphs:
            assert np.all(graph.genotype_matrix(samples=[2, 3]).sum(axis=1) == 1)

    def test_gibbs(self, changing):
        panel = ct.Snapshot(
            changing, 0, np.tile(["0", "1"], (2, 1)), 0.2, 0.1, Counter()
        )
        g = np.array([1, 1], dtype="i1")
        draws = list(panel.gibbs(g, np.random.default_rng(42), 100))
        assert all(len(d.paths) == 2 for d in draws)
        assert all(np.array_equal(d.phase.sum(axis=0), g) for d in draws)
        assert len({d.phase[0, 0] for d in draws}) == 2


class TestReplay:
    def test_resampling(self, panel, tmp_path):
        calls = [[-1], [2], [1]]
        e = run(panel, calls, mu=0.05, threshold=1)
        assert e.history[-1]["resampled"]
        assert e.history[-1]["roots"] < len(e.graphs)
        e.save(tmp_path)
        for j, graph in enumerate(e.graphs):
            recovered = ct.replay(tmp_path, j)
            graph.tables.assert_equals(recovered.tables)
            np.testing.assert_array_equal(
                graph.genotype_matrix(samples=[0, 1]), panel.genotype_matrix()
            )
            assert np.all(
                graph.nodes_time[graph.edges_parent]
                > graph.nodes_time[graph.edges_child]
            )

    def test_frozen(self, changing):
        calls = [[0, 1], [1, -1], [2, 2]]
        a = run(changing, calls, mu=0.04, mode="frozen")
        b = run(changing, calls, mu=0.04, batch_size=3)
        assert a.history == b.history
        for x, y in zip(a.graphs, b.graphs, strict=True):
            x.tables.assert_equals(y.tables)

    def test_batch_order(self, changing, tmp_path):
        calls = [[-1, 0], [1, 1], [2, -1]]
        e = run(changing, calls, n=4, mu=0.1, order=[2, 0, 1], batch_size=2)
        e.save(tmp_path)
        for j, graph in enumerate(e.graphs):
            recovered = ct.replay(tmp_path, j)
            graph.tables.assert_equals(recovered.tables)
            labels = [ind.metadata["array_id"] for ind in graph.individuals()]
            assert labels == ["2", "0", "1"]


class TestPhaseProposal:
    def test_importance_correction(self, changing):
        panel = ct.Snapshot(
            changing, 0, np.tile(["0", "1"], (2, 1)), 0.2, 0.1, Counter()
        )
        g = np.ones(2, dtype="i1")
        rng = np.random.default_rng(954)
        exact = panel.prepare(g, "exact")
        # Deliberately bias the link proposal away from the true probabilities.
        panel.cache["links", g.tobytes()] = np.array([0.85])
        draws = [panel.draw(g, rng, "links") for _ in range(4096)]
        same = np.array([d.phase[0, 0] == d.phase[0, 1] for d in draws])
        w = np.exp([d.log_weight for d in draws])
        assert w.mean() == pytest.approx(np.exp(exact.log_evidence), rel=0.08)
        assert w @ same / w.sum() == pytest.approx(exact.probabilities[0], abs=0.04)


class TestNative:
    @pytest.mark.parametrize("proposal", ["native", "merges"])
    def test_native_replay(self, changing, tmp_path, proposal):
        calls = [[1, -1], [2, 1], [-1, 0]]
        e = run(changing, calls, n=8, mu=0.04, proposal=proposal)
        e.save(tmp_path)
        assert np.isclose(e.weights.sum(), 1)
        for i, graph in enumerate(e.graphs):
            graph.tables.assert_equals(ct.replay(tmp_path, i).tables)
            gt = (
                graph.genotype_matrix(samples=np.arange(3, 9))
                .T.reshape(3, 2, 2)
                .sum(axis=1)
            )
            mask = np.asarray(calls) >= 0
            np.testing.assert_array_equal(gt[mask], np.asarray(calls)[mask])

    def test_scoring(self, changing):
        snapshot = ct.Snapshot(
            changing, 0, np.tile(["0", "1"], (2, 1)), 0.2, 0.04, Counter()
        )
        for g in [[-1, 2], [1, 1], [0, 2]]:
            calls = np.array(g, dtype="i1")
            dist = snapshot.prepare(calls, "exact")
            mu = np.where(calls < 0, 0, 0.04)
            mass = [
                sum(
                    snapshot.sampler.run(h, 0.2, mu, seed=1).log_likelihood
                    for h in pair
                )
                for pair in dist.phases
            ]
            expected = np.logaddexp.reduce(mass)
            np.testing.assert_allclose(np.exp(mass - expected), dist.probabilities)
            native = snapshot.draw(calls, np.random.default_rng(42), "native")
            assert native.log_weight == pytest.approx(dist.log_evidence)
