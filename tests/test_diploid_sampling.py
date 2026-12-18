"""Small deterministic checks for the overnight evaluation."""

import csv
import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import diploid_sampling as bench
import diploid_sampling_report as report


class TestWeights:
    def test_zero(self):
        assert bench.normalise(np.array([-np.inf, -np.inf])) is None

    def test_joint(self):
        stats = bench.summarise(
            np.array([1, 2]),
            np.array([0, 0, 0, 0, 1]),
            np.array([-1000, -1000 + np.log(3), -np.inf]),
            np.array([[0, 2], [1, 2], [2, 0]]),
            np.array([[1, 1, 1, 1, 0], [1, 1, 1, 1, 1], [1, 0, 1, 0, 0]]),
        )
        assert stats["ess"] == pytest.approx(1.6)
        assert stats["largest"] == pytest.approx(0.75)
        assert stats["sse"] == pytest.approx(0.25**2)
        assert stats["links1"] == 4
        assert stats["links4"] == 1
        assert stats["brier_sum1"] == pytest.approx(0.75**2)
        assert stats["brier_sum4"] == pytest.approx(0.75**2)

    @pytest.mark.parametrize("h", [0, 1])
    def test_no_links(self, h):
        phase = np.zeros(h)
        stats = bench.summarise(
            np.zeros(2), phase, np.zeros(8), np.zeros((8, 2)), np.zeros((8, h))
        )
        assert stats["links1"] == stats["links4"] == 0
        assert stats["ess"] == 8


class TestRun:
    def test_design(self):
        jobs = bench.queries()
        assert len(set(q.key for q in jobs)) == 64
        assert sum(q.rice for q in jobs) == 16
        assert sum(q.priority for q in jobs) == 26
        assert bench.methods(1) == ["exact"]
        assert bench.methods(4) == ["merges", "links", "exact"]
        assert bench.methods(5) == ["merges", "links"]

    @pytest.fixture
    def panel(self):
        tables = tskit.TableCollection(6)
        tables.nodes.add_row(flags=1, time=0)
        tables.nodes.add_row(flags=1, time=1)
        tables.edges.add_row(0, 6, 1, 0)
        for j in range(6):
            tables.sites.add_row(j, "0")
            tables.mutations.add_row(j, 0, "1")
        index = bench.tsls.Index(tables.tree_sequence(), alleles=["0", "1"])
        return bench.Panel(
            index,
            np.array([[0] * 6, [1] * 6]),
            np.ones((1, 6), dtype=int),
            np.arange(6) < 3,
            np.arange(6) * 0.1,
            0.01,
        )

    def test_resume(self, panel, tmp_path, monkeypatch):
        monkeypatch.setattr(bench, "rice_panel", lambda name: panel)
        q = bench.Query("pilot", "rice", 0, 0)
        first = list(bench.evaluate(tmp_path, q, 0, 0))
        assert [x["method"] for x in first] == ["smooth", "merges", "links", "exact"]
        second = list(bench.evaluate(tmp_path, q, 1, 0))
        assert all(x["draws"] == 16 for x in second)
        assert second[-1]["ess"] == 16
        monkeypatch.setattr(bench, "draw_batch", None)
        assert list(bench.evaluate(tmp_path, q, 0, 0)) == first


class TestReport:
    def test_pooled(self, tmp_path):
        rows = []
        for i in range(2):
            rows.append(
                dict(
                    tree="true",
                    typed=25,
                    target=i,
                    hets=5,
                    method="links",
                    repeat=0,
                    draws=32,
                    hidden=10,
                    sse=i * 5,
                    links1=4,
                    brier_sum1=i,
                    links4=1,
                    brier_sum4=0.25,
                    failed=False,
                    cpu=1,
                    ess=20 - i * 14,
                    largest=0.1,
                )
            )
        source = tmp_path / "scores.csv"
        out = tmp_path / "summary.csv"
        bench.save(rows, source)
        report.report(source, out)
        with out.open() as f:
            groups = {r["group"]: r for r in csv.DictReader(f)}
        a = groups["true-H5-12"]
        assert float(a["rmse"]) == 0.5
        assert float(a["brier1"]) == 0.125
        assert float(a["ess_per_cpu"]) == 13
        assert int(a["flagged"]) == 1
