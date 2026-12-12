"""Checks for the development tsinfer workflow."""

import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import check_rice
import panel
import scale_up


class TestPanel:
    @pytest.fixture
    def markers(self):
        return np.array([[0, 0], [0, 0], [1, 0], [1, 2], [1, 2], [2, 2]])

    def test_strata_and_replicates(self, markers):
        ids = ["A0", "A1", "A2", "B0", "B1", "B2"]
        result = panel.choose(ids, ["A0"], markers, count=2)
        assert result["paired_neighbours"] == {"A0": ["A1"]}
        assert result["masked"] == ["A2", "B2"]
        assert panel.choose(ids, ["A0"], markers, count=2) == result


class TestSiteMap:
    def test_duplicate_unknown_and_gap(self):
        positions = np.array([1, 2, 2, 3, 4, 5, 6, 7])
        alleles = np.array([["A", "C"]] * 8, dtype=object)
        alleles[5, 1] = "CT"
        aa = np.array(["A", "A", "A", ".", "C", "A", "T", "C"])
        rows = check_rice.eligible_rows(positions, alleles, aa, [[1, 4], [5, 8]])
        np.testing.assert_array_equal(rows, [0, 7])


class TestSampleMap:
    @pytest.fixture
    def tree(self):
        tables = tskit.TableCollection(10)
        schema = tskit.MetadataSchema.permissive_json()
        tables.nodes.metadata_schema = schema
        tables.individuals.metadata_schema = schema
        for name in ["B", "A"]:
            individual = tables.individuals.add_row(metadata={"sample_id": name})
            for phase in [1, 0]:
                tables.nodes.add_row(
                    flags=tskit.NODE_IS_SAMPLE,
                    individual=individual,
                    time=0,
                    metadata={
                        "sample_id": name,
                        "source": "rice",
                        "ploidy_index": phase,
                    },
                )
        return tables.tree_sequence()

    def test_reordered(self, tree, tmp_path):
        cols = check_rice.donor_columns(tree, ["A", "X", "B"], {"X"}, tmp_path / "ids")
        np.testing.assert_array_equal(cols, [5, 4, 1, 0])

    def test_excluded_target(self, tree, tmp_path):
        with pytest.raises(AssertionError):
            check_rice.donor_columns(tree, ["A", "X", "B"], {"B"}, tmp_path / "ids")


class TestScheduling:
    def test_timing(self, tmp_path):
        path = tmp_path / "stage.time"
        path.write_text("Elapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03.5\n")
        assert scale_up.seconds(path) == 3723.5

    def test_extrapolation(self):
        assert scale_up.estimate(10, 1000, 5) == 25000
        assert scale_up.estimate(10, 20, 5) == 100
