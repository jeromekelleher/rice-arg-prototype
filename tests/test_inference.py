"""Small regressions for uncertainty and time constraints used in the benchmark."""

import sys
import unittest
from pathlib import Path

import numpy as np
import tskit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from model import phase_pairs
from retrospective import messages, project
from thread import eligible_view


class InferenceTests(unittest.TestCase):
    def test_phase_assignments_preserve_diploid_observations(self):
        obs = np.array([2, 1, -1, 1, 0, 1])
        ids = np.array([1, 3, 4, 7, 8, 9])
        pairs = list(phase_pairs(obs, ids, 10))
        self.assertEqual(len(pairs), 4)
        for a, b in pairs:
            self.assertEqual(a[ids[1]], 0)
            np.testing.assert_array_equal((a + b)[ids[obs >= 0]], obs[obs >= 0])
            self.assertTrue(np.all(a[[0, 2, 4, 5, 6]] == -1))

    def test_later_votes_use_distinct_stocks(self):
        group = np.zeros((4, 2, 1), dtype=int)
        phase = np.array([[[-1], [-1]], [[1], [1]], [[1], [1]], [[1], [1]]])
        obs = np.array([[-1], [2], [2], [2]])
        birth = np.array([0, 1, 1, 2])
        distinct = np.array(["A", "B", "B", "C"])
        out = messages(group, birth, obs, phase, distinct)
        np.testing.assert_array_equal(out[0], [[1], [1]])
        for invalid in (["A", "A", "B", "B"], ["A", "B", "B", "B"]):
            np.testing.assert_array_equal(
                messages(group, birth, obs, phase, np.array(invalid)), phase
            )
        np.testing.assert_array_equal(
            messages(group, -birth, obs, phase, distinct), phase
        )
        obs[3] = 0
        np.testing.assert_array_equal(
            messages(group, birth, obs, phase, distinct), phase
        )

    def test_parent_correction_can_require_a_reversion_in_an_appended_child(self):
        t = tskit.TableCollection(3)
        t.nodes.add_row(flags=1, time=0)
        t.nodes.add_row(flags=1, time=0)
        root = t.nodes.add_row(time=1)
        for u in (0, 1):
            t.edges.add_row(0, 3, root, u)
        for p in (1, 2):
            t.sites.add_row(p, "A")
        t.sort()
        base = t.tree_sequence()
        a = [t.nodes.add_row(flags=1, time=-1) for _ in range(2)]
        b = [t.nodes.add_row(flags=1, time=-2) for _ in range(2)]
        for parent, child in zip([0, 1, *a], [*a, *b]):
            t.edges.add_row(0, 3, parent, child)
        t.sort()
        threaded = t.tree_sequence()
        probs = np.zeros((2, 2, 2))
        probs[0, :, 0] = 1
        phase = np.full((2, 2, 1), -1)
        result, genotypes, stats = project(
            base,
            threaded,
            np.array([a, b]),
            phase,
            np.array([1]),
            probs,
            np.array([["A", "G"], ["A", "G"]]),
            0,
        )
        np.testing.assert_array_equal(genotypes, [[2, 0], [0, 0]])
        self.assertEqual(stats["off_array_mutations"], 4)
        np.testing.assert_array_equal(
            result.genotype_matrix(samples=[0, 1]), base.genotype_matrix()
        )

    def test_temporal_eligibility_obeys_strict_boundary(self):
        t = tskit.TableCollection(2)
        tip = t.nodes.add_row(flags=1, time=0)
        older = t.nodes.add_row(flags=1, time=1)
        root = t.nodes.add_row(time=2)
        t.edges.add_row(0, 2, root, older)
        t.edges.add_row(0, 2, older, tip)
        t.sites.add_row(1, "A")
        t.sort()
        ts = t.tree_sequence()
        view, mapping = eligible_view(ts, 0)
        self.assertEqual(set(mapping), {older, root})
        np.testing.assert_array_equal(view.nodes_time, ts.nodes_time[mapping])
        with self.assertRaises(ValueError):
            eligible_view(ts, 2)


if __name__ == "__main__":
    unittest.main()
