"""Regression tests for the sample-only map experiments."""

import json
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import map_trials
import panel_trials
import rematch


class TestSampleRematch:
    @pytest.fixture
    def source(self, tmp_path):
        saved = tmp_path / "saved"
        saved.mkdir()
        (saved / "group_10.trees").write_text("ancestor")
        (saved / "match-jobs.json").write_text("[]")
        (tmp_path / "run.toml").write_text(f"""
[[source]]
regions="3:19400001-36413819"
[match]
output="{tmp_path}/matched.trees"
workdir="{tmp_path}/checkpoints"
[match.sources.ancestors]
node_flags=0
[match.sources.rice]
""")
        return tmp_path

    @pytest.mark.parametrize("label", ["default", "uniform"])
    def test_isolated_final_group(self, source, label):
        out = source / label
        saved = source / "saved"
        rematch.configure(source, saved, 10, out, label, source)
        cfg = tomllib.loads((out / "run.toml").read_text())["match"]
        assert cfg["sources"]["ancestors"] == {"node_flags": 0}
        if label == "default":
            assert cfg["sources"]["rice"] == {}
        else:
            assert cfg["sources"]["rice"]["recombination_rate"] == pytest.approx(
                1.668 / 36413819
            )
        assert cfg["output"] == str(out / "matched.trees")
        checkpoint = out / "checkpoints/group_10.trees"
        assert checkpoint.samefile(saved / "group_10.trees")
        checkpoint.unlink()
        assert (saved / "group_10.trees").read_text() == "ancestor"

    def test_chr3_length(self, tmp_path):
        path = tmp_path / "chr3.map"
        events = np.arange(1, 36_413_819, 100000)
        map_trials.write_map(path, events, 10, 3)
        table = np.loadtxt(path, skiprows=1)
        assert np.all(table[:, 0] == 3)
        assert table[-1, 1] == 36413819
        assert table[-1, 3] == pytest.approx(1668)

    def test_rank_validated_panels(self, tmp_path):
        for i, label in enumerate(rematch.TREATMENTS):
            out = tmp_path / label
            (out / "scores").mkdir(parents=True)
            (out / "validation.json").write_text("{}")
            score = {"dosage_rmse": abs(i - 2), "tsls": "0.1.0a2"}
            (out / "scores/fixed.json").write_text(json.dumps(score))
        assert panel_trials.compare_maps(tmp_path) == "nam-1"
        (tmp_path / "uniform/validation.json").unlink()
        with pytest.raises(AssertionError):
            panel_trials.compare_maps(tmp_path)
