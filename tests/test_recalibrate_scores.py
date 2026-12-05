import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

PATH = Path(__file__).resolve().parents[1] / "scripts/recalibrate_scores.py"
SPEC = importlib.util.spec_from_file_location("recalibrate_scores", PATH)
demo = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(demo)


def test_loader_ignores_labels_and_refuses_repeats(tmp_path):
    path = tmp_path / "scores.csv"
    pd.DataFrame({"participant_id": ["b", "a"], "logit_exp": [-1., 1.], "label": ["do not read", "do not read"]}).to_csv(path, index=False)
    frame = demo.read_scores(path, None)
    assert "label" not in frame and frame.participant_id.tolist() == ["a", "b"]
    pd.DataFrame({"participant_id": ["a", "a"], "logit_exp": [-1., 1.]}).to_csv(path, index=False)
    with pytest.raises(ValueError):
        demo.read_scores(path, None)


def test_independent_cli_accepts_one_future_participant(tmp_path, monkeypatch):
    reference, evaluation = tmp_path / "reference.csv", tmp_path / "evaluation.csv"
    output, metadata = tmp_path / "out.csv", tmp_path / "fit.json"
    pd.DataFrame({"participant_id": [f"r{i}" for i in range(16)], "logit_exp": [-5., -4., -3., -2.]*2+[2., 3., 4., 5.]*2}).to_csv(reference, index=False)
    pd.DataFrame({"participant_id": ["new"], "logit_exp": [3.]}).to_csv(evaluation, index=False)
    monkeypatch.setattr("sys.argv", ["demo", "--reference", str(reference), "--evaluation", str(evaluation), "--output", str(output), "--metadata", str(metadata)])
    demo.main()
    assert len(pd.read_csv(output)) == 1
    fit = json.loads(metadata.read_text())
    assert fit["original_threshold"] == 0 and fit["reference_n"] == 16
    assert fit["setting"] == "independent batch" and fit["warnings"]


def test_cli_refuses_to_overwrite_input(tmp_path, monkeypatch):
    path = tmp_path / "scores.csv"
    monkeypatch.setattr("sys.argv", ["demo", "--reference", str(path), "--output", str(path)])
    with pytest.raises(ValueError, match="overwrite"):
        demo.main()


ROOT = PATH.parents[1]
TWO_GROUPS = [-5., -4., -3., -2.]*2+[2., 3., 4., 5.]*2


def run(monkeypatch, *arguments):
    monkeypatch.setattr("sys.argv", ["demo", *map(str, arguments)])
    demo.main()


def test_worked_example(tmp_path, monkeypatch):
    """The example in the README: 16 random participants of GSE47908 as reference, the other 38 predicted."""
    output, metadata = tmp_path / "out.csv", tmp_path / "fit.json"
    run(monkeypatch, "--reference", ROOT / "results/stage3/participant_logits.csv", "--cohort", "GSE47908",
        "--reference-size", 16, "--seed", 2026, "--output", output, "--metadata", metadata)
    fit = json.loads(metadata.read_text())
    expected = {"threshold": -1.3135134726494686, "mean_control": -11.29539485200895, "mean_case": 4.224981530779722,
                "var_control": 18.416345203330884, "var_case": 4.497826464454264, "weight_case": 0.6166746631792421}
    for key, value in expected.items():
        assert fit[key] == pytest.approx(value, rel=1e-12)
    assert fit["status"] == "ok" and fit["method"] == "MIX" and fit["evaluation_n"] == 38
    assert len(pd.read_csv(output)) == 38


def test_bg14_method_and_column_names(tmp_path, monkeypatch):
    reference, output, metadata = tmp_path / "reference.csv", tmp_path / "out.csv", tmp_path / "fit.json"
    pd.DataFrame({"sample": [f"r{i}" for i in range(16)], "score": [z-1 for z in TWO_GROUPS]}).to_csv(reference, index=False)
    run(monkeypatch, "--reference", reference, "--method", "bg14", "--id-column", "sample", "--score-column", "score",
        "--output", output, "--metadata", metadata)
    fit, out = json.loads(metadata.read_text()), pd.read_csv(output)
    assert fit["method"] == "BG14" and fit["status"] == "ok" and fit["setting"] == "transductive"
    assert fit["threshold"] == pytest.approx(-1) and fit["applied_threshold"] == fit["threshold"]
    assert {"sample", "score"} <= set(out) and out.research_prediction.tolist() == [int(z > 0) for z in out.score + 1]


def test_bg14_keeps_threshold_zero_when_not_estimable(tmp_path, monkeypatch):
    reference, output, metadata = tmp_path / "reference.csv", tmp_path / "out.csv", tmp_path / "fit.json"
    pd.DataFrame({"participant_id": ["a", "b", "c"], "logit_exp": [1., 1., 1.]}).to_csv(reference, index=False)
    run(monkeypatch, "--reference", reference, "--method", "bg14", "--output", output, "--metadata", metadata)
    fit = json.loads(metadata.read_text())
    assert fit["status"] == "nonestimable" and fit["applied_threshold"] == 0 and fit["proposed_threshold"] is None
    assert pd.read_csv(output).proposed_threshold.isna().all()


def test_missing_score_column_is_named(tmp_path):
    path = tmp_path / "scores.csv"
    pd.DataFrame({"participant_id": ["a", "b"], "score": [-1., 1.]}).to_csv(path, index=False)
    with pytest.raises(ValueError, match="--score-column"):
        demo.read_scores(path, None)
