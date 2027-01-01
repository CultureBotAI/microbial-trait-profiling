"""Regression checks for figure voting, corrected scopes and snapshot identity (#2878 to #2884)."""

import importlib
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_figure3_checks_coordinates_before_rounding(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend(str(ROOT / "scripts/adhoc"))
    verify = importlib.import_module(
        "issue1047_manuscript_analysis_results"
    ).figure_three_coordinates
    summary = pd.DataFrame(
        {
            "trait": ["a", "b", "c"],
            "sdz_up": [26, 10, 0],
            "sdz_down": [24, 40, 0],
            "sdz_active_studies": [50, 50, 0],
            "study_mean_delta_z": [0.24, -0.12, 0.0],
        },
    ).set_index("trait")
    art = summary.rename(columns={"sdz_active_studies": "sdz_active"}).reset_index()
    art["sdz_pct_up"] = [52.0, 20.0, float("nan")]
    n, corr = verify(summary, art)
    assert n == 2
    assert corr == pytest.approx(1.0)
    # Still rounds to the same figure correlation; the underlying incidence must match.
    art.loc[0, "sdz_pct_up"] = 50.0
    with pytest.raises(AssertionError):
        verify(summary, art)


def test_historical_docx_rejects_different_export(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.syspath_prepend(str(ROOT / "scripts/adhoc"))
    snapshot = importlib.import_module("manuscript_snapshot_2882")
    replacement = tmp_path / "mtp_full.docx"
    replacement.write_bytes(b"replacement export at the original pathname")
    with pytest.raises(ValueError, match="Historical DOCX SHA-256 mismatch"):
        snapshot.verify_historical_docx(replacement)
