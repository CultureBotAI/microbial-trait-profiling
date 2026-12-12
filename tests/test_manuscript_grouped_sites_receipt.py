"""Check frozen cohort and panel table coverage before comparing manuscript replays (#2861)."""

import json
import runpy
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/adhoc/compare_manuscript_grouped_sites.py"
CORRECTED = ROOT / "methods/manuscript-grouped-sites/corrected"


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ("output_sha256", "panel table inventory"),
        ("extra_table", "panel table inventory"),
        ("input_sha256", "cohort input digests"),
        ("input_paired_comparisons", "cohort counts"),
        ("scenario", "revision"),
    ],
)
def test_refuses_incomplete_receipt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, change: str, reason: str
) -> None:
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    load_receipt = runpy.run_path(str(SCRIPT))["load_receipt"]
    folder = tmp_path / "corrected"
    shutil.copytree(CORRECTED, folder)
    validated = load_receipt(folder, "corrected")
    if change == "output_sha256":
        del validated[change]["figS3_leaves.tsv"]
    elif change == "extra_table":
        validated["output_sha256"]["extra.tsv"] = validated["output_sha256"]["figS3_cells.tsv"]
    elif change == "input_sha256":
        del validated[change]["paired_metadata.tsv"]
    elif change == "scenario":
        validated[change] = "main"
    else:
        validated[change] -= 1
    (folder / "receipt.json").write_text(json.dumps(validated))
    with pytest.raises(ValueError, match=reason):
        load_receipt(folder, "corrected")
