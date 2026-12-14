"""Check the manuscript digest even when the producer and its receipt agree (#2871)."""

import json
import runpy
from pathlib import Path

import pytest

from mtp.paths import REPO_ROOT, file_sha256


def test_refuses_rehashed_effects_table(tmp_path: Path) -> None:
    extractor = runpy.run_path(str(REPO_ROOT / "scripts/adhoc/issue2850_fecal_withdrawals.py"))
    effects = tmp_path / "lineage_fraction_effects.tsv"
    effects.write_text("scope\tq_bh_six\npooled\t0.25\n")
    provenance = tmp_path / "extension_provenance.json"
    provenance.write_text(
        json.dumps(
            {
                "core_manifest_sha256": extractor["CORE"],
                "protocol_sha256": extractor["PROTOCOL"],
                "completed": True,
                "reconciliation_mismatches": 0,
                "outputs": {effects.name: file_sha256(effects)},
            }
        )
    )
    (tmp_path / "core_consumption.json").write_text(
        json.dumps(
            {
                "run_manifest_sha256": extractor["CORE"],
                "outputs": [
                    {"path": path.name, "sha256": file_sha256(path)}
                    for path in (effects, provenance)
                ],
            }
        )
    )
    with pytest.raises(ValueError, match="published 684-row"):
        extractor["extract"](tmp_path)
