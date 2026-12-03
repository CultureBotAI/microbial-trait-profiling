"""A declared profile projection binds influence evidence only when it holds (#1003)."""

from __future__ import annotations

import json
from argparse import Namespace
from pathlib import Path

import pytest

from mtp.integrated_evidence import _read_assessment_statuses
from mtp.paths import file_sha256
from mtp.profile_projection import PROJECTION_VERSION, verify_profile_projection
from test_influence_assessment import _native

MEDIUM = "METPO:2000517|mediadive.medium:1"
HEADER = ["study_id", "experiment_id", "inc_dec", "T1", MEDIUM, "T2"]
SOURCE_ROWS = [
    ["s1", "e1", "inc", "3", "0", "1"],
    ["s1", "e1", "dec", "2", "0", "4"],
    ["s2", "e2", "inc", "5", "7", "0"],
    ["s2", "e2", "dec", "1", "2", "0"],
    ["s3", "e3", "inc", "0", "0", "9"],
    ["s3", "e3", "dec", "6", "0", "2"],
]
HOSTS = {"e1": "Homo sapiens", "e2": "Mus musculus", "e3": "Homo sapiens"}


def _table(path: Path, header: list[str], rows: list[list[str]]) -> Path:
    path.write_text("\n".join("\t".join(row) for row in [header, *rows]) + "\n", encoding="utf-8")
    return path


def _target_rows() -> list[list[str]]:
    keep = [0, 1, 2, 3, 5]
    return [[row[i] for i in keep] for row in SOURCE_ROWS if HOSTS[row[1]] == "Homo sapiens"]


def _case(tmp_path: Path) -> tuple[Path, Path, Path]:
    source = _table(tmp_path / "source.tsv", HEADER, SOURCE_ROWS)
    target = _table(tmp_path / "target.tsv", [c for c in HEADER if c != MEDIUM], _target_rows())
    experiments = _table(
        tmp_path / "experiments.tsv",
        ["study_id", "experiment_id", "host_species"],
        [[f"s{e[1:]}", e, host] for e, host in HOSTS.items()],
    )
    return source, target, experiments


def test_a_human_subset_without_media_columns_is_a_verified_projection(tmp_path: Path) -> None:
    source, target, experiments = _case(tmp_path)
    record = verify_profile_projection(source, target, experiments)
    assert record["version"] == PROJECTION_VERSION
    assert record["result"] == "verified"
    assert record["source"] == {
        "path": str(source.resolve()),
        "sha256": file_sha256(source),
        "rows": 6,
        "columns": 6,
    }
    target_record = record["target"]
    assert isinstance(target_record, dict)
    assert target_record["rows"] == 4
    assert record["cells_compared"] == 8
    assert record["removed_columns"] == [MEDIUM]
    assert record["removed_rows"] == 2
    assert record["removed_row_hosts"] == {"Mus musculus": 2}


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("value", "differs from the source"),
        ("medium_nonzero", "removed column is not zero"),
        ("human_removed", "belongs to a human experiment"),
        ("trait_removed", "not MediaDive medium columns"),
        ("order", "not in source order"),
        ("extra_target_row", "absent from the source"),
    ],
)
def test_a_projection_that_does_not_hold_is_refused(
    tmp_path: Path, change: str, message: str
) -> None:
    source, target, experiments = _case(tmp_path)
    header = [c for c in HEADER if c != MEDIUM]
    rows = _target_rows()
    if change == "value":
        rows[0][3] = "99"
    elif change == "medium_nonzero":
        source_rows = [list(row) for row in SOURCE_ROWS]
        source_rows[0][4] = "1"
        _table(source, HEADER, source_rows)
    elif change == "human_removed":
        rows = rows[:2]
    elif change == "trait_removed":
        header = ["study_id", "experiment_id", "inc_dec", "T1"]
        rows = [row[:4] for row in rows]
    elif change == "order":
        rows = [rows[1], rows[0], *rows[2:]]
    elif change == "extra_target_row":
        rows.append(["s9", "e9", "inc", "1", "1"])
    _table(target, header, rows)
    with pytest.raises(ValueError, match=message):
        verify_profile_projection(source, target, experiments)


def _arguments(influence: Path, projection: Path | None) -> Namespace:
    return Namespace(
        calibration_status=None,
        sensitivity_status=None,
        coverage_status=None,
        orientation_provenance=None,
        influence_status=influence,
        influence_profile_source=projection,
    )


def _influence(tmp_path: Path, source: Path, experiments: Path) -> Path:
    native_dir = tmp_path / "native"
    native_dir.mkdir()
    path = _native(native_dir)
    content = json.loads(path.read_text(encoding="utf-8"))
    content["input_sha256"] = {
        "study_trait_profiles_wide.tsv": file_sha256(source),
        "experiments.tsv": file_sha256(experiments),
    }
    path.write_text(json.dumps(content), encoding="utf-8")
    return path


def test_influence_evidence_binds_through_a_verified_projection(tmp_path: Path) -> None:
    source, target, experiments = _case(tmp_path)
    influence = _influence(tmp_path, source, experiments)
    supplied = {
        "calibration_status": False,
        "sensitivity_status": False,
        "coverage_status": False,
        "orientation_provenance": False,
        "influence_status": True,
    }

    unbound = _read_assessment_statuses(
        _arguments(influence, None),
        profile_input=target,
        experiments_input=experiments,
        full_dump_input=tmp_path / "absent.csv",
        supplied=supplied,
    )["taxon_influence_status"]
    assert unbound.default.startswith("unreadable #190: influence evidence belongs to different")

    bound = _read_assessment_statuses(
        _arguments(influence, source),
        profile_input=target,
        experiments_input=experiments,
        full_dump_input=tmp_path / "absent.csv",
        supplied=supplied,
    )["taxon_influence_status"]
    # Execution is reported; no procedure-level verdict is invented.
    assert bound.verdicts == {}
    assert bound.default == (
        "native influence results reported; no procedure-level verdict supplied #190"
    )
    projection = bound.source["profile_projection"]
    assert isinstance(projection, dict)
    assert projection["source"]["sha256"] == file_sha256(source)
    assert projection["target"]["sha256"] == file_sha256(target)
    assert (
        "projection",
        "study_trait_profiles_wide.tsv",
        "cells_differing",
        "0",
    ) in bound.detail


def test_a_failed_projection_stops_the_run(tmp_path: Path) -> None:
    source, target, experiments = _case(tmp_path)
    influence = _influence(tmp_path, source, experiments)
    rows = _target_rows()
    rows[0][3] = "99"
    _table(target, [c for c in HEADER if c != MEDIUM], rows)
    with pytest.raises(ValueError, match="differs from the source"):
        _read_assessment_statuses(
            _arguments(influence, source),
            profile_input=target,
            experiments_input=experiments,
            full_dump_input=tmp_path / "absent.csv",
            supplied={
                "influence_status": True,
                "calibration_status": False,
                "sensitivity_status": False,
                "coverage_status": False,
                "orientation_provenance": False,
            },
        )
