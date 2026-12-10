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
        ("extra_target_column", "target columns absent from the source"),
        ("duplicate_target_key", "duplicate target profile key"),
        ("duplicate_source_key", "duplicate source profile key"),
        ("removed_without_metadata", "has no experiment metadata"),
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
    elif change == "extra_target_column":
        header = [*header, "T9"]
        rows = [[*row, "0"] for row in rows]
    elif change == "duplicate_target_key":
        rows.append(list(rows[0]))
    elif change == "duplicate_source_key":
        _table(source, HEADER, [*SOURCE_ROWS, list(SOURCE_ROWS[0])])
    elif change == "removed_without_metadata":
        _table(
            experiments,
            ["study_id", "experiment_id", "host_species"],
            [["s1", "e1", "Homo sapiens"], ["s3", "e3", "Homo sapiens"]],
        )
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


def test_a_missing_influence_status_keeps_no_projection_metadata(tmp_path: Path) -> None:
    """Unavailable evidence must not carry the read metadata of a binding (#2608)."""
    source, target, experiments = _case(tmp_path)
    status = _read_assessment_statuses(
        _arguments(tmp_path / "absent.json", source),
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
    )["taxon_influence_status"]
    assert status.default == "pending #190: supplied influence evidence missing"
    assert "profile_projection" not in status.source
    assert not any(kind == "projection" for kind, *_ in status.detail)


@pytest.mark.parametrize("status_file", [None, "absent.json"])
def test_the_projection_flag_needs_an_existing_influence_status(
    tmp_path: Path, status_file: str | None
) -> None:
    from mtp.integrated_evidence import main

    source, target, experiments = _case(tmp_path)
    arguments = [
        "--profile-input",
        str(target),
        "--experiments-input",
        str(experiments),
        "--output-dir",
        str(tmp_path / "out"),
        "--influence-profile-source",
        str(source),
    ]
    if status_file is not None:
        arguments += ["--influence-status", str(tmp_path / status_file)]
    with pytest.raises(SystemExit) as exit_info:
        main(arguments)
    assert exit_info.value.code == 2


def test_the_projection_source_must_exist(tmp_path: Path) -> None:
    from mtp.integrated_evidence import main

    _, target, experiments = _case(tmp_path)
    influence = tmp_path / "status.json"
    influence.write_text("{}", encoding="utf-8")
    with pytest.raises(SystemExit) as exit_info:
        main(
            [
                "--profile-input",
                str(target),
                "--experiments-input",
                str(experiments),
                "--influence-status",
                str(influence),
                "--influence-profile-source",
                str(tmp_path / "absent.tsv"),
            ]
        )
    assert exit_info.value.code == 2


def test_stage_copies_only_the_bytes_the_run_recorded(tmp_path: Path) -> None:
    from mtp.profile_projection import main as projection_main
    from mtp.profile_projection import stage_source

    source, _, _ = _case(tmp_path)
    manifest = tmp_path / "run_manifest.json"
    manifest.write_text(
        json.dumps({"input_sha256": {"study_trait_profiles_wide.tsv": file_sha256(source)}}),
        encoding="utf-8",
    )
    destination = tmp_path / "staged" / "study_trait_profiles_wide.tsv"
    assert stage_source(source, manifest, destination) == file_sha256(source)
    assert destination.read_bytes() == source.read_bytes()

    manifest.write_text(
        json.dumps({"input_sha256": {"study_trait_profiles_wide.tsv": "0" * 64}}),
        encoding="utf-8",
    )
    other = tmp_path / "other" / "study_trait_profiles_wide.tsv"
    with pytest.raises(SystemExit):
        projection_main(
            ["stage", str(source), "--manifest", str(manifest), "--destination", str(other)]
        )
    assert not other.exists()


def test_main_records_a_portable_verified_projection(tmp_path: Path) -> None:
    """End to end: the written record keeps root-relative projection paths (#2612)."""
    from mtp.integrated_evidence import main
    from mtp.integrated_provenance import verify_integrated_provenance
    from test_integrated_evidence import _corpus

    inputs = tmp_path / "inputs"
    inputs.mkdir()
    target, experiments = _corpus(inputs)
    lines = target.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    source = inputs / "all_hosts.tsv"
    mouse = ["bsdb:900", "bsdb:900-1"]
    extra = [*mouse, "inc", *(["1"] * (len(header) - 3))]
    source.write_text(
        "\n".join(
            [
                "\t".join([*header, MEDIUM]),
                *(line + "\t0" for line in lines[1:]),
                "\t".join([*extra, "4"]),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    with experiments.open("a", encoding="utf-8") as handle:
        handle.write("\t".join([*mouse, "control", "feces", "Mus musculus"]) + "\n")
    influence = _influence(tmp_path, source, experiments)
    output = tmp_path / "out"
    main(
        [
            "--profile-input",
            str(target),
            "--experiments-input",
            str(experiments),
            "--full-dump-input",
            str(tmp_path / "absent.csv"),
            "--calibration-status",
            str(tmp_path / "absent_calibration.json"),
            "--sensitivity-status",
            str(tmp_path / "absent_sensitivity.json"),
            "--orientation-provenance",
            str(tmp_path / "absent_orientation.json"),
            "--influence-status",
            str(influence),
            "--influence-profile-source",
            str(source),
            "--output-dir",
            str(output),
            "--provenance-root",
            str(tmp_path),
            "--code-commit",
            "test",
        ]
    )
    record_path = output / "integrated_evidence_provenance.json"
    record = json.loads(record_path.read_text(encoding="utf-8"))
    status = record["assessment_status"]["taxon_influence_status"]
    projection = status["source"]["profile_projection"]
    assert projection["source"]["path"] == "inputs/all_hosts.tsv"
    assert projection["target"]["path"] == target.relative_to(tmp_path).as_posix()
    assert projection["removed_rows"] == 1
    assert status["status_for_a_procedure_it_is_silent_about"] == (
        "native influence results reported; no procedure-level verdict supplied #190"
    )
    verified = verify_integrated_provenance(record_path)["verified_references"]
    assert isinstance(verified, list)
    assert "assessment_status.taxon_influence_status.source.profile_projection.source" in verified
