"""Strict count and contrast matrix reader safeguards (#1264, #184)."""

from __future__ import annotations

import importlib.util
import sys
from datetime import UTC, datetime
from pathlib import Path
from types import ModuleType

import pandas as pd
import pytest

from mtp.datamodel.workflow_pydantic import (
    ArmCommandExecution,
    ArmRun,
    ExecutionStatus,
    FileInventoryEntry,
    RecordedPath,
    StorageKind,
)
from mtp.native_composition import load_profile_matrix
from mtp.workflow.comparison import recorded_output

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_script(name: str) -> ModuleType:
    path = REPO_ROOT / "scripts" / f"{name}.py"
    module_name = f"strict_1264_{name}"
    spec = importlib.util.spec_from_file_location(module_name, path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


INFOGRAPHIC = _load_script("create_trait_profile_infographic")
FOLLOWUP = _load_script("analyze_enrichment_infographic_followup")


@pytest.mark.parametrize(
    ("bad_row", "match"),
    [
        ("s1\te1\tdec\t\t2\t0\n", "Missing count"),
        ("s1\te1\tdec\t-1\t2\t0\n", "Expected a finite nonnegative integer count"),
        ("s1\te1\tdec\t1.5\t2\t0\n", "Expected a finite nonnegative integer count"),
        ("s1\te1\tdec\tNA\t2\t0\n", "Expected a finite nonnegative integer count"),
        ("s1\te1\tdec\t3_0\t2\t0\n", "Expected a finite nonnegative integer count"),
        ("s1\te1\tdec\t1\t2\tbad_media\n", "Expected a finite nonnegative integer count"),
        ("s1\te1\tdec\t1\t2\n", "Wrong row width"),
        ("s1\te1\tinc\t1\t2\t0\n", "Duplicate key"),
        ("s1\te1\tup\t1\t2\t0\n", "Invalid profile direction"),
    ],
)
def test_native_composition_and_followup_profile_readers_reject_malformed_counts(
    tmp_path: Path, bad_row: str, match: str
) -> None:
    profile_path = tmp_path / "study_trait_profiles_wide.tsv"
    profile_path.write_text(
        "study_id\texperiment_id\tinc_dec\tMETPO:1\tMETPO:2\tMETPO:2000517|mediadive.medium:1\n"
        "s1\te1\tinc\t3\t0\t5\n"
        f"{bad_row}",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match=match):
        load_profile_matrix(profile_path)
    with pytest.raises(ValueError, match=match):
        INFOGRAPHIC.load_profile_matrix(profile_path)

    experiments = pd.DataFrame({"study_id": ["s1"], "experiment_id": ["e1"]})
    studies = pd.DataFrame({"study_id": ["s1"]})
    labels = pd.DataFrame(columns=FOLLOWUP.PROFILE_LABEL_COLUMNS)
    with pytest.raises(ValueError, match=match):
        FOLLOWUP.load_profiles(profile_path, experiments, studies, labels)


@pytest.mark.parametrize(
    ("matrix_text", "match"),
    [
        ("\tMETPO:1\tMETPO:2\npair1\t1.0\t\npair2\t0.5\t-1.0\n", "Missing numeric value"),
        ("\tMETPO:1\tMETPO:2\npair1\tNA\t0.0\npair2\t0.5\t-1.0\n", "Non-numeric value"),
        ("\tMETPO:1\tMETPO:2\npair1\tNaN\t0.0\npair2\t0.5\t-1.0\n", "Non-finite numeric value"),
        ("\tMETPO:1\tMETPO:2\npair1\tinf\t0.0\npair2\t0.5\t-1.0\n", "Non-finite numeric value"),
        ("\tMETPO:1\tMETPO:2\npair1\t1_0.5\t0.0\npair2\t0.5\t-1.0\n", "Malformed numeric value"),
        ("\tMETPO:1\tMETPO:2\npair1\t1.0\npair2\t0.5\t-1.0\n", "Wrong row width"),
        ("\tMETPO:1\tMETPO:2\n\t1.0\t0.0\npair2\t0.5\t-1.0\n", "Missing row identifier"),
        ("\tMETPO:1\tMETPO:2\npair1\t1.0\t0.0\npair1\t0.5\t-1.0\n", "Duplicate row identifier"),
        ("\tMETPO:1\tMETPO:1\npair1\t1.0\t0.0\npair2\t0.5\t-1.0\n", "duplicate trait column"),
    ],
)
def test_load_paired_inputs_rejects_malformed_contrast_matrix(
    tmp_path: Path, matrix_text: str, match: str
) -> None:
    matrix_path = tmp_path / "paired_matrix.tsv"
    metadata_path = tmp_path / "paired_metadata.tsv"
    trait_metadata_path = tmp_path / "missing_trait_metadata.tsv"
    matrix_path.write_text(matrix_text, encoding="utf-8")
    pd.DataFrame(
        {
            "study_id": ["s1", "s2"],
            "increased_profile_ids": ["s1|e1|inc", "s2|e1|inc"],
            "decreased_profile_ids": ["s1|e1|dec", "s2|e1|dec"],
        },
        index=["pair1", "pair2"],
    ).to_csv(metadata_path, sep="\t")

    with pytest.raises(ValueError, match=match):
        INFOGRAPHIC.load_paired_inputs(matrix_path, metadata_path, trait_metadata_path)


def _write_followup_heatmap_fixture(
    tmp_path: Path, taxa_matrix_body: str
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Path, Path]:
    target = FOLLOWUP.TARGET_CONDITIONS[0]
    values = pd.DataFrame(
        [[4.0, 1.0], [2.0, 3.0]],
        index=["bsdb:1|bsdb:1-1|inc", "bsdb:1|bsdb:1-1|dec"],
        columns=["METPO:1", "METPO:2"],
        dtype="float32",
    )
    metadata = pd.DataFrame(
        {
            "profile_id": values.index,
            "study_id": ["bsdb:1", "bsdb:1"],
            "experiment_id": ["bsdb:1-1", "bsdb:1-1"],
            "inc_dec": ["inc", "dec"],
            "condition": [target, target],
        },
        index=values.index,
    )
    trait_labels = pd.DataFrame(
        {
            "display_name": ["Trait one", "Trait two"],
            "display_category": ["phenotype", "phenotype"],
            "heatmap_label": ["Trait one\nMETPO:1", "Trait two\nMETPO:2"],
        },
        index=["METPO:1", "METPO:2"],
    )
    dump_path = tmp_path / "full_dump.csv"
    dump_path.write_text(
        "BSDB ID,Abundance in Group 1,Condition,NCBI Taxonomy IDs,MetaPhlAn taxon names\n"
        f"bsdb:1/1/1,increased,{target},816,g__Bacteroides\n"
        f"bsdb:1/1/2,decreased,{target},841,g__Roseburia\n",
        encoding="utf-8",
    )
    matrix_path = tmp_path / "taxa_trait_matrix.tsv"
    matrix_path.write_text(taxa_matrix_body, encoding="utf-8")
    return values, metadata, trait_labels, dump_path, matrix_path


@pytest.mark.parametrize(
    ("taxa_row", "match"),
    [
        ("NCBITaxon:841\tRoseburia\tgenus\t\t1\n", "Missing count"),
        ("NCBITaxon:841\tRoseburia\tgenus\t-1\t1\n", "Expected a finite nonnegative integer count"),
        (
            "NCBITaxon:841\tRoseburia\tgenus\t0.5\t1\n",
            "Expected a finite nonnegative integer count",
        ),
        (
            "NCBITaxon:841\tRoseburia\tgenus\tnan\t1\n",
            "Expected a finite nonnegative integer count",
        ),
        (
            "NCBITaxon:841\tRoseburia\tgenus\t3_0\t1\n",
            "Expected a finite nonnegative integer count",
        ),
        ("NCBITaxon:841\tRoseburia\tgenus\t1\n", "Wrong row width"),
        ("NCBITaxon:816\tBacteroides dup\tgenus\t0\t1\n", "Duplicate key"),
    ],
)
def test_followup_companion_heatmap_rejects_malformed_or_duplicate_taxa_matrix(
    tmp_path: Path, taxa_row: str, match: str
) -> None:
    body = (
        "taxon_id\ttaxon_name\ttaxonomic_rank\tMETPO:1\tMETPO:2\n"
        "NCBITaxon:816\tBacteroides\tgenus\t2\t0\n"
        f"{taxa_row}"
    )
    values, metadata, trait_labels, dump_path, matrix_path = _write_followup_heatmap_fixture(
        tmp_path, body
    )
    with pytest.raises(ValueError, match=match):
        FOLLOWUP.build_traits_vs_organisms_heatmap(
            values,
            metadata,
            trait_labels,
            dump_path,
            matrix_path,
            max_traits=2,
            max_taxa=10,
            preferred_traits=["METPO:1", "METPO:2"],
            fill_with_high_signal_traits=False,
            balance_taxa_by_condition=False,
        )


def test_followup_companion_heatmap_builds_binary_matrix_from_strict_taxa_counts(
    tmp_path: Path,
) -> None:
    body = (
        "taxon_id\ttaxon_name\ttaxonomic_rank\tMETPO:1\tMETPO:2\n"
        "NCBITaxon:816\tBacteroides\tgenus\t2\t0\n"
        "NCBITaxon:841\tRoseburia\tgenus\t0\t5\n"
    )
    values, metadata, trait_labels, dump_path, matrix_path = _write_followup_heatmap_fixture(
        tmp_path, body
    )
    selected_matrix, taxa_metadata, selected_traits = FOLLOWUP.build_traits_vs_organisms_heatmap(
        values,
        metadata,
        trait_labels,
        dump_path,
        matrix_path,
        max_traits=2,
        max_taxa=10,
        preferred_traits=["METPO:1", "METPO:2"],
        fill_with_high_signal_traits=False,
        balance_taxa_by_condition=False,
    )
    assert list(selected_matrix.columns) == ["METPO:1", "METPO:2"]
    assert list(selected_traits.index) == ["METPO:1", "METPO:2"]
    assert selected_matrix.loc["NCBITaxon:816"].tolist() == [1, 0]
    assert selected_matrix.loc["NCBITaxon:841"].tolist() == [0, 1]
    assert set(taxa_metadata.index) == {"NCBITaxon:816", "NCBITaxon:841"}


def test_recorded_output_deduplicates_file_and_collection_and_rejects_ambiguity(
    tmp_path: Path,
) -> None:
    step_dir = tmp_path / "composition"
    target = step_dir / "core_consumption.coverage.tsv"
    member = FileInventoryEntry(
        path="core_consumption.coverage.tsv",
        sha256="a" * 64,
        size_bytes=12,
    )
    collection = RecordedPath(
        path=str(step_dir),
        storage_kind=StorageKind.collection,
        sha256="b" * 64,
        size_bytes=12,
        inventory=[member],
    )
    file_entry = RecordedPath(
        path=str(target),
        storage_kind=StorageKind.file,
        sha256="a" * 64,
        size_bytes=12,
        inventory=[],
    )
    started = datetime.now(UTC)
    run = ArmRun.model_construct(
        arm="jed",
        manifest_path=str(tmp_path / "arm_run.json"),
        steps=[
            ArmCommandExecution(
                id="composition",
                status=ExecutionStatus.completed,
                started_at=started,
                inputs=[],
                outputs=[collection, file_entry],
            )
        ],
    )
    assert recorded_output(run, "composition", "core_consumption.coverage.tsv") == target

    collection_only = ArmRun.model_construct(
        arm="jed",
        manifest_path=str(tmp_path / "arm_run.json"),
        steps=[
            ArmCommandExecution(
                id="composition",
                status=ExecutionStatus.completed,
                started_at=started,
                inputs=[],
                outputs=[collection],
            )
        ],
    )
    assert (
        recorded_output(collection_only, "composition", "core_consumption.coverage.tsv") == target
    )

    nested_dup = member.model_copy(update={"path": "nested/core_consumption.coverage.tsv"})
    ambiguous = ArmRun.model_construct(
        arm="jed",
        manifest_path=str(tmp_path / "arm_run.json"),
        steps=[
            ArmCommandExecution(
                id="composition",
                status=ExecutionStatus.completed,
                started_at=started,
                inputs=[],
                outputs=[collection.model_copy(update={"inventory": [member, nested_dup]})],
            )
        ],
    )
    with pytest.raises(ValueError, match=r"recorded 2 files named"):
        recorded_output(ambiguous, "composition", "core_consumption.coverage.tsv")


def test_load_profile_matrix_handles_above_int64_counts_and_rejects_float_overflow(
    tmp_path: Path,
) -> None:
    huge = 10**170
    valid_path = tmp_path / "huge_profiles.tsv"
    valid_path.write_text(
        "study_id\texperiment_id\tinc_dec\tMETPO:1\tMETPO:2\n"
        f"s1\te1\tinc\t{huge}\t1\n"
        f"s1\te1\tdec\t0\t{huge}\n",
        encoding="utf-8",
    )
    matrix = load_profile_matrix(valid_path)
    assert matrix.loc["s1|e1|inc", "METPO:1"] == pytest.approx(float(huge))
    assert matrix.loc["s1|e1|dec", "METPO:2"] == pytest.approx(float(huge))

    overflow_path = tmp_path / "overflow_profiles.tsv"
    overflow_path.write_text(
        f"study_id\texperiment_id\tinc_dec\tMETPO:1\ns1\te1\tinc\t{10**400}\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Count exceeds finite float64 range"):
        load_profile_matrix(overflow_path)
