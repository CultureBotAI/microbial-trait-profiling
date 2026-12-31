"""Publication, provenance and command entry point of the sensitivity runs (#2952)."""

from __future__ import annotations

import dataclasses
import json
import os
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path
from typing import Any
from unittest.mock import Mock

import pandas as pd
import pytest

from mtp import condition_harmonization
from mtp.anatomical_15site_cooccurrence import REGION_MAP
from mtp.condition_harmonization import ALIASES_PATH, AUDIT_PATH
from mtp.multiple_testing import canonical_sha256
from mtp.paths import file_sha256
from mtp.sensitivity_runs import __main__ as cli
from mtp.sensitivity_runs import joint, ledger, oxygen, regional, stage
from mtp.sensitivity_runs.conditions import (
    CONDITION_COLUMNS,
    LEFT_OUT,
    LEFT_OUT_COLUMNS,
    STOOL_CONDITIONS,
    TRAIT_LIST,
    ConditionSet,
    Declarations,
    condition_runs,
    default_declarations,
)
from mtp.sensitivity_runs.gate import GATE_PASSED, Baseline, GateMismatch
from mtp.sensitivity_runs.runs import COLUMNS, RUNS, RunOutput
from mtp.trait_lists import DeclaredTraitList
from sensitivity_runs_fixture import FECES, PAIRED, TRAITS, SyntheticParent, synthetic_parent

REPOSITORY = Path(__file__).resolve().parents[1]
FAMILY_RUN_NAMES = ["site_strata", "reported_rank", "complete_pairs"]
RUN_NAMES = [*FAMILY_RUN_NAMES, LEFT_OUT, STOOL_CONDITIONS]
DECLARED = Declarations(
    DeclaredTraitList(TRAITS[:3], "made_up_list.txt", "0" * 64),
    additional_traits=TRAITS[3:4],
    condition_sets=(ConditionSet("most-comparisons", 1), ConditionSet("min-studies", 2)),
    minimum_studies=2,
    count_floors=(2, 3),
    contrast_minimum=3,
)
LEDGER_REGIONS = {
    regional.STOOL: (12, 5, 2),
    "Saliva": (6, 3, 3),
    "Blood, neonatal & multi-site": (2, 1, 1),
    "Skin": (2, 1, 1),
    "Vagina & reproductive tract": (2, 1, 1),
}
CAPTURE_SOURCE = '''"""Capture the argv a Justfile recipe forwards to uv, for #2952 (2026-12-20).

Inputs: intercepted uv arguments. Output: the test's JSON capture file; no
analysis or external command runs.
"""

import json
import os
import sys
from pathlib import Path

Path(os.environ["MTP_SENSITIVITY_TEST_CAPTURE"]).write_text(
    json.dumps(sys.argv[1:]), encoding="utf-8"
)
'''


@pytest.fixture
def tmp_path() -> Iterator[Path]:
    """Use durable synthetic artifacts independently of the process temporary root."""
    root = REPOSITORY / ".tmp" / "sensitivity-runs-stage-tests"
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="case-", dir=root) as directory:
        yield Path(directory)


@pytest.fixture
def loader() -> Mock:
    """The stubbed completed-table reader, so a test can see whether it was reached."""
    return Mock()


@pytest.fixture
def parent(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, loader: Mock) -> SyntheticParent:
    """Stub only the separately tested completed-table reader and the Git producer."""
    parent = synthetic_parent(tmp_path)
    loader.return_value = parent.bundle
    monkeypatch.setattr(stage, "load_completed_table", loader)

    def recheck(bundle: Any) -> None:
        for path, expected in bundle.snapshots.items():
            if file_sha256(path) != expected["sha256"]:
                raise ValueError("Parent source identity changed")

    monkeypatch.setattr(stage, "recheck_completed_table", recheck)
    producer = {
        "code_commit": "d" * 40,
        "code_dirty": False,
        "code_inventory": {"src/mtp/sensitivity_runs/stage.py": "e" * 64},
        "implementation_sha256": "e" * 64,
        "methods_sha256": "f" * 64,
        "lock_sha256": "0" * 64,
        "environment": {"python": "fixture"},
    }
    monkeypatch.setattr(stage, "_producer", lambda _commit: dict(producer))
    return parent


def run(parent: SyntheticParent, output: Path, **options: Any) -> dict[str, dict[str, Any]]:
    settings: dict[str, Any] = {
        "expected_sha256": parent.digest,
        "family_size": len(TRAITS),
        "declarations": DECLARED,
        **options,
    }
    return stage.run_sensitivity(parent.manifest, parent.comparison, output, **settings)


def leftovers(directory: Path) -> list[str]:
    return sorted(path.name for path in directory.iterdir()) if directory.exists() else []


def test_each_run_publishes_one_table_and_one_record(
    parent: SyntheticParent, tmp_path: Path
) -> None:
    output = tmp_path / "published" / "runs"
    records = run(parent, output, runs=FAMILY_RUN_NAMES)
    assert list(records) == FAMILY_RUN_NAMES
    assert leftovers(output) == sorted(
        f"{name}.{suffix}" for name in FAMILY_RUN_NAMES for suffix in ("json", "tsv")
    )
    assert leftovers(output.parent) == ["runs"]
    invocations = {record["invocation_id"] for record in records.values()}
    assert len(invocations) == 1
    for name, record in records.items():
        assert record == json.loads((output / f"{name}.json").read_text(encoding="utf-8"))
        table_path = output / f"{name}.tsv"
        assert table_path.stat().st_size > 0
        assert record["outputs"] == {
            f"{name}.tsv": {
                "sha256": file_sha256(table_path),
                "size_bytes": table_path.stat().st_size,
            }
        }
        table = pd.read_csv(table_path, sep="\t", keep_default_na=False)
        assert list(table.columns) == COLUMNS == record["table"]["columns"]
        assert len(table) == record["table"]["rows"]
        assert set(table.run) == {name}
        assert set(table.family_size) == {len(TRAITS)}
        # Every population, basis and test carries the whole family.
        cells = table.groupby(["population", "z_basis", "test"]).trait.apply(list)
        assert all(traits == list(TRAITS) for traits in cells)
        untestable = table[table.status == "untestable"]
        assert (untestable[["p_value", "q_by", "q_bh"]] == "").all().all()
        assert (table.loc[table.status == "tested", ["p_value", "q_by", "q_bh"]] != "").all().all()
        assert record["version"] == "sensitivity-runs-v1"
        assert record["run"] == name
        assert record["run_id"].startswith(f"sensitivity-{name}-")
        assert record["runs_in_invocation"] == FAMILY_RUN_NAMES
        assert record["policies"] == json.loads(json.dumps(dict(RUNS[name].policies)))
        assert record["populations"]
        assert all(
            entry["comparisons"] >= 0 and entry["studies"] >= 0 for entry in record["populations"]
        )


def test_condition_runs_are_published_by_default_with_their_declarations(
    parent: SyntheticParent, tmp_path: Path
) -> None:
    output = tmp_path / "runs"
    records = run(parent, output)
    assert list(records) == RUN_NAMES
    columns = {LEFT_OUT: LEFT_OUT_COLUMNS, STOOL_CONDITIONS: CONDITION_COLUMNS}
    for name, declared in condition_runs(DECLARED).items():
        record = json.loads((output / f"{name}.json").read_text(encoding="utf-8"))
        assert record["gate"]["status"] == GATE_PASSED
        assert record["runs_in_invocation"] == RUN_NAMES
        assert record["policies"] == json.loads(json.dumps(dict(declared.policies)))
        assert record["policies"]["trait_list"]["trait_list_file"] == "made_up_list.txt"
        table = pd.read_csv(output / f"{name}.tsv", sep="\t", keep_default_na=False)
        assert list(table.columns) == columns[name] == record["table"]["columns"]
        assert len(table) == record["table"]["rows"] > 0
        assert {entry["population"] for entry in record["populations"]} == {
            "condition alpha",
            "condition beta",
        }
    # Alpha has three stool studies with four comparisons; its saliva comparison is left out.
    left_out = pd.read_csv(output / f"{LEFT_OUT}.tsv", sep="\t")
    alpha = left_out[left_out.condition == "condition alpha"]
    assert set(alpha.condition_set) == {"most-comparisons:1", "min-studies:2"}
    assert set(alpha.comparisons) == {4}
    assert dict(zip(alpha.reference_population, alpha.comparisons_left_out, strict=True)) == {
        "all_sites": 5,
        "feces": 4,
    }


def test_the_corpus_ledger_is_published_with_its_declared_rules(
    parent: SyntheticParent, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # (lists, studies, recorded conditions) of the fixture's paired comparisons by region.
    monkeypatch.setattr(regional, "REGION_TARGETS", LEDGER_REGIONS)
    monkeypatch.setitem(REGION_MAP, "Skin", "Skin")
    output = tmp_path / "runs"
    record = run(parent, output, runs=[ledger.NAME])[ledger.NAME]
    assert leftovers(output) == [f"{ledger.NAME}.json", f"{ledger.NAME}.tsv"]
    assert record == json.loads((output / f"{ledger.NAME}.json").read_text(encoding="utf-8"))
    assert record["gate"]["status"] == GATE_PASSED
    policies = record["policies"]
    assert policies["populations"] == list(ledger.POPULATIONS)
    assert policies["levels"] == list(ledger.LEVELS)
    assert set(policies["joined_rows"]) == {ledger.ALL_SCOPES, ledger.ALL_REGIONS}
    assert set(policies["condition_countings"]) == {ledger.RECORDED, ledger.STRATUM}
    assert policies["stratum_contrast_scopes"]["audited"] == ["hiv_vs_control"]
    assert policies["relations"]["declared"] == list(ledger.RELATIONS)
    assert policies["tests"] == "none"
    assert [
        (entry["population"], entry["comparisons"], entry["studies"])
        for entry in record["populations"]
    ] == [(ledger.ALL_SITES, 12, 10), (ledger.FECES, 6, 5), (ledger.OTHER, 6, 6)]
    table = pd.read_csv(output / f"{ledger.NAME}.tsv", sep="\t", keep_default_na=False)
    assert list(table.columns) == ledger.COLUMNS == record["table"]["columns"]
    assert len(table) == record["table"]["rows"]
    assert record["outputs"][f"{ledger.NAME}.tsv"]["sha256"] == file_sha256(
        output / f"{ledger.NAME}.tsv"
    )
    assert set(table.level) == set(ledger.LEVELS)
    whole = table[table.level == ledger.LEVEL_WHOLE]
    assert dict(zip(whole.population, whole.comparisons, strict=True)) == {
        ledger.ALL_SITES: 12,
        ledger.FECES: 6,
        ledger.OTHER: 6,
    }
    regions = table[(table.level == ledger.LEVEL_REGION) & (table.population == ledger.ALL_SITES)]
    assert {
        name: (lists, studies)
        for name, lists, studies in zip(regions.region, regions.lists, regions.studies, strict=True)
    } == {name: target[:2] for name, target in LEDGER_REGIONS.items()}
    # The fixture's alpha is recorded in four stool comparisons and one of saliva.
    alpha = table[
        (table.level == ledger.LEVEL_CONDITION)
        & (table.harmonized_condition == "condition alpha")
        & (table.counting == ledger.RECORDED)
    ]
    assert dict(zip(alpha.population, alpha.comparisons, strict=True)) == {
        ledger.ALL_SITES: 5,
        ledger.FECES: 4,
        ledger.OTHER: 1,
    }
    # The file that was written satisfies the rules its rows were checked against.
    populations = {ledger.ALL_SITES: PAIRED, ledger.FECES: FECES, ledger.OTHER: PAIRED - FECES}
    ledger.check_table(table, populations)
    for declared_table in (ALIASES_PATH, AUDIT_PATH):
        expected = {
            "sha256": file_sha256(declared_table),
            "size_bytes": declared_table.stat().st_size,
        }
        assert record["inputs"][f"{declared_table.name}@sha256:{expected['sha256']}"] == expected


def test_record_binds_the_core_the_inputs_the_family_and_the_gate(
    parent: SyntheticParent, tmp_path: Path
) -> None:
    record = run(parent, tmp_path / "runs", runs=["complete_pairs"])["complete_pairs"]
    assert record["core_run_id"] == "core-fixture"
    assert record["comparison_run_id"] == "comparison-fixture"
    assert record["parent_run_id"] == "parent-fixture"
    assert record["parent_manifest_sha256"] == parent.digest
    assert record["parent_producer"] == {"code_commit": "a" * 40, "code_dirty": False}
    assert record["code_commit"] == "d" * 40
    assert record["source_commits"] == parent.bundle.record["source_commits"]
    assert record["family"] == {
        "size": len(TRAITS),
        "declared_size": len(TRAITS),
        "source": "retained traits of the bound run, in the parent's order",
        "trait_ids_sha256": canonical_sha256(list(TRAITS)),
    }
    assert record["gate"]["status"] == GATE_PASSED
    assert record["gate"]["checks"]["list_counts"]["rule"] == "identical"
    for path in parent.paths.values():
        identity = {"sha256": file_sha256(path), "size_bytes": path.stat().st_size}
        assert record["inputs"][f"{path.name}@sha256:{identity['sha256']}"] == identity
    assert (
        record["inputs"][f"three_test_run.json@sha256:{parent.digest}"]["sha256"] == parent.digest
    )
    assert record["parent_input_inventory"] == parent.bundle.record["inputs"]
    for table_path in (ALIASES_PATH, AUDIT_PATH, TRAIT_LIST, oxygen.GROUPS_PATH):
        assert not any(key.startswith(f"{table_path.name}@") for key in record["inputs"])
    assert record["counts"] == {"comparisons": 12, "studies": 10}
    assert record["source_rows"]["reported_taxa_rows_outside_lists"] == 2


def test_declared_tables_are_recorded_under_inputs_for_the_runs_that_consume_them(
    parent: SyntheticParent, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    trait_file = tmp_path / "declared" / "declared_traits.txt"
    trait_file.parent.mkdir()
    trait_file.write_text("\n".join(TRAITS[:3]) + "\n", encoding="utf-8")
    trait_digest = file_sha256(trait_file)
    declarations = dataclasses.replace(
        DECLARED,
        trait_list=DeclaredTraitList(TRAITS[:3], trait_file.name, trait_digest),
        trait_list_path=trait_file,
    )
    records = run(
        parent,
        tmp_path / "runs",
        runs=["site_strata", LEFT_OUT, STOOL_CONDITIONS],
        declarations=declarations,
    )
    for table_path in (ALIASES_PATH, AUDIT_PATH, trait_file):
        expected = {"sha256": file_sha256(table_path), "size_bytes": table_path.stat().st_size}
        key = f"{table_path.name}@sha256:{expected['sha256']}"
        assert key not in records["site_strata"]["inputs"]
        assert records[LEFT_OUT]["inputs"][key] == expected
        assert records[STOOL_CONDITIONS]["inputs"][key] == expected

    # Extended condition-grouped runs bind the alias and audit tables under inputs as well.
    monkeypatch.setattr(joint, "DIRECTIONS", dict.fromkeys(TRAITS[:3], 1))
    extended_declarations = dataclasses.replace(declarations, contrast_minimum=2)
    monkeypatch.setattr(
        joint,
        "ConditionSet",
        lambda _rule, _number: ConditionSet("min-studies", 2),
    )
    joint_record = run(
        parent,
        tmp_path / "joint_runs",
        runs=[joint.NAME],
        declarations=extended_declarations,
    )[joint.NAME]
    for table_path in (ALIASES_PATH, AUDIT_PATH, trait_file):
        expected = {"sha256": file_sha256(table_path), "size_bytes": table_path.stat().st_size}
        assert joint_record["inputs"][f"{table_path.name}@sha256:{expected['sha256']}"] == expected


def test_a_declared_table_changed_while_running_publishes_nothing(
    parent: SyntheticParent, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    aliases_copy = tmp_path / "declared" / ALIASES_PATH.name
    aliases_copy.parent.mkdir()
    aliases_copy.write_bytes(ALIASES_PATH.read_bytes())
    monkeypatch.setattr(condition_harmonization, "ALIASES_PATH", aliases_copy)
    original_build = ledger.build_ledger

    def mutating_build(baseline: Baseline) -> RunOutput:
        result = original_build(baseline)
        aliases_copy.write_text(aliases_copy.read_text(encoding="utf-8") + "\n", encoding="utf-8")
        return result

    monkeypatch.setattr(ledger, "build_ledger", mutating_build)
    monkeypatch.setattr(regional, "REGION_TARGETS", LEDGER_REGIONS)
    monkeypatch.setitem(REGION_MAP, "Skin", "Skin")
    output = tmp_path / "new parent" / "runs"
    with pytest.raises(ValueError, match="Sensitivity-run input identity changed"):
        run(parent, output, runs=[ledger.NAME])
    assert not output.parent.exists()


def test_named_runs_are_published_alone_and_in_the_order_given(
    parent: SyntheticParent, tmp_path: Path
) -> None:
    output = tmp_path / "runs"
    records = run(parent, output, runs=["reported_rank", "site_strata"])
    assert list(records) == ["reported_rank", "site_strata"]
    assert leftovers(output) == [
        "reported_rank.json",
        "reported_rank.tsv",
        "site_strata.json",
        "site_strata.tsv",
    ]


@pytest.mark.parametrize(
    ("names", "message"),
    [
        (["leave_one_condition_out"], "Unknown sensitivity run: leave_one_condition_out"),
        (["site_strata", "site_strata"], "Name each sensitivity run once"),
        ([], "Name each sensitivity run once"),
    ],
)
def test_unknown_or_repeated_run_names_are_refused_before_loading(
    parent: SyntheticParent, loader: Mock, tmp_path: Path, names: list[str], message: str
) -> None:
    output = tmp_path / "runs"
    with pytest.raises(ValueError, match=message):
        run(parent, output, runs=names)
    loader.assert_not_called()
    assert not output.exists()


@pytest.mark.parametrize("kind", ["directory", "file", "dangling_symlink"])
def test_existing_output_is_refused_before_loading(
    parent: SyntheticParent, loader: Mock, tmp_path: Path, kind: str
) -> None:
    output = tmp_path / "runs"
    if kind == "directory":
        output.mkdir()
    elif kind == "file":
        output.write_text("kept\n", encoding="utf-8")
    else:
        output.symlink_to(tmp_path / "missing target")
    with pytest.raises(FileExistsError, match="Choose a new sensitivity-run output directory"):
        run(parent, output)
    loader.assert_not_called()
    if kind == "directory":
        assert leftovers(output) == []
    elif kind == "file":
        assert output.read_text(encoding="utf-8") == "kept\n"
    else:
        assert output.is_symlink()


@pytest.mark.parametrize("declared", [4, 6, 50])
def test_family_size_must_equal_the_bound_trait_family(
    parent: SyntheticParent, tmp_path: Path, declared: int
) -> None:
    output = tmp_path / "new parent" / "runs"
    with pytest.raises(ValueError, match=f"Declared family size {declared} differs"):
        run(parent, output, family_size=declared)
    assert not output.parent.exists()


def test_family_must_be_the_one_the_parent_records(parent: SyntheticParent, tmp_path: Path) -> None:
    parent.bundle.record["retained_traits"] = list(reversed(TRAITS))
    with pytest.raises(ValueError, match="Bound trait family differs from the parent record"):
        run(parent, tmp_path / "runs")
    parent.bundle.record["retained_traits"] = list(TRAITS)
    parent.bundle.record["family_size"] = len(TRAITS) + 1
    with pytest.raises(ValueError, match="differs from the bound trait family"):
        run(parent, tmp_path / "runs")
    assert not (tmp_path / "runs").exists()


def test_a_failed_gate_publishes_nothing(parent: SyntheticParent, tmp_path: Path) -> None:
    evidence = parent.bundle.evidence
    evidence["noel_studies_up"] = evidence["noel_studies_up"] + 1
    output = tmp_path / "new parent" / "runs"
    with pytest.raises(GateMismatch, match=r"^noel_studies_up: "):
        run(parent, output)
    assert not output.parent.exists()
    assert leftovers(tmp_path) == ["parent", "sources"]


def test_an_input_changed_while_running_publishes_nothing(
    parent: SyntheticParent, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    declared = RUNS["complete_pairs"]

    def build(baseline: Baseline) -> RunOutput:
        result = declared.build(baseline)
        path = parent.paths["reported_taxa"]
        path.write_text(path.read_text(encoding="utf-8") + "\n", encoding="utf-8")
        return result

    monkeypatch.setitem(RUNS, "complete_pairs", dataclasses.replace(declared, build=build))
    output = tmp_path / "new parent" / "runs"
    with pytest.raises(ValueError, match="Sensitivity-run input identity changed"):
        run(parent, output)
    assert not output.parent.exists()


def test_a_producer_changed_while_running_publishes_nothing(
    parent: SyntheticParent, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls = iter(range(100))
    monkeypatch.setattr(
        stage, "_producer", lambda _commit: {"code_commit": "d" * 40, "call": next(calls) > 1}
    )
    output = tmp_path / "new parent" / "runs"
    with pytest.raises(ValueError, match="Sensitivity-run producer changed"):
        run(parent, output)
    assert not output.parent.exists()


def test_a_failure_while_writing_removes_the_staging_directory(
    parent: SyntheticParent, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        stage, "_publish_directory", Mock(side_effect=OSError("publication failed"))
    )
    output = tmp_path / "new parent" / "runs"
    with pytest.raises(OSError, match="publication failed"):
        run(parent, output)
    assert not output.parent.exists()
    assert leftovers(tmp_path) == ["parent", "sources"]


def test_output_must_be_durable_and_disjoint_from_the_sources(parent: SyntheticParent) -> None:
    with (
        tempfile.TemporaryDirectory() as directory,
        pytest.raises(ValueError, match="durable output directory"),
    ):
        run(parent, Path(directory) / "runs")
    for inside in (
        parent.manifest.parent / "runs",
        parent.paths["taxa_matrix"].parent / "runs",
        ALIASES_PATH.parent / "runs",
    ):
        with pytest.raises(ValueError, match="disjoint from source bundles"):
            run(parent, inside)
        assert not inside.exists()


def test_producer_inventory_binds_this_package_and_its_methods_page() -> None:
    record = stage._producer(None)
    inventory = record["code_inventory"]
    for name in (
        "__main__",
        "conditions",
        "contrasts",
        "extended",
        "gate",
        "inputs",
        "joint",
        "ledger",
        "lineage",
        "oxygen",
        "regional",
        "runs",
        "stage",
    ):
        path = f"src/mtp/sensitivity_runs/{name}.py"
        assert inventory[path] == file_sha256(REPOSITORY / path)
    for path in (
        "src/mtp/condition_harmonization.py",
        "methods/condition_harmonization.md",
        "methods/condition_aliases.tsv",
        "methods/hiv_contrast_audit.tsv",
        "methods/sensitivity_oxygen_groups.json",
        "methods/trait_lists/headline_ten_phenotype.txt",
    ):
        assert inventory[path] == file_sha256(REPOSITORY / path)
    assert inventory["methods/sensitivity_runs.md"] == record["methods_sha256"]
    assert record["methods_sha256"] == file_sha256(REPOSITORY / "methods" / "sensitivity_runs.md")
    assert record["implementation_sha256"] == canonical_sha256(inventory)
    with pytest.raises(ValueError, match="Requested code commit differs"):
        stage._producer("0" * 40)


def arguments() -> list[str]:
    return [
        "--three-test-run",
        "parent/three_test_run.json",
        "--three-test-sha256",
        "a" * 64,
        "--comparison-run",
        "comparison/comparison_run.json",
        "--output",
        "runs",
    ]


def test_command_passes_the_declared_family_and_named_runs(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    records = {"site_strata": {"run_id": "sensitivity-fixture", "gate": {"status": GATE_PASSED}}}
    runner = Mock(return_value=records)
    monkeypatch.setattr(cli, "run_sensitivity", runner)
    assert (
        cli.main(
            [
                *arguments(),
                "--family-size",
                "7",
                "--run",
                "site_strata",
                "--code-commit",
                "b" * 40,
            ]
        )
        == 0
    )
    runner.assert_called_once_with(
        Path("parent/three_test_run.json"),
        Path("comparison/comparison_run.json"),
        Path("runs"),
        expected_sha256="a" * 64,
        family_size=7,
        runs=["site_strata"],
        declarations=default_declarations(),
        code_commit="b" * 40,
    )
    assert (
        capsys.readouterr().out == f"sensitivity-fixture: site_strata; gate {GATE_PASSED}; runs\n"
    )


def test_command_runs_every_declared_run_by_default(monkeypatch: pytest.MonkeyPatch) -> None:
    runner = Mock(return_value={})
    monkeypatch.setattr(cli, "run_sensitivity", runner)
    cli.main([*arguments(), "--family-size", "5"])
    assert runner.call_args.kwargs["runs"] is None
    assert runner.call_args.kwargs["code_commit"] is None


def test_command_passes_the_declared_condition_sets(monkeypatch: pytest.MonkeyPatch) -> None:
    runner = Mock(return_value={})
    monkeypatch.setattr(cli, "run_sensitivity", runner)
    sets = ["--condition-set", "min-studies:10", "--condition-set", "most-comparisons:7"]
    cli.main([*arguments(), "--family-size", "5", "--run", LEFT_OUT, *sets])
    declared = runner.call_args.kwargs["declarations"]
    assert [chosen.name for chosen in declared.condition_sets] == [
        "min-studies:10",
        "most-comparisons:7",
    ]


@pytest.mark.parametrize(
    "extra",
    [
        [],
        ["--family-size", "0"],
        ["--family-size", "-3"],
        ["--family-size", "many"],
        ["--family-size", "5", "--run", "leave_one_condition_out"],
        ["--family-size", "5", "--condition-set", "min-studies:0"],
        ["--family-size", "5", "--run", "site_strata", "--condition-set", "min-studies:10"],
    ],
)
def test_command_requires_a_valid_family_size_and_known_runs(
    monkeypatch: pytest.MonkeyPatch, extra: list[str]
) -> None:
    runner = Mock()
    monkeypatch.setattr(cli, "run_sensitivity", runner)
    with pytest.raises(SystemExit) as error:
        cli.main([*arguments(), *extra])
    assert error.value.code == 2
    runner.assert_not_called()


def test_parent_manifest_hash_is_an_explicit_required_input(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    runner = Mock()
    monkeypatch.setattr(cli, "run_sensitivity", runner)
    args = arguments()
    del args[2:4]
    with pytest.raises(SystemExit) as error:
        cli.main([*args, "--family-size", "5"])
    assert error.value.code == 2
    runner.assert_not_called()


def test_real_module_help_names_the_inputs_and_the_declared_runs() -> None:
    result = subprocess.run(
        [sys.executable, "-m", "mtp.sensitivity_runs", "--help"],
        check=True,
        capture_output=True,
        text=True,
        timeout=60,
    )
    for expected in (
        "--three-test-run",
        "--three-test-sha256",
        "--comparison-run",
        "--family-size",
        "--condition-set",
        "--output",
        *RUN_NAMES,
    ):
        assert expected in result.stdout


def test_just_recipe_forwards_arguments_with_spaces(tmp_path: Path) -> None:
    """Intercept only uv; execute the actual checked-out Justfile with its real shell."""
    tools = tmp_path / "intercepted tools"
    tools.mkdir()
    writer = tools / "capture recipe.py"
    writer.write_text(CAPTURE_SOURCE, encoding="utf-8")
    uv = tools / "uv"
    uv.write_text(
        "#!/bin/sh\n"
        "# Capture actual Justfile argument forwarding for #2952 (2026-12-20).\n"
        'exec "$MTP_SENSITIVITY_TEST_PYTHON" "$MTP_SENSITIVITY_TEST_WRITER" "$@"\n',
        encoding="utf-8",
    )
    uv.chmod(0o755)
    capture = tmp_path / "recipe capture.json"
    forwarded = [
        "--three-test-run",
        "parent with spaces/$(printf literal); three_test_run.json",
        "--three-test-sha256",
        "a" * 64,
        "--comparison-run",
        "comparison with spaces/comparison_run.json",
        "--family-size",
        "7",
        "--run",
        "site_strata",
        "--output",
        "sensitivity output with spaces",
    ]
    result = subprocess.run(
        ["just", "--justfile", str(REPOSITORY / "Justfile"), "sensitivity-runs", *forwarded],
        cwd=REPOSITORY,
        env={
            "PATH": os.pathsep.join([str(tools), os.environ.get("PATH", os.defpath)]),
            "MTP_SENSITIVITY_TEST_PYTHON": sys.executable,
            "MTP_SENSITIVITY_TEST_WRITER": str(writer),
            "MTP_SENSITIVITY_TEST_CAPTURE": str(capture),
        },
        capture_output=True,
        text=True,
        check=False,
        timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert json.loads(capture.read_text(encoding="utf-8")) == [
        "run",
        "python",
        "-m",
        "mtp.sensitivity_runs",
        *forwarded,
    ]
