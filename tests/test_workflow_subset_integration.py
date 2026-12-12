"""Raw-to-core subset and downstream provenance integration checks for #658."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest
import yaml

from mtp import contrast_orientation
from mtp.datamodel.workflow_pydantic import ArmRun, WorkflowRun
from mtp.paths import REPO_ROOT, file_sha256
from mtp.workflow.__main__ import build_parser, main
from mtp.workflow.arms import jed
from mtp.workflow.arms import runtime as arm_runtime
from mtp.workflow.arms.noel import build_commands
from mtp.workflow.arms.runtime import execute_arm, verify_arm
from mtp.workflow.arms.types import ArmContext, Command
from mtp.workflow.consumers import verify_consumer_record
from mtp.workflow.operations import OPERATIONS, validate_execution_product
from mtp.workflow.runtime import artifact_path, content_hash, execute_workflow, validate_run
from mtp.workflow.verification import verify_core_run

POPULATION = "disease_vs_healthy_tier1_2_subject_controls"
FIXTURE = REPO_ROOT / "tests/fixtures/workflow"
INPUTS = {
    "raw_dump": FIXTURE / "contrast_population.csv",
    "kg_edges": FIXTURE / "merged-kg_edges.tsv",
    "kg_nodes": FIXTURE / "merged-kg_nodes.tsv",
}


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@pytest.fixture
def fixture_direction_contract(monkeypatch: pytest.MonkeyPatch) -> None:
    """Exercise a declared direction-aware CLI with real fixture subprocesses."""
    monkeypatch.setattr(
        arm_runtime,
        "DIRECTION_REQUIRED_SCRIPTS",
        arm_runtime.DIRECTION_REQUIRED_SCRIPTS
        | {"scripts/adhoc/issue843_direction_test_command.py"},
    )


@pytest.fixture(scope="module")
def cores(tmp_path_factory: pytest.TempPathFactory) -> dict[str, WorkflowRun]:
    output = tmp_path_factory.mktemp("subset-core")
    return {
        name: execute_workflow(
            REPO_ROOT / "workflows" / spec,
            INPUTS,
            output / name,
            OPERATIONS,
            parameter_overrides={
                "source_mode": "fixture",
                **({"contrast_population": population} if name == "subset" else {}),
            },
            validator=validate_execution_product,
            repository_root=REPO_ROOT,
        )
        for name, spec, population in (
            ("default", "bugsigdb_core.yaml", "all_paired"),
            ("subset", "bugsigdb_core_subset.yaml", POPULATION),
        )
    }


def test_historical_selection_uses_producer_hash_and_replays_current_decisions(
    cores: dict[str, WorkflowRun], monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    selected = cores["subset"]
    original = Path(contrast_orientation.__file__)
    updated = tmp_path / original.name
    updated.write_bytes(original.read_bytes() + b"\n# Later reporting change.\n")
    monkeypatch.setattr(contrast_orientation, "__file__", str(updated))
    assert verify_core_run(Path(selected.manifest_path)) == selected

    monkeypatch.setattr(contrast_orientation, "CLASSIFIER_VERSION", "different-classifier")
    with pytest.raises(ValueError, match="audit differs"):
        verify_core_run(Path(selected.manifest_path))


def test_subset_retains_source_background_and_exact_oriented_profile_values(
    cores: dict[str, WorkflowRun],
) -> None:
    original, selected = cores["default"], cores["subset"]
    assert verify_core_run(Path(selected.manifest_path)) == selected
    assert original.contrast_population == "all_paired"
    assert original.direction_basis == "group_1_vs_group_0"
    assert selected.contrast_population == POPULATION
    assert selected.direction_basis == "disease_vs_comparison"
    for product in ("taxa_matrix", "feature_metadata", "feature_catalog"):
        assert file_sha256(artifact_path(original, product)) == file_sha256(
            artifact_path(selected, product)
        )
    experiments = _rows(artifact_path(selected, "experiments"))
    assert {row["experiment_id"] for row in experiments} == {"bsdb:1-1", "bsdb:1-2"}
    reversed_metadata = next(row for row in experiments if row["experiment_id"] == "bsdb:1-2")
    assert reversed_metadata["group_1_name"] == "Healthy controls"
    for product in ("count_profiles", "ora_profiles"):
        native = {
            (row["study_id"], row["experiment_id"], row["inc_dec"]): row
            for row in _rows(artifact_path(original, product))
        }
        projected = _rows(artifact_path(selected, product))
        assert len(projected) == 4
        for row in projected:
            direction = row["inc_dec"]
            if row["experiment_id"] == "bsdb:1-2":
                direction = {"inc": "dec", "dec": "inc"}[direction]
            before = native[(row["study_id"], row["experiment_id"], direction)]
            assert row == {**before, "inc_dec": row["inc_dec"]}
    audit = json.loads(artifact_path(selected, "contrast_selection").read_text())
    assert audit["reversed_experiments"] == [{"study_id": "bsdb:1", "experiment_id": "bsdb:1-2"}]
    assert audit["counts"]["source"]["experiments"] > audit["counts"]["selected"]["experiments"]
    assert file_sha256(artifact_path(original, "reported_taxa")) == file_sha256(
        artifact_path(selected, "source_reported_taxa")
    )


def test_jed_coverage_cli_consumes_the_real_verified_subset(
    cores: dict[str, WorkflowRun], tmp_path: Path
) -> None:
    """No mocked verifier: the CLI's native record binds the already oriented core (#1344)."""
    core = cores["subset"]
    output = tmp_path / "coverage-from-real-core"
    subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "scripts/create_taxa_coverage_histogram.py"),
            "--core-run",
            core.manifest_path,
            "--output-dir",
            str(output),
            "--contrast-population",
            POPULATION,
            "--direction-basis",
            "disease_vs_comparison",
            "--tables-only",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    record = verify_consumer_record(output / "core_consumption.json")
    assert record.run_id == core.run_id
    assert record.run_manifest_path == core.manifest_path
    assert {"reported_taxa", "kg_edges", "kg_nodes"} <= set(record.product_ids)
    assert record.feature_policy == "include_mediadive"
    summary = _rows(output / "profile_trait_mapping_summary.tsv")
    key_fields = ("study_id", "experiment_id", "inc_dec")
    observed = {tuple(row[field] for field in key_fields): row for row in summary}
    native = _rows(artifact_path(core, "count_profiles"))
    expected = {tuple(row[field] for field in key_fields): row for row in native}
    assert len(observed) == len(summary) == 4
    assert observed.keys() == expected.keys()
    for key, row in expected.items():
        assert int(observed[key]["mapped_trait_count"]) == sum(
            int(value) > 0 for column, value in row.items() if column not in key_fields
        )
    provenance = json.loads((output / "provenance.json").read_text())
    assert provenance["population"]["contrast_filter"] == POPULATION
    assert provenance["population"]["direction_basis"] == "disease_vs_comparison"
    assert "kg_provenance" not in provenance["inputs"]
    assert provenance["inputs"]["profiles"]["sha256"] == file_sha256(
        artifact_path(core, "count_profiles")
    )


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("contrast_population", "all_paired"),
        ("contrast_population", "case_vs_control_subject"),
        ("contrast_population", None),
        ("direction_basis", "group_1_vs_group_0"),
        ("direction_basis", None),
    ],
)
def test_core_record_cannot_relabel_its_executed_population(
    cores: dict[str, WorkflowRun], field: str, value: str | None
) -> None:
    path = Path(cores["subset"].manifest_path)
    original = path.read_bytes()
    changed = json.loads(original)
    changed[field] = value
    try:
        path.write_text(json.dumps(changed))
        with pytest.raises(ValueError, match="contrast population or direction basis"):
            validate_run(path)
    finally:
        path.write_bytes(original)


def test_nondefault_parameter_cannot_label_an_unfiltered_execution(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="Undeclared parameter overrides"):
        execute_workflow(
            REPO_ROOT / "workflows/bugsigdb_core.yaml",
            INPUTS,
            tmp_path / "runs",
            OPERATIONS,
            parameter_overrides={"source_mode": "fixture", "contrast_population": POPULATION},
            validator=validate_execution_product,
        )
    assert not (tmp_path / "runs").exists()


def test_declared_population_requires_an_actual_selection_stage(tmp_path: Path) -> None:
    definition = yaml.safe_load((REPO_ROOT / "workflows/bugsigdb_core.yaml").read_text())
    definition["parameters"].append({"name": "contrast_population", "default": POPULATION})
    definition["steps"][0]["parameters"].append("contrast_population")
    spec = tmp_path / "mislabelled.yaml"
    spec.write_text(yaml.safe_dump(definition))
    with pytest.raises(ValueError, match="requires the subset selection contract"):
        execute_workflow(spec, INPUTS, tmp_path / "runs", OPERATIONS)
    assert not (tmp_path / "runs").exists()


@pytest.mark.parametrize(
    "mutation",
    [
        "selected_background",
        "matrix_reads_selected_taxa",
        "exports_read_selected_studies",
        "unverified_source_studies",
        "unverified_source_taxa",
        "missing_source_identity",
        "wrong_ingest_operation",
        "incomplete_feature_lineage",
    ],
)
def test_subset_requires_full_source_background_before_execution(
    tmp_path: Path, mutation: str
) -> None:
    definition = yaml.safe_load((REPO_ROOT / "workflows/bugsigdb_core_subset.yaml").read_text())
    steps = {step["id"]: step for step in definition["steps"]}
    products = {product["id"]: product for product in definition["products"]}
    if mutation in {"selected_background", "matrix_reads_selected_taxa"}:
        steps["taxa_matrix"].update(
            operation="taxa_matrix", inputs=["reported_taxa", "kg_edges", "kg_nodes"]
        )
        if mutation == "selected_background":
            removed = set(steps["source_export_tables"]["outputs"])
            definition["steps"].remove(steps["source_export_tables"])
            definition["products"] = [
                product for product in definition["products"] if product["id"] not in removed
            ]
    elif mutation == "exports_read_selected_studies":
        steps["source_export_tables"]["inputs"] = ["studies"]
    elif mutation == "unverified_source_studies":
        products["source_studies"]["kind"] = "structural"
    elif mutation == "unverified_source_taxa":
        products["source_reported_taxa"]["kind"] = "structural"
    elif mutation == "missing_source_identity":
        definition["steps"].remove(steps["identify_sources"])
        definition["products"].remove(products["source_identity"])
        definition["parameters"] = [
            parameter
            for parameter in definition["parameters"]
            if parameter["name"] != "source_mode"
        ]
        steps["ingest"].pop("depends_on")
    elif mutation == "wrong_ingest_operation":
        steps["ingest"]["operation"] = "ingest"
    elif mutation == "incomplete_feature_lineage":
        steps["feature_catalog"]["inputs"] = ["feature_metadata"]
    spec = tmp_path / "invalid-background.yaml"
    spec.write_text(yaml.safe_dump(definition))

    with pytest.raises(ValueError, match="requires the full-source background contract"):
        execute_workflow(
            spec,
            INPUTS,
            tmp_path / "runs",
            OPERATIONS,
            parameter_overrides={"contrast_population": POPULATION},
            validator=validate_execution_product,
        )
    assert not (tmp_path / "runs").exists()


def test_serialized_subset_cannot_redeclare_a_selected_taxa_background(
    cores: dict[str, WorkflowRun],
) -> None:
    path = Path(cores["subset"].manifest_path)
    original = path.read_bytes()
    changed = json.loads(original)
    matrix = next(
        step for step in changed["definition"]["steps"] if step["operation"] == "source_taxa_matrix"
    )
    matrix.update(operation="taxa_matrix", inputs=["reported_taxa", "kg_edges", "kg_nodes"])
    changed["definition_sha256"] = content_hash(changed["definition"])
    try:
        path.write_text(json.dumps(changed))
        with pytest.raises(ValueError, match="requires the full-source background contract"):
            validate_run(path)
    finally:
        path.write_bytes(original)


def test_subset_fixture_cli_executes_the_complete_selection_graph(tmp_path: Path) -> None:
    assert (
        main(["fixture", "--output-root", str(tmp_path), "--contrast-population", POPULATION]) == 0
    )
    manifests = list(tmp_path.glob("run-*/run.json"))
    assert len(manifests) == 1
    run = verify_core_run(manifests[0])
    assert run.contrast_population == POPULATION
    assert len(_rows(artifact_path(run, "experiments"))) == 2


@pytest.mark.parametrize("source", [[], ["fixture"]])
def test_rerun_core_accepts_population_without_optional_source_position(source: list[str]) -> None:
    args = build_parser().parse_args(
        [
            "prepare-core",
            "/out",
            "/raw",
            "/edges",
            "/nodes",
            *source,
            "--contrast-population",
            POPULATION,
        ]
    )
    assert args.contrast_population == POPULATION
    assert args.source_mode == ("fixture" if source else "pinned")


@pytest.mark.parametrize("arm", ["jed", "noel", "ilyas"])
def test_each_arm_inherits_and_verifies_subset_identity(
    cores: dict[str, WorkflowRun], tmp_path: Path, arm: str
) -> None:
    core = cores["subset"]
    product = "ora_profiles" if arm == "ilyas" else "count_profiles"

    def plan(context: ArmContext) -> list[Command]:
        assert context.contrast_population == POPULATION
        assert context.direction_basis == "disease_vs_comparison"
        source, output = context.products[product], context.output / "observed.tsv"
        return [
            Command(
                "observe_subset",
                (
                    sys.executable,
                    str(REPO_ROOT / "scripts/adhoc/issue658_arm_test_command.py"),
                    "--input",
                    str(source),
                    "--output",
                    str(output),
                ),
                (source,),
                (output,),
            )
        ]

    result = execute_arm(arm, Path(core.manifest_path), tmp_path / arm, plan, figures=False)
    assert result.contrast_population == POPULATION
    assert result.direction_basis == "disease_vs_comparison"
    assert verify_arm(Path(result.manifest_path)) == result
    changed = json.loads(Path(result.manifest_path).read_text())
    changed["contrast_population"] = "all_paired"
    Path(result.manifest_path).write_text(json.dumps(changed))
    with pytest.raises(ValueError, match="Arm contrast population"):
        verify_arm(Path(result.manifest_path))


@pytest.mark.parametrize(
    ("core_name", "direction_basis"),
    [("default", "group_1_vs_group_0"), ("subset", "disease_vs_comparison")],
)
def test_jed_taxa_guild_heatmap_gets_its_core_direction_basis(
    cores: dict[str, WorkflowRun], tmp_path: Path, core_name: str, direction_basis: str
) -> None:
    """The arm runtime reads the basis from the core and the jed plan passes it to the
    taxa-guild heatmap, so an all-paired core's figure says Group 1 vs Group 0 and a
    subset's says disease vs comparison (#795, #840)."""
    core = cores[core_name]
    passed: list[str] = []

    def plan(context: ArmContext) -> list[Command]:
        heatmap = next(
            command
            for command in jed.build_commands(replace(context, figures=True))
            if command.id == "taxa_guild_heatmap"
        )
        passed.append(heatmap.argv[heatmap.argv.index("--direction-basis") + 1])
        source, output = context.products["count_profiles"], context.output / "observed.tsv"
        return [
            Command(
                "observe_core",
                (
                    sys.executable,
                    str(REPO_ROOT / "scripts/adhoc/issue658_arm_test_command.py"),
                    "--input",
                    str(source),
                    "--output",
                    str(output),
                ),
                (source,),
                (output,),
            )
        ]

    result = execute_arm("jed", Path(core.manifest_path), tmp_path / "jed", plan, figures=False)
    assert passed == [direction_basis]
    assert result.direction_basis == direction_basis


@pytest.fixture(scope="module")
def direction_arms(
    cores: dict[str, WorkflowRun], tmp_path_factory: pytest.TempPathFactory
) -> dict[str, ArmRun]:
    def plan(context: ArmContext) -> list[Command]:
        source, output = context.products["count_profiles"], context.output / "observed.tsv"
        return [
            Command(
                "observe_direction",
                (
                    sys.executable,
                    str(REPO_ROOT / "scripts/adhoc/issue843_direction_test_command.py"),
                    "--input",
                    str(source),
                    "--output",
                    str(output),
                    "--direction-basis",
                    context.direction_basis,
                ),
                (source,),
                (output,),
            )
        ]

    root = tmp_path_factory.mktemp("direction-arms")
    return {
        name: execute_arm("jed", Path(core.manifest_path), root / name, plan, figures=False)
        for name, core in cores.items()
    }


@pytest.mark.parametrize("core_name", ["default", "subset"])
@pytest.mark.parametrize("form", ["split", "equals", "abbreviated", "repeated"])
@pytest.mark.parametrize("matches_core", [False, True])
@pytest.mark.usefixtures("fixture_direction_contract")
def test_verify_arm_checks_effective_recorded_direction_basis(
    direction_arms: dict[str, ArmRun], core_name: str, form: str, matches_core: bool
) -> None:
    """A recomputed plan hash cannot legitimize a direction inconsistent with the core."""
    record = direction_arms[core_name]
    path = Path(record.manifest_path)
    original = path.read_bytes()
    changed = json.loads(original)
    basis = str(record.direction_basis)
    opposite = "disease_vs_comparison" if basis == "group_1_vs_group_0" else "group_1_vs_group_0"
    effective = basis if matches_core else opposite
    options = {
        "split": ["--direction-basis", effective],
        "equals": [f"--direction-basis={effective}"],
        "abbreviated": ["--direction-b", effective],
        "repeated": ["--direction-basis", opposite, "--direction-basis", effective],
    }[form]
    changed["plan"][0]["argv"] = changed["plan"][0]["argv"][:-2] + options
    changed["plan_sha256"] = content_hash(changed["plan"])
    path.write_text(json.dumps(changed))
    try:
        if matches_core:
            assert verify_arm(path).direction_basis == basis
        else:
            with pytest.raises(ValueError, match=r"direction basis.*core"):
                verify_arm(path)
    finally:
        path.write_bytes(original)


@pytest.mark.parametrize("options", [["--direction-basis"], ["--direction-basis=invalid"]])
def test_verify_arm_rejects_malformed_recorded_direction_basis(
    direction_arms: dict[str, ArmRun], options: list[str]
) -> None:
    path = Path(direction_arms["subset"].manifest_path)
    original = path.read_bytes()
    changed = json.loads(original)
    changed["plan"][0]["argv"] = changed["plan"][0]["argv"][:-2] + options
    changed["plan_sha256"] = content_hash(changed["plan"])
    path.write_text(json.dumps(changed))
    try:
        with pytest.raises(ValueError, match="invalid direction-basis arguments"):
            verify_arm(path)
    finally:
        path.write_bytes(original)


@pytest.mark.parametrize("core_name", ["default", "subset"])
def test_arm_execution_rejects_wrong_direction_before_publishing_outputs(
    cores: dict[str, WorkflowRun], tmp_path: Path, core_name: str
) -> None:
    def plan(context: ArmContext) -> list[Command]:
        source, output = context.products["count_profiles"], context.output / "observed.tsv"
        wrong = (
            "disease_vs_comparison"
            if context.direction_basis == "group_1_vs_group_0"
            else "group_1_vs_group_0"
        )
        return [
            Command(
                "wrong_direction",
                (
                    sys.executable,
                    str(REPO_ROOT / "scripts/adhoc/issue843_direction_test_command.py"),
                    "--input",
                    str(source),
                    "--output",
                    str(output),
                    "--direction-basis",
                    wrong,
                ),
                (source,),
                (output,),
            )
        ]

    output = tmp_path / "rejected-arm"
    with pytest.raises(ValueError, match=r"direction basis.*core"):
        execute_arm("jed", Path(cores[core_name].manifest_path), output, plan, figures=False)
    assert not output.exists()


@pytest.mark.parametrize("core_name", ["default", "subset"])
@pytest.mark.parametrize("git_dirty", [False, True])
@pytest.mark.parametrize(
    "script", ["create_taxa_guild_heatmap.py", "create_study_trait_profile_heatmap.py"]
)
def test_verify_arm_rejects_missing_required_heatmap_direction(
    direction_arms: dict[str, ArmRun], core_name: str, script: str, git_dirty: bool
) -> None:
    """Deleting an entrypoint's required option is not an option-free historical step."""
    path = Path(direction_arms[core_name].manifest_path)
    original = path.read_bytes()
    changed = json.loads(original)
    changed["git_dirty"] = git_dirty
    argv = changed["plan"][0]["argv"][:-2]
    argv[1] = str(REPO_ROOT / "scripts" / script)
    changed["plan"][0]["argv"] = argv
    changed["plan_sha256"] = content_hash(changed["plan"])
    path.write_text(json.dumps(changed))
    try:
        with pytest.raises(ValueError, match=r"required.*--direction-basis") as rejected:
            verify_arm(path)
        assert direction_arms[core_name].git_commit in str(rejected.value)
        assert "docs/workflow.md" in str(rejected.value)
        assert "original checkout" in str(rejected.value)
        assert f"git_dirty={git_dirty}" in str(rejected.value)
        if git_dirty:
            assert "commit alone cannot reproduce" in str(rejected.value)
            assert "original modified code" in str(rejected.value)
    finally:
        path.write_bytes(original)


@pytest.mark.parametrize("option", ["--d", "--di"])
def test_profile_direction_verification_preserves_full_parser_ambiguity(
    direction_arms: dict[str, ArmRun], option: str
) -> None:
    record = direction_arms["subset"]
    path = Path(record.manifest_path)
    original = path.read_bytes()
    script = REPO_ROOT / "scripts/create_study_trait_profile_heatmap.py"
    actual = subprocess.run(
        [sys.executable, str(script), option, str(record.direction_basis)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert actual.returncode == 2
    assert "ambiguous option" in actual.stderr
    changed = json.loads(original)
    argv = changed["plan"][0]["argv"]
    argv[1], argv[-2] = str(script), option
    changed["plan_sha256"] = content_hash(changed["plan"])
    path.write_text(json.dumps(changed))
    try:
        with pytest.raises(ValueError, match="ambiguous option"):
            verify_arm(path)
    finally:
        path.write_bytes(original)


@pytest.mark.parametrize("core_name", ["default", "subset"])
@pytest.mark.parametrize(
    "script", ["create_taxa_guild_heatmap.py", "create_study_trait_profile_heatmap.py"]
)
@pytest.mark.parametrize("tamper", ["unknown", "terminator", "case_missing", "case_abbreviated"])
def test_rehashed_record_cannot_hide_non_executable_heatmap_arguments(
    direction_arms: dict[str, ArmRun], core_name: str, script: str, tamper: str
) -> None:
    record = direction_arms[core_name]
    path = Path(record.manifest_path)
    original = path.read_bytes()
    changed = json.loads(original)
    basis = str(record.direction_basis)
    opposite = "disease_vs_comparison" if basis == "group_1_vs_group_0" else "group_1_vs_group_0"
    argv = [sys.executable, str(REPO_ROOT / "scripts" / script), "--direction-basis", basis]
    if tamper == "unknown":
        argv.append("--bogus-option")
    elif tamper == "terminator":
        argv.extend(["--", "--direction-basis", opposite])
    else:
        argv[1] = str(REPO_ROOT / "scripts" / script.replace("create_", "Create_", 1))
        argv[2:] = [] if tamper == "case_missing" else ["--direction-b", opposite]
    changed["plan"][0]["argv"] = argv
    changed["plan_sha256"] = content_hash(changed["plan"])
    path.write_text(json.dumps(changed))
    try:
        message = (
            "canonical script path" if tamper.startswith("case_") else "unrecognized arguments"
        )
        with pytest.raises(ValueError, match=message):
            verify_arm(path)
    finally:
        path.write_bytes(original)
    assert verify_arm(path).direction_basis == record.direction_basis


@pytest.mark.parametrize("direction", ["all", "inc", "dec"])
def test_direction_projection_preserves_other_entrypoint_options(direction: str) -> None:
    script = REPO_ROOT / "scripts/create_condition_trait_module_heatmap.py"
    arguments = [sys.executable, str(script), "--direction", direction]
    command = Command("condition_modules", tuple(arguments), (), ())
    assert arm_runtime._step_direction_basis(command, REPO_ROOT) is None


def test_noel_plan_consumes_selection_evidence_for_already_oriented_core(
    cores: dict[str, WorkflowRun], tmp_path: Path
) -> None:
    core = cores["subset"]
    context = ArmContext(
        repository=REPO_ROOT,
        manifest=Path(core.manifest_path),
        output=tmp_path,
        inputs=tmp_path / "inputs",
        products={
            item.product_id: artifact_path(core, item.product_id) for item in core.artifacts or []
        },
        code_commit="fixture",
        replicates=1,
        seed=182,
        figures=False,
        contrast_population=POPULATION,
    )
    command = next(item for item in build_commands(context) if item.id == "contrast_orientation")
    assert "mtp.workflow.orientation_assessment" in command.argv
    assert command.argv[command.argv.index("--population") + 1] == POPULATION
    for name in ("contrast_selection", "studies", "source_studies"):
        assert context.products[name] in command.inputs
