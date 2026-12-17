"""Reject supplied-root layout errors before workflow writes (#1817).

These bounded routing tests stub scientific verification, but use real portable
path checks. The comparison suite separately verifies complete runs and retries.
"""

from __future__ import annotations

import importlib
import importlib.metadata
import importlib.util
import re
import sys
from dataclasses import dataclass, replace
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

from mtp import integrated_evidence, provenance_paths
from mtp.datamodel.workflow_pydantic import WorkflowRun
from mtp.paths import file_sha256
from mtp.workflow import comparison
from mtp.workflow.arms import runtime
from mtp.workflow.arms.types import ArmContext, Command
from workflow_provenance_fixtures import routing_core, routing_receipt


@dataclass(frozen=True)
class Inputs:
    root: Path
    manifests: dict[str, Path]
    pooled: Path
    products: dict[str, Path]
    evidence: dict[tuple[str, str, str], Path]

    def known_sources(self) -> tuple[Path, ...]:
        return (
            *self.manifests.values(),
            self.pooled,
            *self.products.values(),
            *self.evidence.values(),
        )


@pytest.fixture
def inputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Inputs:
    root = tmp_path / "source-bundle"
    manifests = {name: root / f"{name}.json" for name in ("core", "noel", "jed", "ilyas")}
    pooled = root / "pooled.tsv"
    products = {
        "count_profiles": root / "core-products/count.tsv",
        "ora_profiles": root / "core-products/ora.tsv",
        "experiments": root / "core-products/experiments.tsv",
        "raw_dump": root / "core-products/full_dump.csv",
        "kg_edges": root / "core-products/edges.tsv",
        "kg_nodes": root / "core-products/nodes.tsv",
    }
    keys = {
        *((arm, step, name) for _, arm, step, name in comparison.ARM_EVIDENCE_INPUTS),
        *comparison.CALIBRATION_SOURCES,
        ("jed", "composition", "core_consumption.json"),
    }
    evidence = {(arm, step, name): root / arm / step / name for arm, step, name in keys}
    value = Inputs(root, manifests, pooled, products, evidence)
    for path in value.known_sources():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("synthetic routing input\n", encoding="utf-8")
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    core = routing_core(manifests["core"], products)
    arms = {
        path: SimpleNamespace(
            arm=name,
            core_run_id=core.run_id,
            core_manifest_sha256=file_sha256(manifests["core"]),
            contrast_population=core.contrast_population,
            direction_basis=core.direction_basis,
        )
        for name, path in manifests.items()
        if name != "core"
    }

    def checked_core(path: Path, *, expected_sha256: str | None = None) -> WorkflowRun:
        assert expected_sha256 == file_sha256(path)
        return core

    def checked_arm(path: Path, *, expected_sha256: str | None = None) -> SimpleNamespace:
        assert expected_sha256 == file_sha256(path)
        return arms[path]

    monkeypatch.setattr(comparison, "verify_core_run", checked_core)
    monkeypatch.setattr(comparison, "verify_arm", checked_arm)
    monkeypatch.setattr(comparison, "_verify_consumer_record_with_core", routing_receipt)
    monkeypatch.setattr(comparison, "artifact_path", lambda _run, product: products[product])
    monkeypatch.setattr(
        comparison, "recorded_output", lambda arm, step, name: evidence[(arm.arm, step, name)]
    )
    for name in (
        "noel_calibration_verdict",
        "jed_calibration_verdict",
        "shared_basis_ledger",
        "core_analysis_bases",
    ):
        monkeypatch.setattr(comparison, name, lambda *_args: None)
    bundle = SimpleNamespace(manifest=manifests["core"], run=core, path=products.__getitem__)
    monkeypatch.setattr(runtime, "open_core_bundle", lambda *_args, **_kwargs: bundle)
    monkeypatch.setattr(runtime, "preflight_consumer_outputs", lambda *_args, **_kwargs: None)
    for module in (comparison, runtime):
        monkeypatch.setattr(module, "repository_state", lambda _root: ("a" * 40, False))
    return value


def bad_root(kind: str, inputs: Inputs, boundary: Path) -> Path:
    if kind == "missing":
        return boundary / "missing-root"
    if kind == "file":
        return inputs.pooled
    if kind == "home":
        return Path.home()
    if kind == "temporary-boundary":
        return boundary
    if kind == "filesystem-root":
        return Path(boundary.anchor)
    assert kind == "excludes-sources"
    excluded = inputs.root / "unrelated-directory"
    excluded.mkdir()
    return excluded


def producer_refusal(record: Path, sources: tuple[Path, ...], root: Path) -> str:
    with pytest.raises(
        ValueError,
        match=r"^(?:--provenance-root|Provenance root|The filesystem root|Source is outside)",
    ) as stopped:
        provenance_paths.PortablePaths.create(record, sources, root=root)
    return str(stopped.value)


def invoke_comparison(inputs: Inputs, output: Path, root: Path, *, generated: bool = False) -> None:
    comparison.execute_comparison_run(
        inputs.manifests["core"],
        inputs.manifests["noel"],
        inputs.manifests["jed"],
        inputs.manifests["ilyas"],
        output,
        arm1_pooled_stats=None if generated else inputs.pooled,
        provenance_root=root,
    )


class ReachedNextStage(Exception):
    """A valid retry reached the real wrapper's next stage, without scientific work."""


@pytest.mark.parametrize("workflow", ["comparison", "noel"])
def test_workflow_metadata_preflight_receives_verified_core_identities(
    inputs: Inputs,
    monkeypatch: pytest.MonkeyPatch,
    workflow: str,
) -> None:
    """Route verified identities into the semantic reader, before output creation."""
    output = inputs.root / f"{workflow}-metadata-output"
    seen: list[tuple[Path, Path, Path]] = []

    def capture(
        _args: object,
        *,
        profile_input: Path,
        experiments_input: Path,
        full_dump_input: Path,
        supplied: object,
    ) -> dict[str, integrated_evidence.AssessmentStatus]:
        seen.append((profile_input, experiments_input, full_dump_input))
        assert profile_input == inputs.products["count_profiles"]
        assert experiments_input == inputs.products["experiments"]
        assert full_dump_input == inputs.products["raw_dump"]
        assert isinstance(supplied, dict)
        raise ReachedNextStage

    def planner(context: ArmContext) -> list[Command]:
        # The semantic reader is intercepted; no status or science is fabricated.
        return [
            Command(
                "integrated_evidence",
                (
                    sys.executable,
                    "-m",
                    "mtp.integrated_evidence",
                    "--core-run",
                    str(context.manifest),
                    "--coverage-status",
                    str(context.products["experiments"]),
                ),
                (context.manifest, context.products["experiments"]),
                (output / "integrated_evidence/result.tsv",),
            )
        ]

    monkeypatch.setattr(integrated_evidence, "_read_assessment_statuses", capture)

    def invoke() -> None:
        if workflow == "comparison":
            invoke_comparison(inputs, output, inputs.root)
        else:
            runtime.execute_arm(
                "noel",
                inputs.manifests["core"],
                output,
                planner,
                provenance_root=inputs.root,
            )

    try:
        with pytest.raises(ReachedNextStage):
            invoke()
    except TypeError as error:
        raise AssertionError(
            "Every workflow must forward the required verified identity paths"
        ) from error
    assert seen == [
        (
            inputs.products["count_profiles"],
            inputs.products["experiments"],
            inputs.products["raw_dump"],
        )
    ]
    assert not output.exists()


@pytest.mark.parametrize("workflow", ["comparison", "noel"])
@pytest.mark.parametrize(
    "kind",
    ["missing", "file", "home", "temporary-boundary", "filesystem-root", "excludes-sources"],
)
def test_invalid_supplied_root_leaves_no_output_and_allows_a_retry(
    inputs: Inputs,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    workflow: str,
    kind: str,
) -> None:
    output = (
        tmp_path / "comparison-output" if workflow == "comparison" else inputs.root / "noel-output"
    )
    supplied = bad_root(kind, inputs, tmp_path)
    record = output / "integrated_evidence/integrated_evidence_provenance.json"
    expected = producer_refusal(record, inputs.known_sources(), supplied)
    allowed = False
    reached: list[Path | None] = []
    processes: list[str] = []

    def planner(context: ArmContext) -> list[Command]:
        assert allowed, "An invalid supplied root reached the Noel planner"
        reached.append(context.provenance_root)
        raise ReachedNextStage

    def integrated(arguments: list[str]) -> int:
        assert allowed, "An invalid supplied root reached the integrated producer"
        index = arguments.index("--provenance-root")
        reached.append(Path(arguments[index + 1]))
        raise ReachedNextStage

    async def forbidden_process(*_args: object) -> int:
        processes.append("process")
        raise AssertionError("The root-layout test must not launch any subprocess")

    monkeypatch.setattr(integrated_evidence, "main", integrated)
    monkeypatch.setattr(comparison, "_exec_command", forbidden_process)
    monkeypatch.setattr(runtime, "_run_process", forbidden_process)

    def invoke(root: Path) -> None:
        if workflow == "comparison":
            invoke_comparison(inputs, output, root)
        else:
            runtime.execute_arm(
                "noel", inputs.manifests["core"], output, planner, provenance_root=root
            )

    with pytest.raises(ValueError, match=f"^{re.escape(expected)}$") as stopped:
        invoke(supplied)
    assert str(stopped.value) == expected
    assert not output.exists()
    assert reached == []
    assert processes == []

    allowed = True
    try:
        with pytest.raises(ReachedNextStage):
            invoke(inputs.root)
    except (ValueError, OSError) as error:
        raise AssertionError("The corrected root must allow retrying the same output") from error
    assert reached == [inputs.root.resolve()]
    assert processes == []
    if workflow == "comparison":
        assert list(output.iterdir()) == []
    else:
        assert not output.exists()


@pytest.mark.parametrize("kind", ["missing", "excludes-generated-source"])
def test_generated_pooled_source_is_checked_before_creating_or_running_anything(
    inputs: Inputs, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, kind: str
) -> None:
    output = tmp_path / "outside-comparison"
    supplied = tmp_path / "missing-root" if kind == "missing" else inputs.root
    planned = output / "arm1_pooled_stats/trait_profile_paired_contrast_trait_stats_pooled.tsv"
    record = output / "integrated_evidence/integrated_evidence_provenance.json"
    expected = producer_refusal(record, (*inputs.known_sources(), planned), supplied)
    calls: list[str] = []

    async def forbidden_generator(*_args: object) -> int:
        calls.append("generator")
        raise AssertionError("Invalid root must be refused before generating pooled statistics")

    monkeypatch.setattr(comparison, "_exec_command", forbidden_generator)
    with pytest.raises(ValueError, match=f"^{re.escape(expected)}$") as stopped:
        invoke_comparison(inputs, output, supplied, generated=True)
    assert str(stopped.value) == expected
    assert calls == []
    assert not output.exists()
    assert not planned.exists()


@pytest.mark.parametrize(
    "category", ["core-product", "arm-evidence", "assessment", "manual-pooled"]
)
def test_comparison_checks_each_source_category_before_writing(
    inputs: Inputs, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, category: str
) -> None:
    outside = tmp_path / "external" / "single-source.tsv"
    outside.parent.mkdir()
    outside.write_text("synthetic external source\n", encoding="utf-8")
    if category == "core-product":
        inputs.products["ora_profiles"] = outside
    elif category == "arm-evidence":
        _, arm, step, name = comparison.ARM_EVIDENCE_INPUTS[0]
        inputs.evidence[(arm, step, name)] = outside
    elif category == "assessment":
        # Jed's sensitivity status is located only through the assessment selector.
        inputs.evidence[("jed", "composition_sensitivity", "sensitivity_status.json")] = outside
    else:
        inputs = replace(inputs, pooled=outside)
    output = tmp_path / "comparison-output"
    record = output / "integrated_evidence/integrated_evidence_provenance.json"
    expected = producer_refusal(record, inputs.known_sources(), inputs.root)
    reached: list[str] = []

    def forbidden_integrated(_arguments: list[str]) -> int:
        reached.append("integrated")
        raise AssertionError("An outside source must be rejected before the producer")

    async def forbidden_generator(*_args: object) -> int:
        reached.append("generator")
        raise AssertionError("An outside source must be rejected before a subprocess")

    monkeypatch.setattr(integrated_evidence, "main", forbidden_integrated)
    monkeypatch.setattr(comparison, "_exec_command", forbidden_generator)
    with pytest.raises(ValueError, match=f"^{re.escape(expected)}$") as stopped:
        invoke_comparison(inputs, output, inputs.root)
    assert str(stopped.value) == expected
    assert reached == []
    assert not output.exists()


@pytest.mark.parametrize("category", ["output", "core-product"])
def test_noel_checks_output_and_core_products_before_planning(
    inputs: Inputs, tmp_path: Path, category: str
) -> None:
    output = inputs.root / "noel-output"
    if category == "output":
        output = tmp_path / "outside-noel-output"
    else:
        outside = tmp_path / "external" / "single-core-product.tsv"
        outside.parent.mkdir()
        outside.write_text("synthetic external core product\n", encoding="utf-8")
        inputs.products["ora_profiles"] = outside
    record = output / "integrated_evidence/integrated_evidence_provenance.json"
    expected = producer_refusal(record, (*inputs.known_sources(), output), inputs.root)
    reached: list[str] = []

    def forbidden_planner(_context: ArmContext) -> list[Command]:
        reached.append("planner")
        raise AssertionError("An outside Noel source or output must be rejected before planning")

    with pytest.raises(ValueError, match=f"^{re.escape(expected)}$") as stopped:
        runtime.execute_arm(
            "noel",
            inputs.manifests["core"],
            output,
            forbidden_planner,
            provenance_root=inputs.root,
        )
    assert str(stopped.value) == expected
    assert reached == []
    assert not output.exists()


@pytest.mark.parametrize("workflow", ["comparison", "noel"])
@pytest.mark.parametrize(
    "product", ["raw_dump", "kg_edges", "kg_nodes", "count_profiles", "experiments"]
)
def test_external_unlocated_core_products_do_not_restrict_the_root(
    inputs: Inputs,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    workflow: str,
    product: str,
) -> None:
    outside = tmp_path / "external" / (product + ".tsv")
    outside.parent.mkdir()
    outside.write_text("synthetic external core product\n", encoding="utf-8")
    inputs.products[product] = outside
    output = (
        tmp_path / "comparison-output" if workflow == "comparison" else inputs.root / "noel-output"
    )
    record = output / "integrated_evidence/integrated_evidence_provenance.json"
    provenance_paths.PortablePaths.create(
        record,
        (inputs.products["ora_profiles"], inputs.pooled, *inputs.evidence.values()),
        root=inputs.root,
    )
    reached: list[Path | None] = []

    def planner(context: ArmContext) -> list[Command]:
        reached.append(context.provenance_root)
        raise ReachedNextStage

    def integrated(arguments: list[str]) -> int:
        index = arguments.index("--provenance-root")
        reached.append(Path(arguments[index + 1]))
        raise ReachedNextStage

    monkeypatch.setattr(integrated_evidence, "main", integrated)

    def invoke() -> None:
        if workflow == "comparison":
            invoke_comparison(inputs, output, inputs.root)
        else:
            runtime.execute_arm(
                "noel", inputs.manifests["core"], output, planner, provenance_root=inputs.root
            )

    try:
        with pytest.raises(ReachedNextStage):
            invoke()
    except (ValueError, OSError) as error:
        raise AssertionError("An unlocated core product must not restrict the root") from error
    assert reached == [inputs.root.resolve()]
    if workflow == "comparison":
        assert list(output.iterdir()) == []
    else:
        assert not output.exists()


@pytest.mark.parametrize("native_present", [False, True], ids=["absent", "present"])
def test_noel_only_locates_an_existing_default_native_beside_external_counts(
    inputs: Inputs,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    native_present: bool,
) -> None:
    outside = tmp_path / "external" / "count.tsv"
    outside.parent.mkdir()
    outside.write_text("synthetic external count profiles\n", encoding="utf-8")
    inputs.products["count_profiles"] = outside
    native = outside.parent / "trait_profile_paired_contrast_trait_stats_pooled.tsv"
    if native_present:
        native.write_text("synthetic native pooled statistics\n", encoding="utf-8")
    output = inputs.root / "noel-output"
    record = output / "integrated_evidence/integrated_evidence_provenance.json"
    reached: list[Path | None] = []

    def planner(context: ArmContext) -> list[Command]:
        reached.append(context.provenance_root)
        return [
            Command(
                "integrated_evidence",
                (
                    sys.executable,
                    "-m",
                    "mtp.integrated_evidence",
                    "--core-run",
                    str(context.manifest),
                    "--output-dir",
                    str(record.parent),
                    "--provenance-root",
                    str(inputs.root),
                ),
                (context.manifest, context.products["count_profiles"]),
                (record,),
            )
        ]

    def after_preflight(_repository: Path) -> list[object]:
        raise ReachedNextStage

    # Code inventory starts after plan validation and the second preflight, before
    # ArmRun construction or any output. The planner itself must not be the sentinel.
    monkeypatch.setattr(runtime, "_code_inventory", after_preflight)
    if native_present:
        expected = producer_refusal(record, (inputs.products["ora_profiles"], native), inputs.root)
        try:
            with pytest.raises(ValueError, match=f"^{re.escape(expected)}$") as stopped:
                runtime.execute_arm(
                    "noel", inputs.manifests["core"], output, planner, provenance_root=inputs.root
                )
        except ReachedNextStage as error:
            raise AssertionError(
                "A located default native must be refused after planning"
            ) from error
        assert str(stopped.value) == expected
        assert reached == [inputs.root.resolve()]
    else:
        provenance_paths.PortablePaths.create(
            record, (inputs.products["ora_profiles"],), root=inputs.root
        )
        try:
            with pytest.raises(ReachedNextStage):
                runtime.execute_arm(
                    "noel", inputs.manifests["core"], output, planner, provenance_root=inputs.root
                )
        except (ValueError, OSError) as error:
            raise AssertionError("An absent default native file has no locator to bind") from error
        assert reached == [inputs.root.resolve()]
    assert not output.exists()


@pytest.mark.parametrize("screen_outside", [False, True], ids=["inside", "outside"])
def test_noel_custom_integrated_plan_checks_actual_full_screen_before_execution(
    inputs: Inputs,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    screen_outside: bool,
) -> None:
    repository = (tmp_path if screen_outside else inputs.root) / "synthetic-checkout"
    screen = repository / "methods" / "screen.tsv"
    screen.parent.mkdir(parents=True)
    screen.write_text("synthetic full screen\n", encoding="utf-8")
    outside_count = tmp_path / "external" / "count.tsv"
    outside_count.parent.mkdir()
    outside_count.write_text("synthetic external count profiles\n", encoding="utf-8")
    inputs.products["count_profiles"] = outside_count
    unused_default_screen = outside_count.parent / "trait_screen" / "trait_direction_screen.tsv"
    unused_default_screen.parent.mkdir()
    unused_default_screen.write_text("overridden default screen\n", encoding="utf-8")
    absent_status = tmp_path / "external" / "pending-coverage.json"
    output = inputs.root / "noel-output"
    integrated_output = output / "integrated_evidence" / "result.tsv"
    record = output / "integrated_evidence/integrated_evidence_provenance.json"
    planned: list[Command] = []
    executed: list[Command] = []

    def planner(context: ArmContext) -> list[Command]:
        command = Command(
            "integrated_evidence",
            (
                sys.executable,
                "-m",
                "mtp.integrated_evidence",
                "--core-run",
                str(context.manifest),
                "--profile-input",
                str(context.products["count_profiles"]),
                "--output-dir",
                str(integrated_output.parent),
                "--full-screen",
                str(screen),
                "--coverage-status",
                str(absent_status),
                "--provenance-root",
                str(inputs.root),
            ),
            (context.manifest, context.products["count_profiles"], screen),
            (integrated_output,),
        )
        planned.append(command)
        return [command]

    async def execute(command: Command, _repository: Path, log: Path) -> int:
        executed.append(command)
        log.write_text("synthetic command executed\n", encoding="utf-8")
        integrated_output.write_text("synthetic output\n", encoding="utf-8")
        return 0

    monkeypatch.setattr(runtime, "_run_process", execute)
    monkeypatch.setattr(runtime, "_prepare_inputs", lambda *_args: [])
    monkeypatch.setattr(runtime, "_code_inventory", lambda _root: [])

    def checked_final_core(path: Path, *, expected_sha256: str | None = None) -> None:
        assert expected_sha256 == file_sha256(path)

    monkeypatch.setattr(runtime, "verify_core_run", checked_final_core)
    monkeypatch.setattr(importlib.metadata, "distributions", lambda: ())
    if screen_outside:
        expected = producer_refusal(record, (inputs.products["ora_profiles"], screen), inputs.root)
        with pytest.raises(ValueError, match=f"^{re.escape(expected)}$") as stopped:
            runtime.execute_arm(
                "noel",
                inputs.manifests["core"],
                output,
                planner,
                repository=repository,
                provenance_root=inputs.root,
            )
        assert str(stopped.value) == expected
        assert len(planned) == 1
        assert executed == []
        assert not output.exists()
    else:
        provenance_paths.PortablePaths.create(
            record, (inputs.products["ora_profiles"], screen), root=inputs.root
        )
        try:
            completed = runtime.execute_arm(
                "noel",
                inputs.manifests["core"],
                output,
                planner,
                repository=repository,
                provenance_root=inputs.root,
            )
        except (ValueError, OSError) as error:
            raise AssertionError("An inside full screen must reach synthetic execution") from error
        assert completed.status == "completed"
        assert len(planned) == 1
        assert executed == planned
        assert integrated_output.read_text(encoding="utf-8") == "synthetic output\n"
        assert (output / "arm_run.json").is_file()
    assert not absent_status.exists()
    assert unused_default_screen.read_text(encoding="utf-8") == "overridden default screen\n"


def preflight_module() -> ModuleType:
    assert importlib.util.find_spec("mtp.workflow.provenance") is not None, (
        "The workflows need one shared provenance-root preflight"
    )
    module = importlib.import_module("mtp.workflow.provenance")
    assert callable(getattr(module, "preflight_provenance_root", None))
    assert module.__file__ is not None
    assert Path(module.__file__).resolve() == (
        Path(__file__).resolve().parents[1] / "src/mtp/workflow/provenance.py"
    )
    return module


def test_future_native_child_of_an_earlier_output_directory_is_checked(
    inputs: Inputs,
) -> None:
    module = preflight_module()
    previous_output = inputs.root / "planned"
    selected = previous_output / "Users" / "private" / "native.tsv"
    record = inputs.root / "future-report" / "integrated_evidence_provenance.json"
    expected = producer_refusal(record, (inputs.products["ora_profiles"], selected), inputs.root)
    with pytest.raises(ValueError, match=f"^{re.escape(expected)}$") as stopped:
        module.preflight_integrated_sources(
            record,
            ["--core-run", str(inputs.manifests["core"]), "--full-screen", str(selected)],
            count_profiles=inputs.products["count_profiles"],
            ora_profiles=inputs.products["ora_profiles"],
            experiments=inputs.products["experiments"],
            full_dump=inputs.products["raw_dump"],
            root=inputs.root,
            planned_files=(previous_output,),
        )
    assert str(stopped.value) == expected
    assert not previous_output.exists()
    assert not record.parent.exists()


@pytest.mark.parametrize("account", ["tsv", "json"])
def test_future_file_extension_is_not_mistaken_for_the_account_name(
    inputs: Inputs, monkeypatch: pytest.MonkeyPatch, account: str
) -> None:
    module = preflight_module()
    monkeypatch.setattr(provenance_paths, "_account_names", lambda: {account})
    planned = inputs.root / "future" / ("statistics." + account)
    record = inputs.root / "report/integrated_evidence_provenance.json"
    try:
        module.preflight_provenance_root(
            record, (inputs.manifests["core"],), root=inputs.root, planned_files=(planned,)
        )
    except (ValueError, OSError) as error:
        raise AssertionError(
            "A declared future file must keep its format-suffix exemption"
        ) from error
    assert not planned.parent.exists()
    assert not record.parent.exists()


@pytest.mark.parametrize("account", ["tsv", "json"])
@pytest.mark.parametrize("location", ["directory", "stem"])
def test_future_file_context_does_not_exempt_account_tokens_elsewhere(
    inputs: Inputs, monkeypatch: pytest.MonkeyPatch, account: str, location: str
) -> None:
    module = preflight_module()
    monkeypatch.setattr(provenance_paths, "_account_names", lambda: {account})
    planned = (
        inputs.root / ("chunk." + account) / "statistics.tsv"
        if location == "directory"
        else inputs.root / "future" / (account + ".tsv")
    )
    record = inputs.root / "report/integrated_evidence_provenance.json"
    with pytest.raises(ValueError, match="Provenance contains a local account name"):
        module.preflight_provenance_root(
            record, (inputs.manifests["core"],), root=inputs.root, planned_files=(planned,)
        )
    assert not planned.parent.exists()
    assert not record.parent.exists()
