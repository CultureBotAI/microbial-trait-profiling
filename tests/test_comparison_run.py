"""The compare stage reads its inputs and verdicts from verified arm runs (#814, #815, #844).

The end-to-end fixture runs the real arm steps whose outputs the stage consumes on a
small synthetic corpus that carries every Table 1 and oxygen-guild term. Study bsdb:10
has no annotated taxon on its decreased side, so the shared-basis exclusion drops it.
"""

from __future__ import annotations

import csv
import inspect
import json
import math
import random
import re
import shutil
import sys
from collections.abc import Callable
from pathlib import Path

import pytest

from mtp.datamodel.workflow_pydantic import (
    AnalysisSpec,
    ArmRun,
    CalibrationOutcome,
    CalibrationVerdict,
    ComparisonRun,
    DirectionBasis,
    EligibilityLedger,
    StorageKind,
    WorkflowRun,
)
from mtp.integrated_evidence import main as integrated_evidence_main
from mtp.integrated_provenance import verify_integrated_provenance
from mtp.multiplicity import sources as multiplicity_sources
from mtp.multiplicity.stage import run_post_arm
from mtp.paths import REPO_ROOT, file_sha256
from mtp.provenance_paths import PortablePaths, resolve_provenance_root, verify_reference
from mtp.three_test_table import stage as three_test_stage
from mtp.workflow import comparison
from mtp.workflow import consumers as workflow_consumers
from mtp.workflow.arms import ilyas, jed, noel
from mtp.workflow.arms import runtime as arm_runtime
from mtp.workflow.arms.__main__ import main as arms_main
from mtp.workflow.arms.runtime import INPUT_NAMES, Planner, execute_arm, verify_arm
from mtp.workflow.arms.types import ArmContext, Command
from mtp.workflow.comparison import (
    ARM_EVIDENCE_INPUTS,
    CALIBRATION_SOURCES,
    execute_comparison_run,
    jed_calibration_verdict,
    noel_calibration_verdict,
    reconcile_ledger,
    recorded_output,
    shared_basis_ledger,
    verify_comparison_run,
)
from mtp.workflow.downstream_contracts import STANDARD_ANALYSIS_SPECS, build_eligibility_ledger
from mtp.workflow.locations import LocationResolver
from mtp.workflow.models import ContrastPopulation
from mtp.workflow.operations import OPERATIONS, validate_execution_product
from mtp.workflow.runtime import artifact_path, execute_workflow
from mtp.workflow.verification import verify_core_run

INFLUENCE_FIXTURE = REPO_ROOT / "scripts" / "adhoc" / "issue844_influence_assessment_fixture.py"
TABLE1_SPEC = STANDARD_ANALYSIS_SPECS["noel_table1_six_trait_sign_test_v1"]

#: Every Table 1 and oxygen-guild term, with the predicate that attaches it to a taxon.
TRAITS = {
    "METPO:1000602": "biolink:has_phenotype",
    "METPO:1000603": "biolink:has_phenotype",
    "METPO:1000604": "biolink:has_phenotype",
    "METPO:1000607": "biolink:has_phenotype",
    "METPO:1000608": "biolink:has_phenotype",
    "METPO:1000623": "biolink:has_phenotype",
    "METPO:1000668": "biolink:has_phenotype",
    "METPO:1000683": "biolink:has_phenotype",
    "GO:0030245": "METPO:2000103",
    "pathways:arsenate_reduction": "METPO:2000102",
}
DUMP_HEADER = [
    "BSDB ID",
    "Study",
    "Title",
    "Year",
    "Host species",
    "Body site",
    "Condition",
    "Group 0 name",
    "Group 1 name",
    "Abundance in Group 1",
    "NCBI Taxonomy IDs",
    "MetaPhlAn taxon names",
    "State",
    "Reviewer",
    "Sequencing type",
    "PMID",
    "DOI",
    "Study design",
    "EFO ID",
    "UBERON ID",
    "Group 1 definition",
    "Group 0 sample size",
    "Group 1 sample size",
    "Description",
]

#: Real comparison inputs, their prerequisites, and the optional multiplicity inputs.
CONSUMED_STEPS = {
    "noel": {"directional_screen", "empirical_calibration", "contrast_orientation"},
    "jed": {"human_counts", "composition", "composition_sensitivity", "composition_calibration"},
    "ilyas": {"enrichment", "depletion"},
}
PLANNERS: dict[str, Planner] = {
    "noel": noel.build_commands,
    "jed": jed.build_commands,
    "ilyas": ilyas.build_commands,
}


def _write_inputs(root: Path) -> dict[str, Path]:
    """A raw export and KG whose taxa carry every guild term (deterministic)."""
    rng = random.Random(7)
    root.mkdir(parents=True)
    species = {
        f"NCBITaxon:{1000 + index}": (
            f"NCBITaxon:{2000 + index % 4}",
            f"Synthgenus{index % 4} species{index}",
            sorted(rng.sample(sorted(TRAITS), rng.randint(2, 5))),
        )
        for index in range(1, 25)
    }
    nodes = [["id", "category", "name"], ["NCBITaxon:3000", "biolink:OrganismTaxon", "Family"]]
    nodes += [["NCBITaxon:1999", "biolink:OrganismTaxon", "Unannotated bacterium"]]
    edges = [["id", "subject", "predicate", "object", "primary_knowledge_source"]]
    edges += [["t1999", "NCBITaxon:1999", "biolink:subclass_of", "NCBITaxon:3000", "fixture"]]
    for genus in sorted({genus for genus, _, _ in species.values()}):
        nodes.append([genus, "biolink:OrganismTaxon", f"Synthgenus{genus[-1]}"])
        edges.append([f"t{genus}", genus, "biolink:subclass_of", "NCBITaxon:3000", "fixture"])
    for taxon, (genus, name, traits) in species.items():
        nodes.append([taxon, "biolink:OrganismTaxon", name])
        edges.append([f"t{taxon}", taxon, "biolink:subclass_of", genus, "fixture"])
        edges += [[f"a{taxon}{term}", taxon, TRAITS[term], term, "fixture"] for term in traits]
    oxygen_labels = {"METPO:1000603": "anaerobic", "METPO:1000607": "obligately anaerobic"}
    nodes += [[term, "biolink:PhenotypicQuality", oxygen_labels.get(term, term)] for term in TRAITS]
    nodes += [["METPO:2000102", "biolink:OntologyClass", "has pathway"]]
    nodes += [["METPO:2000103", "biolink:OntologyClass", "capable of"]]
    paths = {"kg_edges": root / "merged-kg_edges.tsv", "kg_nodes": root / "merged-kg_nodes.tsv"}
    for key, rows in (("kg_edges", edges), ("kg_nodes", nodes)):
        with paths[key].open("w", encoding="utf-8", newline="") as handle:
            csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)

    conditions = ("Crohn's disease", "colorectal cancer", "Parkinson's disease", "obesity")
    sites = ("feces", "feces", "feces", "saliva")
    taxa = sorted(species)
    paths["raw_dump"] = root / "full_dump.csv"
    with paths["raw_dump"].open("w", encoding="utf-8", newline="") as handle:
        handle.write("# BugSigDB fixture-814, License: CC0 synthetic test data\n")
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(DUMP_HEADER)
        for study, experiment, (signature, direction) in (
            (study, experiment, side)
            for study in range(1, 11)
            for experiment in (1, 2)
            for side in ((1, "increased"), (2, "decreased"))
        ):
            chosen = (
                ["NCBITaxon:1999"]
                if study == 10 and direction == "decreased"
                else sorted(rng.sample(taxa, rng.randint(3, 6)))
            )
            names = [
                "s__" + species[taxon][1].replace(" ", "_")
                if taxon in species
                else "s__Unannotated_bacterium"
                for taxon in chosen
            ]
            writer.writerow(
                [
                    f"bsdb:{study}/{experiment}/{signature}",
                    f"Study {study}",
                    f"Synthetic study {study}",
                    "2026",
                    "Homo sapiens",
                    sites[study % 4],
                    conditions[study % 4],
                    "healthy controls",
                    "patients",
                    direction,
                    ";".join(taxon.removeprefix("NCBITaxon:") for taxon in chosen),
                    ",".join(names),
                    "Complete",
                    "Fixture",
                    "WMS" if study % 3 == 0 else "16S",
                    str(1000 + study),
                    f"10.0/fixture.{study}",
                    "case-control",
                    "",
                    "",
                    "patients with the condition",
                    "20",
                    "20",
                    "",
                ]
            )
    return paths


def _influence_stand_in(context: ArmContext) -> Command:
    """The influence protocol only runs on the production KG bytes, so an explicit
    assessment bound to this core's inputs takes the native manifest's place."""
    profiles, experiments = context.products["count_profiles"], context.products["experiments"]
    target = context.output / "table1_taxon_influence" / "native_manifest.json"
    argv = (
        sys.executable,
        str(INFLUENCE_FIXTURE),
        "--profiles",
        str(profiles),
        "--experiments",
        str(experiments),
        "--output",
        str(target),
    )
    return Command("native_taxon_influence", argv, (profiles, experiments), (target,))


def _consumed_plan(arm: str) -> Planner:
    def plan(context: ArmContext) -> list[Command]:
        commands = [item for item in PLANNERS[arm](context) if item.id in CONSUMED_STEPS[arm]]
        return [*commands, _influence_stand_in(context)] if arm == "noel" else commands

    return plan


@pytest.fixture(scope="module")
def stage(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """One verified core, three verified arm runs and the comparison run over them."""
    root = tmp_path_factory.mktemp("comparison-stage")
    external = tmp_path_factory.mktemp("comparison-external-inputs")
    sources = _write_inputs(external / "raw")
    core = execute_workflow(
        REPO_ROOT / "workflows" / "bugsigdb_core.yaml",
        sources,
        root / "core",
        OPERATIONS,
        parameter_overrides={"source_mode": "fixture"},
        validator=validate_execution_product,
        repository_root=REPO_ROOT,
    )
    assert external.parent == root.parent
    assert not external.is_relative_to(root)
    assert {
        item.product_id
        for item in core.artifacts or []
        if not artifact_path(core, item.product_id).resolve().is_relative_to(root)
    } == {"raw_dump", "kg_edges", "kg_nodes"}
    assert {name: artifact_path(core, name) for name in sources} == sources
    paths = {"core": Path(core.manifest_path), "comparison": root / "comparison"}
    for arm in ("noel", "jed", "ilyas"):
        record = execute_arm(
            arm, paths["core"], root / arm, _consumed_plan(arm), replicates=2, seed=0, figures=False
        )
        paths[arm] = Path(record.manifest_path)
    arguments = [str(paths[name]) for name in ("core", "noel", "jed", "ilyas", "comparison")]
    # The stage lives in temporary storage, which compare refuses without the opt-in
    assert arms_main(["compare", *arguments, "--allow-temporary-output"]) == 0
    return paths


def _comparison(stage: dict[str, Path]) -> ComparisonRun:
    path = stage["comparison"] / "comparison_run.json"
    return ComparisonRun.model_validate_json(path.read_text(encoding="utf-8"))


def _provenance(stage: dict[str, Path]) -> dict[str, object]:
    path = stage["comparison"] / "integrated_evidence" / "integrated_evidence_provenance.json"
    content = json.loads(path.read_text(encoding="utf-8"))
    assert isinstance(content, dict)
    return content


def test_every_file_the_stage_reads_is_declared_by_its_arm_plan(tmp_path: Path) -> None:
    # The fixture stands in for Noel's influence step, so the real plans are checked here.
    products = {product: tmp_path / "core" / name for product, name in INPUT_NAMES.items()}
    context = ArmContext(
        REPO_ROOT,
        tmp_path / "core" / "run.json",
        tmp_path / "arm",
        tmp_path / "arm" / "inputs",
        products,
        "a" * 40,
        None,
        None,
        True,
    )
    declared = {
        (arm, command.id, path.name)
        for arm, planner in PLANNERS.items()
        for command in planner(context)
        for path in command.outputs
    }
    read = {(arm, step, name) for _, arm, step, name in ARM_EVIDENCE_INPUTS}
    assert read | set(CALIBRATION_SOURCES) <= declared


def test_compare_stage_runs_on_arm_runs_and_verifies(stage: dict[str, Path]) -> None:
    assert arms_main(["verify-comparison", str(stage["comparison"])]) == 0


def _external_comparison_sources(
    stage: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> tuple[Path, Path]:
    """Use genuine sibling source/report trees with a private common ancestor."""
    root = stage["comparison"].parent.resolve()
    boundary = tmp_path.parent.resolve()
    assert root.parent == boundary
    assert not tmp_path.resolve().is_relative_to(root)
    # Environment configuration exercises the real root check: no producer,
    # PortablePaths, core verifier or arm verifier is replaced.
    monkeypatch.setenv("TMPDIR", str(boundary))
    pooled = (
        stage["comparison"]
        / "arm1_pooled_stats"
        / "trait_profile_paired_contrast_trait_stats_pooled.tsv"
    )
    assert pooled.is_file()
    assert pooled.resolve().is_relative_to(root)
    assert all(
        stage[name].resolve().is_relative_to(root) for name in ("core", "noel", "jed", "ilyas")
    )
    core = verify_core_run(stage["core"])
    assert {
        item.product_id
        for item in core.artifacts or []
        if not artifact_path(core, item.product_id).resolve().is_relative_to(root)
    } == {"raw_dump", "kg_edges", "kg_nodes"}
    return root, pooled


def _require_comparison_root_argument() -> None:
    parameter = inspect.signature(execute_comparison_run).parameters.get("provenance_root")
    assert parameter is not None, "The comparison API must accept a provenance root"
    assert parameter.kind == inspect.Parameter.KEYWORD_ONLY
    assert parameter.default is None


@pytest.mark.parametrize("entrypoint", ["cli", "api"])
def test_comparison_forwards_a_safe_source_root_to_an_external_real_report(
    stage: dict[str, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    entrypoint: str,
) -> None:
    root, pooled = _external_comparison_sources(stage, tmp_path, monkeypatch)
    refused = tmp_path / "without-root"
    with pytest.raises(ValueError, match="Provenance root must be below a home or temporary root"):
        execute_comparison_run(
            stage["core"],
            stage["noel"],
            stage["jed"],
            stage["ilyas"],
            refused,
            arm1_pooled_stats=pooled,
        )
    assert not (refused / "comparison_run.json").exists()
    assert not (refused / "integrated_evidence/integrated_evidence_provenance.json").exists()

    output = tmp_path / "with-root"
    if entrypoint == "api":
        _require_comparison_root_argument()
    try:
        if entrypoint == "cli":
            arguments = [str(stage[name]) for name in ("core", "noel", "jed", "ilyas")]
            assert (
                arms_main(
                    [
                        "compare",
                        *arguments,
                        str(output),
                        "--arm1-pooled-stats",
                        str(pooled),
                        "--provenance-root",
                        str(root),
                        "--allow-temporary-output",
                    ]
                )
                == 0
            )
        else:
            execute_comparison_run(
                stage["core"],
                stage["noel"],
                stage["jed"],
                stage["ilyas"],
                output,
                arm1_pooled_stats=pooled,
                provenance_root=root,
            )
    except (SystemExit, ValueError) as error:
        raise AssertionError(
            "A supplied safe root must reach the real integrated producer"
        ) from error

    record_path = output / "integrated_evidence/integrated_evidence_provenance.json"
    raw = record_path.read_text(encoding="utf-8")
    record = json.loads(raw)
    assert record["path_basis"] == {"kind": "supplied-root-v1"}
    assert str(root) not in raw
    assert (
        verify_reference(
            record_path,
            record["native_sources"]["arm1_pooled_stats"],
            path_basis=record["path_basis"],
            provenance_root=root,
        )
        == pooled.resolve()
    )
    verified = verify_integrated_provenance(record_path, provenance_root=root)
    references = verified["verified_references"]
    assert isinstance(references, list)
    assert {
        "native_sources.arm1_pooled_stats",
        "native_sources.arm2_enrichment",
        "native_sources.full_screen",
        "assessment_status.orientation_status.source",
        "ora_eligibility_source",
    } <= set(references)
    assert verify_comparison_run(output).core_run_id == _comparison(stage).core_run_id
    for name in (
        "integrated_evidence.tsv",
        "integrated_evidence_method_results.tsv",
        "integrated_evidence_features.tsv",
        "integrated_evidence_families.tsv",
        "integrated_evidence_assessments.tsv",
    ):
        assert (output / "integrated_evidence" / name).read_bytes() == (
            stage["comparison"] / "integrated_evidence" / name
        ).read_bytes(), name
    with pytest.raises(ValueError, match="requires --provenance-root"):
        verify_integrated_provenance(record_path)
    wrong = tmp_path / "wrong-source-root"
    wrong.mkdir()
    with pytest.raises(ValueError, match="Invalid source reference"):
        verify_integrated_provenance(record_path, provenance_root=wrong)


def test_noel_supplied_root_accepts_external_raw_and_kg_with_real_integrated_step(
    stage: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root, _ = _external_comparison_sources(stage, tmp_path, monkeypatch)
    output = root / "noel-supplied-root"

    def plan(context: ArmContext) -> list[Command]:
        commands = noel.build_commands(context)
        integrated = [command for command in commands if command.id == "integrated_evidence"]
        assert len(integrated) == 1
        return [
            *(command for command in commands if command.id in CONSUMED_STEPS["noel"]),
            _influence_stand_in(context),
            *integrated,
        ]

    try:
        completed = execute_arm(
            "noel",
            stage["core"],
            output,
            plan,
            replicates=2,
            seed=0,
            figures=False,
            provenance_root=root,
        )
    except (ValueError, OSError) as error:
        raise AssertionError(
            "The real Noel integrated step must accept raw/KG inputs outside its source root"
        ) from error
    manifest = output / "arm_run.json"
    assert manifest.is_file()
    assert verify_arm(manifest) == completed
    assert completed.status == "completed"
    assert {step.id for step in completed.steps or []} == {
        *CONSUMED_STEPS["noel"],
        "native_taxon_influence",
        "integrated_evidence",
    }
    definition = next(item for item in completed.plan if item.id == "integrated_evidence")
    root_option = definition.argv.index("--provenance-root")
    assert definition.argv[root_option + 1] == str(root)
    integrated_directory = output / "integrated_evidence"
    record_path = integrated_directory / "integrated_evidence_provenance.json"
    raw = record_path.read_text(encoding="utf-8")
    record = json.loads(raw)
    assert record["path_basis"] == {"kind": "root-relative-v1", "root": "../.."}
    assert resolve_provenance_root(record_path, path_basis=record["path_basis"]) == root
    assert str(root) not in raw
    core = verify_core_run(stage["core"])
    for source, expected in (
        (
            record["native_sources"]["full_screen"],
            output / "trait_direction_screen" / "trait_direction_screen.tsv",
        ),
        (record["ora_eligibility_source"], artifact_path(core, "ora_profiles")),
    ):
        assert source["path"] == expected.relative_to(root).as_posix()
        assert (
            verify_reference(record_path, source, path_basis=record["path_basis"])
            == expected.resolve()
        )
    verified = verify_integrated_provenance(record_path)
    assert verify_integrated_provenance(record_path, provenance_root=root) == verified
    references = verified["verified_references"]
    assert isinstance(references, list)
    assert {
        "native_sources.full_screen",
        "native_sources.full_screen_provenance",
        "assessment_status.calibration_status.source",
        "assessment_status.orientation_status.source",
        "assessment_status.taxon_influence_status.source",
        "ora_eligibility_source",
    } <= set(references)
    assert (integrated_directory / "integrated_evidence.tsv").stat().st_size > 0
    assert (integrated_directory / "core_consumption.json").is_file()


def test_comparison_rejects_a_root_that_excludes_bound_sources(
    stage: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _, pooled = _external_comparison_sources(stage, tmp_path, monkeypatch)
    _require_comparison_root_argument()
    output = tmp_path / "excludes-arm-sources"
    # The core directory exists, but arm outputs and manual pooled stats lie outside it.
    with pytest.raises(ValueError, match="Source is outside the declared provenance root"):
        execute_comparison_run(
            stage["core"],
            stage["noel"],
            stage["jed"],
            stage["ilyas"],
            output,
            arm1_pooled_stats=pooled,
            provenance_root=stage["core"].parent,
        )
    assert not output.exists()


def test_external_comparison_root_must_also_contain_generated_pooled_stats(
    stage: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root, _ = _external_comparison_sources(stage, tmp_path, monkeypatch)
    _require_comparison_root_argument()
    output = tmp_path / "generated-stats-outside-root"
    with pytest.raises(ValueError, match="Source is outside the declared provenance root"):
        execute_comparison_run(
            stage["core"],
            stage["noel"],
            stage["jed"],
            stage["ilyas"],
            output,
            provenance_root=root,
        )
    assert not output.exists()


@pytest.mark.parametrize(
    "root_kind", ["missing", "file", "home", "temporary", "filesystem", "excludes-sources"]
)
def test_invalid_comparison_root_leaves_no_output_and_same_path_retry_verifies(
    stage: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch, root_kind: str
) -> None:
    """Use real producer policy, source verification and comparison execution (#1817)."""
    root, pooled = _external_comparison_sources(stage, tmp_path, monkeypatch)
    non_directory = tmp_path / "root-is-a-file"
    non_directory.write_text("not a directory\n", encoding="utf-8")
    invalid = {
        "missing": tmp_path / "missing-root",
        "file": non_directory,
        "home": Path.home(),
        "temporary": tmp_path.parent,
        "filesystem": Path(tmp_path.anchor),
        "excludes-sources": stage["core"].parent,
    }[root_kind]
    output = tmp_path / "retry-the-same-output"
    record_path = output / "integrated_evidence/integrated_evidence_provenance.json"
    with pytest.raises(
        ValueError,
        match=r"^(?:--provenance-root|Provenance root|The filesystem root|Source is outside)",
    ) as producer_refusal:
        PortablePaths.create(record_path, [pooled], root=invalid)
    assert not output.exists()

    with pytest.raises(
        ValueError, match="^" + re.escape(str(producer_refusal.value)) + "$"
    ) as workflow_refusal:
        execute_comparison_run(
            stage["core"],
            stage["noel"],
            stage["jed"],
            stage["ilyas"],
            output,
            arm1_pooled_stats=pooled,
            provenance_root=invalid,
        )
    assert str(workflow_refusal.value) == str(producer_refusal.value)
    assert not output.exists(), "A refused root must not occupy the requested output"

    completed = execute_comparison_run(
        stage["core"],
        stage["noel"],
        stage["jed"],
        stage["ilyas"],
        output,
        arm1_pooled_stats=pooled,
        provenance_root=root,
    )
    assert verify_comparison_run(output) == completed
    provenance = verify_integrated_provenance(record_path, provenance_root=root)
    references = provenance["verified_references"]
    assert isinstance(references, list)
    assert "native_sources.arm1_pooled_stats" in references


def test_saved_nominal_p_declaration_matches_both_real_comparison_exports(
    stage: dict[str, Path],
) -> None:
    directory = stage["comparison"] / "integrated_evidence"
    provenance_path = directory / "integrated_evidence_provenance.json"
    provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    assert "nominal_p_columns" in provenance, "The producer must save its p-column contract"
    tables = {}
    for name in ("integrated_evidence.tsv", "integrated_evidence_method_results.tsv"):
        with (directory / name).open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            assert {"p_value", "native_pair_p_value"} <= set(reader.fieldnames or [])
            rows = list(reader)
        columns = {}
        for column in ("p_value", "native_pair_p_value"):
            # Parse the exported cells independently of the producer's Record helper.
            finite = 0
            for row in rows:
                text = row[column].strip()
                if text and math.isfinite(float(text)):
                    finite += 1
            columns[column] = {
                "finite_nominal_rows": finite,
                "missing_or_nonfinite_rows": len(rows) - finite,
            }
        tables[name] = {"row_count": len(rows), "columns": columns}
    assert provenance["nominal_p_columns"] == {
        "version": "nominal-p-columns-v1",
        "value_policy": {
            "finite": "nominal",
            "missing_or_nonfinite": "no_finite_value",
            "correction": "none",
        },
        "tables": tables,
    }
    verified = verify_integrated_provenance(provenance_path)
    assert verified["verified_references"]
    assert verify_comparison_run(stage["comparison"]).core_run_id == _comparison(stage).core_run_id


@pytest.mark.parametrize("entrypoint", ["comparison", "sources"])
def test_verified_comparison_uses_supplied_manifest_bytes(
    stage: dict[str, Path], monkeypatch: pytest.MonkeyPatch, entrypoint: str
) -> None:
    """A transient path read cannot replace the caller's captured manifest (#1169)."""
    manifest = stage["comparison"] / "comparison_run.json"
    raw = manifest.read_bytes()
    expected = ComparisonRun.model_validate_json(raw)
    changed = expected.model_copy(update={"started_at": expected.started_at.replace(year=2000)})
    original_bytes = Path.read_bytes
    original_text = Path.read_text

    def transient_bytes(path: Path) -> bytes:
        if path == manifest:
            return changed.model_dump_json().encode("utf-8")
        return original_bytes(path)

    def transient_text(path: Path, encoding: str | None = None, errors: str | None = None) -> str:
        if path == manifest:
            return changed.model_dump_json()
        return original_text(path, encoding=encoding, errors=errors)

    monkeypatch.setattr(Path, "read_bytes", transient_bytes)
    monkeypatch.setattr(Path, "read_text", transient_text)
    if entrypoint == "comparison":
        record, core, arms = comparison.verify_comparison_sources(manifest, manifest_bytes=raw)
    else:
        sources = multiplicity_sources.open_verified_sources(manifest, manifest_bytes=raw)
        record, core, arms = sources.comparison, sources.core, sources.arms
    assert record == expected
    assert core.run_id == expected.core_run_id
    assert set(arms) == {"noel", "jed", "ilyas"}
    assert original_bytes(manifest) == raw


@pytest.mark.parametrize("entrypoint", ["comparison", "sources"])
@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("status", "running", "expected completed"),
        ("core_manifest_sha256", "0" * 64, "Core manifest SHA-256 mismatch"),
    ],
)
def test_supplied_comparison_buffer_retains_execution_and_source_checks(
    stage: dict[str, Path], entrypoint: str, field: str, value: str, message: str
) -> None:
    """Supplying captured bytes changes parsing, never the native verification contract."""
    manifest = stage["comparison"] / "comparison_run.json"
    raw = manifest.read_bytes()
    record = json.loads(raw)
    record[field] = value
    invalid = json.dumps(record).encode("utf-8")
    verify = (
        comparison.verify_comparison_sources
        if entrypoint == "comparison"
        else multiplicity_sources.open_verified_sources
    )
    with pytest.raises(ValueError, match=message):
        verify(manifest, manifest_bytes=invalid)
    assert manifest.read_bytes() == raw


@pytest.mark.parametrize("entrypoint", ["comparison", "sources"])
def test_buffered_comparison_rejects_wrong_manifest_path(
    stage: dict[str, Path], entrypoint: str
) -> None:
    manifest = stage["comparison"] / "comparison_run.json"
    raw = manifest.read_bytes()
    record = json.loads(raw)
    record["manifest_path"] = str(manifest.parent / "different_run.json")
    verify = (
        comparison.verify_comparison_sources
        if entrypoint == "comparison"
        else multiplicity_sources.open_verified_sources
    )
    with pytest.raises(ValueError, match=r"ComparisonRun manifest_path .* does not match"):
        verify(manifest, manifest_bytes=json.dumps(record).encode("utf-8"))
    assert manifest.read_bytes() == raw


@pytest.mark.parametrize("entrypoint", ["comparison", "sources"])
@pytest.mark.parametrize(
    ("mutation", "error", "message"),
    [
        ("missing_inventory", ValueError, r"outputs\s+Field required"),
        ("empty_inventory", ValueError, "ComparisonRun has no recorded outputs"),
        ("missing_file", FileNotFoundError, "Missing ComparisonRun output file"),
        ("hash", ValueError, "SHA-256 mismatch for ComparisonRun output file"),
        ("size", ValueError, "Size mismatch for ComparisonRun output file"),
    ],
    ids=["missing_inventory", "empty_inventory", "missing_file", "hash", "size"],
)
def test_buffered_comparison_retains_output_inventory_checks(
    stage: dict[str, Path], entrypoint: str, mutation: str, error: type[Exception], message: str
) -> None:
    """Corrupt only the caller buffer; the shared verified fixture stays unchanged."""
    manifest = stage["comparison"] / "comparison_run.json"
    raw = manifest.read_bytes()
    record = json.loads(raw)
    assert record["outputs"]
    first = record["outputs"][0]
    original_output = manifest.parent / first["path"]
    original_bytes = original_output.read_bytes()
    if mutation == "missing_inventory":
        del record["outputs"]
    elif mutation == "empty_inventory":
        record["outputs"] = []
    elif mutation == "missing_file":
        missing = "not-created-output.tsv"
        assert not (manifest.parent / missing).exists()
        first["path"] = missing
    elif mutation == "hash":
        assert first["sha256"] != "0" * 64
        first["sha256"] = "0" * 64
    else:
        first["size_bytes"] += 1
    verify = (
        comparison.verify_comparison_sources
        if entrypoint == "comparison"
        else multiplicity_sources.open_verified_sources
    )
    with pytest.raises(error, match=message):
        verify(manifest, manifest_bytes=json.dumps(record).encode("utf-8"))
    assert manifest.read_bytes() == raw
    assert original_output.read_bytes() == original_bytes


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("contrast_population", ContrastPopulation.case_vs_control_subject),
        ("direction_basis", DirectionBasis.disease_vs_comparison),
    ],
    ids=["population", "direction"],
)
def test_buffered_adapter_rejects_one_core_population_or_direction_mismatch(
    stage: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    field: str,
    value: ContrastPopulation | DirectionBasis,
) -> None:
    """Isolate the adapter guard after the real upstream verification has succeeded."""
    manifest = stage["comparison"] / "comparison_run.json"
    raw = manifest.read_bytes()
    core_raw = stage["core"].read_bytes()
    real_verify = comparison.verify_comparison_sources
    verified_calls: list[Path] = []

    def different_core(
        path: Path, *, manifest_bytes: bytes | None = None, expected_sha256: str | None = None
    ) -> tuple[ComparisonRun, WorkflowRun, dict[str, ArmRun]]:
        assert manifest_bytes == raw
        record, core, arms = real_verify(
            path, manifest_bytes=manifest_bytes, expected_sha256=expected_sha256
        )
        verified_calls.append(path)
        assert core.contrast_population == record.contrast_population
        assert core.direction_basis == record.direction_basis
        assert getattr(core, field) != value
        changed = core.model_copy(update={field: value})
        before, after = core.model_dump(mode="json"), changed.model_dump(mode="json")
        assert {key for key in before if before[key] != after[key]} == {field}
        return record, changed, arms

    monkeypatch.setattr(multiplicity_sources, "verify_comparison_sources", different_core)
    with pytest.raises(
        ValueError, match=r"^Comparison population/direction differs from the verified core$"
    ):
        multiplicity_sources.open_verified_sources(manifest, manifest_bytes=raw)
    assert verified_calls == [manifest]
    assert manifest.read_bytes() == raw
    assert stage["core"].read_bytes() == core_raw


@pytest.mark.parametrize("entrypoint", ["comparison", "sources"])
def test_empty_supplied_comparison_buffer_does_not_fall_back_to_file(
    stage: dict[str, Path], entrypoint: str
) -> None:
    verify = (
        comparison.verify_comparison_sources
        if entrypoint == "comparison"
        else multiplicity_sources.open_verified_sources
    )
    with pytest.raises(ValueError, match="Invalid JSON"):
        verify(stage["comparison"], manifest_bytes=b"")


@pytest.mark.parametrize(
    "entrypoint", ["sources", "comparison", "arm", "sources-buffer", "comparison-buffer"]
)
def test_upstream_graph_verifies_each_execution_once(
    stage: dict[str, Path], monkeypatch: pytest.MonkeyPatch, entrypoint: str
) -> None:
    """Spy the actual verifiers on real completed runs, without bypassing their checks."""
    core_calls: list[Path] = []
    arm_calls: list[Path] = []
    verify_core = verify_core_run
    validate_plan = arm_runtime._validate_plan

    def counted_core(path: Path, *, expected_sha256: str | None = None) -> WorkflowRun:
        core_calls.append(path.resolve())
        assert expected_sha256 == file_sha256(path)
        return verify_core(path, expected_sha256=expected_sha256)

    def counted_plan(
        commands: list[Command], context: ArmContext, *, absent_scope_is_off: bool = False
    ) -> None:
        arm_calls.append(context.output)
        validate_plan(commands, context, absent_scope_is_off=absent_scope_is_off)

    for module in (comparison, arm_runtime, multiplicity_sources):
        if hasattr(module, "verify_core_run"):
            monkeypatch.setattr(module, "verify_core_run", counted_core)
    monkeypatch.setattr(arm_runtime, "_validate_plan", counted_plan)
    if entrypoint.startswith("sources"):
        raw = (stage["comparison"] / "comparison_run.json").read_bytes()
        loaded = (
            multiplicity_sources.open_verified_sources(stage["comparison"], manifest_bytes=raw)
            if entrypoint.endswith("buffer")
            else multiplicity_sources.open_verified_sources(stage["comparison"])
        )
        assert loaded.core.run_id == _comparison(stage).core_run_id
    elif entrypoint.startswith("comparison"):
        raw = (stage["comparison"] / "comparison_run.json").read_bytes()
        checked = (
            comparison.verify_comparison_sources(stage["comparison"], manifest_bytes=raw)[0]
            if entrypoint.endswith("buffer")
            else comparison.verify_comparison_run(stage["comparison"])
        )
        assert checked == _comparison(stage)
    else:
        assert verify_arm(stage["jed"]).arm == "jed"
    assert core_calls == [stage["core"].resolve()]
    expected = (
        [stage["jed"].parent]
        if entrypoint == "arm"
        else [stage[name].parent for name in ("noel", "jed", "ilyas")]
    )
    assert arm_calls == expected


def test_reused_core_must_be_the_arms_recorded_manifest(stage: dict[str, Path]) -> None:
    core = verify_core_run(stage["core"])
    core.manifest_path = str(stage["core"].parent / "different-run.json")
    with pytest.raises(ValueError, match=r"Core manifest.*verified core"):
        arm_runtime._verify_arm_with_core(
            stage["jed"], core, core_manifest_sha256=file_sha256(stage["core"])
        )


@pytest.mark.parametrize("with_multiplicity", [False, True])
def test_table_generation_verifies_full_graph_once_including_native_consumer(
    stage: dict[str, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    with_multiplicity: bool,
) -> None:
    """Exercise native_family and its real consumer record, not the adapter mock."""
    sidecar = tmp_path / "multiplicity" if with_multiplicity else None
    if sidecar is not None:
        run_post_arm(stage["comparison"], sidecar)
    core_calls: list[Path] = []
    arm_calls: list[Path] = []
    validate_plan = arm_runtime._validate_plan

    def counted_core(
        path: Path, *, resolver: LocationResolver | None = None, expected_sha256: str | None = None
    ) -> WorkflowRun:
        core_calls.append(path.resolve())
        assert expected_sha256 == file_sha256(path)
        return verify_core_run(path, resolver=resolver, expected_sha256=expected_sha256)

    def counted_plan(
        commands: list[Command], context: ArmContext, *, absent_scope_is_off: bool = False
    ) -> None:
        arm_calls.append(context.output)
        validate_plan(commands, context, absent_scope_is_off=absent_scope_is_off)

    for module in (comparison, arm_runtime, workflow_consumers):
        monkeypatch.setattr(module, "verify_core_run", counted_core)
    monkeypatch.setattr(arm_runtime, "_validate_plan", counted_plan)
    # This deliberately small test run may use the external pytest scratch root.
    monkeypatch.setattr(three_test_stage, "require_durable", lambda path: path.resolve())
    result = three_test_stage.run_table(
        stage["comparison"],
        tmp_path / "table",
        scratch=tmp_path / "scratch",
        multiplicity=sidecar,
    )
    assert result["core_run_id"] == _comparison(stage).core_run_id
    assert (tmp_path / "table" / "per_trait_evidence.tsv").is_file()
    assert core_calls == [stage["core"].resolve()]
    assert arm_calls == [stage[name].parent for name in ("noel", "jed", "ilyas")]


def test_comparison_rejects_changed_consumed_coverage(
    stage: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from mtp import integrated_evidence

    output = tmp_path / "comparison"

    def changed_source(argv: list[str]) -> int:
        result = integrated_evidence_main(argv)
        path = output / "integrated_evidence" / "integrated_evidence_provenance.json"
        provenance = json.loads(path.read_bytes())
        provenance["assessment_status"]["coverage_status"]["source"]["sha256"] = "0" * 64
        path.write_text(json.dumps(provenance), encoding="utf-8")
        return result

    monkeypatch.setattr(integrated_evidence, "main", changed_source)
    with pytest.raises(ValueError, match="Consumed coverage differs"):
        execute_comparison_run(stage["core"], stage["noel"], stage["jed"], stage["ilyas"], output)
    assert not (output / "comparison_run.json").exists()


def test_comparison_requires_the_coverage_file_bound_by_composition(
    stage: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Even an identical, independently inventoried sidecar is not the one bound
    # by this run's composition receipt.
    copy = tmp_path / "core_consumption.coverage.tsv"
    shutil.copyfile(stage["jed"].parent / "composition" / copy.name, copy)

    def select_other_file(run: ArmRun, step: str, name: str) -> Path:
        if name == copy.name:
            return copy
        return recorded_output(run, step, name)

    monkeypatch.setattr(comparison, "recorded_output", select_other_file)
    output = tmp_path / "comparison"
    with pytest.raises(ValueError, match="composition consumer receipt"):
        execute_comparison_run(stage["core"], stage["noel"], stage["jed"], stage["ilyas"], output)
    assert not output.exists()


def test_every_evidence_input_is_the_file_its_arm_step_recorded(stage: dict[str, Path]) -> None:
    runs = {arm: verify_arm(stage[arm]) for arm in ("noel", "jed", "ilyas")}
    expected = {
        option: str(recorded_output(runs[arm], step, name))
        for option, arm, step, name in ARM_EVIDENCE_INPUTS
    }
    assert expected["--arm2-enrichment-results"] == str(
        stage["ilyas"].parent / "trait_enrichment_all_results.tsv"
    )
    assert expected["--full-screen"] == str(
        stage["noel"].parent / "trait_direction_screen" / "trait_direction_screen.tsv"
    )
    assert expected["--sensitivity-status"] == str(
        stage["jed"].parent / "composition_sensitivity" / "sensitivity_status.json"
    )
    assert expected["--coverage-status"] == str(
        stage["jed"].parent / "composition" / "core_consumption.coverage.tsv"
    )
    provenance = _provenance(stage)
    native = provenance["native_sources"]
    assert isinstance(native, dict)
    basis = provenance["path_basis"]
    assert isinstance(basis, dict)
    provenance_path = (
        stage["comparison"] / "integrated_evidence/integrated_evidence_provenance.json"
    )
    for key, option in (
        ("arm2_enrichment", "--arm2-enrichment-results"),
        ("arm2_depletion", "--arm2-depletion-results"),
        ("full_screen", "--full-screen"),
        ("full_screen_provenance", "--full-screen-provenance"),
    ):
        assert (
            verify_reference(provenance_path, native[key], path_basis=basis)
            == Path(expected[option]).resolve()
        )
    statuses = provenance["assessment_status"]
    assert isinstance(statuses, dict)
    for key, option in (
        ("calibration_status", "--calibration-status"),
        ("orientation_status", "--orientation-provenance"),
        ("sensitivity_status", "--sensitivity-status"),
        ("coverage_status", "--coverage-status"),
    ):
        assert (
            verify_reference(provenance_path, statuses[key]["source"], path_basis=basis)
            == Path(expected[option]).resolve()
        )
    coverage_source = statuses["coverage_status"]["source"]
    assert coverage_source["format"] == "profile coverage sidecar (count-input-v1)"
    assert coverage_source["binding"] in {"matched", "profile_keys_and_vocabulary_only"}
    assert coverage_source["input_origin"] == "supplied"
    assert coverage_source["supplied"] is True
    for filename in ("integrated_evidence.tsv", "integrated_evidence_method_results.tsv"):
        table_path = stage["comparison"] / "integrated_evidence" / filename
        with table_path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert rows
        assert all(row["coverage_status"] != "pending #184" for row in rows)
        assert all("source coverage described" in row["coverage_status"] for row in rows)


def test_the_ledger_lists_the_studies_integrated_evidence_kept(stage: dict[str, Path]) -> None:
    (ledger,) = _comparison(stage).eligibility_ledgers
    assert ledger.analysis_spec_id == TABLE1_SPEC.id
    assert TABLE1_SPEC.sampling_unit == "study"
    assert ledger.included_ids == [f"bsdb:{study}" for study in range(1, 10)]
    assert ledger.included_count == 9
    assert ledger.excluded_count == 1
    assert json.loads(ledger.exclusion_counts_json) == {"zero_retained_total": 1}


def test_the_verdicts_are_the_arms_own_calibration_results(stage: dict[str, Path]) -> None:
    verdicts = {verdict.id: verdict for verdict in _comparison(stage).calibration_verdicts}
    # Two replicates leave every criterion of Noel's harness below its declared budget.
    table1 = verdicts["verdict:noel_table1_six_trait_sign_test_v1"]
    assert table1.estimator_match is True
    assert table1.outcome == CalibrationOutcome.insufficient_budget
    assert table1.replicate_budget_sufficient is False
    assert table1.null_control_passed is None
    assert table1.power_passed is None
    assert "fraction_sign_test not_certified [family_error=insufficient_budget" in (
        table1.summary_message
    )
    assert "screened_fraction_sign_test not_certified" in table1.summary_message
    assert table1.negative_control_procedure == "screened_fraction_sign_test"
    assert table1.negative_control_outcome == "not_certified"
    # Two replicates cannot settle whether the control fails as declared.
    assert table1.negative_control_as_expected is None
    assert table1.selection_uncertainty is not None
    assert "p-values are exploratory" in table1.selection_uncertainty
    assert table1.selection_uncertainty in table1.summary_message
    composition = verdicts["verdict:jed_log_ratio_vs_transformed_t_calibration"]
    assert composition.selection_uncertainty is None
    assert composition.outcome == CalibrationOutcome.different_estimator_uncalibrated
    assert composition.replicate_budget_sufficient is False
    assert composition.null_control_passed is None
    assert composition.power_passed is None
    assert "2 of 2 replicates completed" in composition.summary_message


def test_the_influence_status_is_read_and_bound(stage: dict[str, Path]) -> None:
    statuses = _provenance(stage)["assessment_status"]
    assert isinstance(statuses, dict)
    influence = statuses["taxon_influence_status"]
    assert influence["verdicts_by_procedure"] == {"fraction_sign_test": "fixture_assessment #190"}
    assert not influence["status_for_a_procedure_it_is_silent_about"].startswith("unreadable")


def _evidence_argv(
    stage: dict[str, Path], output: Path, statuses: dict[str, str | None]
) -> list[str]:
    """The stage's own integrated_evidence arguments with some status inputs replaced."""
    runs = {arm: verify_arm(stage[arm]) for arm in ("noel", "jed", "ilyas")}
    inputs: dict[str, str | None] = {
        option: str(recorded_output(runs[arm], step, name))
        for option, arm, step, name in ARM_EVIDENCE_INPUTS
    }
    inputs.update(statuses)
    pooled = stage["comparison"] / "arm1_pooled_stats"
    return [
        "--core-run",
        str(stage["core"]),
        "--output-dir",
        str(output),
        "--arm1-pooled-stats",
        str(pooled / "trait_profile_paired_contrast_trait_stats_pooled.tsv"),
        *(part for option, path in inputs.items() if path is not None for part in (option, path)),
        "--require-complete-sources",
    ]


@pytest.mark.parametrize(
    ("option", "supplied"),
    [
        ("--calibration-status", False),
        ("--sensitivity-status", True),
        ("--orientation-provenance", True),
        ("--influence-status", False),
        ("--coverage-status", True),
    ],
)
def test_complete_sources_reject_a_missing_status_input(
    stage: dict[str, Path], tmp_path: Path, option: str, supplied: bool
) -> None:
    missing = str(tmp_path / "no_such_status.json") if supplied else None
    argv = _evidence_argv(stage, tmp_path / "integrated_evidence", {option: missing})
    status = option.removeprefix("--").replace("-", "_")
    with pytest.raises(ValueError, match=f"missing source files: {status}"):
        integrated_evidence_main(argv)


def test_complete_sources_reject_an_unreadable_status(
    stage: dict[str, Path], tmp_path: Path
) -> None:
    # The influence file the fixture used before #844: valid JSON, but not a status.
    wrong = tmp_path / "native_manifest.json"
    shutil.copyfile(REPO_ROOT / "methods" / "table1_native_influence_protocol.json", wrong)
    argv = _evidence_argv(stage, tmp_path / "out", {"--influence-status": str(wrong)})
    with pytest.raises(ValueError, match=r"unbound statuses: taxon_influence_status \(unreadable"):
        integrated_evidence_main(argv)


def test_complete_sources_reject_a_status_from_other_input_bytes(
    stage: dict[str, Path], tmp_path: Path
) -> None:
    source = recorded_output(
        verify_arm(stage["noel"]), "empirical_calibration", "calibration_status.json"
    )
    content = json.loads(source.read_text(encoding="utf-8"))
    content["inputs"]["profile_sha256"] = "0" * 64
    other = tmp_path / "calibration_status.json"
    other.write_text(json.dumps(content), encoding="utf-8")
    output = tmp_path / "out"
    argv = _evidence_argv(stage, output, {"--calibration-status": str(other)})
    with pytest.raises(ValueError, match="unbound statuses: calibration_status"):
        integrated_evidence_main(argv)
    # Without the flag the same status is recorded rather than rejected.
    integrated_evidence_main([item for item in argv if item != "--require-complete-sources"])
    recorded = json.loads((output / "integrated_evidence_provenance.json").read_text())
    binding = recorded["assessment_status"]["calibration_status"]["source"]["binding"]
    assert binding == "mismatch_or_missing_identity"


@pytest.mark.parametrize(
    ("fault", "message"),
    [
        ("calibration", "absent_control"),
        ("ledger", "unreadable count profiles"),
        ("bases", "unreadable count profiles"),
    ],
)
def test_a_bad_verdict_ledger_or_basis_input_writes_nothing(
    stage: dict[str, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    fault: str,
    message: str,
) -> None:
    def unreadable(*_args: object, **_kwargs: object) -> object:
        raise ValueError("unreadable count profiles")

    if fault == "calibration":
        monkeypatch.setattr(comparison, "NOEL_NEGATIVE_CONTROL", "absent_control")
    elif fault == "ledger":
        monkeypatch.setattr(comparison, "load_profiles", unreadable)
    else:
        monkeypatch.setattr(comparison, "retained_profile_features", unreadable)
    output = tmp_path / "comparison"
    with pytest.raises(ValueError, match=message):
        execute_comparison_run(stage["core"], stage["noel"], stage["jed"], stage["ilyas"], output)
    assert not output.exists()


def _noel_status(path: Path, table1: dict[str, str], control: dict[str, str]) -> Path:
    """A calibration status whose overall statuses follow Noel's rule for these criteria."""
    from mtp.calibration import calibration_status

    rows = [
        {"procedure": procedure, "criterion": criterion, "verdict": verdict}
        for procedure, criteria in (
            ("fraction_sign_test", table1),
            ("screened_fraction_sign_test", control),
        )
        for criterion, verdict in criteria.items()
    ]
    path.write_text(json.dumps({"calibration_status": calibration_status(rows)}))
    return path


#: The production procedure's criteria as Noel's harness reports a clean run of it.
CLEAN = {"per_test_level": "pass (sanity check)", "family_error": "pass", "power_reported": "pass"}
#: The negative control failing, as the protocol declares and as on the Tier 1+2 run.
CONTROL_FAILS = {
    "per_test_level": "fail",
    "family_error": "fail",
    "selection_inflation_measured": "reported",
}
CONTROL_PASSES = {
    "per_test_level": "pass",
    "family_error": "pass",
    "selection_inflation_measured": "reported",
}


def test_clean_production_with_the_expected_control_failure(tmp_path: Path) -> None:
    status = _noel_status(tmp_path / "calibration_status.json", CLEAN, CONTROL_FAILS)
    verdict = noel_calibration_verdict(status, TABLE1_SPEC)
    # The control failing as declared says nothing against the production procedure (#855).
    assert verdict.outcome != CalibrationOutcome.anti_conservative
    assert verdict.null_control_passed is True
    assert verdict.replicate_budget_sufficient is True
    # Power has no threshold in Noel's protocol, so this is the best outcome there (#850).
    assert verdict.power_passed is None
    assert verdict.outcome == CalibrationOutcome.partially_calibrated
    assert verdict.negative_control_procedure == "screened_fraction_sign_test"
    assert verdict.negative_control_outcome == "fail"
    assert verdict.negative_control_as_expected is True
    assert verdict.selection_uncertainty is not None
    assert "selected on this corpus" in verdict.selection_uncertainty
    assert "p-values are exploratory" in verdict.selection_uncertainty
    assert "does not validate the post-hoc six-trait analysis" in verdict.selection_uncertainty
    # The qualifier travels with the summary too, so no reader sees the label without it.
    assert verdict.selection_uncertainty in verdict.summary_message
    assert "fraction_sign_test pass [" in verdict.summary_message
    assert "screened_fraction_sign_test fail [family_error=fail" in verdict.summary_message
    assert "selecting and then testing exceeds the tolerance" in verdict.summary_message


@pytest.mark.parametrize(
    "control",
    [CONTROL_PASSES, {**CONTROL_FAILS, "family_error": "pass"}],
    ids=["control_passes", "control_passes_family_error"],
)
def test_an_unexpected_control_pass_withholds_certification(
    tmp_path: Path, control: dict[str, str]
) -> None:
    status = _noel_status(tmp_path / "calibration_status.json", CLEAN, control)
    verdict = noel_calibration_verdict(status, TABLE1_SPEC)
    assert verdict.null_control_passed is None
    assert verdict.outcome != CalibrationOutcome.calibrated
    assert verdict.negative_control_as_expected is False
    assert "passed family_error, which the protocol declares it must fail" in (
        verdict.summary_message
    )
    assert "certification is withheld" in verdict.summary_message


def test_an_actual_production_null_failure_is_anti_conservative(tmp_path: Path) -> None:
    table1 = {**CLEAN, "family_error": "fail"}
    status = _noel_status(tmp_path / "calibration_status.json", table1, CONTROL_FAILS)
    verdict = noel_calibration_verdict(status, TABLE1_SPEC)
    assert verdict.outcome == CalibrationOutcome.anti_conservative
    assert verdict.null_control_passed is False
    assert verdict.negative_control_as_expected is True


def test_labelling_the_selection_is_one_switch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The owner may label the selected traits anti-conservative; that is the only change.
    monkeypatch.setattr(comparison, "SELECTION_LABELS_ANTI_CONSERVATIVE", True)
    status = _noel_status(tmp_path / "calibration_status.json", CLEAN, CONTROL_FAILS)
    verdict = noel_calibration_verdict(status, TABLE1_SPEC)
    assert verdict.outcome == CalibrationOutcome.anti_conservative
    assert "The label counts the selection of the features" in verdict.summary_message


def test_a_failed_noel_criterion_is_recorded_whatever_the_budget(tmp_path: Path) -> None:
    table1 = {**CLEAN, "family_error": "fail", "power_reported": "insufficient_budget"}
    control = {**CONTROL_FAILS, "family_error": "insufficient_budget"}
    status = _noel_status(tmp_path / "calibration_status.json", table1, control)
    verdict = noel_calibration_verdict(status, TABLE1_SPEC)
    assert verdict.outcome == CalibrationOutcome.anti_conservative
    assert verdict.null_control_passed is False
    assert verdict.replicate_budget_sufficient is False


def test_a_failed_power_criterion_is_failed_power(tmp_path: Path) -> None:
    status = _noel_status(
        tmp_path / "calibration_status.json", {**CLEAN, "power_reported": "fail"}, CONTROL_FAILS
    )
    verdict = noel_calibration_verdict(status, TABLE1_SPEC)
    assert verdict.outcome == CalibrationOutcome.null_controlled_low_power
    assert verdict.null_control_passed is True
    assert verdict.power_passed is False
    assert "fraction_sign_test fail [" in verdict.summary_message


@pytest.mark.parametrize("unevaluated", ["insufficient_budget", "not_evaluated"])
@pytest.mark.parametrize("procedure", ["fraction_sign_test", "screened_fraction_sign_test"])
def test_a_not_certified_procedure_is_an_insufficient_budget(
    tmp_path: Path, procedure: str, unevaluated: str
) -> None:
    table1, control = CLEAN, CONTROL_FAILS
    if procedure == "fraction_sign_test":
        table1 = {**CLEAN, "family_error": unevaluated}
    else:
        control = {**CONTROL_FAILS, "per_test_level": unevaluated, "family_error": unevaluated}
    status = _noel_status(tmp_path / "calibration_status.json", table1, control)
    verdict = noel_calibration_verdict(status, TABLE1_SPEC)
    assert verdict.outcome == CalibrationOutcome.insufficient_budget
    assert verdict.replicate_budget_sufficient is False
    assert verdict.null_control_passed is None
    assert f"{procedure} not_certified" in verdict.summary_message
    if procedure == "screened_fraction_sign_test":
        assert verdict.negative_control_as_expected is None


@pytest.mark.parametrize(
    ("procedure", "overall"),
    [("fraction_sign_test", "pass"), ("screened_fraction_sign_test", "not_certified")],
)
def test_an_overall_status_its_criteria_contradict_is_an_error(
    tmp_path: Path, procedure: str, overall: str
) -> None:
    path = _noel_status(
        tmp_path / "calibration_status.json", {**CLEAN, "family_error": "fail"}, CONTROL_FAILS
    )
    content = json.loads(path.read_text())
    content["calibration_status"][procedure]["overall"] = overall
    path.write_text(json.dumps(content))
    with pytest.raises(ValueError, match=f"records '{procedure}' as '{overall}'"):
        noel_calibration_verdict(path, TABLE1_SPEC)


@pytest.mark.parametrize("procedure", ["fraction_sign_test", "screened_fraction_sign_test"])
def test_a_status_without_either_procedure_is_an_error(tmp_path: Path, procedure: str) -> None:
    path = _noel_status(tmp_path / "calibration_status.json", CLEAN, CONTROL_FAILS)
    content = json.loads(path.read_text())
    del content["calibration_status"][procedure]
    path.write_text(json.dumps(content))
    with pytest.raises(ValueError, match=procedure):
        noel_calibration_verdict(path, TABLE1_SPEC)


COMPOSITION_COLUMNS = (
    "seed",
    "stream",
    "unit",
    "replicate",
    "correction",
    "threshold",
    "n_tests",
    "significant",
)


def _composition_rows(replicates: int) -> list[dict[str, object]]:
    """Rows in the producer's order: each threshold, then BH and BY, for each replicate."""
    return [
        {
            "seed": 182,
            "stream": "complete_null_study_flip",
            "unit": "study",
            "replicate": replicate,
            "correction": correction,
            "threshold": threshold,
            "n_tests": 317,
            "significant": int(replicate % 7 == 0 and correction == "BH"),
        }
        for replicate in range(replicates)
        for threshold in (0.05, 0.01, 0.001)
        for correction in ("BH", "BY")
    ]


def _composition_summary(replicates: int) -> dict[str, object]:
    called = len(range(0, replicates, 7))
    return {
        "seed": 182,
        "stream": "complete_null_study_flip",
        "unit": "study",
        "n_traits": 317,
        "replicates_requested": replicates,
        "replicates_completed": replicates,
        "summary": [
            {
                "correction": correction,
                "threshold": threshold,
                "replicates": replicates,
                "replicates_with_any_call": called if correction == "BH" else 0,
            }
            for correction in ("BH", "BY")
            for threshold in (0.05, 0.01, 0.001)
        ],
    }


def _composition_verdict(
    root: Path, rows: list[dict[str, object]], summary: dict[str, object]
) -> CalibrationVerdict:
    summary_path = root / "composition_calibration_summary.json"
    summary_path.write_text(json.dumps(summary))
    table = root / "composition_calibration_replicates.tsv"
    lines = ["\t".join(COMPOSITION_COLUMNS)]
    lines += ["\t".join(str(row[column]) for column in COMPOSITION_COLUMNS) for row in rows]
    table.write_text("\n".join(lines) + "\n")
    return jed_calibration_verdict(
        summary_path,
        table,
        STANDARD_ANALYSIS_SPECS["jed_table1_paired_log_ratio_sign_test_v1"],
        STANDARD_ANALYSIS_SPECS["jed_composition_arcsine_sqrt_ttest_calibration_v1"],
    )


def test_a_complete_composition_table_meets_the_budget(tmp_path: Path) -> None:
    verdict = _composition_verdict(tmp_path, _composition_rows(100), _composition_summary(100))
    assert verdict.replicate_budget_sufficient is True
    assert verdict.null_control_passed is None
    assert verdict.negative_control_procedure is None
    assert "100 of 100 replicates completed" in verdict.summary_message


@pytest.mark.parametrize(
    ("case", "message"),
    [
        ("final_replicate_truncated", "truncated"),
        ("duplicate_cell", "duplicate row"),
        ("replicate_out_of_range", "outside 0..99"),
        ("other_stream", "inconsistent"),
        ("summary_cell_count", "per-cell replicate counts disagree"),
        ("summary_completed", "records 100 complete"),
    ],
)
def test_an_incomplete_or_inconsistent_composition_table_is_an_error(
    tmp_path: Path, case: str, message: str
) -> None:
    rows, summary = _composition_rows(100), _composition_summary(100)
    if case == "final_replicate_truncated":
        # The producer's last five rows: replicate 99 keeps only its first cell (#856).
        rows = rows[:-5]
    elif case == "duplicate_cell":
        rows = [*rows, rows[0]]
    elif case == "replicate_out_of_range":
        rows = [{**row, "replicate": 100} if row["replicate"] == 99 else row for row in rows]
    elif case == "other_stream":
        rows = [*rows[:3], {**rows[3], "stream": "complete_null_experiment_flip"}, *rows[4:]]
    elif case == "summary_cell_count":
        groups = [{"correction": "BH", "threshold": 0.05, "replicates": 99}]
        summary = {**summary, "summary": groups}
    else:
        summary = {**summary, "replicates_completed": 99}
    with pytest.raises(ValueError, match=message):
        _composition_verdict(tmp_path, rows, summary)


def _ledger(included: list[str], excluded: int) -> EligibilityLedger:
    return build_eligibility_ledger(
        ledger_id=f"ledger:{TABLE1_SPEC.id}",
        analysis_spec_id=TABLE1_SPEC.id,
        contrast_population=ContrastPopulation.all_paired,
        included_ids=included,
        exclusion_counts={"zero_retained_total": excluded},
    )


@pytest.mark.parametrize(
    "exclusion",
    [
        None,
        {"studies_before": 3, "studies_after": 2, "studies_lost": 1},
        {"study_ids_after": ["bsdb:1", "bsdb:2"], "studies_after": 2, "studies_lost": 1},
        {
            "study_ids_after": ["bsdb:1", "bsdb:2"],
            "studies_before": 4,
            "studies_after": 2,
            "studies_lost": 1,
        },
        {
            "study_ids_after": ["bsdb:1", "bsdb:3"],
            "studies_before": 3,
            "studies_after": 2,
            "studies_lost": 1,
        },
    ],
)
def test_a_ledger_must_reconcile_with_the_recorded_exclusion(
    exclusion: dict[str, object] | None,
) -> None:
    ledger = _ledger(["bsdb:1", "bsdb:2"], 1)
    provenance = {} if exclusion is None else {"pair_exclusion": exclusion}
    with pytest.raises(ValueError, match="pair_exclusion"):
        reconcile_ledger(ledger, provenance)
    complete = {
        "study_ids_after": ["bsdb:1", "bsdb:2"],
        "studies_before": 3,
        "studies_after": 2,
        "studies_lost": 1,
    }
    reconcile_ledger(ledger, {"pair_exclusion": complete})


def test_a_ledger_needs_a_study_level_spec(stage: dict[str, Path]) -> None:
    signature = STANDARD_ANALYSIS_SPECS["ilyas_signature_hypergeometric_ora_v1"]
    with pytest.raises(ValueError, match="directional_signature"):
        shared_basis_ledger(
            signature, verify_core_run(stage["core"]), ContrastPopulation.all_paired
        )


def test_an_input_no_step_recorded_is_an_error(stage: dict[str, Path]) -> None:
    run: ArmRun = verify_arm(stage["noel"])
    with pytest.raises(ValueError, match="records no 'taxon_influence' step"):
        recorded_output(run, "taxon_influence", "taxon_influence_status.json")
    with pytest.raises(ValueError, match=r"0 files named 'coverage_status\.json'"):
        recorded_output(run, "contrast_orientation", "coverage_status.json")


def test_recorded_output_resolves_historical_collection_inventory_member(
    stage: dict[str, Path],
) -> None:
    """Completed pre-#1264 arm runs recorded core_consumption.coverage.tsv in the step
    directory collection inventory without a separate file entry; recorded_output resolves
    it unambiguously and still rejects duplicate names across subdirectories."""
    jed_run = verify_arm(stage["jed"])
    expected = stage["jed"].parent / "composition" / "core_consumption.coverage.tsv"
    historical_steps = [
        step.model_copy(
            update={
                "outputs": [
                    out
                    for out in (step.outputs or [])
                    if Path(out.path).name != "core_consumption.coverage.tsv"
                ]
            }
        )
        if step.id == "composition"
        else step
        for step in (jed_run.steps or [])
    ]
    historical_run = jed_run.model_copy(update={"steps": historical_steps})
    assert recorded_output(historical_run, "composition", "core_consumption.coverage.tsv") == (
        expected
    )

    comp_step = next(step for step in historical_steps if step.id == "composition")
    collection = next(
        out for out in (comp_step.outputs or []) if out.storage_kind == StorageKind.collection
    )
    dup_member = collection.inventory[0].model_copy(
        update={"path": "nested/core_consumption.coverage.tsv"}
    )
    ambiguous_collection = collection.model_copy(
        update={"inventory": [*collection.inventory, dup_member]}
    )
    ambiguous_step = comp_step.model_copy(update={"outputs": [ambiguous_collection]})
    ambiguous_run = jed_run.model_copy(
        update={"steps": [ambiguous_step if s.id == "composition" else s for s in historical_steps]}
    )
    pattern = r"recorded 2 files named 'core_consumption\.coverage\.tsv'"
    with pytest.raises(ValueError, match=pattern):
        recorded_output(ambiguous_run, "composition", "core_consumption.coverage.tsv")


Bases = list[dict[str, object]]
COUNT_BASIS, ORA_BASIS = "basis:count_profiles_non_mediadive", "basis:ora_profiles_binary"


def _comparison_copy(
    stage: dict[str, Path], tmp_path: Path, edit: Callable[[Bases], Bases] | None = None
) -> Path:
    """A copy of the verified comparison run, with its recorded analysis bases edited."""
    copy = tmp_path / "comparison"
    shutil.copytree(stage["comparison"], copy)
    manifest = copy / "comparison_run.json"
    record = json.loads(manifest.read_text(encoding="utf-8"))
    record["manifest_path"] = str(manifest.resolve())
    bases = record["analysis_bases"]
    assert [basis["id"] for basis in bases] == [COUNT_BASIS, ORA_BASIS]
    if edit is not None:
        record["analysis_bases"] = edit(bases)
    manifest.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return copy


def _replace(index: int, field: str, value: str | int) -> Callable[[Bases], Bases]:
    """Replace one field of one recorded basis, which must change its value."""

    def edit(bases: Bases) -> Bases:
        assert bases[index][field] != value
        return [{**basis, field: value} if at == index else basis for at, basis in enumerate(bases)]

    return edit


def _as_merged(basis: dict[str, object]) -> dict[str, object]:
    """A basis as a bad merge of #828 and #829 could bring it back."""
    return {
        **basis,
        "retained_feature_count": 317,
        "rollup_policy": "ncbi_taxonomy_closure_rollup_off",
    }


def test_an_unchanged_copy_of_the_comparison_verifies(
    stage: dict[str, Path], tmp_path: Path
) -> None:
    """The copy the tampering tests start from is itself a valid comparison run."""
    copy = _comparison_copy(stage, tmp_path)
    assert verify_comparison_run(copy).analysis_bases == _comparison(stage).analysis_bases


@pytest.mark.parametrize("variant", ["historical-f0cb5b7", "arbitrary-schema-valid"])
def test_recorded_specs_are_preserved_without_semantic_revalidation(
    stage: dict[str, Path], tmp_path: Path, variant: str
) -> None:
    """All historical or arbitrary descriptive fields pass unchanged (#1498, #1606).

    This uses a real historical declaration list in a synthetic verified run;
    upstream/hash/basis/output checks do not certify those declaration strings.
    """
    copy = _comparison_copy(stage, tmp_path)
    manifest = copy / "comparison_run.json"
    record = json.loads(manifest.read_text(encoding="utf-8"))
    current = {item["id"]: AnalysisSpec.model_validate(item) for item in record["analysis_specs"]}
    if variant == "historical-f0cb5b7":
        fixture = REPO_ROOT / "tests/fixtures/comparison_specs/analysis_specs_f0cb5b7.json"
        record["analysis_specs"] = json.loads(fixture.read_text(encoding="utf-8"))
        historical = {
            item["id"]: AnalysisSpec.model_validate(item) for item in record["analysis_specs"]
        }
        assert historical.keys() == current.keys()
        assert {key for key in historical if historical[key] != current[key]} == {
            "jed_pooled_contrast_fraction_diff_v1",
            "ilyas_signature_hypergeometric_ora_v1",
            "jed_table1_paired_log_ratio_sign_test_v1",
            "jed_composition_arcsine_sqrt_ttest_calibration_v1",
            "historical_native_taxon_influence_experiment_weighted_v1",
        }
        pooled_id = "jed_pooled_contrast_fraction_diff_v1"
        assert historical[pooled_id].kernel != current[pooled_id].kernel
        assert historical[pooled_id].estimand != current[pooled_id].estimand
    else:
        for spec in record["analysis_specs"]:
            for field in AnalysisSpec.model_fields.keys() - {"id"}:
                replacement = f"unreviewed fixture {field} for {spec['id']}"
                assert spec[field] != replacement
                spec[field] = replacement
    recorded_bytes = json.dumps(record).encode("utf-8")
    manifest.write_bytes(recorded_bytes)
    verified = verify_comparison_run(copy)
    assert (
        verified.analysis_specs == ComparisonRun.model_validate_json(recorded_bytes).analysis_specs
    )
    assert manifest.read_bytes() == recorded_bytes


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("retained_feature_count", 317),
        ("rollup_policy", "ncbi_taxonomy_closure_rollup_off"),
        ("feature_filter_id", "sha256:" + "0" * 64),
        ("feature_catalog_sha256", "0" * 64),
    ],
)
def test_verification_rederives_the_analysis_bases_from_the_core(
    stage: dict[str, Path], tmp_path: Path, field: str, value: str | int
) -> None:
    """A record whose bases its verified core does not derive fails: another trait count,
    scope, retained-feature identity or catalog (#817, #860)."""
    copy = _comparison_copy(stage, tmp_path, _replace(0, field, value))
    with pytest.raises(ValueError, match=f"{COUNT_BASIS} {field}"):
        verify_comparison_run(copy)


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        pytest.param(
            lambda bases: [_as_merged(bases[0]), _as_merged(bases[1]), *bases],
            "records analysis bases",
            id="both_sides_of_a_merge",
        ),
        pytest.param(lambda bases: [*bases, *bases], "records analysis bases", id="repeated"),
        pytest.param(lambda bases: bases[::-1], "records analysis bases", id="swapped"),
        pytest.param(lambda bases: bases[:1], "records analysis bases", id="missing_ora"),
        pytest.param(
            lambda bases: [*bases, {**bases[1], "id": "basis:extra"}],
            "records analysis bases",
            id="extra",
        ),
        pytest.param(
            _replace(1, "retained_feature_count", 317),
            f"{ORA_BASIS} retained_feature_count",
            id="ora_field",
        ),
    ],
)
def test_verification_refuses_any_other_list_of_bases(
    stage: dict[str, Path], tmp_path: Path, edit: Callable[[Bases], Bases], message: str
) -> None:
    """The recorded bases must be exactly the derived ones, in order, each once (#941, #942)."""
    copy = _comparison_copy(stage, tmp_path, edit)
    with pytest.raises(ValueError, match=message):
        verify_comparison_run(copy)
