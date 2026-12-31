"""Publish declared sensitivity runs bound to one pinned completed table (#2952).

The parent bundle is read with the completed-table reader, which verifies the
comparison, the core and the arms it was built from. The gate then rebuilds the
released tables from the bound sources. Only when the rebuild equals the
release are the named runs computed. Each run publishes one table and one run
record; all of them reach the new output directory together or not at all.
"""

from __future__ import annotations

import json
import uuid
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from git import Repo

from mtp.condition_harmonization import ALIASES_PATH, AUDIT_PATH
from mtp.delta_z_derived.stage import (
    _cleanup_failed_output,
    _create_parents,
    _declared_roots,
    _directory_identity,
    _durable,
    _input_inventory,
)
from mtp.multiple_testing import canonical_sha256
from mtp.paths import file_sha256
from mtp.sensitivity_runs.carriers import DECLARATION_PATH as CARRIERS_PATH
from mtp.sensitivity_runs.conditions import (
    CONDITION_RUN_NAMES,
    TRAIT_LIST,
    Declarations,
    condition_runs,
    default_declarations,
)
from mtp.sensitivity_runs.extended import EXTRA_NAMES, extend
from mtp.sensitivity_runs.gate import check_release
from mtp.sensitivity_runs.heterogeneity import DECLARATION_PATH
from mtp.sensitivity_runs.inputs import load_inputs
from mtp.sensitivity_runs.oxygen import GROUPS_PATH
from mtp.sensitivity_runs.oxygen_sources import DECLARATION_PATH as PANEL_PATH
from mtp.sensitivity_runs.runs import RUNS, RunOutput
from mtp.sensitivity_runs.site_variants import DECLARATION_PATH as SITE_VARIANTS_PATH
from mtp.three_test_table.reader import (
    CompletedTable,
    load_completed_table,
    recheck_completed_table,
)
from mtp.three_test_table.stage import (
    _disjoint,
    _inventory,
    _manifest_roots,
    _probe_publication,
    _publish_directory,
    _source_roots,
)
from mtp.three_test_table.stage import _producer as _parent_producer

VERSION = "sensitivity-runs-v1"
METHODS = "methods/sensitivity_runs.md"
RUN_NAMES = (*RUNS, *CONDITION_RUN_NAMES)
PARENT_FIELDS = (
    "core_run_id",
    "comparison_run_id",
    "source_run_ids",
    "source_commits",
    "strain_rollup",
    "scope_role",
    "contrast_population",
    "direction_basis",
)


def _producer(requested_commit: str | None) -> dict[str, Any]:
    """Extend the parent producer inventory with this package and its declared files."""
    record = _parent_producer(requested_commit)
    package = Path(__file__).resolve().parent
    root = package.parents[2]
    inventory = dict(record["code_inventory"])
    declared = [
        root / METHODS,
        ALIASES_PATH,
        AUDIT_PATH,
        TRAIT_LIST,
        GROUPS_PATH,
        PANEL_PATH,
        DECLARATION_PATH,
        CARRIERS_PATH,
        SITE_VARIANTS_PATH,
    ]
    for path in [*package.glob("*.py"), *declared]:
        inventory[path.relative_to(root).as_posix()] = file_sha256(path)
    with Repo(root) as repository:
        record["code_dirty"] = repository.is_dirty(untracked_files=True)
    record["code_inventory"] = dict(sorted(inventory.items()))
    record["implementation_sha256"] = canonical_sha256(record["code_inventory"])
    record["methods_sha256"] = file_sha256(root / METHODS)
    return record


def _recheck(
    bundle: CompletedTable,
    additional: dict[Path, dict[str, Any]],
    producer: dict[str, Any],
    code_commit: str | None,
) -> None:
    recheck_completed_table(bundle)
    if any(_inventory(path) != identity for path, identity in additional.items()):
        raise ValueError("Sensitivity-run input identity changed")
    if _producer(code_commit) != producer:
        raise ValueError("Sensitivity-run producer changed")


def selected_runs(names: Sequence[str] | None) -> list[str]:
    """No name retains the standard five runs. Extended analyses are opt-in."""
    if names is None:
        return list(RUN_NAMES)
    if not names or len(set(names)) != len(names):
        raise ValueError("Name each sensitivity run once")
    unknown = sorted(set(names) - set(RUN_NAMES) - set(EXTRA_NAMES))
    if unknown:
        raise ValueError(f"Unknown sensitivity run: {', '.join(unknown)}")
    return list(names)


def _check_family(bundle: CompletedTable, traits: Sequence[str], family_size: int) -> None:
    """The caller's declared family size must be the family of the bound run."""
    if isinstance(family_size, bool) or not isinstance(family_size, int) or family_size < 1:
        raise ValueError("family_size must be a positive integer")
    if len(set(traits)) != len(traits):
        raise ValueError("Duplicate trait in the bound trait family")
    if len(traits) != family_size or bundle.record.get("family_size") != family_size:
        raise ValueError(
            f"Declared family size {family_size} differs from the bound trait family "
            f"({len(traits)} retained traits)"
        )
    if bundle.record.get("retained_traits") != list(traits):
        raise ValueError("Bound trait family differs from the parent record")


def run_sensitivity(
    three_test: Path,
    comparison: Path,
    output: Path,
    *,
    expected_sha256: str,
    family_size: int,
    runs: Sequence[str] | None = None,
    declarations: Declarations | None = None,
    code_commit: str | None = None,
) -> dict[str, dict[str, Any]]:
    """Gate on the release, then publish one table and one record for each named run."""
    if output.exists() or output.is_symlink():
        raise FileExistsError("Choose a new sensitivity-run output directory")
    output = _durable(output)
    names = selected_runs(runs)
    parent_path = three_test / "three_test_run.json" if three_test.is_dir() else three_test
    comparison_path = comparison / "comparison_run.json" if comparison.is_dir() else comparison
    roots = _declared_roots(parent_path, comparison_path)
    _disjoint(output, roots)
    producer = _producer(code_commit)
    selection = declarations or default_declarations()
    declared = {**RUNS, **condition_runs(selection)}
    bundle = load_completed_table(three_test, comparison, expected_sha256=expected_sha256)
    roots.extend(
        [bundle.root, *_source_roots(bundle.sources, multiplicity=None, label_support=None)]
    )
    # Snapshots include auxiliary source files whose roots the comparison may not declare.
    roots.extend(_manifest_roots(list(bundle.snapshots), multiplicity=None, label_support=None))
    _disjoint(output, roots)
    inputs = load_inputs(bundle)
    _check_family(bundle, inputs.traits, family_size)
    additional = dict(inputs.identities)
    declared.update(extend(names, bundle, additional, selection.trait_list))
    roots.extend(_manifest_roots(list(additional), multiplicity=None, label_support=None))
    _disjoint(output, roots)
    _probe_publication(output, roots)
    baseline = check_release(bundle, inputs)
    results: dict[str, RunOutput] = {name: declared[name].build(baseline) for name in names}
    _recheck(bundle, additional, producer, code_commit)
    invocation = uuid.uuid4().hex
    shared: dict[str, Any] = {
        "version": VERSION,
        "invocation_id": f"sensitivity-runs-{invocation}",
        "runs_in_invocation": names,
        "recorded_at": datetime.now(UTC).isoformat(),
        **producer,
        "parent_run_id": bundle.record["run_id"],
        "parent_manifest_sha256": expected_sha256,
        "parent_producer": {name: bundle.record[name] for name in ("code_commit", "code_dirty")},
        **{name: bundle.record[name] for name in PARENT_FIELDS},
        "family": {
            "size": len(inputs.traits),
            "declared_size": family_size,
            "source": "retained traits of the bound run, in the parent's order",
            "trait_ids_sha256": canonical_sha256(list(inputs.traits)),
        },
        "gate": baseline.record,
        "source_rows": {
            "reported_taxa_rows": inputs.reported_rows,
            "reported_taxa_rows_outside_lists": inputs.reported_rows_outside_lists,
            "taxa_in_matrix": len(inputs.matrix),
        },
        "parent_input_inventory": bundle.record["inputs"],
        "inputs": _input_inventory({**bundle.snapshots, **additional}),
    }
    staging = output.parent / f".{output.name}-staging-{uuid.uuid4().hex}"
    _durable(staging)
    _disjoint(staging, roots)
    created: list[tuple[Path, tuple[int, int]]] = []
    staging_identity: tuple[int, int] | None = None
    records: dict[str, dict[str, Any]] = {}
    try:
        _create_parents(output.parent, created)
        # An exclusive mkdir never grants ownership of a colliding path.
        staging.mkdir()
        staging_identity = _directory_identity(staging)
        if staging_identity is None:
            raise FileNotFoundError(f"Created staging directory disappeared: {staging}")
        for name, result in results.items():
            table = staging / f"{name}.tsv"
            result.table.to_csv(table, sep="\t", index=False, lineterminator="\n")
            records[name] = {
                **shared,
                "run": name,
                "run_id": f"sensitivity-{name}-{invocation}",
                "description": declared[name].description,
                "policies": dict(declared[name].policies),
                "counts": result.counts,
                "populations": result.populations,
                "table": {"rows": len(result.table), "columns": list(result.table.columns)},
                "outputs": {table.name: _inventory(table)},
            }
        _recheck(bundle, additional, producer, code_commit)
        for name, record in records.items():
            (staging / f"{name}.json").write_text(
                json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n",
                encoding="utf-8",
            )
        _publish_directory(staging, output)
    except BaseException as error:
        # Clean up on body interruptions too, without masking the original failure.
        try:
            _cleanup_failed_output(staging, staging_identity, created)
        except Exception as cleanup_error:
            error.add_note(
                f"Output cleanup failed ({type(cleanup_error).__name__}): {cleanup_error}"
            )
        raise
    return records
