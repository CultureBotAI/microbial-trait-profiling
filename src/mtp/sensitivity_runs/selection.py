"""How the BugSigDB export becomes the paired comparisons, rule by rule (#2979).

The core run archives its export, its ingest log and one selection decision per
experiment. This run counts what each rule leaves, in the order the code applies the
rules, and refuses the result unless the last step is the paired population of the
gate-checked release. It also lists the studies that more than one harmonized
condition shares. It runs no test.
"""

from __future__ import annotations

import json
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Any

import pandas as pd

from mtp.contrast_orientation import CASE_VS_CONTROL_SUBJECT, DISEASE_VS_HEALTHY
from mtp.human_host_corpus import CORPUS_SEQUENCING_TYPES
from mtp.ingest import _parse_experiment_id, _parse_signature_id, _parse_study_id, _read_csv
from mtp.sensitivity_runs.conditions import stool_conditions
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import Identity, PairKey
from mtp.sensitivity_runs.ledger import ALL_SITES, FECES, LISTS_PER_COMPARISON
from mtp.sensitivity_runs.runs import RunOutput, _population, _studies
from mtp.three_test_table.reader import CompletedTable
from mtp.three_test_table.stage import _inventory

NAME = "selection_flow"
PRODUCTS = ("raw_dump", "ingest_log", "contrast_selection", "source_signatures")
STEP = "step"
DECISION = "decision"
SHARED = "shared_studies"
SELECTED = "selected"

COLUMNS = [
    "run",
    "row_kind",
    "position",
    "step",
    "rule",
    "code",
    "exclusion_reason",
    "contrast_class",
    "contrast_type",
    "control_tier",
    "population",
    "condition",
    "second_condition",
    "studies",
    "experiments",
    "signatures",
    "lists",
    "experiments_left_out",
    "signatures_left_out",
]
COUNT_COLUMNS = ("position", *COLUMNS[COLUMNS.index("studies") :])

SignatureKey = tuple[str, str, str]


@dataclass(frozen=True)
class Rule:
    """One selection rule in words, with the code that applies it."""

    step: str
    words: str
    code: str


EXPORT = Rule(
    "export",
    "every signature of the BugSigDB export that has an identifier",
    "src/mtp/ingest.py:ingest",
)
READABLE = Rule(
    "readable_signature",
    "the signature names a direction and at least one readable taxon",
    "src/mtp/ingest.py:_build_study_record",
)
# The archived reasons, in the order in which population._reason checks them.
POPULATION_CODE = "src/mtp/workflow/population.py:_reason"
CLASSIFIER_CODE = "src/mtp/contrast_orientation.py:classify"
TIER_CODE = "src/mtp/contrast_orientation.py:_classify_control_tier"
SELECTION: dict[str, Rule] = {
    "non_human": Rule("human_host", "the recorded host is Homo sapiens", POPULATION_CODE),
    "unpaired": Rule(
        "both_directions",
        "the experiment has an increased and a decreased signature",
        POPULATION_CODE,
    ),
    "contrast_class": Rule(
        DISEASE_VS_HEALTHY,
        "one group has the disease and the other is a comparison group without it",
        CLASSIFIER_CODE,
    ),
    "contrast_type": Rule(
        CASE_VS_CONTROL_SUBJECT,
        "the controls are other people, not other tissue of the patients, and have no other "
        "disease that the classifier recognises",
        TIER_CODE,
    ),
    "control_tier": Rule(
        "control_tier_1_or_2",
        "the controls are described as healthy or normal, or as without the condition; "
        "hospital, symptomatic, precursor-lesion and patient controls and treated cases are "
        "left out",
        TIER_CODE,
    ),
    "sequencing_type": Rule(
        "sequencing_type",
        f"the recorded sequencing type is {' or '.join(CORPUS_SEQUENCING_TYPES)}",
        POPULATION_CODE,
    ),
}
MERGED = Rule(
    "one_list_per_direction",
    "signatures of one experiment and direction form one list",
    "src/mtp/workflow/operations.py:count_profiles",
)


def bound_products(bundle: CompletedTable, extra: dict[Path, Identity]) -> dict[str, Path]:
    """The archived files of the core run, each at its recorded hash."""
    paths = {}
    for name in PRODUCTS:
        path = bundle.sources.product(name)
        extra[path] = identity = _inventory(path)
        if identity["sha256"] != bundle.sources.expected_digest(path):
            raise GateMismatch(f"Selection input differs from the core run: {name}")
        paths[name] = path
    return paths


def read_export(path: Path) -> list[SignatureKey]:
    """Study, experiment and signature of every export row, keyed as the ingest keys them."""
    identifiers = [row["BSDB ID"].strip() for row in _read_csv(path)]
    keys = [
        (_parse_study_id(value), _parse_experiment_id(value), _parse_signature_id(value))
        for value in identifiers
        if value
    ]
    if len(set(keys)) != len(keys):
        raise GateMismatch("The export repeats a signature identifier")
    return keys


def read_skipped(path: Path) -> set[str]:
    """Signatures the archived ingest log records as skipped."""
    entries = json.loads(path.read_text(encoding="utf-8"))
    skipped = [
        str(entry["id"])
        for entry in entries
        if entry["level"] == "skip" and entry["entity"] == "signature"
    ]
    return set(skipped)


def read_decisions(path: Path) -> dict[PairKey, dict[str, str]]:
    """The archived decision for every ingested experiment."""
    fields = ("exclusion_reason", "contrast_class", "contrast_type", "control_tier")
    decisions = {}
    for row in json.loads(path.read_text(encoding="utf-8"))["experiments"]:
        found = {field: str(row[field] or "") for field in fields}
        found["exclusion_reason"] = found["exclusion_reason"] or SELECTED
        if bool(row["selected"]) != (found["exclusion_reason"] == SELECTED):
            raise GateMismatch("An archived decision and its reason disagree")
        decisions[str(row["study_id"]), str(row["experiment_id"])] = found
    unknown = {found["exclusion_reason"] for found in decisions.values()} - {SELECTED, *SELECTION}
    if unknown:
        raise GateMismatch(f"Undeclared exclusion reasons: {sorted(unknown)}")
    return decisions


def _step(rule: Rule, position: int, kept: list[SignatureKey], before: int) -> dict[str, Any]:
    experiments = {key[:2] for key in kept}
    return {
        "row_kind": STEP,
        "position": position,
        "step": rule.step,
        "rule": rule.words,
        "code": rule.code,
        "studies": len({study for study, _ in experiments}),
        "experiments": len(experiments),
        "signatures": len(kept),
        "signatures_left_out": before - len(kept),
    }


def step_rows(
    exported: list[SignatureKey],
    ingested: Mapping[str, tuple[str, str, str]],
    skipped: set[str],
    decisions: Mapping[PairKey, Mapping[str, str]],
    released: Iterable[PairKey],
) -> list[dict[str, Any]]:
    """What is left after each rule, ending at the released paired population."""
    kept = [key for key in exported if key[2] not in skipped]
    if {key[2]: key[:2] for key in kept} != {
        name: (study, experiment) for name, (study, experiment, _) in ingested.items()
    }:
        raise GateMismatch("The export without the skipped signatures is not the ingested corpus")
    if {key[:2] for key in kept} != set(decisions):
        raise GateMismatch("The selection does not decide every ingested experiment once")
    rows = [_step(EXPORT, 1, exported, len(exported)), _step(READABLE, 2, kept, len(exported))]
    for reason, rule in SELECTION.items():
        left = [key for key in kept if decisions[key[:2]]["exclusion_reason"] != reason]
        rows.append(_step(rule, len(rows) + 1, left, len(kept)))
        kept = left
    if {key[:2] for key in kept} != set(released):
        raise GateMismatch("The selected experiments are not the released paired comparisons")
    lists = {(*key[:2], ingested[key[2]][2]) for key in kept}
    if len(lists) != LISTS_PER_COMPARISON * len({key[:2] for key in kept}):
        raise GateMismatch("A selected experiment does not have two lists")
    rows.append(_step(MERGED, len(rows) + 1, kept, len(kept)) | {"lists": len(lists)})
    for earlier, later in zip([rows[0], *rows], rows, strict=False):
        later["experiments_left_out"] = earlier["experiments"] - later["experiments"]
    return rows


def decision_rows(decisions: Mapping[PairKey, Mapping[str, str]]) -> list[dict[str, Any]]:
    """Experiments and studies of every combination of reason, contrast and control tier."""
    cells: dict[tuple[str, str, str, str], list[PairKey]] = {}
    for key, found in decisions.items():
        cell = (
            found["exclusion_reason"],
            found["contrast_class"],
            found["contrast_type"],
            found["control_tier"],
        )
        cells.setdefault(cell, []).append(key)
    return [
        {
            "row_kind": DECISION,
            "exclusion_reason": reason,
            "contrast_class": contrast_class,
            "contrast_type": contrast_type,
            "control_tier": tier,
            "studies": len(_studies(keys)),
            "experiments": len(keys),
        }
        for (reason, contrast_class, contrast_type, tier), keys in sorted(cells.items())
    ]


def shared_rows(base: Baseline) -> list[dict[str, Any]]:
    """Every two harmonized conditions with a study in common, at all sites and in stool."""
    conditions = stool_conditions(base)
    rows = []
    for population, scope in (
        (ALL_SITES, frozenset(base.pairs.index)),
        (FECES, conditions.feces),
    ):
        studies = {name: _studies(pairs & scope) for name, pairs in conditions.named.items()}
        for first, second in combinations(sorted(studies), 2):
            common = studies[first] & studies[second]
            if common:
                rows.append(
                    {
                        "row_kind": SHARED,
                        "population": population,
                        "condition": first,
                        "second_condition": second,
                        "studies": len(common),
                    }
                )
    return rows


def build_selection(base: Baseline, *, paths: Mapping[str, Path]) -> RunOutput:
    """The selection flow, its decisions and the studies conditions share."""
    table = pd.read_csv(paths["source_signatures"], sep="\t", dtype=str, keep_default_na=False)
    ingested = {
        str(row["signature_id"]): (
            str(row["study_id"]),
            str(row["experiment_id"]),
            str(row["direction"]),
        )
        for row in table.to_dict("records")
    }
    if len(ingested) != len(table):
        raise GateMismatch("The ingested corpus repeats a signature")
    decisions = read_decisions(paths["contrast_selection"])
    released = frozenset(base.pairs.index)
    steps = step_rows(
        read_export(paths["raw_dump"]),
        ingested,
        read_skipped(paths["ingest_log"]),
        decisions,
        released,
    )
    shared = shared_rows(base)
    records = [{"run": NAME, **row} for row in (*steps, *decision_rows(decisions), *shared)]
    reasons = Counter(found["exclusion_reason"] for found in decisions.values())
    flow = pd.DataFrame.from_records(records).reindex(columns=COLUMNS)
    for column in COUNT_COLUMNS:
        flow[column] = flow[column].astype("Int64")
    return RunOutput(
        flow,
        [
            _population(
                ALL_SITES, "every paired comparison of the bound run", released, len(released)
            )
        ],
        {
            "ingested_experiments": len(decisions),
            "selected_experiments": reasons[SELECTED],
            "condition_pairs_sharing_a_study": sum(
                row["population"] == ALL_SITES for row in shared
            ),
            "condition_pairs_sharing_a_stool_study": sum(
                row["population"] == FECES for row in shared
            ),
        },
    )
