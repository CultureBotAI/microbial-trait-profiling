"""The selection flow from the export to the paired comparisons (#2979)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from mtp.sensitivity_runs import ledger, selection, stage
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs
from mtp.sensitivity_runs.runs import RunOutput

CASE = ("disease_vs_healthy", "case_vs_control_subject", "tier_1_healthy_normal")
SECOND = (*CASE[:2], "tier_2_condition_negative_screened")
THIRD = (*CASE[:2], "tier_3_hospital_comorbid_or_tissue")
# (study, experiment) -> (archived reason or None, contrast fields, directions of its signatures)
EXPERIMENTS: dict[tuple[int, int], tuple[str | None, tuple[str, str, str], str]] = {
    (1, 1): (None, CASE, "iid"),  # two increased signatures become one list
    (1, 2): (None, SECOND, "id"),
    (2, 1): (None, CASE, "id"),
    (3, 1): ("non_human", CASE, "id"),
    (4, 1): ("unpaired", CASE, "i"),
    (4, 2): ("contrast_class", ("treatment", "n/a", "n/a"), "id"),
    (5, 1): ("contrast_type", (CASE[0], "paired_tissue_autologous", THIRD[2]), "id"),
    (6, 1): ("control_tier", THIRD, "id"),
    (7, 1): ("sequencing_type", CASE, "id"),
}
CONDITIONS = {(1, 1): "alpha", (1, 2): "beta", (2, 1): "alpha"}
SITES = {(1, 1): "Feces", (1, 2): "Saliva", (2, 1): "Feces"}


def _key(study: int, experiment: int) -> tuple[str, str]:
    return f"bsdb:{study}", f"bsdb:{study}-{experiment}"


def _write(folder: Path) -> dict[str, Path]:
    """The four archived files. Study 8 has only a signature without taxa."""
    exported, ingested = [], []
    for (study, experiment), (_reason, _fields, directions) in EXPERIMENTS.items():
        for number, letter in enumerate(directions, 1):
            exported.append(f"bsdb:{study}/{experiment}/{number}")
            ingested.append(
                (
                    *_key(study, experiment),
                    f"bsdb:{study}-{experiment}-{number}",
                    {"i": "increased", "d": "decreased"}[letter],
                )
            )
    exported += ["bsdb:8/1/1", ""]
    paths = {name: folder / name for name in selection.PRODUCTS}
    paths["raw_dump"].write_text("# release\nBSDB ID\n" + "\n".join(f'"{v}"' for v in exported))
    paths["ingest_log"].write_text(
        json.dumps(
            [
                {"level": "skip", "entity": "signature", "id": "bsdb:8-1-1", "reason": "no taxa"},
                {"level": "skip", "entity": "study", "id": "bsdb:8", "reason": "none"},
                {"level": "info", "entity": "signature", "id": "bsdb:1-1-1", "reason": "note"},
            ]
        )
    )
    paths["contrast_selection"].write_text(
        json.dumps(
            {
                "experiments": [
                    {
                        "study_id": _key(*key)[0],
                        "experiment_id": _key(*key)[1],
                        "selected": reason is None,
                        "exclusion_reason": reason,
                        "contrast_class": fields[0],
                        "contrast_type": fields[1],
                        "control_tier": fields[2],
                    }
                    for key, (reason, fields, _directions) in EXPERIMENTS.items()
                ]
            }
        )
    )
    columns = ["study_id", "experiment_id", "signature_id", "direction"]
    pd.DataFrame(ingested, columns=columns).to_csv(
        paths["source_signatures"], sep="\t", index=False
    )
    return paths


def _baseline(keys: dict[tuple[int, int], str] | None = None) -> Baseline:
    chosen = CONDITIONS if keys is None else keys
    index = pd.MultiIndex.from_tuples(
        [_key(*key) for key in chosen], names=["study_id", "experiment_id"]
    )
    inputs = BoundInputs(
        traits=("t",),
        labels={"t": "t"},
        profiles=pd.DataFrame(),
        screen_profiles=(),
        body_sites={_key(*key): SITES[key] for key in chosen},
        conditions=pd.DataFrame({"condition": list(chosen.values())}, index=index),
        reported={},
        matrix={},
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    return Baseline(inputs=inputs, pairs=pd.DataFrame({"t": 0.0}, index=index))


def _rows(output: RunOutput, kind: str) -> list[dict[str, Any]]:
    return [
        {str(k): v for k, v in row.items()}
        for row in output.table.to_dict("records")
        if row["row_kind"] == kind
    ]


def test_the_run_is_opt_in() -> None:
    assert stage.selected_runs([selection.NAME]) == [selection.NAME]
    assert selection.NAME not in stage.selected_runs(None)


def test_every_rule_removes_its_own_experiments(tmp_path: Path) -> None:
    output = selection.build_selection(_baseline(), paths=_write(tmp_path))
    steps = _rows(output, selection.STEP)
    found = [(r["step"], r["studies"], r["experiments"], r["signatures"]) for r in steps]
    assert found == [
        ("export", 8, 10, 19),
        ("readable_signature", 7, 9, 18),
        ("human_host", 6, 8, 16),
        ("both_directions", 6, 7, 15),
        ("disease_vs_healthy", 5, 6, 13),
        ("case_vs_control_subject", 4, 5, 11),
        ("control_tier_1_or_2", 3, 4, 9),
        ("sequencing_type", 2, 3, 7),
        ("one_list_per_direction", 2, 3, 7),
    ]
    assert [r["experiments_left_out"] for r in steps] == [0, 1, 1, 1, 1, 1, 1, 1, 0]
    assert [r["signatures_left_out"] for r in steps] == [0, 1, 2, 1, 2, 2, 2, 2, 0]
    assert steps[-1]["lists"] == 6
    assert [r["position"] for r in steps] == list(range(1, 10))


def test_decisions_count_every_ingested_experiment_once(tmp_path: Path) -> None:
    output = selection.build_selection(_baseline(), paths=_write(tmp_path))
    rows = _rows(output, selection.DECISION)
    assert sum(row["experiments"] for row in rows) == len(EXPERIMENTS)
    selected = {
        row["control_tier"]: (row["studies"], row["experiments"])
        for row in rows
        if row["exclusion_reason"] == selection.SELECTED
    }
    assert selected == {CASE[2]: (2, 2), SECOND[2]: (1, 1)}


def test_lists_the_studies_two_conditions_share(tmp_path: Path) -> None:
    output = selection.build_selection(_baseline(), paths=_write(tmp_path))
    found = [
        (row["population"], row["condition"], row["second_condition"], row["studies"])
        for row in _rows(output, selection.SHARED)
    ]
    # Study 1 has alpha in stool and beta in saliva, so they share it over all sites only.
    assert found == [(ledger.ALL_SITES, "alpha", "beta", 1)]


def test_refuses_a_release_with_other_comparisons(tmp_path: Path) -> None:
    fewer = {key: name for key, name in CONDITIONS.items() if key != (2, 1)}
    with pytest.raises(GateMismatch, match="not the released paired comparisons"):
        selection.build_selection(_baseline(fewer), paths=_write(tmp_path))


def _edit(path: Path, change: Any) -> None:
    value = json.loads(path.read_text())
    change(value)
    path.write_text(json.dumps(value))


@pytest.mark.parametrize(
    ("name", "change", "message"),
    [
        ("ingest_log", lambda v: v.clear(), "not the ingested corpus"),
        ("contrast_selection", lambda v: v["experiments"].pop(), "does not decide every"),
        (
            "contrast_selection",
            lambda v: v["experiments"][3].update(exclusion_reason="other"),
            "Undeclared exclusion reasons",
        ),
        ("contrast_selection", lambda v: v["experiments"][0].update(selected=False), "disagree"),
    ],
)
def test_refuses_archived_files_that_disagree(
    name: str, change: Any, message: str, tmp_path: Path
) -> None:
    paths = _write(tmp_path)
    _edit(paths[name], change)
    with pytest.raises(GateMismatch, match=message):
        selection.build_selection(_baseline(), paths=paths)


def test_refuses_a_repeated_export_row(tmp_path: Path) -> None:
    paths = _write(tmp_path)
    with paths["raw_dump"].open("a") as handle:
        handle.write('\n"bsdb:1/1/1"\n')
    with pytest.raises(GateMismatch, match="repeats a signature"):
        selection.build_selection(_baseline(), paths=paths)


def test_the_steps_follow_the_order_of_the_selection_code() -> None:
    """Every reason the selection can give for a human case-control population is a step."""
    from mtp.workflow.population import _reason

    source = Path(_reason.__code__.co_filename).read_text(encoding="utf-8")
    body = source[source.index("def _reason(") : source.index("def _direction_map(")]
    positions = [body.index(f'return "{reason}"') for reason in selection.SELECTION]
    assert positions == sorted(positions)
    assert body.count("return ") == len(selection.SELECTION) + 2
