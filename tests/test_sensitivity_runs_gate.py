"""The release gate and the input binding of the sensitivity runs (#2952)."""

from __future__ import annotations

import tempfile
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from mtp.sensitivity_runs.contrasts import study_sign_rows
from mtp.sensitivity_runs.gate import GATE_PASSED, GateMismatch, check_release
from mtp.sensitivity_runs.inputs import list_counts, load_inputs
from sensitivity_runs_fixture import (
    COMPARISONS,
    MATRIX,
    PAIRED,
    TRAITS,
    SyntheticParent,
    expected_counts,
    synthetic_parent,
    write_matrix,
    write_reported,
)


@pytest.fixture
def tmp_path() -> Iterator[Path]:
    """Use durable synthetic artifacts independently of the process temporary root."""
    root = Path(__file__).resolve().parents[1] / ".tmp" / "sensitivity-runs-gate-tests"
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="case-", dir=root) as directory:
        yield Path(directory)


@pytest.fixture
def parent(tmp_path: Path) -> SyntheticParent:
    return synthetic_parent(tmp_path)


def gate(parent: SyntheticParent) -> Any:
    return check_release(parent.bundle, load_inputs(parent.bundle))


def set_cell(parent: SyntheticParent, column: str, value: object, row: int = 0) -> None:
    """Change one released cell; the column becomes untyped, as a blank makes it on reading."""
    evidence = parent.bundle.evidence
    evidence[column] = evidence[column].astype(object)
    evidence.loc[row, column] = value


def test_rebuild_from_the_bound_sources_equals_the_release(parent: SyntheticParent) -> None:
    baseline = gate(parent)
    record = baseline.record
    assert record["status"] == GATE_PASSED
    assert (record["lists"], record["comparisons"], record["studies"]) == (25, 12, 10)
    assert set(baseline.pairs.index) == PAIRED
    assert list(baseline.pairs.columns) == list(TRAITS)
    assert {
        "list_counts",
        "comparison_delta_z",
        "study_delta_z",
        "study_mean_delta_z",
        "study_t_p",
        "study_t_q_by",
        "noel_studies_up",
        "noel_studies_down",
        "noel_studies_tied",
        "noel_q_by_nominal",
    } <= set(record["checks"])
    assert record["checks"]["list_counts"]["lists_compared"] == 25
    for check in record["checks"].values():
        assert check.get("largest_absolute_difference", 0.0) <= 1e-12


def test_list_counts_come_from_distinct_reported_taxa(parent: SyntheticParent) -> None:
    inputs = load_inputs(parent.bundle)
    rebuilt = list_counts(inputs.reported, inputs.matrix, inputs.traits)
    for (study, experiment), (_site, _host, increased, decreased) in COMPARISONS.items():
        for direction, taxa in (("inc", increased), ("dec", decreased)):
            if (study, experiment, direction) in rebuilt:
                assert tuple(rebuilt[(study, experiment, direction)]) == expected_counts(taxa)
    # The non-human comparison is reported but is not a list of the population.
    assert ("S11", "E1", "inc") not in rebuilt
    assert inputs.reported_rows_outside_lists == 2
    # One taxon is reported twice in one list; it counts once.
    assert (
        inputs.reported_rows
        == sum(len(inc) + len(dec) for _, _, inc, dec in COMPARISONS.values()) + 1
    )


def test_gate_fails_when_the_matrix_no_longer_rebuilds_the_counts(parent: SyntheticParent) -> None:
    rank, counts, media = MATRIX["t_sp1"]
    write_matrix(
        parent.paths["taxa_matrix"],
        {**MATRIX, "t_sp1": (rank, (counts[0] + 1, *counts[1:]), media)},
    )
    parent.rebind()
    with pytest.raises(GateMismatch, match="list_counts"):
        gate(parent)


def test_gate_fails_when_a_released_count_is_perturbed(parent: SyntheticParent) -> None:
    path = parent.paths["count_profiles"]
    lines = path.read_text(encoding="utf-8").splitlines()
    cells = lines[1].split("\t")
    cells[3] = str(int(cells[3]) + 1)
    lines[1] = "\t".join(cells)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    parent.rebind()
    with pytest.raises(GateMismatch, match=r"list_counts: .*S01/E1/inc"):
        gate(parent)


def test_gate_fails_when_a_reported_taxon_changes(parent: SyntheticParent) -> None:
    lines = parent.paths["reported_taxa"].read_text(encoding="utf-8").splitlines()
    kept = [line for line in lines if not (line.startswith("S02\tE1\t") and "\tt_fam2\t" in line)]
    assert len(kept) == len(lines) - 1
    parent.paths["reported_taxa"].write_text("\n".join(kept) + "\n", encoding="utf-8")
    parent.rebind()
    with pytest.raises(GateMismatch, match="list_counts"):
        gate(parent)


@pytest.mark.parametrize(
    ("column", "check"),
    [
        ("study_mean_delta_z", "study_mean_delta_z"),
        ("study_t_p", "study_t_p"),
        ("study_t_q_by", "study_t_q_by"),
        ("study_t_q_bh", "study_t_q_bh"),
        ("noel_p_value", "noel_p_value"),
        ("noel_q_by_nominal", "noel_q_by_nominal"),
        ("noel_q_bh_nominal", "noel_q_bh_nominal"),
    ],
)
def test_gate_fails_on_a_perturbed_mean_probability_or_q_value(
    parent: SyntheticParent, column: str, check: str
) -> None:
    released = float(parent.bundle.evidence.loc[0, column])
    set_cell(parent, column, released * 0.5 + 0.01)
    with pytest.raises(GateMismatch, match=f"^{check}: "):
        gate(parent)


def test_sign_test_probabilities_are_compared_at_the_precision_the_release_stores(
    parent: SyntheticParent,
) -> None:
    inputs = load_inputs(parent.bundle)
    rebuilt = study_sign_rows(inputs.screen_profiles, inputs.traits).p_value[2]
    released = float(parent.bundle.evidence.loc[2, "noel_p_value"])
    # The native screen stores six significant digits; the rebuilt value has seven.
    assert (rebuilt, released) == (0.7265625, 0.726562)
    check = gate(parent).record["checks"]["noel_p_value"]
    assert check["largest_absolute_difference"] == 0.0
    assert "native screen" in check["rebuilt_value"]
    set_cell(parent, "noel_p_value", 0.726563, row=2)
    with pytest.raises(GateMismatch, match=r"^noel_p_value: "):
        gate(parent)


@pytest.mark.parametrize("column", ["study_t_q_by", "noel_q_by_nominal", "study_t_p"])
def test_gate_treats_a_value_missing_on_one_side_as_a_difference(
    parent: SyntheticParent, column: str
) -> None:
    set_cell(parent, column, "")
    with pytest.raises(GateMismatch, match=f"^{column}: "):
        gate(parent)


@pytest.mark.parametrize("column", ["noel_studies_up", "noel_studies_down", "noel_studies_tied"])
def test_gate_fails_on_a_perturbed_vote(parent: SyntheticParent, column: str) -> None:
    set_cell(parent, column, int(parent.bundle.evidence.loc[0, column]) + 1)
    with pytest.raises(GateMismatch, match=f"^{column}: "):
        gate(parent)


@pytest.mark.parametrize(
    ("column", "value"),
    [
        ("study_t_status", "untestable"),
        ("noel_status", "all_tied"),
        ("composition_pairs", 11),
        ("composition_studies", 9),
        ("composition_zero_total_profiles", 0),
        ("composition_family_size", 4),
    ],
)
def test_gate_fails_on_a_perturbed_status_or_population_count(
    parent: SyntheticParent, column: str, value: object
) -> None:
    set_cell(parent, column, value)
    with pytest.raises(GateMismatch, match=f"^{column}: "):
        gate(parent)


@pytest.mark.parametrize(
    ("ledger", "check"),
    [("pair_delta_z", "comparison_delta_z"), ("study_delta_z", "study_delta_z")],
)
def test_gate_fails_on_a_perturbed_shift_and_accepts_only_declared_rounding(
    parent: SyntheticParent, ledger: str, check: str
) -> None:
    frame = getattr(parent.bundle, ledger)
    released = frame.iloc[0, 0]
    frame.iloc[0, 0] = released + 1e-14
    assert gate(parent).record["checks"][check]["largest_absolute_difference"] > 0.0
    frame.iloc[0, 0] = released + 1e-9
    with pytest.raises(GateMismatch, match=f"^{check}: "):
        gate(parent)


def test_gate_fails_when_the_released_ledger_names_other_comparisons(
    parent: SyntheticParent,
) -> None:
    parent.bundle.pair_delta_z = parent.bundle.pair_delta_z.iloc[1:]
    with pytest.raises(GateMismatch, match=r"comparison_delta_z: .*different units"):
        gate(parent)


def test_gate_fails_when_the_released_trait_order_differs(parent: SyntheticParent) -> None:
    evidence = parent.bundle.evidence
    parent.bundle.evidence = evidence.iloc[::-1].reset_index(drop=True)
    with pytest.raises(ValueError, match="trait family"):
        gate(parent)


def test_a_source_changed_after_the_core_recorded_it_is_refused(parent: SyntheticParent) -> None:
    path = parent.paths["taxa_matrix"]
    path.write_text(path.read_text(encoding="utf-8") + "t_new\tname\tspecies\t1\t0\t0\t0\t0\t0\n")
    with pytest.raises(ValueError, match=r"differs from the verified core: taxa_trait_matrix\.tsv"):
        load_inputs(parent.bundle)


def test_a_source_the_parent_did_not_consume_is_refused(parent: SyntheticParent) -> None:
    inputs = parent.bundle.record["inputs"]
    for identity in [name for name in inputs if name.startswith("bugsigdb_taxa.tsv@")]:
        del inputs[identity]
    with pytest.raises(ValueError, match=r"not an input of the pinned parent: bugsigdb_taxa\.tsv"):
        load_inputs(parent.bundle)


def test_a_taxon_reported_at_two_ranks_is_refused(parent: SyntheticParent) -> None:
    path = parent.paths["reported_taxa"]
    lines = path.read_text(encoding="utf-8").splitlines()
    position = next(index for index, line in enumerate(lines) if "\tt_sp2\t" in line)
    lines[position] = lines[position].removesuffix("species") + "genus"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    parent.rebind()
    with pytest.raises(ValueError, match="conflicting ranks: t_sp2"):
        load_inputs(parent.bundle)


def test_an_unknown_reported_direction_is_refused(parent: SyntheticParent) -> None:
    path = parent.paths["reported_taxa"]
    path.write_text(
        path.read_text(encoding="utf-8").replace("\tincreased\t", "\tunchanged\t", 1),
        encoding="utf-8",
    )
    parent.rebind()
    with pytest.raises(ValueError, match="Unknown reported-taxon direction"):
        load_inputs(parent.bundle)


def test_reported_ranks_are_carried_for_every_list(parent: SyntheticParent) -> None:
    write_reported(parent.paths["reported_taxa"])
    parent.rebind()
    inputs = load_inputs(parent.bundle)
    assert inputs.reported[("S06", "E1", "inc")] == {"t_phy": "phylum"}
    assert inputs.reported[("S09", "E1", "inc")] == {
        "t_sp2": "species",
        "t_sp4": "species",
        "t_missing": "genus",
    }
    assert inputs.body_sites[("S05", "E1")] == "Feces,Blood"
