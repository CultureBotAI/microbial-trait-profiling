"""The integrated evidence table: states, families and what a join must not lose (#178)."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import sys
import zlib
from dataclasses import fields, replace
from pathlib import Path
from typing import NamedTuple, TypedDict

import pytest

from mtp import guild_maps
from mtp.count_input import ProfileCoverage, annotation_coverage_status
from mtp.guild_maps import (
    CELL_BELOW_MIN_STUDIES,
    CELL_NO_SIGNAL,
    CELL_NOT_SAMPLED,
    CELL_VALUE,
    OTHER_LABEL,
    GuildMatrix,
    build_matrix,
    cell_status_rows,
    compute_correlation,
)
from mtp.integrated_evidence import (
    ALL_TIED,
    ASSESSMENTS,
    CELL_STATES,
    DRAWN,
    GUILD_MAX_BODY_SITES,
    GUILD_MAX_CONDITIONS,
    GUILD_MIN_STUDIES,
    GUILD_SELECTION_NOTE,
    INSUFFICIENT,
    MASKED,
    NO_ELIGIBLE_PAIRS,
    NOT_APPLICABLE,
    NOT_DRAWN,
    NOT_SAMPLED,
    NOT_SIGNIFICANT,
    SHARED_BASIS_POPULATION,
    SIGNIFICANT,
    SOURCE_MISSING,
    TESTED,
    UNDECIDED,
    UNTESTED,
    ZERO_ANNOTATION,
    AssessmentStatus,
    CoverageBinding,
    Record,
    apply_statuses,
    assessment_rows,
    build_guild_matrix,
    cell_support_records,
    coverage_binding,
    family_inventory,
    feature_column_rows,
    fraction_sign_records,
    guild_records,
    is_cell_row,
    log_ratio_records,
    main,
    nominal_p_columns,
    placeholder_records,
    read_status,
    summarize,
    unmatched_terms,
    write_table,
    write_view,
)
from mtp.integrated_provenance import verify_integrated_provenance
from mtp.paths import REPO_ROOT, file_sha256
from mtp.table1_trait_maps import compute_direction_shifts
from mtp.trait_composition import compute_log_ratio_shifts
from mtp.trait_guilds import (
    OXYGEN_GUILDS,
    TABLE1_TRAITS,
    Profile,
    drop_zero_total_pairs,
    load_profiles,
    resolve_trait_columns,
)
from mtp.workflow.coverage import feature_filter_id, write_profile_coverage


class _Thresholds(TypedDict):
    q_threshold: float
    strict_q_threshold: float


#: Both decision thresholds every record builder now takes (#294).
THRESHOLDS: _Thresholds = {"q_threshold": 0.05, "strict_q_threshold": 0.001}

TRAITS = tuple(TABLE1_TRAITS)
#: A per-assessment status as `read_status` now returns it. #182 has a verdict
#: for one procedure and excludes the rest; the others are pending.
STATUSES: dict[str, AssessmentStatus] = {
    "calibration_status": AssessmentStatus(
        issue="#182",
        verdicts={"fraction_sign_test": "pass"},
        default="not_calibrated_here #182",
    ),
    "sensitivity_status": AssessmentStatus(
        issue="#183",
        verdicts={"log_ratio_sign_test": "scenarios reported, no verdict #183"},
        default="pending #183",
    ),
    "coverage_status": AssessmentStatus(issue="#184", verdicts={}, default="pending #184"),
    "orientation_status": AssessmentStatus(
        issue="#188", verdicts={}, default="contrast population described, no verdict #188"
    ),
    "taxon_influence_status": AssessmentStatus(issue="#190", verdicts={}, default="pending #190"),
}

#: The matrix header, as the pinned corpus actually spells it: four of the six
#: Table 1 terms are bare CURIEs and two are METPO-qualified composites, so the
#: declared term is not the column name and cannot be joined on (#294). The two
#: aerobe-guild terms are in the reverse of their declared order, so a result in
#: declaration order cannot pass for one in header order.
MATRIX_COLUMNS: dict[str, str] = {
    "METPO:1000608": "METPO:1000608",
    "GO:0030245": "METPO:2000103|GO:0030245",
    "METPO:1000668": "METPO:1000668",
    "METPO:1000683": "METPO:1000683",
    "pathways:arsenate_reduction": "METPO:2000103|pathways:arsenate_reduction",
    "METPO:1000623": "METPO:1000623",
    "METPO:1000604": "METPO:1000604",
    "METPO:1000602": "METPO:1000602",
    "METPO:1000603": "METPO:1000603",
    "METPO:1000607": "METPO:1000607",
}


def write_matrix(tmp_path: Path, rows: list[list[str]]) -> Path:
    """Write a profile matrix whose header spells the columns as the corpus does."""
    header = ["study_id", "experiment_id", "inc_dec", *MATRIX_COLUMNS.values()]
    # A MediaDive growth-medium column, which the loader must exclude from both
    # the guild sums and the denominator.
    header.append("mediadive.medium:372")
    path = tmp_path / "study_trait_profiles_wide.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    return path


def resolved_columns(tmp_path: Path) -> dict[str, tuple[tuple[str, str], ...]]:
    """The real resolution of the real header, not a hand-written expectation."""
    return resolve_trait_columns(write_matrix(tmp_path, []), {**TABLE1_TRAITS, **OXYGEN_GUILDS})


#: Per-direction trait counts for one profile of the synthetic corpus. The
#: MediaDive column carries a count too, so the run has to exclude it from both
#: the guild sums and the denominator rather than merely tolerate it.
def _counts(direction: str, kind: str) -> dict[str, int]:
    high = direction == "inc"
    if kind == "zero_total":
        return dict.fromkeys(MATRIX_COLUMNS.values(), 0)
    shapes = {
        "METPO:2000103|GO:0030245": 9 if high else 4,
        "METPO:1000668": 9 if high else 4,
        "METPO:1000683": 9 if high else 4,
        "METPO:2000103|pathways:arsenate_reduction": 4 if high else 9,
        "METPO:1000623": 9 if high else 4,
    }
    if kind == "no_oxygen":
        # Annotated, and carrying no term of either oxygen guild: the cell is
        # sampled and its guild signal is genuinely absent.
        oxygen = dict.fromkeys(
            (
                "METPO:1000608",
                "METPO:1000602",
                "METPO:1000604",
                "METPO:1000603",
                "METPO:1000607",
            ),
            0,
        )
    else:
        oxygen = {
            "METPO:1000608": 30 if high else 5,
            "METPO:1000602": 20 if high else 5,
            "METPO:1000604": 20 if high else 5,
            "METPO:1000603": 2 if high else 30,
            "METPO:1000607": 2 if high else 30,
        }
    return {**shapes, **oxygen}


#: (studies, condition, body site, host, kind, directions) of the corpus below.
CORPUS_BLOCKS: tuple[tuple[int, str, str, str, str, tuple[str, ...]], ...] = (
    (6, "Colitis", "Feces", "Homo sapiens", "signal", ("inc", "dec")),
    (2, "Colitis", "Saliva", "Homo sapiens", "signal", ("inc", "dec")),
    (4, "IBS", "Saliva", "Homo sapiens", "signal", ("inc", "dec")),
    (3, "Crohn", "Feces", "Homo sapiens", "no_oxygen", ("inc", "dec")),
    (1, "Colitis", "Feces", "Homo sapiens", "zero_total", ("inc", "dec")),
    (1, "Colitis", "Feces", "Mus musculus", "signal", ("inc", "dec")),
    (1, "Colitis", "Feces", "Homo sapiens", "signal", ("inc",)),
)


def _corpus(
    tmp_path: Path,
    blocks: tuple[tuple[int, str, str, str, str, tuple[str, ...]], ...] = CORPUS_BLOCKS,
) -> tuple[Path, Path]:
    """A matrix and an experiments table exercising every filter the run applies.

    By default, twelve human paired studies with an oxygen signal, three more
    that carry no oxygen term at all, one whose retained-annotation total is zero
    on both sides, one mouse study, and one experiment with only an increased side.
    """
    rows: list[list[str]] = []
    experiments: list[list[str]] = []
    index = 0
    for count, condition, site, host, kind, directions in blocks:
        for _ in range(count):
            index += 1
            study = f"bsdb:{index}"
            experiment = f"{study}-1"
            experiments.append([study, experiment, condition, site, host])
            for direction in directions:
                counts = _counts(direction, kind)
                rows.append(
                    [
                        study,
                        experiment,
                        direction,
                        *(str(counts[column]) for column in MATRIX_COLUMNS.values()),
                        "77",
                    ]
                )

    profile_path = write_matrix(tmp_path, rows)
    experiments_path = tmp_path / "experiments.tsv"
    with experiments_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["study_id", "experiment_id", "condition", "body_site", "host_species"])
        writer.writerows(experiments)
    return profile_path, experiments_path


def _profiles(pattern: str = "signal") -> list[Profile]:
    """Twelve studies whose counts give a signal, a tie, or no annotation at all."""
    profiles: list[Profile] = []
    for study in range(12):
        for direction in ("inc", "dec"):
            counts = dict.fromkeys(TRAITS, 5)
            if pattern == "signal" and direction == "inc":
                counts[TRAITS[0]] = 30
            if pattern == "tied":
                counts = dict.fromkeys(TRAITS, 5)
            if pattern == "empty":
                counts = dict.fromkeys(TRAITS, 0)
            profiles.append(
                Profile(
                    study_id=f"s{study}",
                    experiment_id=f"s{study}-1",
                    inc_dec=direction,
                    condition="C",
                    body_site="Feces",
                    guild_counts=counts,
                    total=sum(counts.values()) + (0 if pattern == "empty" else 20),
                )
            )
    return profiles


def _ratio_profiles() -> list[Profile]:
    """Twelve studies of two experiments each, with uneven ratio eligibility.

    A log-ratio population is conditional: an experiment counts for a pair only
    when both traits are positive on both sides. Zeroing one trait in some
    experiments makes ``studies_total``, ``studies_eligible``,
    ``paired_experiments`` and ``experiments_eligible`` four different numbers.
    A fixture in which they coincide cannot tell those columns apart, so it would
    pass on code that exported one of them in another's place.
    """
    sparse = TRAITS[1]
    profiles: list[Profile] = []
    for study in range(12):
        for experiment in range(2):
            for direction in ("inc", "dec"):
                counts = dict.fromkeys(TRAITS, 5)
                if direction == "inc":
                    counts[TRAITS[0]] = 30
                # Studies 10 and 11 never carry the sparse trait, so every pair
                # involving it drops them; studies 8 and 9 carry it in their
                # second experiment only, so they are partially observed.
                if study >= 10 or (study >= 8 and experiment == 0):
                    counts[sparse] = 0
                profiles.append(
                    Profile(
                        study_id=f"s{study}",
                        experiment_id=f"s{study}-{experiment}",
                        inc_dec=direction,
                        condition="C",
                        body_site="Feces",
                        guild_counts=counts,
                        total=sum(counts.values()) + 20,
                    )
                )
    return profiles


def _guild_profiles(reverse: int = 0) -> list[Profile]:
    """Twelve studies with discordant oxygen guild signs, ``reverse`` of them flipped.

    The McNemar runs on the two pooled guilds, so the counts have to be keyed on
    ``aerobe`` and ``anaerobe`` rather than on the six Table 1 trait names. With
    ``reverse=0`` no study is discordant the other way and the discordant ratio
    has a zero denominator; with ``reverse>0`` the ratio is defined.
    """
    profiles: list[Profile] = []
    for study in range(12):
        flipped = study < reverse
        for direction in ("inc", "dec"):
            aerobe_high = (direction == "inc") != flipped
            counts = {
                "aerobe": 30 if aerobe_high else 5,
                "anaerobe": 5 if aerobe_high else 30,
            }
            profiles.append(
                Profile(
                    study_id=f"g{study}",
                    experiment_id=f"g{study}-1",
                    inc_dec=direction,
                    condition="C",
                    body_site="Feces",
                    guild_counts=counts,
                    total=sum(counts.values()) + 20,
                )
            )
    return profiles


def _built(
    pattern: str = "signal",
    *,
    q_threshold: float | None = 0.05,
    strict_q_threshold: float | None = 0.001,
) -> list[Record]:
    """Fraction-sign records with no resolved columns, for state-only assertions."""
    return fraction_sign_records(
        _profiles(pattern),
        source="x",
        columns={},
        q_threshold=q_threshold,
        strict_q_threshold=strict_q_threshold,
    )


def test_counts_reconcile_with_the_source_run() -> None:
    profiles = _profiles()
    built = fraction_sign_records(profiles, source="x", columns={}, **THRESHOLDS)
    records = {r.trait: r for r in built}
    for shift in compute_direction_shifts(profiles).shifts:
        record = records[shift.trait]
        assert record.testable_units == shift.studies_scored
        assert record.ties == shift.studies_tied
        assert record.effect_value == shift.share_up
        assert record.q_value == shift.q_value
        assert record.unique_studies == 12
        assert record.family_size == 6


def test_an_all_tied_trait_is_not_a_negative_result() -> None:
    records = fraction_sign_records(_profiles("tied"), source="x", columns={}, **THRESHOLDS)
    for record in records:
        assert record.test_status == ALL_TIED
        assert record.decision == UNDECIDED
        assert record.effect_value is None
        assert record.q_value is None
        assert record.interval_type == "unavailable"


def test_a_pair_with_no_eligible_experiment_is_not_absent_annotation() -> None:
    """An eligibility failure and absent annotation are different claims (#294).

    ``no_positive_pairs`` was mapped onto ``zero_annotation_signal``, which says
    the annotation is not there. The second fixture below shows why that is wrong:
    both traits are annotated on every profile, and the pair is still untestable
    because they are never both positive on both sides of one experiment.
    """
    empty = log_ratio_records(_profiles("empty"), source="x", columns={}, **THRESHOLDS)
    assert empty
    for record in empty:
        assert record.test_status == NO_ELIGIBLE_PAIRS
        assert record.test_status != ZERO_ANNOTATION
        assert record.decision == UNDECIDED
        assert record.q_value is None

    # Two traits that are each well annotated but never co-occur on one side.
    exclusive: list[Profile] = []
    for study in range(6):
        for direction in ("inc", "dec"):
            counts = dict.fromkeys(TRAITS, 4)
            counts[TRAITS[0]] = 9 if direction == "inc" else 0
            counts[TRAITS[1]] = 0 if direction == "inc" else 9
            exclusive.append(
                Profile(
                    study_id=f"e{study}",
                    experiment_id=f"e{study}-1",
                    inc_dec=direction,
                    condition="C",
                    body_site="Feces",
                    guild_counts=counts,
                    total=sum(counts.values()) + 20,
                )
            )
    pair = next(
        record
        for record in log_ratio_records(exclusive, source="x", columns={}, **THRESHOLDS)
        if (record.trait, record.reference) == (TRAITS[0], TRAITS[1])
    )
    assert pair.test_status == NO_ELIGIBLE_PAIRS
    assert pair.experiments_excluded_zero_count == 6
    # The annotation is present on every profile; only the pairing fails.
    assert all(
        profile.guild_counts[TRAITS[0]] + profile.guild_counts[TRAITS[1]] > 0
        for profile in exclusive
    )


def test_an_unsupplied_method_is_not_a_nonsignificant_result() -> None:
    records = placeholder_records("enrichment", "profile", "not supplied", TRAITS)
    assert len(records) == len(TRAITS)
    for record in records:
        assert record.test_status == SOURCE_MISSING
        assert record.decision == UNDECIDED
        assert record.q_value is None
        assert record.notes == "not supplied"


def test_each_method_keeps_its_own_family_and_units() -> None:
    profiles = _profiles()
    records = fraction_sign_records(
        profiles, source="x", columns={}, **THRESHOLDS
    ) + log_ratio_records(profiles, source="x", columns={}, **THRESHOLDS)
    families = {(r.method, r.family_id, r.correction_method) for r in records}
    assert (
        "directional_consistency_fraction_sign_test",
        "table1_six_fractions",
        "Benjamini-Hochberg",
    ) in families
    assert (
        "directional_consistency_log_ratio_sign_test",
        "table1_fifteen_ratios",
        "Benjamini-Yekutieli",
    ) in families
    assert len({r.effect_units for r in records}) == 2
    summary = {row["method"]: row for row in summarize(records)}
    assert summary["directional_consistency_fraction_sign_test"]["families"] == (
        "table1_six_fractions"
    )
    assert all(
        row["combined_guarantee"] == "none; each family is corrected on its own"
        for row in summary.values()
    )


def _support_profiles() -> list[Profile]:
    """A corpus whose figure cells land in each of the four support states.

    - Colitis in Feces: four studies, enough to be drawn.
    - Colitis in Saliva: two studies, below the min-studies rule, so masked.
    - Crohn in Feces: three studies in which no taxon carries either guild, so
      sampled with no signal.
    - IBS in Saliva: four studies, so the Saliva column block survives the rule
      that drops a body site no condition is drawn in - without it the masked
      Colitis/Saliva cell would be dropped with the whole block.
    - Crohn in Saliva and IBS in Feces: never sampled.
    """
    profiles: list[Profile] = []

    def add(study: str, condition: str, site: str, *, signal: bool) -> None:
        for direction in ("inc", "dec"):
            aerobe_high = direction == "inc"
            counts = (
                {"aerobe": 30 if aerobe_high else 5, "anaerobe": 5 if aerobe_high else 30}
                if signal
                else {"aerobe": 0, "anaerobe": 0}
            )
            profiles.append(
                Profile(
                    study_id=study,
                    experiment_id=f"{study}-{site}",
                    inc_dec=direction,
                    condition=condition,
                    body_site=site,
                    guild_counts=counts,
                    total=sum(counts.values()) + 20,
                )
            )

    for index in range(4):
        add(f"drawn{index}", "Colitis", "Feces", signal=True)
    for index in range(2):
        add(f"thin{index}", "Colitis", "Saliva", signal=True)
    for index in range(3):
        add(f"blank{index}", "Crohn", "Feces", signal=False)
    for index in range(4):
        add(f"keep{index}", "IBS", "Saliva", signal=True)
    return profiles


def _cells_by_stratum(records: list[Record]) -> dict[tuple[str, str, str, str], Record]:
    return {(r.condition, r.body_site, r.trait, r.direction): r for r in records if is_cell_row(r)}


def test_the_four_cell_support_states_come_from_the_real_matrix() -> None:
    """Drawn, masked, sampled-without-signal and not-sampled, each emitted (#294).

    Nothing used to set ``drawn`` or ``masked_below_min_studies``, and
    ``not_sampled`` was never emitted at all, so three of the enum's states named
    something the table could not produce. These rows come from the same
    ``cell_status`` classification the figure writer uses, over the figure's own
    matrix.
    """
    profiles = _support_profiles()
    matrix = build_guild_matrix(profiles)
    records = cell_support_records(matrix, source="x", columns={}, min_studies=GUILD_MIN_STUDIES)
    cells = _cells_by_stratum(records)

    drawn = cells[("Colitis", "Feces", "aerobe", "inc")]
    assert (drawn.display_status, drawn.test_status) == (DRAWN, UNTESTED)
    assert drawn.unique_studies == 4

    masked = cells[("Colitis", "Saliva", "aerobe", "inc")]
    assert (masked.display_status, masked.test_status) == (MASKED, INSUFFICIENT)
    assert masked.unique_studies == 2
    assert masked.support_threshold == GUILD_MIN_STUDIES == 3

    no_signal = cells[("Crohn", "Feces", "aerobe", "inc")]
    assert (no_signal.display_status, no_signal.test_status) == (DRAWN, ZERO_ANNOTATION)
    assert no_signal.unique_studies == 3, "sampled; the annotation is what is absent"

    not_sampled = cells[("Crohn", "Saliva", "aerobe", "inc")]
    assert (not_sampled.display_status, not_sampled.test_status) == (NOT_DRAWN, NOT_SAMPLED)
    assert not_sampled.unique_studies == 0

    # The four states are different claims, so no two of them collapse.
    assert len({(c.display_status, c.test_status) for c in cells.values()}) == 4
    # Every cell of the matrix is present, including the unsampled ones.
    assert len([r for r in records if is_cell_row(r)]) == len(matrix.conditions) * len(
        matrix.columns
    )


def test_cell_rows_line_up_with_the_figure_writers_cell_grid() -> None:
    """The rows must be the figure's own cells, in the figure's own order.

    This pins the alignment, not the mapping: it re-derives the expectation from
    ``CELL_STATES``, so a change to that table passes here and is caught by
    ``test_the_four_cell_support_states_come_from_the_real_matrix`` instead. What
    it does catch is a row emitted against the wrong cell - a transposed index,
    a column parsed into the wrong site or direction, or a skipped cell.
    """
    matrix = build_guild_matrix(_support_profiles())
    records = cell_support_records(matrix, source="x", columns={}, min_studies=GUILD_MIN_STUDIES)
    statuses = cell_status_rows(matrix)

    expected = [
        CELL_STATES[statuses[row][column]]
        for row in range(len(matrix.conditions))
        for column in range(len(matrix.columns))
    ]
    assert [(r.display_status, r.test_status) for r in records] == [
        (display, test) for test, display in expected
    ]
    # Each row names the cell it came from, so the grid can be rebuilt from it.
    assert [f"{r.body_site}|{r.trait}_{r.direction}" for r in records] == [
        column for _ in matrix.conditions for column in matrix.columns
    ]
    assert [r.condition for r in records] == [
        condition for condition in matrix.conditions for _ in matrix.columns
    ]


def test_a_cell_row_parses_a_trait_name_that_contains_an_underscore() -> None:
    """The column is ``site|feature_direction``, and five of the features have
    underscores in their own names.

    The oxygen guilds do not, so a fixture built on them cannot tell a split on
    the first underscore from a split on the last. The six Table 1 traits can,
    and this builder is given whichever matrix it is handed.
    """
    traits = ("facultatively_aerobic", "coccus_shaped")
    profiles = [
        Profile(
            study_id=f"u{study}",
            experiment_id=f"u{study}-1",
            inc_dec=direction,
            condition="Colitis",
            body_site="Feces",
            guild_counts={
                "facultatively_aerobic": 30 if direction == "inc" else 5,
                "coccus_shaped": 5,
            },
            total=60,
        )
        for study in range(4)
        for direction in ("inc", "dec")
    ]
    matrix = build_matrix(
        profiles,
        max_conditions=10,
        max_body_sites=4,
        min_studies=3,
        guild_order=traits,
    )
    records = cell_support_records(matrix, source="x", columns={}, min_studies=3)

    cells = _cells_by_stratum(records)
    assert ("Colitis", "Feces", "facultatively_aerobic", "inc") in cells
    assert ("Colitis", "Feces", "coccus_shaped", "dec") in cells
    assert {r.trait for r in records} == set(traits)
    assert {r.direction for r in records} == {"inc", "dec"}


def test_a_masked_cell_does_not_change_a_tested_result() -> None:
    """Display state never feeds back into a decision (#178).

    The previous version of this test built its own masked record with
    ``dataclasses.replace``, so it passed whatever the code did. This one takes
    a corpus in which the tested corpus-level result and a masked figure cell
    are both produced by the real builders, and checks that the masking is
    recorded without touching the result.
    """
    profiles = _support_profiles()
    matrix = build_guild_matrix(profiles)
    (tested,) = guild_records(profiles, source="x", columns={}, **THRESHOLDS)
    cells = _cells_by_stratum(
        cell_support_records(matrix, source="x", columns={}, min_studies=GUILD_MIN_STUDIES)
    )

    masked = cells[("Colitis", "Saliva", "aerobe", "inc")]
    assert masked.display_status == MASKED
    assert masked.decision == UNDECIDED
    assert masked.q_value is None

    # The corpus-level test ran over the same studies and is unaffected by what
    # the figure draws, so it is not a figure cell and has no display state.
    assert tested.test_status == TESTED
    assert tested.display_status == NOT_APPLICABLE
    assert not is_cell_row(tested)
    assert tested.p_value is not None


def test_statuses_are_attached_without_changing_any_result() -> None:
    records = _built()
    annotated = apply_statuses(records, STATUSES)
    for before, after in zip(records, annotated, strict=True):
        assert (after.decision, after.test_status, after.q_value) == (
            before.decision,
            before.test_status,
            before.q_value,
        )
        assert after.calibration_status == "pass"
        assert after.coverage_status == "pending #184"
    with pytest.raises(ValueError, match="no status supplied"):
        apply_statuses(records, {"calibration_status": STATUSES["calibration_status"]})


def test_each_row_carries_its_own_procedures_verdict_only() -> None:
    """A verdict belongs to the procedure it was reached for (#294).

    #182 reports per procedure and names the arms it does not cover. Copying a
    concatenation of every verdict onto every row attached a calibration result
    to the three arms that assessment had explicitly excluded.
    """
    profiles = _profiles()
    records = apply_statuses(
        fraction_sign_records(profiles, source="x", columns={}, **THRESHOLDS)
        + log_ratio_records(profiles, source="x", columns={}, **THRESHOLDS)
        + placeholder_records(
            "enrichment_arm_profile_hypergeometric", "profile", "not supplied", TRAITS
        ),
        STATUSES,
    )
    by_method: dict[str, Record] = {record.method: record for record in records}

    fraction = by_method["directional_consistency_fraction_sign_test"]
    ratio = by_method["directional_consistency_log_ratio_sign_test"]
    enrichment = by_method["enrichment_arm_profile_hypergeometric"]

    # Only the procedure #182 reached carries its verdict.
    assert fraction.calibration_status == "pass"
    assert ratio.calibration_status == "not_calibrated_here #182"
    assert enrichment.calibration_status == "not_calibrated_here #182"
    assert "pass" not in enrichment.calibration_status

    # #183 restricts the log-ratio population and assesses nothing else.
    assert ratio.sensitivity_status == "scenarios reported, no verdict #183"
    assert fraction.sensitivity_status == "pending #183"
    assert enrichment.sensitivity_status == "pending #183"

    # #188 describes the corpus, so it reaches every row the same way.
    assert {record.orientation_status for record in records} == {
        "contrast population described, no verdict #188"
    }


def test_a_sensitivity_scenario_count_is_not_a_verdict(tmp_path: Path) -> None:
    """#183 reports per scenario; a count of scenarios read as cleared (#294)."""
    path = tmp_path / "sensitivity_status.json"
    path.write_text(
        json.dumps(
            {
                "scenario_status": {
                    "zero_exclusion": {"tested": 9, "all_tied": 6},
                    "reference_choice": {"tested": 15},
                }
            }
        ),
        encoding="utf-8",
    )

    status = read_status(path, "sensitivity_status", "#183")

    applied = status.for_procedure("log_ratio_sign_test")
    assert "no verdict" in applied
    assert applied != "2 scenarios reported"
    assert not any(character.isdigit() for character in applied.replace("#183", ""))
    # Pooled scenario records name no family kind, so they reach the log-ratio
    # rows only; another procedure says so and is not pending on #183.
    assert (
        status.for_procedure("fraction_sign_test")
        == "no sensitivity scenario for this procedure #183"
    )
    # Without a sensitivity file every procedure is still pending.
    missing = read_status(tmp_path / "absent.json", "sensitivity_status", "#183")
    assert missing.for_procedure("fraction_sign_test") == "pending #183"
    # The per-scenario numbers are kept, attached to the scenario they describe.
    assert ("scenario", "zero_exclusion", "tested", "9") in status.detail
    assert ("scenario", "reference_choice", "tested", "15") in status.detail


def test_a_calibration_file_keeps_its_uncovered_arms(tmp_path: Path) -> None:
    """`not_calibrated_here` is preserved rather than being read as a pass."""
    path = tmp_path / "calibration_status.json"
    path.write_text(
        json.dumps(
            {
                "calibration_status": {
                    "fraction_sign_test": {
                        "overall": "pass",
                        "criteria": {"per_test_level": "pass", "family_error": "pass"},
                    },
                    "guild_mcnemar": {
                        "overall": "fail",
                        "criteria": {"per_test_level": "pass", "family_error": "fail"},
                    },
                },
                "not_calibrated_here": ["the enrichment arm's hypergeometric urn (#131)"],
            }
        ),
        encoding="utf-8",
    )

    status = read_status(path, "calibration_status", "#182")

    assert status.for_procedure("fraction_sign_test") == (
        "pass #182 [per_test_level=pass, family_error=pass]"
    )
    # A failed family criterion is no longer dropped behind a per-test pass.
    assert status.for_procedure("guild_mcnemar") == (
        "fail #182 [per_test_level=pass, family_error=fail]"
    )
    assert ("procedure", "guild_mcnemar", "criterion:family_error", "fail") in status.detail
    assert status.for_procedure("log_ratio_sign_test") == "not_calibrated_here #182"
    assert (
        "note",
        "not_calibrated_here",
        "procedure",
        "the enrichment arm's hypergeometric urn (#131)",
    ) in status.detail


def test_absent_assessment_files_read_as_pending(tmp_path: Path) -> None:
    assert read_status(None, "calibration_status", "#182").default == "pending #182"
    missing = read_status(tmp_path / "missing.json", "coverage_status", "#184")
    assert missing.for_procedure("anything") == "pending #184"
    broken = tmp_path / "broken.json"
    broken.write_text("not json", encoding="utf-8")
    assert read_status(broken, "coverage_status", "#184").default == "unreadable #184"
    written = tmp_path / "calibration.json"
    written.write_text(
        '{"calibration_status": {"a": {"overall": "pass", "criteria": {"c": "pass"}}}}',
        encoding="utf-8",
    )
    assert read_status(written, "calibration_status", "#182").for_procedure("a") == (
        "pass #182 [c=pass]"
    )


@pytest.mark.parametrize(
    ("payload", "key", "why"),
    [
        ("[1, 2, 3]", "coverage_status", "JSON list"),
        ('"just a string"', "coverage_status", "JSON str"),
        ("17", "coverage_status", "JSON int"),
        ('{"coverage_status": {"nested": "object"}}', "coverage_status", "not a string"),
        ('{"coverage_status": [1]}', "coverage_status", "not a string"),
        ('{"calibration_status": ["a", "b"]}', "calibration_status", "not a mapping"),
        ('{"calibration_status": {"a": "pass"}}', "calibration_status", "single verdict"),
        ('{"calibration_status": {"a": {"b": "c"}}}', "calibration_status", "lacks an overall"),
        ('{"family_status": ["one"]}', "sensitivity_status", "not an object"),
        ('{"family_status": {"S4:x": {"tested": 6}}}', "sensitivity_status", "lacks one of"),
        ('{"scenario_status": ["one"]}', "sensitivity_status", "not an object"),
        ('{"class_counts": {"a": 1}}', "orientation_status", "not a list"),
        ('{"class_counts": ["a"]}', "orientation_status", "not an object"),
    ],
)
def test_a_status_file_of_the_wrong_shape_is_unreadable_and_says_why(
    tmp_path: Path, payload: str, key: str, why: str
) -> None:
    """A status file is validated, not trusted (#294).

    The previous version called `.get` on whatever JSON held, so an array raised
    `AttributeError` and killed the run, and a nested object was written into a
    status column verbatim.
    """
    path = tmp_path / "status.json"
    path.write_text(payload, encoding="utf-8")

    status = read_status(path, key, "#184")

    applied = status.for_procedure("fraction_sign_test")
    assert applied.startswith("unreadable #184")
    assert why in applied
    assert status.verdicts == {}


def test_every_field_survives_the_export(tmp_path: Path) -> None:
    records = apply_statuses(
        _built() + placeholder_records("enrichment", "profile", "not supplied", TRAITS[:1]),
        STATUSES,
    )
    path = write_table(records, tmp_path / "evidence.tsv")
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == len(records)
    assert {"test_status", "decision", "display_status", "family_id", "interval_type"} <= set(
        rows[0]
    )
    unsupplied = next(r for r in rows if r["method"] == "enrichment")
    assert unsupplied["q_value"] == ""
    assert unsupplied["test_status"] == SOURCE_MISSING
    assert unsupplied["decision"] == UNDECIDED
    signal = next(r for r in rows if r["trait"] == TRAITS[0] and r["method"] != "enrichment")
    assert signal["decision"] in (SIGNIFICANT, NOT_SIGNIFICANT)
    view = write_view(records, summarize(records), tmp_path / "evidence.md")
    text = view.read_text(encoding="utf-8")
    assert "no pooled p-value" in text
    assert "source_not_supplied" in text


def test_a_record_carries_the_selection_note() -> None:
    record = _built()[0]
    assert "selected on this corpus" in record.selection_note
    assert isinstance(record, Record)


def test_the_guild_selection_note_matches_the_guild_definition() -> None:
    """Every guild row carries this note, so it must not claim a member the guild lacks.

    It said the aerobe guild contains METPO:1000608. Since #1237 no oxygen guild does,
    and the note says the membership was revised once, on semantic grounds. It must
    not say when the guilds were first declared: nothing here records it (#294, #1352).
    """
    assert all("METPO:1000608" not in terms for terms in OXYGEN_GUILDS.values())
    assert "aerobe guild contains" not in GUILD_SELECTION_NOTE
    assert "neither guild contains METPO:1000608" in GUILD_SELECTION_NOTE
    assert "no record in this repository of where or when" in GUILD_SELECTION_NOTE
    assert "revised once (#1237)" in GUILD_SELECTION_NOTE
    assert "on semantic grounds and not because of results" in GUILD_SELECTION_NOTE
    for withdrawn in ("a priori", "before the analysis", "fixed before"):
        assert withdrawn not in GUILD_SELECTION_NOTE


def test_a_zero_total_pair_is_excluded_rather_than_counted_as_a_tie() -> None:
    """A pair with no retained annotation on a side has an undefined share (#294).

    ``Profile.fraction`` returns 0.0 for a zero total, so such a pair enters the
    contrast as a measured share of nothing, the contrast comes out exactly zero,
    and the sign test counts it as a tie. That merges all-tied studies with
    zero-annotation studies, which the shared comparison basis of #178 forbids.
    """
    scored = _profiles()
    blank = [
        Profile(
            study_id="bsdb:blank",
            experiment_id="bsdb:blank-1",
            inc_dec=direction,
            condition="c",
            body_site="s",
            guild_counts=dict.fromkeys(TRAITS, 0),
            total=0,
        )
        for direction in ("inc", "dec")
    ]

    exclusion = drop_zero_total_pairs(scored + blank)

    assert exclusion.zero_total_experiments == 1
    assert exclusion.studies_lost == 1
    assert exclusion.studies_after == len({p.study_id for p in scored})
    assert all(p.study_id != "bsdb:blank" for p in exclusion.profiles)

    # Kept as a tie under historical scoring, the blank study would inflate the tie count;
    # excluded under the shared comparison basis, the tallies match the corpus that has
    # a defined share (#294, #228).
    with_historical = fraction_sign_records(
        scored + blank, source="x", columns={}, exclude_zero_totals=False, **THRESHOLDS
    )
    without = fraction_sign_records(exclusion.profiles, source="x", columns={}, **THRESHOLDS)
    assert {r.trait: r.ties for r in with_historical} != {r.trait: r.ties for r in without}
    with_blank = fraction_sign_records(scored + blank, source="x", columns={}, **THRESHOLDS)
    assert {r.trait: r.ties for r in with_blank} == {r.trait: r.ties for r in without}

    # Each row names the population it ran on. These rows read "human, paired
    # experiments" while running on the excluded set, as if the pairs were in (#783).
    assert {r.population for r in without} == {SHARED_BASIS_POPULATION}
    assert all("is excluded" in r.zero_annotation_state for r in without)
    assert {r.population for r in with_historical} == {"human, paired experiments"}
    assert {r.zero_annotation_state for r in with_historical} == {
        "profiles with no retained annotation score share 0"
    }


def test_no_zero_total_pair_reaches_the_figure_or_either_mcnemar() -> None:
    """The figure's builder and the table's McNemar drop a zero-total pair whatever
    the caller passes (#783).

    Study ``mixed`` has one annotated experiment that is discordant with the aerobe
    up, and one whose increased side carries no retained annotation. Scored as a
    share of 0, that side pulls both of the study's guild means down, and the study
    stops being discordant, so letting the pair in would change the test.
    """

    def side(study: str, experiment: str, direction: str, aerobe: int, total: int) -> Profile:
        anaerobe = total - aerobe if total else 0
        return Profile(
            study_id=study,
            experiment_id=experiment,
            inc_dec=direction,
            condition="Colitis",
            body_site="Feces",
            guild_counts={"aerobe": aerobe, "anaerobe": anaerobe},
            total=total,
        )

    profiles = [
        profile
        for index in range(4)
        for profile in (
            side(f"s{index}", f"s{index}-1", "inc", 30, 35),
            side(f"s{index}", f"s{index}-1", "dec", 5, 35),
        )
    ]
    profiles += [
        side("mixed", "mixed-1", "inc", 30, 35),
        side("mixed", "mixed-1", "dec", 5, 35),
        side("mixed", "mixed-2", "inc", 0, 0),
        side("mixed", "mixed-2", "dec", 35, 35),
    ]
    excluded = drop_zero_total_pairs(profiles).profiles
    assert len(excluded) == len(profiles) - 2

    # Letting the pair in would change the McNemar, so dropping it is not a no-op.
    expected = compute_correlation(excluded)
    assert compute_correlation(profiles).discordant != expected.discordant

    (row,) = guild_records(profiles, source="x", columns={}, **THRESHOLDS)
    assert row.p_value == expected.mcnemar_p
    assert row.testable_units == sum(expected.discordant)
    assert row.paired_experiments == len({(p.study_id, p.experiment_id) for p in excluded})
    assert build_guild_matrix(profiles) == build_guild_matrix(excluded)


def test_each_row_is_decided_at_both_thresholds_with_their_sources() -> None:
    """One cutoff cannot speak for three families, so both are reported (#294)."""
    records = _built()

    for record in records:
        assert record.q_threshold == 0.05
        assert record.strict_q_threshold == 0.001
        # Each threshold says where it comes from rather than appearing as a bare number.
        assert record.q_threshold_source
        assert record.strict_q_threshold_source
        assert record.q_threshold_source != record.strict_q_threshold_source


def test_the_two_thresholds_decide_independently() -> None:
    """The strict column must read its own threshold, not copy the loose decision.

    The fixture's q values sit below both default thresholds, so a run at the
    defaults cannot tell the two columns apart - which is how a strict column
    that silently reuses ``q_threshold`` would pass. The thresholds here bracket
    the fixture's q instead, so the two decisions are required to disagree (#294).
    """
    records = _built(q_threshold=0.05, strict_q_threshold=1e-9)

    assert records
    for record in records:
        assert record.q_value is not None
        assert 1e-9 < record.q_value <= 0.05, "fixture must sit between the two thresholds"
        assert record.decision == SIGNIFICANT
        assert record.strict_decision == NOT_SIGNIFICANT


def test_the_stricter_threshold_can_only_shrink_the_significant_set() -> None:
    """A row significant at the stricter cutoff is significant at the looser one."""
    records = _built()

    assert records
    for record in records:
        if record.strict_decision == SIGNIFICANT:
            assert record.decision == SIGNIFICANT


def test_a_row_exports_the_raw_matrix_column_not_the_declared_term(tmp_path: Path) -> None:
    """The declared CURIE does not name a column, so it cannot be joined on (#294).

    Two of the six Table 1 traits are carried as METPO-qualified composites. A
    row exported under the bare term, and a ratio row that drops the reference's
    identifier altogether, cannot be joined back to the matrix at all.
    """
    columns = resolved_columns(tmp_path)
    profiles = _profiles()

    fractions = {
        r.trait: r
        for r in fraction_sign_records(profiles, source="x", columns=columns, **THRESHOLDS)
    }
    cellulose = fractions["cellulose_catabolic_process"]
    assert cellulose.trait_qualifier == "GO:0030245"
    assert cellulose.trait_columns == "METPO:2000103|GO:0030245"
    assert cellulose.trait_columns != cellulose.trait_qualifier
    arsenate = fractions["arsenate_reduction"]
    assert arsenate.trait_columns == "METPO:2000103|pathways:arsenate_reduction"

    ratios = log_ratio_records(profiles, source="x", columns=columns, **THRESHOLDS)
    pair = next(
        r
        for r in ratios
        if (r.trait, r.reference) == ("cellulose_catabolic_process", "arsenate_reduction")
    )
    # Both halves of the hypothesis are named, each with its own raw column.
    assert pair.reference_qualifier == "pathways:arsenate_reduction"
    assert pair.reference_columns == "METPO:2000103|pathways:arsenate_reduction"
    assert pair.trait_columns == "METPO:2000103|GO:0030245"


def test_the_feature_column_sidecar_is_atomic_and_covers_every_feature(tmp_path: Path) -> None:
    """A pooled guild lists several columns in one cell; the side-car splits them.

    Each of the six Table 1 traits resolves to exactly one column, so a side-car
    that simply copied the main table's packed cell would be indistinguishable on
    them. The aerobe guild pools two terms, which is what forces the split.
    """
    columns = resolved_columns(tmp_path)
    records = fraction_sign_records(
        _profiles(), source="x", columns=columns, **THRESHOLDS
    ) + placeholder_records(
        "oxygen_guild_placeholder", "corpus", "not supplied", ("aerobe",), columns=columns
    )
    rows = feature_column_rows(records, columns)

    assert {row["feature"] for row in rows} == {*TRAITS, "aerobe"}
    for row in rows:
        assert ";" not in row["matrix_column"]
        assert ";" not in row["term_id"]
    # One row per pooled term, not one packed row for the guild.
    aerobe = [row for row in rows if row["feature"] == "aerobe"]
    assert {row["matrix_column"] for row in aerobe} == set(OXYGEN_GUILDS["aerobe"])
    # The facultative column is in the header and in no oxygen guild (#1237).
    assert "METPO:1000608" not in {row["matrix_column"] for row in aerobe}
    # Header order, not declaration order: the header puts METPO:1000604 first.
    assert [row["matrix_column"] for row in aerobe] == [
        "METPO:1000604",
        "METPO:1000602",
    ]
    assert {
        "feature": "cellulose_catabolic_process",
        "term_id": "GO:0030245",
        "matrix_column": "METPO:2000103|GO:0030245",
    } in rows


def test_an_unresolved_declared_term_is_reported(tmp_path: Path) -> None:
    """A guild with no column at all is rejected upstream; one missing term is not.

    The aerobe guild pools two terms. If one of them matched no column the sum
    would silently cover one, so the run names the term rather than staying quiet.
    """
    columns = resolved_columns(tmp_path)
    assert unmatched_terms(columns, {**TABLE1_TRAITS, **OXYGEN_GUILDS}) == []
    assert unmatched_terms(columns, {"aerobe": ("METPO:1000602", "METPO:9999999")}) == [
        "aerobe/METPO:9999999"
    ]


def test_a_ratio_row_exports_its_own_population_and_effect_summary() -> None:
    """The ratio population is conditional, so each field is its own column (#294).

    The mean previously survived only as a string inside ``notes``, and the
    population fields the #178 spec lists were absent, so a reader could not tell
    how many studies a ratio hypothesis had dropped.
    """
    profiles = _ratio_profiles()
    records = {
        (r.trait, r.reference): r
        for r in log_ratio_records(profiles, source="x", columns={}, **THRESHOLDS)
    }
    summaries = compute_log_ratio_shifts(profiles).summaries
    assert summaries

    # The fixture must separate the four population counts, or an export that
    # put one of them in another's column would pass this test.
    assert any(r.studies_total != r.unique_studies for r in records.values())
    assert any(r.paired_experiments != r.experiments_eligible for r in records.values())
    assert any((r.studies_partially_observed or 0) > 0 for r in records.values())
    assert any((r.studies_excluded or 0) > 0 for r in records.values())

    for summary in summaries:
        record = records[(summary.numerator, summary.reference)]
        assert record.studies_total == summary.studies_total
        assert record.studies_excluded == summary.studies_excluded
        assert record.studies_partially_observed == summary.studies_partially_observed
        assert record.paired_experiments == summary.paired_experiments
        assert record.experiments_eligible == summary.eligible_experiments
        assert record.experiments_excluded_zero_count == summary.excluded_zero_experiments
        assert record.study_effect_mean == summary.mean_log2_ratio_change
        assert record.study_effect_median == summary.median_log2_ratio_change
        assert record.study_effect_units
        # The numbers are in numeric columns, so no text column carries one.
        assert record.notes == ""
        assert not any(character.isdigit() for character in record.zero_annotation_state)


def test_every_family_exports_its_size_and_the_size_is_checked() -> None:
    """A q is unreadable without its family and that family's size (#236, #289)."""
    profiles = _profiles()
    records = (
        fraction_sign_records(profiles, source="x", columns={}, **THRESHOLDS)
        + log_ratio_records(profiles, source="x", columns={}, **THRESHOLDS)
        + placeholder_records("enrichment", "profile", "not supplied", TRAITS)
    )

    inventory = {row["family_id"]: row for row in family_inventory(records)}
    assert inventory["table1_six_fractions"]["family_size"] == 6
    assert inventory["table1_six_fractions"]["rows_exported"] == 6
    assert inventory["table1_fifteen_ratios"]["family_size"] == 15
    assert inventory["table1_fifteen_ratios"]["rows_exported"] == 15
    # Unsupplied rows carry no q, so they belong to no correction family.
    assert "" not in inventory

    # A family whose declared size no longer matches the rows exported for it
    # means the q was corrected over a different set of tests than the table
    # shows, which makes every q in it unreadable.
    shrunk = [r for r in records if r.family_id != "table1_six_fractions"] + [
        r for r in records if r.family_id == "table1_six_fractions"
    ][:5]
    with pytest.raises(ValueError, match="declares 6 members but the table exports 5"):
        family_inventory(shrunk)


def test_the_mcnemar_row_keeps_its_p_and_leaves_q_blank() -> None:
    """A single uncorrected test has no q, so it gets no q-threshold decision.

    Writing the uncorrected p into ``q_value`` made the guild row a one-member
    FDR family, and both threshold columns then read as though a multiplicity
    correction had been applied to it (#294).
    """
    profiles = _guild_profiles()
    (record,) = guild_records(profiles, source="x", columns={}, **THRESHOLDS)
    correlation = compute_correlation(profiles)
    up_down, down_up = correlation.discordant

    assert record.test_status == TESTED
    assert record.p_value == correlation.mcnemar_p
    assert record.p_value is not None
    assert record.q_value is None
    # The p clears both thresholds, so a decision on this row could only come
    # from reading the uncorrected p as though it were a q.
    assert record.p_value <= 0.001
    assert record.decision == UNDECIDED
    assert record.strict_decision == UNDECIDED
    assert record.testable_units == up_down + down_up == 12
    assert record.unique_studies == correlation.studies == 12
    assert "no q is computed" in record.correction_method


def test_an_undefined_odds_ratio_is_missing_rather_than_infinite() -> None:
    """Every study discordant the same way leaves the ratio undefined (#294).

    The discordant ratio has a zero denominator when no study is discordant in
    the reverse direction. ``float("inf")`` in a TSV cell is a sentinel value,
    which this repository does not use for missing data. The defined case is
    asserted alongside it, so code that simply never reported a ratio would
    fail here too.
    """
    undefined = _guild_profiles(reverse=0)
    (blank,) = guild_records(undefined, source="x", columns={}, **THRESHOLDS)
    correlation = compute_correlation(undefined)

    assert correlation.discordant == (12, 0)
    assert correlation.odds_ratio is None
    assert blank.effect_value is None
    assert blank.effect_units == "odds ratio of discordant study signs"
    assert blank.test_status == TESTED, "the test ran; only the ratio is undefined"

    defined = _guild_profiles(reverse=3)
    (ratio,) = guild_records(defined, source="x", columns={}, **THRESHOLDS)
    defined_correlation = compute_correlation(defined)

    assert defined_correlation.discordant == (9, 3)
    assert defined_correlation.odds_ratio == 3.0
    assert ratio.effect_value == 3.0


def test_a_nonfinite_mcnemar_p_is_not_tested_and_leaves_p_blank(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A non-finite McNemar p must be recorded as untested, never tested (#1808, #1882)."""
    from types import SimpleNamespace

    import mtp.integrated_evidence as ie

    profiles = _guild_profiles(reverse=1)
    baseline = compute_correlation(profiles)
    assert baseline.status == "tested"
    assert baseline.discordant == (11, 1)

    for label, bad_p in (
        ("nan", float("nan")),
        ("pos_inf", float("inf")),
        ("neg_inf", float("-inf")),
    ):
        with monkeypatch.context() as patch:
            patch.setattr(
                guild_maps, "binomtest", lambda *_a, _p=bad_p, **_k: SimpleNamespace(pvalue=_p)
            )
            (record,) = guild_records(profiles, source="x", columns={}, **THRESHOLDS)
        assert record.test_status == UNTESTED
        assert record.p_value is None
        assert record.q_value is None
        assert record.effect_value is None
        assert record.decision == UNDECIDED
        assert record.strict_decision == UNDECIDED
        assert record.testable_units == 12

        table_path = write_table([record], tmp_path / f"evidence_{label}.tsv")
        with table_path.open(encoding="utf-8", newline="") as handle:
            (written,) = list(csv.DictReader(handle, delimiter="\t"))
        assert written["test_status"] == UNTESTED
        assert written["p_value"] == ""
        assert written["q_value"] == ""
        assert written["effect_value"] == ""
        assert written["decision"] == UNDECIDED

        (summary,) = summarize([record])
        assert summary["tested"] == 0
        assert summary["untested_or_unsupplied"] == 1
        assert summary["undecided"] == 1

        (family,) = family_inventory([record])
        assert family["tested"] == 0
        assert family["rows_exported"] == 1
        assert family["with_q_value"] == 0

        nominal = nominal_p_columns([record], [record])
        tables = nominal["tables"]
        assert isinstance(tables, dict)
        for entry in tables.values():
            assert entry["columns"]["p_value"] == {
                "finite_nominal_rows": 0,
                "missing_or_nonfinite_rows": 1,
            }

    for overridden in (
        replace(baseline, status="tested", mcnemar_p=float("nan")),
        replace(baseline, status="tested", mcnemar_p=float("inf")),
        replace(baseline, status="tested", mcnemar_p=None),
        replace(baseline, status="not_tested", mcnemar_p=0.25),
    ):
        with monkeypatch.context() as patch:
            patch.setattr(ie, "compute_correlation", lambda *_a, _c=overridden, **_k: _c)
            (record,) = guild_records(profiles, source="x", columns={}, **THRESHOLDS)
        assert record.test_status == UNTESTED
        assert record.p_value is None
        assert record.effect_value is None
        assert record.decision == UNDECIDED


def test_a_q_value_without_a_family_is_rejected() -> None:
    """Every corrected value must name the family it was corrected in (#236)."""
    record = _built()[0]
    assert record.q_value is not None
    with pytest.raises(ValueError, match="no correction family"):
        family_inventory([replace(record, family_id="", family_size=None)])


def test_main_writes_every_artifact_and_its_provenance(tmp_path: Path) -> None:
    """The CLI end to end: the files it writes, and what they agree on (#294).

    Nothing covered `main()` or the provenance record, so the exclusion counts,
    the thresholds and the family sizes could drift from the table beside them
    without any test noticing.
    """
    profile_path, experiments_path = _corpus(tmp_path)
    output = tmp_path / "out"

    exit_code = main(
        [
            "--profile-input",
            str(profile_path),
            "--experiments-input",
            str(experiments_path),
            "--full-dump-input",
            str(tmp_path / "no_such_full_dump.csv"),
            "--calibration-status",
            str(tmp_path / "no_such_calibration_status.json"),
            "--sensitivity-status",
            str(tmp_path / "no_such_sensitivity_status.json"),
            "--orientation-provenance",
            str(tmp_path / "no_such_orientation_provenance.json"),
            "--output-dir",
            str(output),
            "--code-commit",
            "0123456789abcdef",
        ]
    )

    assert exit_code == 0
    written = {
        "integrated_evidence.tsv",
        "integrated_evidence_method_results.tsv",
        "integrated_evidence_features.tsv",
        "integrated_evidence_families.tsv",
        "integrated_evidence_assessments.tsv",
        "integrated_evidence.md",
        "integrated_evidence_provenance.json",
    }
    assert {path.name for path in output.iterdir()} == written

    with (output / "integrated_evidence.tsv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    provenance = json.loads(
        (output / "integrated_evidence_provenance.json").read_text(encoding="utf-8")
    )

    # Every declared field is exported, under its own name.
    assert list(rows[0]) == [field.name for field in fields(Record)]
    assert "nominal_p_columns" in provenance, "The saved record must declare its p columns"
    declaration = provenance["nominal_p_columns"]
    assert declaration["version"] == "nominal-p-columns-v1"
    assert set(declaration["tables"]) == {
        "integrated_evidence.tsv",
        "integrated_evidence_method_results.tsv",
    }

    # The corpus cascade: one mouse study and one unpaired increased side are
    # dropped by the loader, and the zero-total pair by the shared basis.
    corpus = provenance["corpus"]
    assert corpus["dropped_non_human"] == 2
    assert corpus["dropped_unpaired"] == 1
    assert corpus["mediadive_columns_excluded"] == 1
    assert corpus["trait_columns_used"] == 10
    exclusion = provenance["pair_exclusion"]
    assert exclusion["zero_total_experiments"] == 1
    assert exclusion["studies_before"] - exclusion["studies_after"] == 1
    assert exclusion["studies_after"] == 15
    assert exclusion["experiments_kept"] == 15
    assert "undefined, not zero" in exclusion["rule"]

    # The exclusion is applied to the data, not merely reported beside it: the
    # tests run on the 15 remaining studies, and the only ties on the oxygen
    # trait are the three studies that carry no oxygen term.
    fractions = [
        row for row in rows if row["method"] == "directional_consistency_fraction_sign_test"
    ]
    assert {row["unique_studies"] for row in fractions} == {str(exclusion["studies_after"])}
    assert {row["studies_total"] for row in fractions} == {str(exclusion["studies_after"])}
    aerobic = next(row for row in fractions if row["trait"] == "facultatively_aerobic")
    assert aerobic["ties"] == "3"
    assert aerobic["testable_units"] == "12"

    # Both thresholds are recorded with their sources, not as bare numbers.
    assert provenance["thresholds"]["q_threshold"] == 0.05
    assert provenance["thresholds"]["strict_q_threshold"] == 0.001
    assert provenance["thresholds"]["q_threshold_source"]
    assert (
        provenance["thresholds"]["q_threshold_source"]
        != provenance["thresholds"]["strict_q_threshold_source"]
    )
    assert provenance["code_commit"] == "0123456789abcdef"
    assert provenance["bugsigdb_vintage"] is None
    assert provenance["declared_terms_without_a_matrix_column"] == []

    # The family export, the provenance record and the table all agree, and the
    # declared size is the number of rows exported for that family.
    with (output / "integrated_evidence_families.tsv").open(encoding="utf-8") as handle:
        families = {row["family_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert {name: row["family_size"] for name, row in families.items()} == {
        "table1_six_fractions": "6",
        "table1_fifteen_ratios": "15",
        "guild_mcnemar": "1",
    }
    for name, row in families.items():
        assert row["rows_exported"] == row["family_size"]
        assert sum(r["family_id"] == name for r in rows) == int(row["family_size"])
    assert {row["family_id"]: row["family_size"] for row in provenance["families"]} == {
        name: int(row["family_size"]) for name, row in families.items()
    }
    # No exported q belongs to no family.
    assert all(row["family_id"] for row in rows if row["q_value"])

    # The raw column is exported and is joinable against the matrix header.
    with (output / "integrated_evidence_features.tsv").open(encoding="utf-8") as handle:
        features = list(csv.DictReader(handle, delimiter="\t"))
    header = profile_path.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert features
    for feature in features:
        assert feature["matrix_column"] in header
    assert {
        "feature": "cellulose_catabolic_process",
        "term_id": "GO:0030245",
        "matrix_column": "METPO:2000103|GO:0030245",
    } in features

    # The uncorrected guild test keeps its p and leaves q blank.
    mcnemar = next(row for row in rows if row["method"] == "oxygen_guild_mcnemar")
    assert mcnemar["p_value"]
    assert mcnemar["q_value"] == ""
    assert mcnemar["decision"] == UNDECIDED

    # The cell inventory covers all four support states, and nothing else does.
    cell_states = {
        (row["display_status"], row["test_status"]) for row in rows if row["support_threshold"]
    }
    assert cell_states == {
        (DRAWN, UNTESTED),
        (DRAWN, ZERO_ANNOTATION),
        (MASKED, INSUFFICIENT),
        (NOT_DRAWN, NOT_SAMPLED),
    }
    assert all(row["condition"] and row["body_site"] for row in rows if row["support_threshold"])

    # With no assessment output present, every status is pending, per procedure.
    with (output / "integrated_evidence_assessments.tsv").open(encoding="utf-8") as handle:
        assessments = list(csv.DictReader(handle, delimiter="\t"))
    assert assessments
    assert {row["state_value"] for row in assessments} == {
        f"pending {issue}" for issue in ASSESSMENTS.values() if issue != "#190"
    } | {"pending #190: influence evidence not supplied"}
    assert {row["calibration_status"] for row in rows} == {"pending #182"}

    view = (output / "integrated_evidence.md").read_text(encoding="utf-8")
    assert "no pooled p-value" in view
    assert "Figure cells, by what the figure does with them" in view
    # The cell inventory is counted in the view, never listed row by row.
    before, records_section = view.split("## Records", 1)
    assert "oxygen_guild_cell_support" not in records_section
    assert "oxygen_guild_cell_support" in before
    assert "oxygen_guild_mcnemar" in records_section


#: Ten body sites, more than the 8 the table's own copy of the figure's cut kept
#: after the figure moved to 20 (#770), and two cells that a zero-total pair would
#: reach if it were not excluded (#783). Crohn in Feces has three annotated
#: studies and one with a zero total, so the figure draws it from three studies,
#: not four. IBS in Saliva has only zero-total studies, so nothing was sampled
#: there once they are excluded; before #783 the figure shaded it as sampled
#: without signal. IBS in Vagina has two studies, below the figure's three, so a
#: looser threshold in the table would draw what the figure masks (#798). Asthma
#: in Lung has three annotated studies whose taxa carry no oxygen term, so its
#: cells are sampled without signal: the dark-grey state, which only annotated
#: profiles can now produce (#810).
FIGURE_SITES = (
    "Feces",
    "Lung",
    "Nasopharynx",
    "Oropharynx",
    "Saliva",
    "Skin",
    "Subgingival dental plaque",
    "Tongue",
    "Uterine cervix",
    "Vagina",
)
FIGURE_BLOCKS: tuple[tuple[int, str, str, str, str, tuple[str, ...]], ...] = (
    *((3, "Colitis", site, "Homo sapiens", "signal", ("inc", "dec")) for site in FIGURE_SITES),
    (3, "Crohn", "Feces", "Homo sapiens", "signal", ("inc", "dec")),
    (1, "Crohn", "Feces", "Homo sapiens", "zero_total", ("inc", "dec")),
    (3, "IBS", "Saliva", "Homo sapiens", "zero_total", ("inc", "dec")),
    (3, "IBS", "Feces", "Homo sapiens", "signal", ("inc", "dec")),
    (2, "IBS", "Vagina", "Homo sapiens", "signal", ("inc", "dec")),
    (3, "Asthma", "Lung", "Homo sapiens", "no_oxygen", ("inc", "dec")),
)

#: One cell as both artifacts can state it: (condition, column), then its status
#: in the figure's vocabulary and the number of studies behind it.
CellRow = tuple[tuple[str, str], tuple[str, int]]


def _figure_cells(directory: Path) -> list[CellRow]:
    """The figure's cell-status and study-count tables, cell by cell in their order."""
    tables: list[list[tuple[tuple[str, str], str]]] = []
    for name in ("cell_status", "study_counts"):
        path = directory / f"guild_condition_body_site_{name}.tsv"
        with path.open(encoding="utf-8") as handle:
            header, *rows = list(csv.reader(handle, delimiter="\t"))
        tables.append(
            [
                ((row[0], column), value)
                for row in rows
                for column, value in zip(header[1:], row[1:], strict=True)
            ]
        )
    statuses, counts = tables
    assert [key for key, _ in statuses] == [key for key, _ in counts]
    return [
        (key, (status, int(count)))
        for (key, status), (_, count) in zip(statuses, counts, strict=True)
    ]


def _inventory_cells(path: Path) -> list[CellRow]:
    """The table's cell rows in their own order, in the figure's status vocabulary.

    A list rather than a mapping, so a cell written twice is a difference and not
    a silently merged key (#798).
    """
    status_of = {(display, test): status for status, (test, display) in CELL_STATES.items()}
    with path.open(encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["support_threshold"]]
    return [
        (
            (row["condition"], f"{row['body_site']}|{row['trait']}_{row['direction']}"),
            (status_of[(row["display_status"], row["test_status"])], int(row["unique_studies"])),
        )
        for row in rows
    ]


class _FigureMcNemar(NamedTuple):
    """The figure's McNemar as its statistics table records it."""

    studies: int
    discordant: int
    p_value: float
    excluded_pairs: int


def _figure_mcnemar(directory: Path) -> _FigureMcNemar:
    """The figure's McNemar and the pairs it excluded, from its statistics table."""
    path = directory / "guild_aerobe_anaerobe_correlation.tsv"
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    (test,) = [row for row in rows if row["statistic"] == "mcnemar_odds_ratio"]
    (excluded,) = [row for row in rows if row["statistic"] == "excluded_experiment_pairs"]
    (studies,) = {row["n"] for row in rows if row["statistic"] == "studies_shifted"}
    return _FigureMcNemar(
        studies=int(studies),
        discordant=int(test["n"]),
        p_value=float(test["p_value"]),
        excluded_pairs=int(excluded["value"]),
    )


def test_the_cell_inventory_is_the_figures_cell_status_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Both command lines on one corpus list the same cells, states and studies (#770).

    The table rebuilt the figure's grid itself, at an 8-site cut the figure had
    left for 20 and on a different population. On the Tier 1+2 subset that
    inventoried 1,148 cells against the figure's 2,016, while claiming to classify
    the figure's own cells. Both now run on the shared comparison basis, and so
    does each artifact's McNemar, which must therefore agree too (#783).
    """
    profile_path, experiments_path = _corpus(tmp_path, FIGURE_BLOCKS)
    inputs = [
        "--profile-input",
        str(profile_path),
        "--experiments-input",
        str(experiments_path),
        "--full-dump-input",
        str(tmp_path / "no_such_full_dump.csv"),
    ]
    notes: list[str | None] = []

    def render_stub(
        _matrix: GuildMatrix, path: Path, _vintage: str | None, *, note: str | None = None
    ) -> Path:
        notes.append(note)
        path.write_text("renderer excluded from the cell inventory test\n", encoding="utf-8")
        return path

    figure_dir = tmp_path / "guild_maps"
    monkeypatch.setattr(guild_maps, "write_figure", render_stub)
    monkeypatch.setattr(
        sys, "argv", ["create_guild_maps.py", *inputs, "--output-dir", str(figure_dir)]
    )
    assert guild_maps.main() == 0

    evidence_dir = tmp_path / "integrated_evidence"
    absent = tmp_path / "no_such_status"
    assert (
        main(
            [
                *inputs,
                "--calibration-status",
                str(absent / "calibration_status.json"),
                "--sensitivity-status",
                str(absent / "sensitivity_status.json"),
                "--orientation-provenance",
                str(absent / "contrast_orientation_provenance.json"),
                "--output-dir",
                str(evidence_dir),
            ]
        )
        == 0
    )

    figure = _figure_cells(figure_dir)
    inventory = _inventory_cells(evidence_dir / "integrated_evidence.tsv")
    # The same cells in the figure's own order, each with the figure's state and
    # the number of studies behind it, and each exactly once.
    assert inventory == figure

    # The corpus reaches every way the two grids came apart, so this cannot pass
    # on a fixture where they happen to coincide. No zero-total pair reaches a
    # cell: Crohn in Feces is drawn from its three annotated studies, and IBS in
    # Saliva, sampled only by zero-total pairs, has nothing sampled (#783). Asthma
    # in Lung keeps the fourth state, sampled without signal, in the comparison:
    # each of its four cells is dark grey (#810).
    cells = dict(figure)
    assert len(cells) == len(figure)
    assert len({column.split("|", 1)[0] for _, column in cells}) == len(FIGURE_SITES) > 8
    assert cells[("Crohn", "Feces|aerobe_inc")] == (CELL_VALUE, 3)
    assert cells[("IBS", "Saliva|aerobe_inc")] == (CELL_NOT_SAMPLED, 0)
    assert cells[("IBS", "Vagina|aerobe_inc")] == (CELL_BELOW_MIN_STUDIES, 2)
    assert cells[("Asthma", "Lung|aerobe_inc")] == (CELL_NO_SIGNAL, 3)
    no_signal = {key for key, (status, _) in cells.items() if status == CELL_NO_SIGNAL}
    assert no_signal == {
        ("Asthma", f"Lung|{guild}_{direction}")
        for guild in ("aerobe", "anaerobe")
        for direction in ("inc", "dec")
    }

    # The view names the grid it counts and its population, so it can be set
    # against the figure's.
    view = " ".join((evidence_dir / "integrated_evidence.md").read_text(encoding="utf-8").split())
    conditions = {condition for condition, _ in cells}
    assert (
        f"{len(conditions)} condition rows by {len(FIGURE_SITES)} body-site blocks, "
        "each block 4 guild-direction columns wide" in view
    )
    assert "Like the tests computed here, the figure leaves out every experiment pair" in view

    # Every test and figure cell computed here shares the exclusion, the rows say
    # so, and the provenance record names them. The imported placeholder rows are
    # named as the rows it is not applied to, rather than left out.
    provenance = json.loads(
        (evidence_dir / "integrated_evidence_provenance.json").read_text(encoding="utf-8")
    )
    exclusion = provenance["pair_exclusion"]
    assert exclusion["zero_total_experiments"] == 4
    with (evidence_dir / "integrated_evidence.tsv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    on_basis = [
        "directional_consistency_fraction_sign_test",
        "directional_consistency_log_ratio_sign_test",
        "oxygen_guild_cell_support",
        "oxygen_guild_mcnemar",
    ]
    assert exclusion["applies_to"] == on_basis
    assert exclusion["not_applied_to"] == sorted({row["method"] for row in rows} - set(on_basis))
    assert exclusion["not_applied_to"]
    # The log-ratio rows already named their own, stricter population.
    relabelled = [
        row
        for row in rows
        if row["method"]
        in {
            "directional_consistency_fraction_sign_test",
            "oxygen_guild_cell_support",
            "oxygen_guild_mcnemar",
        }
    ]
    assert {row["population"] for row in relabelled} == {SHARED_BASIS_POPULATION}
    assert all(
        "is excluded" in row["zero_annotation_state"]
        for row in relabelled
        if row["test_status"] != ZERO_ANNOTATION
    )
    # A dark-grey cell is a finding about annotated profiles, and its row says so
    # instead of repeating the exclusion (#810).
    zero_signal = [row for row in relabelled if row["test_status"] == ZERO_ANNOTATION]
    assert len(zero_signal) == len(no_signal)
    assert {row["zero_annotation_state"] for row in zero_signal} == {
        "sampled by annotated profiles, and no taxon in them carried an annotated term of the guild"
    }

    # The figure's own McNemar and the table's are one test on one population:
    # the same studies, the same discordant studies and the same p (#783).
    figure_test = _figure_mcnemar(figure_dir)
    mcnemar = next(row for row in rows if row["method"] == "oxygen_guild_mcnemar")
    assert int(mcnemar["unique_studies"]) == exclusion["studies_after"] == figure_test.studies
    assert int(mcnemar["testable_units"]) == figure_test.discordant
    assert float(mcnemar["p_value"]) == pytest.approx(figure_test.p_value, rel=1e-5)
    assert figure_test.excluded_pairs == exclusion["zero_total_experiments"]
    # The figure states its population in its subtitle.
    (note,) = notes
    assert note is not None
    assert "4 experiment pairs with a zero retained-annotation" in note


def test_the_view_names_the_pooled_other_row_and_block(tmp_path: Path) -> None:
    """A surviving pooled Other is named, not counted as one more label (#798).

    Twenty-one sites leave one outside the figure's top-20 cut, and sixty-three
    conditions leave three outside its top 60. Each pooled bucket carries three
    studies, so the Other row and the Other block are both drawn.
    """
    profiles: list[Profile] = []

    def add(study: str, condition: str, site: str) -> None:
        for direction in ("inc", "dec"):
            aerobe_high = direction == "inc"
            counts = {"aerobe": 30 if aerobe_high else 5, "anaerobe": 5 if aerobe_high else 30}
            profiles.append(
                Profile(
                    study_id=study,
                    experiment_id=f"{study}-1",
                    inc_dec=direction,
                    condition=condition,
                    body_site=site,
                    guild_counts=counts,
                    total=sum(counts.values()) + 20,
                )
            )

    sites = [f"Site {index:02d}" for index in range(1, 22)]
    for site in sites:
        for index in range(3):
            add(f"colitis-{site}-{index}", "Colitis", site)
    # One study each: the 59 kept are masked and left out, the 3 pooled are drawn.
    for index in range(1, 63):
        add(f"rare-{index:02d}", f"Rare {index:02d}", sites[0])

    matrix = build_guild_matrix(profiles)
    records = cell_support_records(matrix, source="x", columns={}, min_studies=GUILD_MIN_STUDIES)
    view = write_view(records, summarize(records), tmp_path / "view.md")
    text = " ".join(view.read_text(encoding="utf-8").split())

    assert matrix.conditions.count(OTHER_LABEL) == 1
    assert matrix.body_sites.count(OTHER_LABEL) == 1
    assert (
        "2 condition rows (1 condition and the pooled Other) by 21 body-site blocks "
        "(20 sites and the pooled Other)" in text
    )


def test_the_inventory_is_cut_at_the_figures_own_parameters() -> None:
    """The cut the cell rows report is the figure's command-line default (#770).

    The table kept its own copy of the parameters, which stayed at 8 body sites
    when the figure moved to 20, and nothing compared the two.
    """
    parser = guild_maps.build_parser()
    figure_defaults = (
        parser.get_default("max_conditions"),
        parser.get_default("max_body_sites"),
        parser.get_default("min_studies"),
    )
    assert figure_defaults == (GUILD_MAX_CONDITIONS, GUILD_MAX_BODY_SITES, GUILD_MIN_STUDIES)


FIXTURES = Path(__file__).parent / "fixtures"


def test_the_sensitivity_producers_family_records_survive_the_export() -> None:
    """Cross-PR: #237's status at c9fb6f1 keeps S4's two families apart (#241 review).

    The producer and consumer tests each passed on their own while the consumer read
    only ``scenario_status``, which pools S4 into tested=21 with no family, size or
    correction. This feeds the producer's real output through the consumer.
    """
    status = read_status(FIXTURES / "sensitivity_status_c9fb6f1.json", "sensitivity_status", "#183")
    detail = set(status.detail)
    assert ("family", "S4:six_fractions", "correction", "Benjamini-Hochberg") in detail
    assert ("family", "S4:six_fractions", "family_size", "6") in detail
    assert ("family", "S4:six_fractions", "q_at_or_below_0.05", "2") in detail
    assert ("family", "S4:fifteen_ratios", "correction", "Benjamini-Yekutieli") in detail
    assert ("family", "S4:fifteen_ratios", "family_size", "15") in detail
    assert ("family", "S4:fifteen_ratios", "q_at_or_below_0.05", "4") in detail
    assert not any(value == "21" for _kind, _scope, _variable, value in detail)
    assert not any(kind == "scenario" for kind, _scope, _variable, _value in detail)
    rows = assessment_rows(
        apply_statuses(_built(), {**STATUSES, "sensitivity_status": status}),
        {**STATUSES, "sensitivity_status": status},
    )
    exported = {
        (str(r["scope"]), str(r["state_variable"]), str(r["state_value"]))
        for r in rows
        if r["assessment"] == "sensitivity_status"
    }
    assert ("S4:six_fractions", "correction", "Benjamini-Hochberg") in exported
    assert ("S4:fifteen_ratios", "family_size", "15") in exported


def test_a_quick_calibration_run_never_reaches_the_table_as_a_pass() -> None:
    """Cross-PR: #240's quick run (5 replicates, seed 1) at da8e1c1, end to end.

    Before the #240 fix this file said ``guild_mcnemar: "pass"`` and this table
    carried it as an unqualified pass on the McNemar row.
    """
    status = read_status(
        FIXTURES / "calibration_status_quick_run.json", "calibration_status", "#182"
    )
    for procedure in ("fraction_sign_test", "log_ratio_sign_test", "guild_mcnemar"):
        applied = status.for_procedure(procedure)
        assert applied.startswith("not_certified #182 ["), applied
        assert "insufficient_budget" in applied
    assert ("scenario", "complete_null_study_flip", "replicates_completed", "5") in status.detail
    records = apply_statuses(_built(), {**STATUSES, "calibration_status": status})
    assert not any(record.calibration_status.startswith("pass") for record in records)


def test_orientation_carries_class_orientation_and_validation() -> None:
    """Cross-PR: #238's provenance at 3d9d5cd, read for #188's fifth criterion."""
    status = read_status(
        FIXTURES / "contrast_orientation_provenance_3d9d5cd.json", "orientation_status", "#188"
    )
    detail = set(status.detail)
    assert ("contrast_class", "disease_vs_healthy:native", "experiments", "1003") in detail
    assert ("contrast_class", "disease_vs_healthy:reversed", "experiments", "1") in detail
    assert ("contrast_class", "disease_vs_healthy:native", "studies", "569") in detail
    assert ("validation", "hand_review", "disagreed", "17") in detail
    assert (
        "validation",
        "hand_review",
        "validation_status",
        "hand_review_disagreements_unresolved",
    ) in detail
    assert status.for_procedure("anything") == (
        "contrast population described, hand_review_disagreements_unresolved, no verdict #188"
    )


def _bound_status_payload(key: str, inputs: dict[str, str]) -> dict[str, object]:
    identity = {**inputs, "analysis_source_sha256": "a" * 64}
    if key == "calibration_status":
        return {
            "version": "calibration-v3",
            "code_commit": "historical-producer-revision",
            "inputs": {**identity, "protocol_sha256": "b" * 64},
            "protocol": "methods/calibration_protocol.json",
            "eligibility": {"id": "whole_pair_nonzero_retained_totals_v1"},
            "procedures": {
                "guild_mcnemar": {"eligibility_policy": "whole_pair_nonzero_retained_totals_v1"}
            },
            "calibration_status": {
                "fraction_sign_test": {"overall": "pass", "criteria": {"family_error": "pass"}},
                "guild_mcnemar": {"overall": "fail", "criteria": {"family_error": "fail"}},
            },
            "not_calibrated_here": ["native ORA and composition"],
        }
    return {
        **identity,
        "classifier_version": "contrast-orientation-v4",
        "code_commit": "historical-classifier-revision",
        "class_counts": [
            {"contrast_class": "unresolved", "orientation": "not_applicable", "experiments": 2}
        ],
        "review": {"reviewed_experiments": 60, "agreed": 58, "disagreed": 2},
    }


@pytest.mark.parametrize("key", ["calibration_status", "orientation_status"])
@pytest.mark.parametrize("bad_field", ["profile_sha256", "experiments_sha256", "full_dump_sha256"])
@pytest.mark.parametrize("corruption", ["mismatch", "missing", "malformed"])
def test_assessment_cannot_attach_verdicts_from_another_corpus(
    tmp_path: Path, key: str, bad_field: str, corruption: str
) -> None:
    expected = {
        "profile_sha256": "1" * 64,
        "experiments_sha256": "2" * 64,
        "full_dump_sha256": "3" * 64,
    }
    declared = dict(expected)
    if corruption == "missing":
        del declared[bad_field]
    else:
        declared[bad_field] = "4" * 64 if corruption == "mismatch" else "not-a-checksum"
    path = tmp_path / "assessment.json"
    path.write_text(json.dumps(_bound_status_payload(key, declared)), encoding="utf-8")
    status = read_status(path, key, "#729", expected_input_sha256=expected)
    assert status.verdicts == {}
    assert status.default == f"unreadable #729: assessment {bad_field} missing or mismatched"
    assert status.source["sha256"] == file_sha256(path)
    assert status.source["binding"] == "mismatch_or_missing_identity"


@pytest.mark.parametrize("key", ["calibration_status", "orientation_status"])
def test_bound_assessment_preserves_historical_identity_and_scoped_findings(
    tmp_path: Path, key: str
) -> None:
    expected = {
        "profile_sha256": "1" * 64,
        "experiments_sha256": "2" * 64,
        "full_dump_sha256": "3" * 64,
    }
    path = tmp_path / "assessment.json"
    payload = _bound_status_payload(key, expected)
    path.write_text(json.dumps(payload), encoding="utf-8")
    status = read_status(path, key, "#729", expected_input_sha256=expected)
    assert status.source["binding"] == "matched"
    assert status.source["input_sha256"] == expected
    assert status.source["code_commit"] == payload["code_commit"]
    assert status.source["sha256"] == file_sha256(path)
    assert "not an independent assessment" in str(status.source["validation_scope"])
    if key == "calibration_status":
        assert status.for_procedure("fraction_sign_test").startswith("pass #729")
        assert status.for_procedure("guild_mcnemar").startswith("fail #729")
        assert status.for_procedure("composition_arm_native_transformed_contrast") == (
            "not_calibrated_here #729"
        )
    else:
        assert "hand_review_disagreements_unresolved" in status.default
        assert "no verdict" in status.default


@pytest.mark.parametrize("key", ["calibration_status", "orientation_status"])
@pytest.mark.parametrize("missing", ["version", "code_commit", "analysis_source_sha256"])
def test_input_match_without_producer_identity_cannot_supply_a_verdict(
    tmp_path: Path, key: str, missing: str
) -> None:
    expected = {
        "profile_sha256": "1" * 64,
        "experiments_sha256": "2" * 64,
        "full_dump_sha256": "3" * 64,
    }
    payload = _bound_status_payload(key, expected)
    if missing == "analysis_source_sha256" and key == "calibration_status":
        inputs = payload["inputs"]
        assert isinstance(inputs, dict)
        del inputs[missing]
    else:
        field_name = missing
        if missing == "version" and key == "orientation_status":
            field_name = "classifier_version"
        del payload[field_name]
    path = tmp_path / "assessment.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    status = read_status(path, key, "#729", expected_input_sha256=expected)
    assert status.verdicts == {}
    assert status.default.startswith("unreadable #729: assessment lacks valid ")
    assert status.source["binding"] == "missing_producer_identity"


def test_calibration_without_protocol_identity_cannot_supply_a_verdict(tmp_path: Path) -> None:
    expected = dict.fromkeys(("profile_sha256", "experiments_sha256", "full_dump_sha256"), "1" * 64)
    payload = _bound_status_payload("calibration_status", expected)
    inputs = payload["inputs"]
    assert isinstance(inputs, dict)
    del inputs["protocol_sha256"]
    path = tmp_path / "assessment.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    status = read_status(path, "calibration_status", "#729", expected_input_sha256=expected)
    assert status.verdicts == {}
    assert status.default == "unreadable #729: assessment lacks valid protocol_sha256"


@pytest.mark.parametrize("missing", ["eligibility", "procedures"])
def test_matched_historical_calibration_does_not_certify_different_guild_eligibility(
    tmp_path: Path, missing: str
) -> None:
    expected = dict.fromkeys(("profile_sha256", "experiments_sha256", "full_dump_sha256"), "1" * 64)
    payload = _bound_status_payload("calibration_status", expected)
    payload["version"] = "calibration-v2"
    del payload[missing]
    path = tmp_path / "assessment.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    status = read_status(path, "calibration_status", "#182", expected_input_sha256=expected)
    assert status.source["binding"] == "matched"
    assert status.source["guild_eligibility_applicability"] == "not_established"
    assert status.for_procedure("guild_mcnemar").startswith("not_applicable #182")
    assert status.for_procedure("fraction_sign_test").startswith("pass #182")
    # The historical failure remains inspectable; it is not relabeled a pass.
    assert ("procedure", "guild_mcnemar", "overall", "fail") in status.detail


def test_cli_binds_imported_assessments_to_its_actual_inputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The sensitivity status is not supplied; point its default at an absent tmp file so a
    # local data/derived status cannot join the bound sources (#2434).
    monkeypatch.setattr(
        "mtp.integrated_evidence.DEFAULT_SENSITIVITY_STATUS", tmp_path / "sensitivity_status.json"
    )
    profiles, experiments = _corpus(tmp_path)
    dump = tmp_path / "dump.csv"
    dump.write_text("unversioned test dump\n", encoding="utf-8")
    expected = {
        "profile_sha256": file_sha256(profiles),
        "experiments_sha256": file_sha256(experiments),
        "full_dump_sha256": file_sha256(dump),
    }
    calibration = tmp_path / "calibration.json"
    calibration.write_text(
        json.dumps(_bound_status_payload("calibration_status", expected)), encoding="utf-8"
    )
    orientation = tmp_path / "orientation.json"
    orientation.write_text(
        json.dumps(
            _bound_status_payload("orientation_status", {**expected, "profile_sha256": "0" * 64})
        ),
        encoding="utf-8",
    )
    output = tmp_path / "integrated"
    assert (
        main(
            [
                "--profile-input",
                str(profiles),
                "--experiments-input",
                str(experiments),
                "--full-dump-input",
                str(dump),
                "--calibration-status",
                str(calibration),
                "--orientation-provenance",
                str(orientation),
                "--output-dir",
                str(output),
            ]
        )
        == 0
    )
    provenance = json.loads((output / "integrated_evidence_provenance.json").read_text())
    statuses = provenance["assessment_status"]
    assert statuses["calibration_status"]["source"]["binding"] == "matched"
    assert statuses["orientation_status"]["source"]["binding"] == "mismatch_or_missing_identity"
    with (output / "integrated_evidence_method_results.tsv").open() as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    assert all(row["orientation_status"].startswith("unreadable #188") for row in records)
    fraction = next(
        row for row in records if row["method"] == "directional_consistency_fraction_sign_test"
    )
    assert fraction["calibration_status"].startswith("pass #182")


@pytest.mark.parametrize("shape", ["nested", "top_level"])
@pytest.mark.parametrize("missing", ["profile_sha256", "experiments_sha256"])
@pytest.mark.parametrize("change", ["absent", "renamed"])
def test_status_missing_input_keys_816(
    tmp_path: Path, shape: str, missing: str, change: str
) -> None:
    from mtp.integrated_evidence import UNBOUND_STATUSES

    expected = {"profile_sha256": "1" * 64, "experiments_sha256": "2" * 64}
    claimed = dict(expected)
    value = claimed.pop(missing)
    if change == "renamed":
        claimed[f"old_{missing}"] = value
    content = {"inputs": claimed} if shape == "nested" else claimed
    path = tmp_path / "status.json"
    path.write_text(json.dumps({**content, "sensitivity_status": "pass"}))
    status = read_status(path, "sensitivity_status", "#183", expected_input_sha256=expected)
    assert status.source["binding"] == "incomplete_inputs"
    assert status.source["missing_input_keys"] == [missing]
    assert status.source["binding"] in UNBOUND_STATUSES
    assert status.default.startswith("unreadable")
    assert status.verdicts == {}


@pytest.mark.parametrize("shape", ["nested", "top_level"])
@pytest.mark.parametrize("bad", ["", "wrong", None])
def test_status_rejects_invalid_hashes_816(tmp_path: Path, shape: str, bad: str | None) -> None:
    expected = {"profile_sha256": "1" * 64, "experiments_sha256": "2" * 64}
    claimed = {**expected, "profile_sha256": bad}
    path = tmp_path / "status.json"
    path.write_text(json.dumps({"inputs": claimed} if shape == "nested" else claimed))
    status = read_status(path, "sensitivity_status", "#183", expected_input_sha256=expected)
    assert status.source["binding"] == "mismatch_or_missing_identity"
    assert status.default.startswith("unreadable")


def test_real_sensitivity_producer_binding_816(tmp_path: Path) -> None:
    from argparse import Namespace

    from mtp.integrated_evidence import _read_assessment_statuses
    from mtp.log_ratio_sensitivity import write_outputs

    profiles, experiments = _corpus(tmp_path)
    expected = {
        "profile_sha256": file_sha256(profiles),
        "experiments_sha256": file_sha256(experiments),
    }
    write_outputs(
        [],
        [],
        [],
        [],
        tmp_path / "producer",
        {
            **expected,
            "taxa_sha256": "3" * 64,
            "analysis_source_sha256": "4" * 64,
        },
        population=[],
        stratum_influence=[],
        strata_below_minimum=0,
        label_counts={},
    )
    path = tmp_path / "producer/sensitivity_status.json"
    content = json.loads(path.read_text())
    assert "inputs" not in content
    assert "full_dump_sha256" not in content
    args = Namespace(
        calibration_status=None,
        sensitivity_status=path,
        coverage_status=None,
        orientation_provenance=None,
        influence_status=None,
    )
    statuses = _read_assessment_statuses(
        args,
        profile_input=profiles,
        experiments_input=experiments,
        full_dump_input=tmp_path / "absent.csv",
        supplied={name: name == "sensitivity_status" for name in vars(args)},
    )
    status = statuses["sensitivity_status"]
    assert status.source["binding"] == "matched"
    assert status.source["expected_input_sha256"] == expected
    assert status.source["input_sha256"] == {key: content[key] for key in expected}
    scope = status.source["validation_scope"]
    assert isinstance(scope, str)
    assert "taxa" in scope
    assert "not checked" in scope
    content["experiments_sha256"] = "0" * 64
    path.write_text(json.dumps(content))
    changed = read_status(path, "sensitivity_status", "#183", expected_input_sha256=expected)
    assert changed.source["binding"] == "mismatch_or_missing_identity"


@pytest.mark.parametrize("inputs", [{}, None, []])
def test_present_invalid_or_empty_inputs_never_fall_back_816(
    tmp_path: Path, inputs: object
) -> None:
    expected = {"profile_sha256": "1" * 64}
    path = tmp_path / "status.json"
    path.write_text(json.dumps({**expected, "inputs": inputs, "coverage_status": "pass"}))
    status = read_status(path, "coverage_status", "#184", expected_input_sha256=expected)
    assert status.source["binding"] == "incomplete_inputs"
    assert status.source["missing_input_keys"] == ["profile_sha256"]


@pytest.mark.parametrize("binding", ["incomplete_inputs", "inputs_not_declared"])
def test_strict_cli_rejects_unbound_status_816(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, binding: str
) -> None:
    module = sys.modules[read_status.__module__]
    profiles, experiments = _corpus(tmp_path)
    status_path = tmp_path / "status.json"
    status_path.write_text("{}")
    for name in ("native_composition_records", "ora_profile_records"):
        monkeypatch.setattr(module, name, lambda *_a, **_kw: [])
    monkeypatch.setattr(module, "attach_full_screen", lambda records, *_a, **_kw: records)
    monkeypatch.setattr(
        module,
        "_read_assessment_statuses",
        lambda *_a, **_kw: {
            "sensitivity_status": AssessmentStatus("#183", {}, "pass", source={"binding": binding})
        },
    )
    arguments = [
        "--profile-input",
        str(profiles),
        "--experiments-input",
        str(experiments),
        "--output-dir",
        str(tmp_path / "output"),
        "--require-complete-sources",
    ]
    for flag in (
        "--arm1-pooled-stats",
        "--arm2-enrichment-results",
        "--arm2-depletion-results",
        "--full-screen",
        "--full-screen-provenance",
        "--calibration-status",
        "--sensitivity-status",
        "--orientation-provenance",
        "--influence-status",
    ):
        arguments.extend([flag, str(status_path)])
    with pytest.raises(ValueError, match="unreadable or unbound statuses"):
        main(arguments)
    assert not (tmp_path / "output/integrated_evidence_provenance.json").exists()


#: The retained, non-MediaDive vocabulary every profile total in `_corpus` is built from.
RETAINED_FILTER_ID = feature_filter_id(list(MATRIX_COLUMNS.values()))


def _coverage_record(key: tuple[str, str, str], kind: str, filter_id: str) -> ProfileCoverage:
    """One sidecar row across lookup and annotation completeness states."""
    matched, unmatched, annotated = {
        "complete": (3, 0, 3),
        "many_annotated": (5, 0, 5),
        "partial_annotated": (3, 0, 2),
        "unmatched": (2, 1, 2),
        "unannotated": (3, 0, 0),
        "no_lookup": (0, 2, 0),
        "no_reported": (0, 0, 0),
    }[kind]
    return ProfileCoverage(
        *key,
        reported_distinct_taxa=matched + unmatched,
        lookup_matched_taxa=matched,
        lookup_unmatched_taxa=unmatched,
        matched_taxa_with_annotations=annotated,
        matched_taxa_without_annotations=matched - annotated,
        coverage_status=annotation_coverage_status(
            reported=matched + unmatched,
            matched=matched,
            unmatched=unmatched,
            with_annotations=annotated,
            without_annotations=matched - annotated,
        ),
        unmatched_taxon_ids=tuple(f"NCBITaxon:9{i}" for i in range(unmatched)),
        matched_without_annotation_taxon_ids=tuple(
            f"NCBITaxon:{i}" for i in range(matched - annotated)
        ),
        trait_filter_id=filter_id,
    )


def _corpus_coverage(
    tmp_path: Path,
    profile_path: Path,
    *,
    filter_id: str = RETAINED_FILTER_ID,
    drop: tuple[str, str, str] | None = None,
    overrides: dict[tuple[str, str, str], str] | None = None,
) -> Path:
    """A sidecar for every matrix row: the zero-total study unannotated, bsdb:1 short."""
    with profile_path.open(encoding="utf-8") as handle:
        keys = [
            (row["study_id"], row["experiment_id"], row["inc_dec"])
            for row in csv.DictReader(handle, delimiter="\t")
        ]
    zero_total_study = f"bsdb:{sum(block[0] for block in CORPUS_BLOCKS[:4]) + 1}"
    coverage = {}
    for key in keys:
        if key == drop:
            continue
        if overrides and key in overrides:
            kind = overrides[key]
        else:
            kind = (
                "unannotated"
                if key[0] == zero_total_study
                else "unmatched"
                if key == ("bsdb:1", "bsdb:1-1", "inc")
                else "complete"
            )
        coverage[key] = _coverage_record(key, kind, filter_id)
    path = tmp_path / "core_consumption.coverage.tsv"
    write_profile_coverage(path, coverage)
    return path


def _corpus_binding(profile_path: Path, experiments_path: Path) -> CoverageBinding:
    profiles, _ = load_profiles(profile_path, experiments_path, {**TABLE1_TRAITS, **OXYGEN_GUILDS})
    return coverage_binding(profile_path, profiles, drop_zero_total_pairs(profiles).profiles)


def _complete_strict_cli_inputs(
    directory: Path,
    profile_path: Path,
    experiments_path: Path,
) -> list[str]:
    """Build valid native and assessment inputs for a real ``--require-complete-sources`` run."""
    directory.mkdir(parents=True, exist_ok=True)
    dump_path = directory / "full_dump.csv"
    dump_path.write_text("# BugSigDB 2026-04-24_00:41_UTC, License: CC-BY\n", encoding="utf-8")
    profile_sha = file_sha256(profile_path)
    experiments_sha = file_sha256(experiments_path)
    dump_sha = file_sha256(dump_path)
    expected = {
        "profile_sha256": profile_sha,
        "experiments_sha256": experiments_sha,
        "full_dump_sha256": dump_sha,
    }

    guilds = {**TABLE1_TRAITS, **OXYGEN_GUILDS}
    paired_profiles, _ = load_profiles(profile_path, experiments_path, guilds)
    exclusion = drop_zero_total_pairs(paired_profiles)
    kept_profiles = exclusion.profiles
    shifts = compute_direction_shifts(kept_profiles, exclude_zero_totals=True).shifts
    columns = resolve_trait_columns(profile_path, guilds)
    table1_raw = [columns[slug][0][1] for slug in TABLE1_TRAITS]
    extra_col = "METPO:1000603"

    n_pairs = len({(p.study_id, p.experiment_id) for p in paired_profiles})
    n_studies = len({p.study_id for p in paired_profiles})
    n_nonzero = n_pairs - exclusion.zero_total_experiments
    arm1_path = directory / "arm1_pooled.tsv"
    arm1_rows = [
        {
            "trait": col,
            "stratum_kind": "pooled",
            "stratum": "pooled",
            "profile_sha256": profile_sha,
            "experiments_sha256": experiments_sha,
            "correction_family_size": str(len(table1_raw) + 1),
            "correction_method": "BH",
            "test_method": "two_sided_one_sample_t_test",
            "pair_count": str(n_pairs),
            "study_count": str(n_studies),
            "profile_count": str(len(paired_profiles)),
            "n_nonzero_experiments": str(n_nonzero),
            "n_zero_total_experiments": str(exclusion.zero_total_experiments),
            "n_zero_total_excluded": "0",
            "zero_total_policy": "historical zero-total pairs retained",
            "study_mean_increased_minus_decreased": "0.2",
            "study_median_increased_minus_decreased": "0.15",
            "study_ci95_lower": "0.1",
            "study_ci95_upper": "0.3",
            "study_p_value": "0.02",
            "study_q_value": "0.02",
            "p_value": "0.00001",
            "q_value": "0.00001",
            "mean_increased_minus_decreased": "-0.7",
        }
        for col in [*table1_raw, extra_col]
    ]
    with arm1_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(arm1_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(arm1_rows)

    n_ora = len(paired_profiles)
    total_ora_tests = n_ora * len(table1_raw)
    enrichment_path = directory / "enrichment.tsv"
    depletion_path = directory / "depletion.tsv"
    for target, tail, hit_flag, fold_val in (
        (enrichment_path, "upper", True, "2"),
        (depletion_path, "lower", False, "1"),
    ):
        meta = {
            "Tail": tail,
            "Testable-Set": "K>0 & N>0",
            "FDR": "True",
            "FDR-Scope": "global",
            "P-Threshold": "0.001",
            "Min-Fold" if tail == "upper" else "Max-Fold": "1.5" if tail == "upper" else "0.5",
            "Total-Profiles-Input": str(n_ora),
            "Testable-Profiles": str(n_ora),
            "Background-Taxa-Universe-M": "100",
            "Background-Mode": "TaxaMatrix (fixture.tsv)",
            "Background-Universe-Definition": "fixture taxa",
            "Total-Tests-Performed": str(total_ora_tests),
        }
        ora_rows = [
            {
                "study_id": p.study_id,
                "experiment_id": p.experiment_id,
                "inc_dec": p.inc_dec,
                "trait": col,
                "fdr_q": "0.0001" if hit_flag and p.inc_dec == "inc" else "0.5",
                "fold": fold_val if hit_flag and p.inc_dec == "inc" else "1",
                "is_significant": str(hit_flag and p.inc_dec == "inc"),
                "correction_family": "global",
                "eligibility_status": "testable",
                "background_m": "100",
                "background_k": "10",
                "testable_profiles": str(n_ora),
            }
            for col in table1_raw
            for p in paired_profiles
        ]
        with target.open("w", encoding="utf-8", newline="") as handle:
            for m_key, m_val in meta.items():
                handle.write(f"# {m_key}: {m_val}\n")
            writer = csv.DictWriter(handle, fieldnames=list(ora_rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(ora_rows)

    screen_path = directory / "screen.tsv"
    screen_prov_path = directory / "screen_provenance.json"
    family_size = len(shifts) + 1
    screen_rows = [
        {
            "trait": columns[shift.trait][0][1],
            "studies_scored": str(shift.studies_scored),
            "studies_tied": str(shift.studies_tied),
            "family_size_nominal": str(family_size),
            "family_id": "trait-direction-screen-v1",
            "test_status": TESTED if shift.p_value is not None else "all_tied",
            "binomial_p": "" if shift.p_value is None else f"{shift.p_value:.12g}",
            "share_up": "0" if shift.share_up is None else f"{shift.share_up:.12g}",
            "bh_q_nominal": "0.2",
            "by_q_nominal": "0.5",
        }
        for shift in shifts
    ]
    screen_rows.append(
        {
            "trait": extra_col,
            "studies_scored": str(shifts[0].studies_scored),
            "studies_tied": str(shifts[0].studies_tied),
            "family_size_nominal": str(family_size),
            "family_id": "trait-direction-screen-v1",
            "test_status": TESTED,
            "binomial_p": "0.25",
            "share_up": "0.6",
            "bh_q_nominal": "0.3",
            "by_q_nominal": "0.6",
        }
    )
    with screen_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(screen_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(screen_rows)
    screen_prov_path.write_text(
        json.dumps(
            {
                "profile_sha256": profile_sha,
                "experiments_sha256": experiments_sha,
                "family_size_nominal": family_size,
            }
        ),
        encoding="utf-8",
    )

    calibration_path = directory / "calibration.json"
    calibration_path.write_text(
        json.dumps(_bound_status_payload("calibration_status", expected)), encoding="utf-8"
    )
    review_path = directory / "review.tsv"
    review_path.write_text("reviewed\n", encoding="utf-8")
    orientation_payload = _bound_status_payload("orientation_status", expected)
    orientation_payload["review"] = {
        "path": str(review_path),
        "sha256": file_sha256(review_path),
        "reviewed_experiments": 60,
        "agreed": 58,
        "disagreed": 2,
    }
    orientation_path = directory / "orientation.json"
    orientation_path.write_text(json.dumps(orientation_payload), encoding="utf-8")
    sensitivity_path = directory / "sensitivity.json"
    sensitivity_path.write_text(
        json.dumps(
            {
                "profile_sha256": profile_sha,
                "experiments_sha256": experiments_sha,
                "family_status": {
                    "S1:six_fractions": {
                        "scenario": "S1_fraction_baseline",
                        "family_size": 6,
                        "correction": "Benjamini-Hochberg",
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    influence_path = directory / "influence.json"
    influence_path.write_text(
        json.dumps(
            {
                "schema_version": "taxon-influence-assessment-v1",
                "input_sha256": {
                    "study_trait_profiles_wide.tsv": profile_sha,
                    "experiments.tsv": experiments_sha,
                },
                "procedure_verdicts": {
                    "fraction_sign_test": {
                        "verdict": "assessed_fixture",
                        "basis": "fixture",
                        "applies_to": "all_rows_of_procedure",
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    return [
        "--profile-input",
        str(profile_path),
        "--experiments-input",
        str(experiments_path),
        "--full-dump-input",
        str(dump_path),
        "--arm1-pooled-stats",
        str(arm1_path),
        "--arm2-enrichment-results",
        str(enrichment_path),
        "--arm2-depletion-results",
        str(depletion_path),
        "--full-screen",
        str(screen_path),
        "--full-screen-provenance",
        str(screen_prov_path),
        "--calibration-status",
        str(calibration_path),
        "--sensitivity-status",
        str(sensitivity_path),
        "--orientation-provenance",
        str(orientation_path),
        "--influence-status",
        str(influence_path),
    ]


def test_coverage_sidecar_reaches_every_row_and_keeps_zero_exclusion_apart(
    tmp_path: Path,
) -> None:
    """#184/#2747: each row names its own coverage denominator alongside paired source counts.

    Source missingness (a reported taxon with no matrix row, a matched taxon with no
    retained annotation) is described per method population rather than mislabeling
    pre-exclusion paired source profiles as every row's analysed population.
    """
    profile_path, experiments_path = _corpus(tmp_path)
    sidecar = _corpus_coverage(tmp_path, profile_path)
    output = tmp_path / "out"
    assert (
        main(
            [
                "--profile-input",
                str(profile_path),
                "--experiments-input",
                str(experiments_path),
                "--full-dump-input",
                str(tmp_path / "no_such_full_dump.csv"),
                "--calibration-status",
                str(tmp_path / "no_such_calibration_status.json"),
                "--sensitivity-status",
                str(tmp_path / "no_such_sensitivity_status.json"),
                "--orientation-provenance",
                str(tmp_path / "no_such_orientation_provenance.json"),
                "--coverage-status",
                str(sidecar),
                "--output-dir",
                str(output),
            ]
        )
        == 0
    )
    with (output / "integrated_evidence.tsv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    source_clause = "3 of 32 paired source profiles incomplete before zero-total exclusion"
    by_method: dict[str, set[str]] = {}
    for row in rows:
        by_method.setdefault(row["method"], set()).add(row["coverage_status"])
        assert "32 analysed profiles" not in row["coverage_status"]
    shared_expected = (
        f"source coverage described, 1 of 30 zero-total-excluded paired profiles "
        f"incomplete ({source_clause}), no verdict #184"
    )
    assert by_method["directional_consistency_fraction_sign_test"] == {shared_expected}
    assert by_method["oxygen_guild_mcnemar"] == {shared_expected}
    assert by_method["oxygen_guild_cell_support"] == {
        f"source coverage described, 1 of 30 zero-total-excluded figure-grid profiles "
        f"incomplete ({source_clause}), no verdict #184"
    }
    unsupplied_expected = (
        f"source coverage described, method source not supplied ({source_clause}), no verdict #184"
    )
    assert by_method["composition_arm_native_transformed_contrast"] == {unsupplied_expected}
    assert by_method["enrichment_arm_profile_hypergeometric"] == {unsupplied_expected}
    assert by_method["aggregated_profile_support"] == {unsupplied_expected}
    assert by_method["directional_consistency_log_ratio_sign_test"] == {
        f"source coverage described, 1 of 24 pair-eligible profiles incomplete "
        f"(1 of 30 zero-total-excluded candidate profiles; {source_clause}), no verdict #184",
        f"source coverage described, 1 of 30 pair-eligible profiles incomplete "
        f"(1 of 30 zero-total-excluded candidate profiles; {source_clause}), no verdict #184",
    }

    with (output / "integrated_evidence_assessments.tsv").open(encoding="utf-8") as handle:
        detail = {
            (row["scope_kind"], row["scope"], row["state_variable"]): row["state_value"]
            for row in csv.DictReader(handle, delimiter="\t")
            if row["assessment"] == "coverage_status"
        }
    paired_source = "paired_source_profiles"
    assert detail[(paired_source, "complete_annotation_coverage", "profiles")] == "29"
    assert detail[(paired_source, "partial_lookup_coverage", "profiles")] == "1"
    assert detail[(paired_source, "matched_without_annotations", "profiles")] == "2"
    assert detail[(paired_source, "taxa", "lookup_unmatched_taxa")] == "1"
    shared = "shared_basis_profiles"
    assert detail[(shared, "complete_annotation_coverage", "profiles")] == "29"
    assert detail[(shared, "partial_lookup_coverage", "profiles")] == "1"
    assert detail[(shared, "matched_without_annotations", "profiles")] == "0"
    excluded = "zero_total_excluded_profiles"
    assert detail[(excluded, "matched_without_annotations", "profiles")] == "2"
    assert detail[(excluded, "complete_annotation_coverage", "profiles")] == "0"
    assert (
        detail[
            (
                "log_ratio_pair",
                "facultatively_aerobic/cellulose_catabolic_process",
                "eligible_profiles",
            )
        ]
        == "24"
    )
    assert detail[("log_ratio_pair", "coccus_shaped/sphere_shaped", "eligible_profiles")] == "30"
    # The mouse study's two profiles and the unpaired side are in the sidecar only.
    assert detail[("note", "sidecar_profiles_outside_paired_source", "profiles")] == "3"

    provenance = json.loads(
        (output / "integrated_evidence_provenance.json").read_text(encoding="utf-8")
    )
    source = provenance["assessment_status"]["coverage_status"]["source"]
    assert source["binding"] == "profile_keys_and_vocabulary_only"
    assert source["feature_filter_id"] == [RETAINED_FILTER_ID]
    assert source["input_origin"] == "supplied"
    # The analytical exclusion is still reported by its own rule, unchanged.
    assert provenance["pair_exclusion"]["zero_total_experiments"] == 1


def test_coverage_sidecar_for_another_vocabulary_or_cohort_is_unbound(tmp_path: Path) -> None:
    """A sidecar counted over MediaDive too, or missing a profile, is not this table's."""
    profile_path, experiments_path = _corpus(tmp_path)
    binding = _corpus_binding(profile_path, experiments_path)
    assert binding.feature_filter_id == RETAINED_FILTER_ID

    with_media = feature_filter_id([*MATRIX_COLUMNS.values(), "mediadive.medium:372"])
    other = read_status(
        _corpus_coverage(tmp_path, profile_path, filter_id=with_media),
        "coverage_status",
        "#184",
        coverage=binding,
    )
    assert other.default == (
        "unreadable #184: coverage sidecar describes another retained feature vocabulary"
    )
    assert other.source["binding"] == "mismatch_or_missing_identity"

    short = read_status(
        _corpus_coverage(tmp_path, profile_path, drop=("bsdb:2", "bsdb:2-1", "dec")),
        "coverage_status",
        "#184",
        coverage=binding,
    )
    assert short.default == "unreadable #184: coverage sidecar lacks 1 of 32 paired source profiles"
    assert short.source["binding"] == "mismatch_or_missing_identity"


def test_malformed_coverage_sidecar_is_unreadable_without_a_machine_path(
    tmp_path: Path,
) -> None:
    """The strict sidecar reader's rejection reaches the row, naming only the file."""
    profile_path, experiments_path = _corpus(tmp_path)
    sidecar = _corpus_coverage(tmp_path, profile_path)
    lines = sidecar.read_text(encoding="utf-8").splitlines()
    lines[1] = lines[1].replace("complete_annotation_coverage", "partial_lookup_coverage", 1)
    sidecar.write_text("\n".join(lines) + "\n", encoding="utf-8")

    status = read_status(
        sidecar,
        "coverage_status",
        "#184",
        coverage=_corpus_binding(profile_path, experiments_path),
    )
    assert status.default.startswith(
        "unreadable #184: Coverage status mismatch in core_consumption.coverage.tsv:2"
    )
    assert str(tmp_path) not in status.default
    assert status.source["binding"] == "rejected_by_reader"
    assert status.source["format"] == "profile coverage sidecar (count-input-v1)"
    assert status.source["sha256"] == hashlib.sha256(sidecar.read_bytes()).hexdigest()


def test_coverage_status_hashes_the_parsed_snapshot(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    profiles, experiments = _corpus(tmp_path)
    binding = _corpus_binding(profiles, experiments)
    sidecar = tmp_path / "coverage.tsv.gz"
    sidecar.write_bytes(gzip.compress(_corpus_coverage(tmp_path, profiles).read_bytes()))
    expected = file_sha256(sidecar)
    read = Path.read_bytes

    def replace_after_read(path: Path) -> bytes:
        data = read(path)
        if path == sidecar:
            path.write_bytes(b"invalid gzip")
        return data

    monkeypatch.setattr(Path, "read_bytes", replace_after_read)
    status = read_status(sidecar, "coverage_status", "#184", coverage=binding)
    assert file_sha256(sidecar) != expected
    assert status.source["sha256"] == expected
    assert status.source["binding"] == "profile_keys_and_vocabulary_only"


def test_empty_coverage_sidecar_is_rejected_for_having_no_rows(tmp_path: Path) -> None:
    profile_path, experiments_path = _corpus(tmp_path)
    sidecar = _corpus_coverage(tmp_path, profile_path)
    header = sidecar.read_text(encoding="utf-8").splitlines()[0]
    sidecar.write_text(header + "\n", encoding="utf-8")
    status = read_status(
        sidecar,
        "coverage_status",
        "#184",
        coverage=_corpus_binding(profile_path, experiments_path),
    )
    assert status.default == "unreadable #184: coverage sidecar has no profile rows"


def test_coverage_sidecar_suffix_is_case_insensitive(tmp_path: Path) -> None:
    profile_path, experiments_path = _corpus(tmp_path)
    upper = tmp_path / "COVERAGE.TSV.GZ"
    upper.write_bytes(gzip.compress(_corpus_coverage(tmp_path, profile_path).read_bytes()))
    status = read_status(
        upper,
        "coverage_status",
        "#184",
        coverage=_corpus_binding(profile_path, experiments_path),
    )
    assert status.source["binding"] == "profile_keys_and_vocabulary_only"


@pytest.mark.parametrize(
    ("target_key", "bad_kind", "profile_edit", "expected_fragment"),
    [
        (("bsdb:1", "bsdb:1-1", "dec"), "no_reported", None, "0 annotated (0 reported"),
        (("bsdb:1", "bsdb:1-1", "dec"), "no_lookup", None, "0 annotated (2 reported"),
        (("bsdb:1", "bsdb:1-1", "dec"), "unannotated", None, "0 annotated (3 reported"),
        (("bsdb:16", "bsdb:16-1", "inc"), "complete", None, "zero retained annotation total"),
        (
            ("bsdb:16", "bsdb:16-1", "dec"),
            "partial_annotated",
            None,
            "zero retained annotation total",
        ),
        (
            ("bsdb:1", "bsdb:1-1", "dec"),
            "many_annotated",
            "two_retained_total",
            "retained annotation total 2 is less than 5 distinct annotated",
        ),
        (("bsdb:1", "bsdb:1-1", "dec"), "annotated_gt_reported_tsv", None, "must equal"),
    ],
)
def test_coverage_sidecar_rejects_contradictory_profile_counts_2746(
    tmp_path: Path,
    target_key: tuple[str, str, str],
    bad_kind: str,
    profile_edit: str | None,
    expected_fragment: str,
) -> None:
    """#2746: contradictory profile totals vs sidecar taxon counts fail in permissive & strict."""
    profile_path, experiments_path = _corpus(tmp_path)
    if profile_edit == "two_retained_total":
        with profile_path.open(encoding="utf-8", newline="") as handle:
            raw_rows = list(csv.reader(handle, delimiter="\t"))
        header, body = raw_rows[0], raw_rows[1:]
        for row in body:
            if tuple(row[:3]) == target_key:
                for col_idx in range(3, len(header) - 1):
                    row[col_idx] = "2" if col_idx == 3 else "0"
        with profile_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(body)

    if bad_kind == "annotated_gt_reported_tsv":
        sidecar = _corpus_coverage(tmp_path, profile_path)
        lines = sidecar.read_text(encoding="utf-8").splitlines()
        fields_row = lines[1].split("\t")
        # reported=3, matched=3, unmatched=0, with_annotations=4 (> reported!), without=0
        fields_row[3:8] = ["3", "3", "0", "4", "0"]
        lines[1] = "\t".join(fields_row)
        sidecar.write_text("\n".join(lines) + "\n", encoding="utf-8")
    else:
        sidecar = _corpus_coverage(tmp_path, profile_path, overrides={target_key: bad_kind})

    status = read_status(
        sidecar,
        "coverage_status",
        "#184",
        coverage=_corpus_binding(profile_path, experiments_path),
    )
    assert status.default.startswith("unreadable #184:")
    assert expected_fragment in status.default
    assert str(tmp_path) not in status.default
    if bad_kind != "annotated_gt_reported_tsv":
        assert status.source["binding"] == "mismatch_or_missing_identity"

    strict_inputs = _complete_strict_cli_inputs(tmp_path / "inputs", profile_path, experiments_path)
    permissive_out = tmp_path / "permissive_out"
    assert (
        main(
            [*strict_inputs, "--coverage-status", str(sidecar), "--output-dir", str(permissive_out)]
        )
        == 0
    )
    with (permissive_out / "integrated_evidence_method_results.tsv").open(
        encoding="utf-8"
    ) as handle:
        permissive_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert all(row["coverage_status"].startswith("unreadable #184:") for row in permissive_rows)
    assert all(expected_fragment in row["coverage_status"] for row in permissive_rows)
    verify_integrated_provenance(permissive_out / "integrated_evidence_provenance.json")

    strict_out = tmp_path / "strict_out"
    with pytest.raises(ValueError, match=r"unreadable or unbound statuses.*coverage_status"):
        main(
            [
                *strict_inputs,
                "--coverage-status",
                str(sidecar),
                "--output-dir",
                str(strict_out),
                "--require-complete-sources",
            ]
        )
    assert not strict_out.exists()


def test_coverage_denominators_distinguish_every_method_and_zero_total_exclusion_2747(
    tmp_path: Path,
) -> None:
    """#2747: asymmetric zero-total exclusions separate source, shared-basis, ORA and ratio counts.

    Six paired human studies (12 profiles) are constructed so no two population levels
    coincide:
    - Paired source cohort: 5 of 12 incomplete (s1 inc, s2 dec, s4 inc, s5 inc, s6 inc).
    - Asymmetric zero-total pairs s5 and s6 each have one zero-total incomplete side and one
      positive complete side, removing 2 incomplete and 2 complete profiles (50% vs 37.5%).
    - Shared comparison basis (s1..s4): 3 of 8 incomplete.
    - Log-ratio pairs with facultatively_aerobic (s1..s3, since s4 has no oxygen signal):
      2 of 6 pair-eligible profiles incomplete; other pairs: 3 of 8 incomplete.
    - ORA N > 0 testable subset (drops s6 inc with 0 lookup matches, keeps s6 dec):
      4 of 11 ORA-testable paired profiles incomplete.
    """
    profile_rows: list[list[str]] = []
    experiment_rows: list[list[str]] = []
    study_specs = [
        ("s1", "Colitis", "Feces", "signal", "signal"),
        ("s2", "Colitis", "Feces", "signal", "signal"),
        ("s3", "Colitis", "Feces", "signal", "signal"),
        ("s4", "Crohn", "Feces", "no_oxygen", "no_oxygen"),
        ("s5", "IBS", "Saliva", "zero_total", "signal"),
        ("s6", "IBS", "Saliva", "zero_total", "signal"),
    ]
    for study_id, condition, site, inc_kind, dec_kind in study_specs:
        exp_id = f"{study_id}-1"
        experiment_rows.append([study_id, exp_id, condition, site, "Homo sapiens"])
        for direction, kind in (("inc", inc_kind), ("dec", dec_kind)):
            counts = _counts(direction, kind)
            profile_rows.append(
                [
                    study_id,
                    exp_id,
                    direction,
                    *(str(counts[column]) for column in MATRIX_COLUMNS.values()),
                    "77",
                ]
            )
    profile_path = write_matrix(tmp_path, profile_rows)
    experiments_path = tmp_path / "experiments.tsv"
    with experiments_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["study_id", "experiment_id", "condition", "body_site", "host_species"])
        writer.writerows(experiment_rows)

    coverage_kinds = {
        ("s1", "s1-1", "inc"): "unmatched",
        ("s1", "s1-1", "dec"): "complete",
        ("s2", "s2-1", "inc"): "complete",
        ("s2", "s2-1", "dec"): "partial_annotated",
        ("s3", "s3-1", "inc"): "complete",
        ("s3", "s3-1", "dec"): "complete",
        ("s4", "s4-1", "inc"): "partial_annotated",
        ("s4", "s4-1", "dec"): "complete",
        ("s5", "s5-1", "inc"): "unannotated",
        ("s5", "s5-1", "dec"): "complete",
        ("s6", "s6-1", "inc"): "unannotated",
        ("s6", "s6-1", "dec"): "complete",
    }
    sidecar = tmp_path / "asymmetric.coverage.tsv"
    write_profile_coverage(
        sidecar,
        {
            key: _coverage_record(key, kind, RETAINED_FILTER_ID)
            for key, kind in coverage_kinds.items()
        },
    )

    strict_inputs = _complete_strict_cli_inputs(tmp_path / "inputs", profile_path, experiments_path)
    out_dir = tmp_path / "full_out"
    assert (
        main(
            [
                *strict_inputs,
                "--coverage-status",
                str(sidecar),
                "--output-dir",
                str(out_dir),
                "--require-complete-sources",
            ]
        )
        == 0
    )
    with (out_dir / "integrated_evidence.tsv").open(encoding="utf-8") as handle:
        exported = list(csv.DictReader(handle, delimiter="\t"))

    src_clause = "5 of 12 paired source profiles incomplete before zero-total exclusion"
    for row in exported:
        method = row["method"]
        cov = row["coverage_status"]
        assert "12 analysed profiles" not in cov
        if method in {"directional_consistency_fraction_sign_test", "oxygen_guild_mcnemar"}:
            assert row["profiles"] == "8"
            assert cov == (
                f"source coverage described, 3 of 8 zero-total-excluded paired profiles "
                f"incomplete ({src_clause}), no verdict #184"
            )
        elif method == "oxygen_guild_cell_support":
            assert cov == (
                f"source coverage described, 3 of 8 zero-total-excluded figure-grid profiles "
                f"incomplete ({src_clause}), no verdict #184"
            )
        elif method == "composition_arm_native_transformed_contrast":
            assert row["profiles"] == "12"
            assert cov == (
                "source coverage described, 5 of 12 paired profiles incomplete "
                "(zero-total pairs retained), no verdict #184"
            )
        elif method in {"enrichment_arm_profile_hypergeometric", "aggregated_profile_support"}:
            assert row["n_tests"] == "12"
            assert cov == (
                f"source coverage described, 5 of 12 ORA-testable paired profiles "
                f"incomplete ({src_clause}), no verdict #184"
            )
        elif method == "directional_consistency_log_ratio_sign_test":
            eligible_profiles = 2 * int(row["experiments_eligible"])
            if "facultatively_aerobic" in {row["trait"], row["reference"]}:
                assert eligible_profiles == 6
                assert cov == (
                    "source coverage described, 2 of 6 pair-eligible profiles incomplete "
                    f"(3 of 8 zero-total-excluded candidate profiles; {src_clause}), "
                    "no verdict #184"
                )
            else:
                assert eligible_profiles == 8
                assert cov == (
                    "source coverage described, 3 of 8 pair-eligible profiles incomplete "
                    f"(3 of 8 zero-total-excluded candidate profiles; {src_clause}), "
                    "no verdict #184"
                )

    # Also verify N > 0 ORA subset (11 profiles, excluding s6 inc when it has 0 lookup matches).
    no_lookup_kinds = {**coverage_kinds, ("s6", "s6-1", "inc"): "no_lookup"}
    no_lookup_sidecar = tmp_path / "asymmetric_no_lookup.coverage.tsv"
    write_profile_coverage(
        no_lookup_sidecar,
        {
            key: _coverage_record(key, kind, RETAINED_FILTER_ID)
            for key, kind in no_lookup_kinds.items()
        },
    )
    guilds = {**TABLE1_TRAITS, **OXYGEN_GUILDS}
    paired, _ = load_profiles(profile_path, experiments_path, guilds)
    compared = drop_zero_total_pairs(paired).profiles
    ora_n_pos = {key for key in no_lookup_kinds if key != ("s6", "s6-1", "inc")}
    ora_binding = coverage_binding(profile_path, paired, compared, ora_profiles=ora_n_pos)
    ora_status = read_status(no_lookup_sidecar, "coverage_status", "#184", coverage=ora_binding)
    ora_placeholder = replace(
        placeholder_records("enrichment_arm_profile_hypergeometric", "profile", "", ("aerobe",))[0],
        test_status="tested_profiles_summarized",
        n_tests=11,
    )
    (applied_ora,) = apply_statuses([ora_placeholder], {**STATUSES, "coverage_status": ora_status})
    assert applied_ora.coverage_status == (
        f"source coverage described, 4 of 11 ORA-testable paired profiles incomplete "
        f"({src_clause}), no verdict #184"
    )

    # Contradicting ORA N > 0 by including the 0-matched profile s6 inc in ora_profiles is rejected.
    bad_ora_binding = coverage_binding(
        profile_path, paired, compared, ora_profiles=set(no_lookup_kinds)
    )
    bad_ora_status = read_status(
        no_lookup_sidecar, "coverage_status", "#184", coverage=bad_ora_binding
    )
    assert bad_ora_status.default.startswith("unreadable #184:")
    assert "ORA-tested profile (N > 0) contradicts 0 lookup-matched taxa" in bad_ora_status.default
    assert bad_ora_status.source["binding"] == "mismatch_or_missing_identity"


@pytest.mark.parametrize("corruption", ["strip_6_trailer_bytes", "zlib_corrupt", "bad_header"])
def test_truncated_or_corrupt_compressed_coverage_sidecar_2748(
    tmp_path: Path, corruption: str
) -> None:
    """#2748: a truncated or corrupt .tsv.gz coverage sidecar never crashes permissive runs."""
    profile_path, experiments_path = _corpus(tmp_path)
    plain_sidecar = _corpus_coverage(tmp_path, profile_path)
    gz_sidecar = tmp_path / "core_consumption.coverage.tsv.gz"
    compressed = gzip.compress(plain_sidecar.read_bytes())

    # Sanity check: the intact compressed sidecar binds cleanly in strict mode.
    gz_sidecar.write_bytes(compressed)
    strict_inputs = _complete_strict_cli_inputs(tmp_path / "inputs", profile_path, experiments_path)
    intact_out = tmp_path / "intact_out"
    assert (
        main(
            [
                *strict_inputs,
                "--coverage-status",
                str(gz_sidecar),
                "--output-dir",
                str(intact_out),
                "--require-complete-sources",
            ]
        )
        == 0
    )

    if corruption == "strip_6_trailer_bytes":
        damaged = compressed[:-6]
        with pytest.raises(EOFError):
            gzip.decompress(damaged)
    elif corruption == "zlib_corrupt":
        midpoint = max(12, len(compressed) // 2)
        damaged = (
            compressed[:midpoint]
            + bytes([compressed[midpoint] ^ 0xFF])
            + compressed[midpoint + 1 :]
        )
        with pytest.raises((zlib.error, gzip.BadGzipFile, EOFError)):
            gzip.decompress(damaged)
    else:
        damaged = b"not-a-gzip-stream\n"
    gz_sidecar.write_bytes(damaged)

    status = read_status(
        gz_sidecar,
        "coverage_status",
        "#184",
        coverage=_corpus_binding(profile_path, experiments_path),
    )
    assert status.default.startswith("unreadable #184:")
    assert str(tmp_path) not in status.default

    permissive_out = tmp_path / "permissive_out"
    assert (
        main(
            [
                *strict_inputs,
                "--coverage-status",
                str(gz_sidecar),
                "--output-dir",
                str(permissive_out),
            ]
        )
        == 0
    )
    with (permissive_out / "integrated_evidence_method_results.tsv").open(
        encoding="utf-8"
    ) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert all(row["coverage_status"].startswith("unreadable #184:") for row in rows)
    assert all(str(tmp_path) not in row["coverage_status"] for row in rows)
    verify_integrated_provenance(permissive_out / "integrated_evidence_provenance.json")

    strict_out = tmp_path / "strict_out"
    with pytest.raises(ValueError, match=r"unreadable or unbound statuses.*coverage_status"):
        main(
            [
                *strict_inputs,
                "--coverage-status",
                str(gz_sidecar),
                "--output-dir",
                str(strict_out),
                "--require-complete-sources",
            ]
        )
    assert not strict_out.exists()


def test_methods_integrated_evidence_documents_strict_gate_and_coverage_rules_2749() -> None:
    """#2749/#2611: Methods prose matches the strict identity gate and #184 sidecar rules."""
    text = (REPO_ROOT / "methods/integrated_evidence.md").read_text(encoding="utf-8")
    assert "accepted, pending #816" not in text
    assert "outputs once those exist" not in text
    for required in (
        "UNBOUND_STATUSES",
        "inputs_not_declared",
        "incomplete_inputs",
        "mismatch_or_missing_identity",
        "missing_producer_identity",
        "matched_taxa_with_annotations == 0",
        "paired_source_profiles",
        "shared_basis_profiles",
        "pair-eligible profiles",
        "truncated or corrupt `.tsv.gz`",
    ):
        assert required in text, f"Missing {required!r} in methods/integrated_evidence.md"
