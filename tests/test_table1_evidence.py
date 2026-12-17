"""Evidence marks on the Table 1 heatmaps (#172) and the review issues on #173.

#176: a site test counts each study once and ignores the display cuts.
#177: profile support is descriptive and carries no cell-level p or q.
#215: every departure from the composition arm is one constant, rendered on the
figure and in the methods text.
#216: a legend counts only the marks its figure draws.
#217: site glyphs are drawn once per trait, and every colour bar survives a cut.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import runpy
import sys
from collections.abc import Collection
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pytest
from PIL import Image
from scipy.stats import false_discovery_control

from mtp import table1_trait_maps
from mtp.condition_harmonization import HIV_VS_CONTROL, MIXED_SUPPORT, read_audit
from mtp.guild_maps import (
    COLUMN_MARK_GLYPH,
    MARK_LINE_COLOR,
    OTHER_LABEL,
    EvidenceMarks,
    GuildMatrix,
    MarkStyle,
    build_body_site_panels,
    build_figure,
    build_figure_matrix,
    visible_columns,
    write_body_site_panels,
)
from mtp.paths import REPO_ROOT
from mtp.table1_evidence import (
    CELL_COMPOSITION,
    COMPOSITION_DEPARTURES,
    INSUFFICIENT_STUDIES,
    MAJORITY_SUPPORT,
    NO_MAJORITY,
    NOT_SELECTED,
    SITE_COMPOSITION,
    SITE_DRAWN,
    SITE_FEWER_THAN_TWO_TRAITS,
    SITE_NOT_DRAWN,
    SUPPORT,
    SUPPORT_COLUMNS,
    TESTED,
    TRAIT_NOT_DRAWN,
    CompositionResult,
    EnrichmentCalls,
    Table1Evidence,
    _correct,
    _read_ora_profile_eligibility,
    _sibling_artifact,
    aggregate_support,
    build_evidence,
    cell_display_status,
    composition_contrasts,
    evidence_marks,
    pair_metadata,
    read_enrichment_calls,
    report_lines,
    write_evidence_tables,
)
from mtp.table1_trait_maps import TRAIT_ORDER, trait_colorscale
from mtp.trait_guilds import TABLE1_TRAITS, Profile
from mtp.workflow.consumers import open_core_bundle, verify_consumer_record
from mtp.workflow.operations import OPERATIONS, validate_execution_product
from mtp.workflow.runtime import execute_workflow

if TYPE_CHECKING:
    from plotly.graph_objects import Figure

TABLE1_COLUMNS = {
    "facultatively_aerobic": "METPO:1000608",
    "cellulose_catabolic_process": "METPO:2000103|GO:0030245",
    "coccus_shaped": "METPO:1000668",
    "sphere_shaped": "METPO:1000683",
    "arsenate_reduction": "METPO:2000103|pathways:arsenate_reduction",
    "moderately_halophilic": "METPO:1000623",
}
EXTRA_COLUMNS = [f"METPO:90000{i:02d}" for i in range(6)]
COLUMNS = [*TABLE1_COLUMNS.values(), *EXTRA_COLUMNS]
SCALES: dict[str, object] = {trait: trait_colorscale(trait) for trait in TRAIT_ORDER}
METHODS_DOC = REPO_ROOT / "methods" / "table1_trait_condition_body_site_maps.md"

Pair = tuple[str, str, str, str]  # study, experiment, condition, body site


def _profiles(pairs: list[Pair]) -> list[Profile]:
    return [
        Profile(
            study_id=study,
            experiment_id=experiment,
            inc_dec=side,
            condition=condition,
            body_site=site,
            guild_counts={},
            total=1,
        )
        for study, experiment, condition, site in pairs
        for side in ("inc", "dec")
    ]


def _counts(pairs: list[Pair], seed: int, *, shift: dict[str, int] | None = None) -> pd.DataFrame:
    """Random counts per profile; ``shift`` adds to the increased side of a study."""
    rng = np.random.default_rng(seed)
    rows: dict[str, list[float]] = {}
    for study, experiment, _, _ in pairs:
        for side in ("inc", "dec"):
            values = rng.integers(1, 9, size=len(COLUMNS)).astype(float)
            values[rng.random(len(COLUMNS)) < 0.15] = 0.0
            if side == "inc" and shift is not None:
                values[0] += shift.get(study, 0)
            rows[f"{study}|{experiment}|{side}"] = list(values)
    return pd.DataFrame.from_dict(rows, orient="index", columns=COLUMNS)


def _site_corpus() -> list[Pair]:
    """Ten Feces studies; study s0 spans three conditions with unequal experiments."""
    pairs: list[Pair] = [
        ("s0", "s0-1", "A", "Feces"),
        ("s0", "s0-2", "A", "Feces"),
        ("s0", "s0-3", "A", "Feces"),
        ("s0", "s0-4", "B", "Feces"),
        ("s0", "s0-5", "C", "Feces"),
    ]
    for index in range(1, 10):
        pairs.append((f"s{index}", f"s{index}-1", "AB"[index % 2], "Feces"))
    return pairs


def _site_rows(results: list[CompositionResult]) -> dict[str, CompositionResult]:
    return {r.trait: r for r in results if r.evidence_type == SITE_COMPOSITION}


def test_a_study_with_several_conditions_is_one_site_observation() -> None:
    """#176: grouping by (condition, study) entered s0 three times; by study, once."""
    pairs = _site_corpus()
    # s0 shifts hard one way; opposing studies the other way.
    counts = _counts(pairs, 1, shift={"s0": 40})
    results = composition_contrasts(
        pair_metadata(_profiles(pairs)), counts, TABLE1_COLUMNS, min_site_pairs=5
    )
    site = _site_rows(results)["facultatively_aerobic"]
    assert site.status == TESTED
    assert site.studies == 10
    assert site.paired_experiments == len(pairs)
    assert site.conditions == 3

    # Relabelling s0's conditions as one changes nothing at site level: the site
    # value is one mean per study, whatever conditions the study spans.
    merged = [(s, e, "A" if s == "s0" else c, b) for s, e, c, b in pairs]
    again = composition_contrasts(
        pair_metadata(_profiles(merged)), counts, TABLE1_COLUMNS, min_site_pairs=5
    )
    for trait, result in _site_rows(results).items():
        other = _site_rows(again)[trait]
        assert (result.mean_contrast_z, result.p_value, result.q_value, result.family_size) == (
            other.mean_contrast_z,
            other.p_value,
            other.q_value,
            other.family_size,
        )


def test_conditions_keep_their_own_contrasts() -> None:
    pairs = _site_corpus()
    results = composition_contrasts(
        pair_metadata(_profiles(pairs)), _counts(pairs, 2), TABLE1_COLUMNS, min_site_pairs=5
    )
    cells = [
        r for r in results if r.evidence_type == CELL_COMPOSITION and r.trait == "coccus_shaped"
    ]
    by_condition = {r.condition: r for r in cells}
    # A: s0 plus s2, s4, s6, s8. B: s0 plus s1, s3, s5, s7, s9. C: s0 alone.
    assert by_condition["A"].studies == 5
    assert by_condition["B"].studies == 6
    assert by_condition["C"].status == "condition_below_min_studies"
    assert by_condition["C"].q_value is None
    assert {r.family for r in cells if r.q_value is not None} == {"all_condition_site_cells"}


def test_untestable_members_stay_in_the_family_at_p_one() -> None:
    """The arm fills an untestable trait's p with 1 before correcting; so does this."""
    base = CompositionResult(SITE_COMPOSITION, "Feces", None, "t", "t", TESTED, 3, 3, 1)
    results = [
        replace(base, trait="a", column="a", p_value=0.01),
        replace(base, trait="b", column="b", p_value=0.04),
        replace(base, trait="c", column="c", status="all_tied"),
    ]
    corrected = _correct(results, lambda _result: "site:Feces")
    assert [r.family_size for r in corrected] == [3, 3, 3]
    assert corrected[0].q_value == pytest.approx(0.03)
    assert corrected[2].q_value is None


def _enrichment_file(path: Path, rows: list[tuple[str, str, str, str, bool]]) -> Path:
    header = [
        "study_id",
        "experiment_id",
        "inc_dec",
        "trait",
        "p_value",
        "fdr_q",
        "fold",
        "count",
        "expected",
        "testable_profiles",
        "background_m",
        "background_k",
        "is_significant",
        "correction_family",
        "eligibility_status",
    ]
    hits = sum(flag for *_, flag in rows)
    tested_profiles = {(study, experiment, side) for study, experiment, side, _, _ in rows}
    p_values = [1e-6 if flag else 0.5 for *_, flag in rows]
    q_values = (
        [float(q) for q in false_discovery_control(p_values, method="bh")] if p_values else []
    )
    lines = [
        "# Tail: upper",
        "# FDR: True",
        "# FDR-Scope: global",
        "# P-Threshold: 0.001",
        "# Min-Fold: 1.5",
        f"# Testable-Profiles: {len(tested_profiles)}",
        f"# Total-Tests-Performed: {len(rows)}",
        f"# Significant-Hits: {hits}",
        f"# Result-Status: {'discoveries' if hits else 'zero_discoveries'}",
        "\t".join(header),
    ]
    for (study, experiment, side, column, flag), p_val, q_val in zip(
        rows, p_values, q_values, strict=True
    ):
        stats = [str(p_val), str(q_val), "2.0", "3", "1.5", str(len(tested_profiles)), "100", "20"]
        extra = [str(flag), "global", "testable"]
        lines.append("\t".join([study, experiment, side, column, *stats, *extra]))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


FAC = TABLE1_COLUMNS["facultatively_aerobic"]


def test_ora_threshold_preserves_distinct_exported_floats(tmp_path: Path) -> None:
    path = _enrichment_file(tmp_path / "boundary.tsv", [("s", "e", "inc", FAC, False)])
    original = path.read_text()
    above = str(float(np.nextafter(0.001, 1.0)))
    path.write_text(original.replace("\t0.5\t0.5\t2.0\t", f"\t{above}\t{above}\t2.0\t"))
    assert not any(read_enrichment_calls(path, TABLE1_COLUMNS).called.values())
    for fold in ("-2", "inf"):
        path.write_text(original.replace("\t2.0\t", f"\t{fold}\t"))
        with pytest.raises(ValueError, match="finite, nonnegative folds"):
            read_enrichment_calls(path, TABLE1_COLUMNS)


def test_digest_matched_sibling_and_ignored_unpaired_draw(tmp_path: Path) -> None:
    plain = tmp_path / "study_trait_profiles_ora_wide.tsv"
    plain.write_text("stale source")
    compressed = tmp_path / f"{plain.name}.gz"
    keys = {("s", "e", side) for side in ("inc", "dec")}
    content = (
        "study_id\texperiment_id\tinc_dec\ttaxa_count\ttrait\n"
        "s\te\tinc\t1\t1\ns\te\tdec\t0\t0\ns\tu\tinc\t\t0\n"
    )
    compressed.write_bytes(gzip.compress(content.encode()))
    source = _sibling_artifact(
        tmp_path, plain.name, hashlib.sha256(compressed.read_bytes()).hexdigest()
    )
    assert source == compressed
    assert _read_ora_profile_eligibility(source) == (keys, {("s", "e", "inc")}, {"trait"})
    plain.write_text(content.replace("s\te\tinc\t1\t1", "s\te\tinc\t\t1"))
    with pytest.raises(ValueError, match="invalid taxa_count"):
        _read_ora_profile_eligibility(plain)


def _calls(tmp_path: Path, rows: list[tuple[str, str, str, str, bool]]) -> EnrichmentCalls:
    return read_enrichment_calls(_enrichment_file(tmp_path / "all.tsv", rows), TABLE1_COLUMNS)


def test_one_study_never_speaks_for_a_cell(tmp_path: Path) -> None:
    pairs: list[Pair] = [("s1", "e1", "X", "Feces")]
    calls = _calls(tmp_path, [("s1", "e1", "inc", FAC, True)])
    record = aggregate_support(_profiles(pairs), calls, ["facultatively_aerobic"])[
        ("X", "Feces", "facultatively_aerobic", "inc")
    ]
    assert (record.eligible_studies, record.supporting_studies) == (1, 1)
    assert record.status == INSUFFICIENT_STUDIES


def test_support_counts_unique_studies_and_the_alternative_removes_extra_chances(
    tmp_path: Path,
) -> None:
    """#177: a study with three experiments and one call supports under the any-profile
    rule but not under the per-study majority rule."""
    pairs: list[Pair] = [
        ("s1", "e1", "X", "Feces"),
        ("s1", "e2", "X", "Feces"),
        ("s1", "e3", "X", "Feces"),
        ("s2", "e1", "X", "Feces"),
        ("s3", "e1", "X", "Feces"),
    ]
    calls = _calls(
        tmp_path,
        [
            ("s1", "e1", "inc", FAC, True),
            ("s1", "e2", "inc", FAC, False),
            ("s1", "e3", "inc", FAC, False),
            ("s2", "e1", "inc", FAC, True),
            ("s3", "e1", "inc", FAC, False),
        ],
    )
    record = aggregate_support(_profiles(pairs), calls, ["facultatively_aerobic"])[
        ("X", "Feces", "facultatively_aerobic", "inc")
    ]
    assert record.eligible_studies == 3
    assert record.supporting_studies == 2
    assert record.alternative_supporting_studies == 1
    assert record.status == MAJORITY_SUPPORT
    assert record.alternative_status == NO_MAJORITY
    assert (record.tested_profiles, record.called_profiles) == (5, 2)
    assert record.studies_with_repeated_profiles == 1
    # The dec side has no result rows at all: untested, never a miss.
    dec = aggregate_support(_profiles(pairs), calls, ["facultatively_aerobic"])[
        ("X", "Feces", "facultatively_aerobic", "dec")
    ]
    assert (dec.eligible_studies, dec.untested_profiles) == (0, 5)


def test_only_an_fdr_corrected_enrichment_run_is_accepted(tmp_path: Path) -> None:
    path = _enrichment_file(tmp_path / "all.tsv", [("s1", "e1", "inc", FAC, True)])
    path.write_text(
        path.read_text(encoding="utf-8").replace("# Tail: upper", "# Tail: lower"),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="upper-tail"):
        read_enrichment_calls(path, TABLE1_COLUMNS)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("P-Threshold", None),
        ("Min-Fold", None),
        ("P-Threshold", "nan"),
        ("P-Threshold", "1.01"),
        ("Min-Fold", "inf"),
        ("Min-Fold", "-1"),
        ("Min-Fold", "unknown"),
    ],
)
def test_invalid_ora_thresholds_cannot_reach_support_legend(
    tmp_path: Path, field: str, value: str | None
) -> None:
    path = _enrichment_file(tmp_path / "all.tsv", [("s1", "e1", "inc", FAC, True)])
    # With P-Threshold absent, the remaining fold cutoff alone rules out the true flag.
    text = path.read_text().replace("# Min-Fold: 1.5", "# Min-Fold: 3")
    lines = text.splitlines()
    original = next(line for line in lines if line.startswith(f"# {field}:"))
    lines.remove(original)
    if value is not None:
        lines.insert(0, f"# {field}: {value}")
    path.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match=field):
        evidence_marks(
            Table1Evidence(TRAIT_ORDER, [], {}, read_enrichment_calls(path, TABLE1_COLUMNS))
        )


def _matrix() -> GuildMatrix:
    columns = [
        f"{site}|{trait}_{side}"
        for site in ("Feces", OTHER_LABEL)
        for trait in TRAIT_ORDER
        for side in ("inc", "dec")
    ]
    width = len(columns)
    values: list[list[float | None]] = [
        [0.1] * width,
        [None] * 2 + [0.1] * (width - 2),
    ]
    return GuildMatrix(
        conditions=["Colorectal cancer", "Asthma"],
        body_sites=["Feces", OTHER_LABEL],
        columns=columns,
        values=values,
        study_counts=[[5] * width, [1] * 2 + [5] * (width - 2)],
        row_clusters=[1, 1],
        pooled=[],
        dropped_empty_conditions=[],
        dropped_body_sites=[],
        sampled_no_signal=[[False] * width, [False] * width],
    )


def _marks(
    cells: dict[tuple[str, str, str, str], frozenset[str]],
    columns: dict[tuple[str, str], str] | None = None,
    totals: dict[str, int] | None = None,
) -> EvidenceMarks:
    styles = {SUPPORT: MarkStyle("solid", 0.0), CELL_COMPOSITION: MarkStyle("dot", 0.18)}
    return EvidenceMarks(
        cells=cells,
        styles=styles,
        legend={kind: f"<{kind}>" for kind in styles},
        corpus_totals=totals or {kind: sum(kind in k for k in cells.values()) for kind in styles},
        columns=columns or {},
        column_legend="<glyph>",
    )


def _outlines(figure: Figure) -> list[str]:
    """The dash style of every evidence outline the figure draws."""
    return [s.line.dash for s in figure.layout.shapes if s.line.color == MARK_LINE_COLOR]


def test_legend_counts_only_the_marks_a_figure_draws() -> None:
    """#216: a mark on a masked cell is neither drawn nor counted as drawn."""
    matrix = _matrix()
    drawn = ("Colorectal cancer", "Feces", "facultatively_aerobic", "inc")
    masked = ("Asthma", "Feces", "facultatively_aerobic", "inc")
    assert cell_display_status(matrix, drawn) == "drawn"
    assert cell_display_status(matrix, masked) == "below_min_studies"
    marks = _marks({drawn: frozenset({SUPPORT}), masked: frozenset({SUPPORT})})
    figure = build_figure(matrix, None, guild_order=TRAIT_ORDER, colorscales=SCALES, evidence=marks)
    assert len(_outlines(figure)) == 1
    subtitle = str(figure.layout.title.text).replace("<br>", " ")
    assert (
        f"<{SUPPORT}> Drawn here: 1 cells. Across the corpus, among the displayed traits, "
        "2 cells meet the rule" in subtitle
    )


def test_narrow_combined_map_keeps_title_text_inside_the_png(tmp_path: Path) -> None:
    figure = build_figure(
        _matrix(), None, guild_order=TRAIT_ORDER, colorscales=SCALES, evidence=_marks({})
    )
    path = tmp_path / "combined.png"
    figure.write_image(str(path))
    with Image.open(path) as image:
        title = np.asarray(image.convert("L"))[: int(figure.layout.margin.t)]
    assert np.any(title < 170)
    assert np.all(title[:, -12:] > 220), "Title ink reaches the right edge of the combined map"


def test_every_mark_type_is_explained_even_when_none_is_drawn() -> None:
    figure = build_figure(
        _matrix(), None, guild_order=TRAIT_ORDER, colorscales=SCALES, evidence=_marks({})
    )
    subtitle = str(figure.layout.title.text).replace("<br>", " ")
    assert f"<{SUPPORT}> Drawn here: 0 cells" in subtitle
    assert f"<{CELL_COMPOSITION}> Drawn here: 0 cells" in subtitle


def test_an_unknown_mark_type_is_an_error_not_a_default_style() -> None:
    cell = ("Colorectal cancer", "Feces", "coccus_shaped", "inc")
    with pytest.raises(KeyError):
        build_figure(
            _matrix(),
            None,
            guild_order=TRAIT_ORDER,
            colorscales=SCALES,
            evidence=_marks({cell: frozenset({"both"})}),
        )


def test_two_evidence_types_on_one_cell_are_both_visible() -> None:
    cell = ("Colorectal cancer", "Feces", "coccus_shaped", "inc")
    figure = build_figure(
        _matrix(),
        None,
        guild_order=TRAIT_ORDER,
        colorscales=SCALES,
        evidence=_marks({cell: frozenset({SUPPORT, CELL_COMPOSITION})}),
    )
    assert sorted(_outlines(figure)) == ["dot", "solid"]


def test_the_pooled_other_block_is_never_marked() -> None:
    cell = ("Colorectal cancer", OTHER_LABEL, "coccus_shaped", "inc")
    assert cell_display_status(_matrix(), cell) == "site_not_drawn"
    figure = build_figure(
        _matrix(),
        None,
        guild_order=TRAIT_ORDER,
        colorscales=SCALES,
        evidence=_marks(
            {cell: frozenset({SUPPORT})}, columns={(OTHER_LABEL, "coccus_shaped"): "increased"}
        ),
    )
    assert not _outlines(figure)
    assert not [a for a in figure.layout.annotations if a.text in COLUMN_MARK_GLYPH.values()]


def test_a_site_glyph_is_drawn_once_per_trait_over_both_columns() -> None:
    """#217: the glyph is one statement about the trait, centred on its two columns."""
    marks = _marks({}, columns={("Feces", "coccus_shaped"): "decreased"})
    for figure in (
        build_figure(_matrix(), None, guild_order=TRAIT_ORDER, colorscales=SCALES, evidence=marks),
        build_body_site_panels(
            _matrix(),
            None,
            sites=["Feces"],
            guild_order=TRAIT_ORDER,
            colorscales=SCALES,
            evidence=marks,
        ),
    ):
        glyphs = [a for a in figure.layout.annotations if a.text in COLUMN_MARK_GLYPH.values()]
        assert len(glyphs) == 1
        assert glyphs[0].text == COLUMN_MARK_GLYPH["decreased"]
        # coccus shaped is the third trait: columns 4 and 5 of the Feces block.
        assert glyphs[0].x == 4.5
        assert glyphs[0].textangle is None


def test_every_trait_keeps_its_colour_bar_when_the_last_panel_lacks_it() -> None:
    """#217: a trait with no cell in the last panel lost its bar."""
    matrix = _matrix()
    missing = {i for i, c in enumerate(matrix.columns) if c.startswith(f"{OTHER_LABEL}|arsenate")}
    matrix = replace(
        matrix,
        values=[[None if i in missing else v for i, v in enumerate(row)] for row in matrix.values],
    )
    figure = build_body_site_panels(
        matrix,
        None,
        sites=["Feces", OTHER_LABEL],
        guild_order=TRAIT_ORDER,
        colorscales=SCALES,
    )
    # Plotly drops the colour bar of a trace with no values, so each bar must sit on
    # a trace that draws at least one cell.
    shown = [
        trace.name
        for trace in figure.data
        if trace.showscale and any(v is not None for row in trace.z for v in row)
    ]
    assert sorted(shown) == sorted(TRAIT_ORDER)


def test_site_results_are_never_promoted_to_cells() -> None:
    site = CompositionResult(
        SITE_COMPOSITION,
        "Feces",
        None,
        "coccus_shaped",
        FAC,
        TESTED,
        9,
        9,
        3,
        mean_contrast_z=0.3,
        p_value=0.001,
        q_value=0.001,
    )
    evidence = Table1Evidence(traits=TRAIT_ORDER, composition=[site], support=None, enrichment=None)
    assert evidence.cell_marks() == {}
    assert evidence.site_marks() == {("Feces", "coccus_shaped"): "increased"}
    marks = evidence_marks(evidence)
    assert SUPPORT not in marks.legend
    assert any("profile-level support is not drawn" in note for note in marks.notes)


def test_a_condition_contrast_marks_only_the_side_it_favours() -> None:
    cell = CompositionResult(
        CELL_COMPOSITION,
        "Feces",
        "X",
        "coccus_shaped",
        FAC,
        TESTED,
        4,
        4,
        1,
        mean_contrast_z=-0.4,
        p_value=0.001,
        q_value=0.01,
    )
    evidence = Table1Evidence(traits=TRAIT_ORDER, composition=[cell], support=None, enrichment=None)
    assert evidence.cell_marks() == {
        ("X", "Feces", "coccus_shaped", "dec"): frozenset({CELL_COMPOSITION})
    }


def test_support_is_labelled_descriptive_with_no_cell_p_or_q(tmp_path: Path) -> None:
    """#177: the legend says what the rule is, and the table has no p or q column."""
    pairs: list[Pair] = [("s1", "e1", "X", "Feces"), ("s2", "e1", "X", "Feces")]
    calls = _calls(tmp_path, [("s1", "e1", "inc", FAC, True), ("s2", "e1", "inc", FAC, True)])
    evidence = Table1Evidence(
        traits=TRAIT_ORDER,
        composition=[],
        support=aggregate_support(_profiles(pairs), calls, list(TRAIT_ORDER)),
        enrichment=calls,
    )
    marks = evidence_marks(evidence)
    assert "A descriptive support rule with no cell-level p- or q-value." in marks.legend[SUPPORT]
    assert "FDR q <= 0.001, fold >= 1.5" in marks.legend[SUPPORT]
    assert marks.corpus_totals[SUPPORT] == 1
    assert not [c for c in SUPPORT_COLUMNS if re.search(r"(^|_)(p|q)(_|$)", c)]


def _methods_rows() -> set[tuple[str, str, str]]:
    rows = set()
    for line in METHODS_DOC.read_text(encoding="utf-8").splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) == 3 and line.startswith("|"):
            rows.add((cells[0], cells[1], cells[2]))
    return rows


def test_departures_are_one_constant_rendered_in_figure_and_methods() -> None:
    """#215: the figure note and the methods table both come from the same rows."""
    evidence = Table1Evidence(traits=TRAIT_ORDER, composition=[], support=None, enrichment=None)
    note = evidence_marks(evidence).notes[0]
    rows = _methods_rows()
    for aspect, arm, ours in COMPOSITION_DEPARTURES:
        assert f"{aspect}: {ours}" in note
        assert (aspect, arm.replace("|", "\\|"), ours.replace("|", "\\|")) in rows


def _run_main(
    corpus: tuple[Path, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *extra: str
) -> tuple[Path, list[EvidenceMarks]]:
    marks: list[EvidenceMarks] = []

    def record(*_args: object, **kwargs: object) -> Path:
        evidence = kwargs["evidence"]
        assert isinstance(evidence, EvidenceMarks)
        marks.append(evidence)
        return tmp_path / "figure.png"

    monkeypatch.setattr(table1_trait_maps, "write_figure", record)
    monkeypatch.setattr(table1_trait_maps, "write_body_site_panels", record)
    monkeypatch.setattr(table1_trait_maps, "write_shift_figure", lambda *_a, **_k: tmp_path / "s")
    monkeypatch.setattr(table1_trait_maps, "read_bugsigdb_vintage", lambda _path: "fixture")
    output = tmp_path / f"out{len(list(tmp_path.glob('out*')))}"
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(corpus[0]),
            "--experiments-input",
            str(corpus[1]),
            "--output-dir",
            str(output),
            "--min-studies",
            "1",
            "--min-site-conditions",
            "1",
            *extra,
        ],
    )
    assert table1_trait_maps.main() == 0
    return output, marks


@pytest.fixture
def corpus(tmp_path: Path) -> tuple[Path, Path]:
    """Sixty Feces pairs over twelve studies and four conditions, plus some Saliva."""
    rng = np.random.default_rng(7)
    profiles = tmp_path / "profiles.tsv"
    experiments = tmp_path / "experiments.tsv"
    header = ["study_id", "experiment_id", "inc_dec", *COLUMNS]
    lines = ["\t".join(header)]
    meta = ["\t".join(["study_id", "experiment_id", "condition", "body_site", "host_species"])]
    for index in range(70):
        study = f"bsdb:{index % 12}"
        experiment = f"{study}-{index}"
        site = "Feces" if index < 60 else "Saliva"
        meta.append("\t".join([study, experiment, f"C{index % 4}", site, "Homo sapiens"]))
        for side in ("inc", "dec"):
            counts = rng.integers(1, 9, size=len(COLUMNS))
            counts[rng.random(len(COLUMNS)) < 0.15] = 0
            if side == "inc":
                counts[0] += 5
            lines.append("\t".join([study, experiment, side, *map(str, counts)]))
    profiles.write_text("\n".join(lines) + "\n", encoding="utf-8")
    experiments.write_text("\n".join(meta) + "\n", encoding="utf-8")
    return profiles, experiments


def _evidence_rows(path: Path) -> list[list[str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    drop = rows[0].index("display_status")
    return [row[:drop] + row[drop + 1 :] for row in rows]


def test_evidence_does_not_depend_on_the_display_cut(
    corpus: tuple[Path, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#176: narrowing the drawn rows and columns moves marks, never results."""
    wide, wide_marks = _run_main(corpus, tmp_path, monkeypatch)
    narrow, narrow_marks = _run_main(
        corpus, tmp_path, monkeypatch, "--max-conditions", "1", "--max-body-sites", "1"
    )
    for name in ("composition_contrasts", "composition_screen"):
        left = _evidence_rows(wide / f"table1_traits_{name}.tsv")
        right = _evidence_rows(narrow / f"table1_traits_{name}.tsv")
        assert left == right
    feces = [row for row in left if row[1] == "Feces" and row[0] == SITE_COMPOSITION]
    assert feces
    assert all(row[6] == "12" for row in feces)
    assert wide_marks[0].cells == narrow_marks[0].cells
    assert wide_marks[0].corpus_totals == narrow_marks[0].corpus_totals
    assert wide_marks[0].columns == narrow_marks[0].columns


def test_single_condition_single_site_panel_renders_via_kaleido(tmp_path: Path) -> None:
    """#2751: a 1-condition x 1-site focus panel with evidence legend renders without Error 525."""
    columns = [f"{OTHER_LABEL}|{trait}_{side}" for trait in TRAIT_ORDER for side in ("inc", "dec")]
    cut = GuildMatrix(
        conditions=["Human papilloma virus infection"],
        body_sites=[OTHER_LABEL],
        columns=columns,
        values=[[0.02 + 0.003 * index for index in range(len(columns))]],
        study_counts=[[4] * len(columns)],
        row_clusters=[1],
        pooled=[],
        dropped_empty_conditions=[],
        dropped_body_sites=[],
        sampled_no_signal=[[False] * len(columns)],
        mark_no_signal=False,
    )
    calls = _calls(tmp_path, [("s1", "e1", "inc", FAC, True), ("s2", "e1", "inc", FAC, True)])
    evidence = Table1Evidence(
        traits=TRAIT_ORDER,
        composition=[],
        support=aggregate_support(
            _profiles([("s1", "e1", "Asthma", "Feces"), ("s2", "e1", "Asthma", "Feces")]),
            calls,
            list(TRAIT_ORDER),
        ),
        enrichment=calls,
    )
    output_png = tmp_path / "focus_cervical_single.png"
    note = (
        "Sampled in this export but outside the top-60 condition cut, so not drawn: "
        "Cervical glandular intraepithelial neoplasia.<br>"
        "15 experiment pairs with a zero retained-annotation total on a side are excluded."
    )
    written = write_body_site_panels(
        cut,
        output_png,
        "2026-04-24_00:41_UTC",
        sites=[OTHER_LABEL],
        guild_order=TRAIT_ORDER,
        colorscales=SCALES,
        title=(
            "Matched-corpus Table 1-trait analog: cervical neoplasia and papilloma virus infection"
        ),
        group_noun="trait",
        value_phrase="trait fraction",
        range_quantile=0.98,
        mark_no_signal=False,
        note=note,
        evidence=evidence_marks(evidence),
    )
    assert written == output_png
    raw = output_png.read_bytes()
    assert raw.startswith(b"\x89PNG\r\n\x1a\n")
    assert len(raw) > 10_000


def test_condition_evidence_harmonizes_aliases_and_excludes_non_direct_hiv_pairs(
    tmp_path: Path,
) -> None:
    """#2738: condition cells merge HIV aliases and exclude non-direct HIV pairs; site keeps all."""
    audit = read_audit().reset_index()
    hiv_alias = audit[
        (audit["scope"] == HIV_VS_CONTROL) & (audit["condition"] == "Human immunodeficiency virus")
    ].iloc[0]
    hiv_canonical = audit[
        (audit["scope"] == HIV_VS_CONTROL)
        & (audit["condition"] == "HIV infection")
        & (audit["study_id"] != hiv_alias["study_id"])
    ].iloc[0]
    hiv_within = audit[
        (audit["scope"] == "within_hiv")
        & (audit["condition"] == "HIV-1 infection")
        & (~audit["study_id"].isin({hiv_alias["study_id"], hiv_canonical["study_id"]}))
    ].iloc[0]
    hiv_mixed = audit[audit["scope"] == MIXED_SUPPORT].iloc[0]

    pairs: list[Pair] = [
        (
            str(hiv_alias["study_id"]),
            str(hiv_alias["experiment_id"]),
            str(hiv_alias["condition"]),
            "Feces",
        ),
        (
            str(hiv_canonical["study_id"]),
            str(hiv_canonical["experiment_id"]),
            str(hiv_canonical["condition"]),
            "Feces",
        ),
        (
            str(hiv_within["study_id"]),
            str(hiv_within["experiment_id"]),
            str(hiv_within["condition"]),
            "Feces",
        ),
        (
            str(hiv_mixed["study_id"]),
            str(hiv_mixed["experiment_id"]),
            str(hiv_mixed["condition"]),
            "Feces",
        ),
        ("s_ctrl_1", "s_ctrl_1-1", "Asthma", "Feces"),
        ("s_ctrl_2", "s_ctrl_2-1", "Asthma", "Feces"),
        ("s_ctrl_3", "s_ctrl_3-1", "Asthma", "Feces"),
        ("s_ctrl_4", "s_ctrl_4-1", "Asthma", "Feces"),
        ("s_ctrl_5", "s_ctrl_5-1", "Colitis", "Feces"),
        ("s_ctrl_6", "s_ctrl_6-1", "Colitis", "Feces"),
    ]
    profiles = [
        Profile(
            study_id=study,
            experiment_id=experiment,
            inc_dec=side,
            condition=condition,
            body_site=site,
            guild_counts=dict.fromkeys(TRAIT_ORDER, 2),
            total=12,
        )
        for study, experiment, condition, site in pairs
        for side in ("inc", "dec")
    ]
    matrix = build_figure_matrix(profiles, min_studies=2, include_other_conditions=False)
    assert sorted(matrix.conditions) == ["Asthma", "Colitis", "HIV infection"]

    counts = _counts(
        pairs,
        seed=11,
        shift={
            str(hiv_alias["study_id"]): 25,
            str(hiv_canonical["study_id"]): 25,
        },
    )
    # Give the excluded within-HIV pair a strong dec count so including it would flip the cell.
    counts.loc[f"{hiv_within['study_id']}|{hiv_within['experiment_id']}|dec", FAC] = 200.0
    comp = composition_contrasts(pair_metadata(profiles), counts, TABLE1_COLUMNS, min_site_pairs=5)
    site_row = _site_rows(comp)["facultatively_aerobic"]
    # Whole-site analysis retains all 10 pairs across all 10 studies.
    assert site_row.paired_experiments == 10
    assert site_row.studies == 10

    cell_rows = {
        r.condition: r
        for r in comp
        if r.evidence_type == CELL_COMPOSITION and r.trait == "facultatively_aerobic"
    }
    assert set(cell_rows) == {"Asthma", "Colitis", "HIV infection"}
    hiv_cell = cell_rows["HIV infection"]
    assert hiv_cell.studies == 2
    assert hiv_cell.paired_experiments == 2
    assert hiv_cell.mean_contrast_z is not None
    assert hiv_cell.mean_contrast_z > 0

    calls = _calls(
        tmp_path,
        [
            (str(hiv_alias["study_id"]), str(hiv_alias["experiment_id"]), "inc", FAC, True),
            (str(hiv_canonical["study_id"]), str(hiv_canonical["experiment_id"]), "inc", FAC, True),
            (str(hiv_within["study_id"]), str(hiv_within["experiment_id"]), "inc", FAC, False),
            (str(hiv_mixed["study_id"]), str(hiv_mixed["experiment_id"]), "inc", FAC, False),
        ],
    )
    support = aggregate_support(profiles, calls, ["facultatively_aerobic"])
    assert {cell[0] for cell in support} == {"Asthma", "Colitis", "HIV infection"}
    hiv_support = support[("HIV infection", "Feces", "facultatively_aerobic", "inc")]
    assert hiv_support.eligible_studies == 2
    assert hiv_support.supporting_studies == 2
    assert hiv_support.tested_profiles == 2
    assert hiv_support.status == MAJORITY_SUPPORT


def test_per_profile_fdr_enrichment_file_is_rejected(tmp_path: Path) -> None:
    """#2739: per-profile BH adjustment is rejected both by scope header and by q-values."""
    # Profile p1 has 2 traits: p=[0.0004, 0.8] -> per-profile BH q=[0.0008, 0.8].
    # Profile p2..p5 each have 2 traits at p=0.8 -> across all 10 tests, global BH for
    # 0.0004 is 0.0004 * 10 / 1 = 0.004 > 0.001 (not globally significant!).
    traits = [FAC, TABLE1_COLUMNS["coccus_shaped"]]
    raw_rows: list[tuple[str, str, str, str, float, float, bool]] = [
        ("s1", "e1", "inc", traits[0], 0.0004, 0.0008, True),
        ("s1", "e1", "inc", traits[1], 0.8, 0.8, False),
    ]
    for idx in range(2, 6):
        for col in traits:
            raw_rows.append((f"s{idx}", "e1", "inc", col, 0.8, 0.8, False))

    header = [
        "study_id",
        "experiment_id",
        "inc_dec",
        "trait",
        "p_value",
        "fdr_q",
        "fold",
        "count",
        "expected",
        "testable_profiles",
        "background_m",
        "background_k",
        "is_significant",
        "correction_family",
        "eligibility_status",
    ]
    for scope_label, expected_match in (
        ("profile", "global-FDR"),
        ("global", "global Benjamini-Hochberg"),
    ):
        lines = [
            "# Tail: upper",
            "# FDR: True",
            f"# FDR-Scope: {scope_label}",
            "# P-Threshold: 0.001",
            "# Min-Fold: 1.5",
            "# Testable-Profiles: 5",
            f"# Total-Tests-Performed: {len(raw_rows)}",
            "# Significant-Hits: 1",
            "# Result-Status: discoveries",
            "\t".join(header),
        ]
        for study, experiment, side, col, p_val, q_val, sig in raw_rows:
            lines.append(
                "\t".join(
                    [
                        study,
                        experiment,
                        side,
                        col,
                        str(p_val),
                        str(q_val),
                        "2.5",
                        "5",
                        "2.0",
                        "5",
                        "100",
                        "20",
                        str(sig),
                        scope_label,
                        "testable",
                    ]
                )
            )
        candidate = tmp_path / f"per_profile_{scope_label}.tsv"
        candidate.write_text("\n".join(lines) + "\n", encoding="utf-8")
        with pytest.raises(ValueError, match=expected_match):
            read_enrichment_calls(candidate, TABLE1_COLUMNS)


def _write_ora_inputs(
    path: Path,
    keys: list[tuple[str, str, str]],
    *,
    zero_taxa_keys: Collection[tuple[str, str, str]] = (),
    positive_traits: Collection[str] = COLUMNS,
) -> None:
    candidates = [*COLUMNS, "mediadive.medium:1"]
    header = ["study_id", "experiment_id", "inc_dec", "taxa_count", *candidates]
    lines = ["\t".join(header)]
    for key in keys:
        taxa_count = 0 if key in zero_taxa_keys else 10
        vals = [str(int(taxa_count > 0 and col in positive_traits)) for col in candidates]
        lines.append("\t".join([*key, str(taxa_count), *vals]))
    (path / "study_trait_profiles_ora_wide.tsv").write_text("\n".join(lines) + "\n")
    # Include a positive MediaDive trait and a background-only column, both outside the family.
    background_header = ["taxon_id", *candidates, "background_only"]
    background_rows = ["\t".join(background_header)]
    for i in range(100):
        vals = [str(int(i < 20 and col in positive_traits)) for col in COLUMNS]
        background_rows.append("\t".join([str(i), *vals, "1", "1"]))
    (path / "taxa_trait_matrix.tsv").write_text("\n".join(background_rows) + "\n")


def _write_matched_enrichment(
    path: Path,
    tested_keys: list[tuple[str, str, str]],
    *,
    total_profiles_input: int,
    traits: Collection[str] = COLUMNS,
) -> Path:
    rows = [
        (study, experiment, side, col, side == "inc" and col == FAC)
        for study, experiment, side in tested_keys
        for col in traits
    ]
    _enrichment_file(path, rows)
    extra_meta = [f"# Total-Profiles-Input: {total_profiles_input}"]
    for key, filename in (
        ("Profiles-SHA256", "study_trait_profiles_ora_wide.tsv"),
        ("Taxa-Matrix-SHA256", "taxa_trait_matrix.tsv"),
    ):
        digest = hashlib.sha256(path.with_name(filename).read_bytes()).hexdigest()
        extra_meta.append(f"# {key}: {digest}")
    content = path.read_text(encoding="utf-8")
    path.write_text("\n".join(extra_meta) + "\n" + content, encoding="utf-8")
    return path


def test_enrichment_binding_rejects_unrelated_ids_and_accepts_matched_zero_taxa_profile(
    tmp_path: Path,
) -> None:
    """#2740: unrelated or partial ORA files raise; a matched N=0 ORA profile is untested."""
    pairs: list[Pair] = [
        *(("bsdb:a" + str(i), f"bsdb:a{i}-1", "Asthma", "Feces") for i in range(1, 6)),
        *(("bsdb:c" + str(i), f"bsdb:c{i}-1", "Colitis", "Feces") for i in range(1, 6)),
    ]
    profiles_tsv = tmp_path / "study_trait_profiles_wide.tsv"
    counts_frame = _counts(pairs, seed=3)
    counts_by_id = {
        str(row_id): [int(x) for x in values]
        for row_id, values in zip(counts_frame.index, counts_frame.to_numpy(dtype=int), strict=True)
    }
    header = ["study_id", "experiment_id", "inc_dec", *COLUMNS]
    lines = ["\t".join(header)]
    for study, experiment, _, _ in pairs:
        for side in ("inc", "dec"):
            vals = counts_by_id[f"{study}|{experiment}|{side}"]
            lines.append("\t".join([study, experiment, side, *map(str, vals)]))
    profiles_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
    profiles = _profiles(pairs)
    n_total = 2 * len(pairs)
    untested_key = ("bsdb:c5", "bsdb:c5-1", "dec")
    all_keys = [(s, e, side) for s, e, _, _ in pairs for side in ("inc", "dec")]
    tested_keys = [k for k in all_keys if k != untested_key]
    # One zero-background trait is legitimately absent from every profile's ORA export.
    positive_traits = COLUMNS[:-1]
    _write_ora_inputs(
        tmp_path, all_keys, zero_taxa_keys={untested_key}, positive_traits=positive_traits
    )

    # 1. Completely unrelated (study_id, experiment_id) keys must fail.
    unrelated_path = _write_matched_enrichment(
        tmp_path / "unrelated.tsv",
        [("other:9", "other:9-1", "inc"), ("other:9", "other:9-1", "dec")],
        total_profiles_input=n_total,
    )
    with pytest.raises(ValueError, match="absent from paired corpus"):
        build_evidence(
            profiles,
            profiles_tsv,
            TABLE1_TRAITS,
            enrichment_results=unrelated_path,
            min_site_pairs=5,
        )

    # 2. Partial ORA file omitting positive-count plotted profiles without N=0 evidence must fail.
    partial_path = _write_matched_enrichment(
        tmp_path / "partial.tsv",
        [("bsdb:a1", "bsdb:a1-1", "inc"), ("bsdb:a1", "bsdb:a1-1", "dec")],
        total_profiles_input=n_total,
    )
    with pytest.raises(ValueError, match="positive ORA draws"):
        build_evidence(
            profiles,
            profiles_tsv,
            TABLE1_TRAITS,
            enrichment_results=partial_path,
            min_site_pairs=5,
        )

    # 3. Matched ORA run where ("bsdb:c5", "bsdb:c5-1", "dec") legitimately has taxa_count=0
    # in sibling study_trait_profiles_ora_wide.tsv must succeed and record untested_profiles=1.
    matched_path = _write_matched_enrichment(
        tmp_path / "matched.tsv",
        tested_keys,
        total_profiles_input=len(all_keys),
        traits=positive_traits,
    )
    evidence = build_evidence(
        profiles,
        profiles_tsv,
        TABLE1_TRAITS,
        enrichment_results=matched_path,
        min_site_pairs=5,
    )
    assert evidence.support is not None
    colitis_dec = evidence.support[("Colitis", "Feces", "facultatively_aerobic", "dec")]
    assert colitis_dec.untested_profiles == 1
    assert colitis_dec.tested_profiles == 4
    asthma_inc = evidence.support[("Asthma", "Feces", "facultatively_aerobic", "inc")]
    assert asthma_inc.eligible_studies == 5
    assert asthma_inc.supporting_studies == 5

    host_filtered = [p for p in profiles if p.study_id != "bsdb:a1"]
    host_keys = {(p.study_id, p.experiment_id, p.inc_dec) for p in host_filtered}
    subset = build_evidence(
        host_filtered,
        profiles_tsv,
        TABLE1_TRAITS,
        enrichment_results=matched_path,
        map_keys_before_zero_exclusion=host_keys,
    )
    assert subset.ora_profiles_outside_map_population == 2
    assert any("2 tested profiles outside" in note for note in evidence_marks(subset).notes)
    singleton = replace(subset, ora_profiles_outside_map_population=1)
    assert any("1 tested profile outside" in note for note in evidence_marks(singleton).notes)
    # A count-only pair leaves room for either incorrect total inside the broader cohort.
    extra_count_rows = [
        "\t".join(["other-study", "other-experiment", side, *(["1"] * len(COLUMNS))])
        for side in ("inc", "dec")
    ]
    broader_counts = tmp_path / "broader-counts.tsv"
    broader_counts.write_text(profiles_tsv.read_text() + "\n".join(extra_count_rows) + "\n")
    wrong_total = tmp_path / "wrong-total.tsv"
    for declared in (n_total - 1, n_total + 1):
        wrong_total.write_text(
            matched_path.read_text().replace(
                f"# Total-Profiles-Input: {n_total}", f"# Total-Profiles-Input: {declared}"
            )
        )
        with pytest.raises(ValueError, match="differs from its paired ORA inputs"):
            build_evidence(
                host_filtered, broader_counts, TABLE1_TRAITS, enrichment_results=wrong_total
            )
    assert asthma_inc.status == MAJORITY_SUPPORT

    # All profile keys, both companion hashes, the declared test count and the BH
    # adjustment match. Dropping a whole testable trait still changes the family.
    for omitted in (FAC, EXTRA_COLUMNS[0]):
        truncated = _write_matched_enrichment(
            tmp_path / "truncated.tsv",
            tested_keys,
            total_profiles_input=n_total,
            traits=[col for col in positive_traits if col != omitted],
        )
        with pytest.raises(ValueError, match=f"missing .*{re.escape(omitted)}"):
            build_evidence(profiles, profiles_tsv, TABLE1_TRAITS, enrichment_results=truncated)


def test_rerun_without_enrichment_removes_stale_cell_support_tsv(
    corpus: tuple[Path, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#2741: rerunning into the same output directory without ORA removes stale cell_support."""
    profiles_tsv, experiments_tsv = corpus
    with profiles_tsv.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        tested_keys = [(row[0], row[1], row[2]) for row in reader if row]
    _write_ora_inputs(tmp_path, tested_keys)
    enrichment_path = _write_matched_enrichment(
        tmp_path / "enrichment_all.tsv",
        tested_keys,
        total_profiles_input=len(tested_keys),
    )

    monkeypatch.setattr(table1_trait_maps, "write_figure", lambda *_a, **_k: tmp_path / "f.png")
    monkeypatch.setattr(
        table1_trait_maps, "write_body_site_panels", lambda *_a, **_k: tmp_path / "p.png"
    )
    monkeypatch.setattr(
        table1_trait_maps, "write_shift_figure", lambda *_a, **_k: tmp_path / "s.png"
    )
    monkeypatch.setattr(table1_trait_maps, "read_bugsigdb_vintage", lambda _path: "fixture")

    shared_out = tmp_path / "shared_output"
    base_argv = [
        "table1-trait-maps",
        "--profile-input",
        str(profiles_tsv),
        "--experiments-input",
        str(experiments_tsv),
        "--output-dir",
        str(shared_out),
        "--min-studies",
        "1",
        "--min-site-conditions",
        "1",
    ]

    monkeypatch.setattr("sys.argv", [*base_argv, "--enrichment-results", str(enrichment_path)])
    assert table1_trait_maps.main() == 0
    support_tsv = shared_out / "table1_traits_cell_support.tsv"
    prov_json = shared_out / "table1_traits_evidence_provenance.json"
    assert support_tsv.is_file()
    prov_with = json.loads(prov_json.read_text(encoding="utf-8"))
    assert prov_with["evidence_types"][SUPPORT] is not None

    # Rerun into the exact same directory without enrichment support.
    monkeypatch.setattr("sys.argv", base_argv)
    assert table1_trait_maps.main() == 0
    assert not support_tsv.exists()
    prov_without = json.loads(prov_json.read_text(encoding="utf-8"))
    assert prov_without["evidence_types"][SUPPORT] is None


def test_profile_corpus_overlay_uses_producer_family_and_membership(
    corpus: tuple[Path, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Replay a real ORA export with subset-only exclusions and ORA-specific columns."""
    with corpus[0].open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        next(rows)
        keys = [row[:3] for row in rows]
    traits = [*TABLE1_COLUMNS.values(), "taxon_count", "species_count"]
    ora = tmp_path / "study_trait_profiles_ora_wide.tsv"
    with ora.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["study_id", "experiment_id", "inc_dec", "taxa_count", *traits])
        writer.writerows([*key, 1, *([0] * len(traits))] for key in keys)
    background = tmp_path / "taxa_trait_matrix.tsv"
    with background.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["taxon_id", *traits])
        writer.writerow(["a", *[int(t != FAC) for t in traits]])
        writer.writerow(["b", *([0] * len(traits))])
        writer.writerow(["c", *[int(t == FAC) for t in traits]])
    membership = tmp_path / "original-subset.tsv"
    membership.write_bytes(b"note\ttaxon_id\r\nfirst\ta\r\nsecond\tb\r\n")
    results = tmp_path / "all.tsv"
    producer = runpy.run_path(str(REPO_ROOT / "scripts/trait_enrichment.py"))["main"]
    producer(
        [
            "--input",
            str(ora),
            "--taxa-matrix",
            str(background),
            "--output",
            str(tmp_path / "report.txt"),
            "--background-scope",
            "profile_corpus",
            "--corpus-taxa-file",
            str(membership),
            "--all-results-output",
            str(results),
        ]
    )
    args = ("--enrichment-results", str(results))
    with pytest.raises(ValueError, match="profile_corpus requires --corpus-taxa-file"):
        _run_main(corpus, tmp_path, monkeypatch, *args)
    # The export names the original file. Its label cannot stand in for the user's supplied bytes.
    other = tmp_path / "other.tsv"
    other.write_text("a\nc\n")
    with pytest.raises(ValueError, match="Corpus-Taxa-SHA256"):
        _run_main(corpus, tmp_path, monkeypatch, *args, "--corpus-taxa-file", str(other))
    output, _ = _run_main(
        corpus, tmp_path, monkeypatch, *args, "--corpus-taxa-file", str(membership)
    )
    with (output / "table1_traits_cell_support.tsv").open(newline="") as handle:
        support = list(csv.DictReader(handle, delimiter="\t"))
    assert (
        sum(
            int(row["tested_profiles"])
            for row in support
            if row["trait"] == "facultatively_aerobic"
        )
        == 0
    )
    provenance = json.loads((output / "table1_traits_evidence_provenance.json").read_text())
    recorded = provenance["evidence_types"][SUPPORT]
    assert recorded["tests_performed"] == len(keys) * (len(traits) - 1)
    assert (
        recorded["results_metadata"]["Corpus-Taxa-SHA256"]
        == hashlib.sha256(membership.read_bytes()).hexdigest()
    )


@pytest.mark.parametrize("zero_draws", [False, True])
def test_empty_source_family_leaves_all_cells_untested(tmp_path: Path, zero_draws: bool) -> None:
    """No K > 0 traits or no N > 0 profiles gives a legitimate zero-test export."""
    pairs = [("s1", "e1", "Asthma", "Feces")]
    profiles = _profiles(pairs)
    keys = [(p.study_id, p.experiment_id, p.inc_dec) for p in profiles]
    annotations = tmp_path / "profiles.tsv"
    header = ["study_id", "experiment_id", "inc_dec", *COLUMNS]
    with annotations.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows([*key, *([1] * len(COLUMNS))] for key in keys)
    _write_ora_inputs(
        tmp_path,
        keys,
        zero_taxa_keys=keys if zero_draws else (),
        positive_traits=COLUMNS if zero_draws else (),
    )
    path = _write_matched_enrichment(
        tmp_path / "empty.tsv", [], total_profiles_input=len(keys), traits=()
    )
    metadata = path.read_text().replace("zero_discoveries", "zero_eligible_tests")
    if not zero_draws:
        metadata = metadata.replace("# Testable-Profiles: 0", "# Testable-Profiles: 2")
    path.write_text(metadata)
    evidence = build_evidence(profiles, annotations, TABLE1_TRAITS, enrichment_results=path)
    assert evidence.support is not None
    assert {r.untested_profiles for r in evidence.support.values()} == {1}
    assert {r.tested_profiles for r in evidence.support.values()} == {0}


def test_cell_display_status_distinguishes_hidden_traits_from_undrawn_sites(
    tmp_path: Path,
) -> None:
    """#2742: non-displayed traits on a drawn site report trait_not_drawn, not site_not_drawn."""
    matrix = _matrix()  # draws Feces (6 Table 1 traits) and Other; does not draw Saliva
    assert (
        cell_display_status(matrix, ("Colorectal cancer", "Feces", "METPO:9000000", "inc"))
        == TRAIT_NOT_DRAWN
    )
    assert (
        cell_display_status(matrix, ("Colorectal cancer", "Saliva", "facultatively_aerobic", "inc"))
        == SITE_NOT_DRAWN
    )
    assert (
        cell_display_status(matrix, ("Colorectal cancer", "Saliva", "METPO:9000000", "inc"))
        == SITE_NOT_DRAWN
    )
    assert (
        cell_display_status(matrix, ("Colorectal cancer", OTHER_LABEL, "coccus_shaped", "inc"))
        == SITE_NOT_DRAWN
    )

    hidden_site = CompositionResult(
        SITE_COMPOSITION, "Feces", None, "METPO:9000000", "METPO:9000000", TESTED, 5, 5, 2
    )
    shown_site = CompositionResult(
        SITE_COMPOSITION,
        "Feces",
        None,
        "coccus_shaped",
        TABLE1_COLUMNS["coccus_shaped"],
        TESTED,
        5,
        5,
        2,
    )
    undrawn_site = CompositionResult(
        SITE_COMPOSITION,
        "Saliva",
        None,
        "coccus_shaped",
        TABLE1_COLUMNS["coccus_shaped"],
        TESTED,
        5,
        5,
        2,
    )
    hidden_cell = CompositionResult(
        CELL_COMPOSITION,
        "Feces",
        "Colorectal cancer",
        "METPO:9000000",
        "METPO:9000000",
        TESTED,
        5,
        5,
        1,
        mean_contrast_z=0.2,
    )
    evidence = Table1Evidence(
        traits=TRAIT_ORDER,
        composition=[hidden_site, shown_site, undrawn_site, hidden_cell],
        support=None,
        enrichment=None,
    )
    write_evidence_tables(
        evidence,
        tmp_path,
        "table1_traits",
        display_status=lambda cell: cell_display_status(matrix, cell),
        site_drawn=lambda site: site in matrix.body_sites,
        provenance={"code_commit": "test"},
    )
    with (tmp_path / "table1_traits_composition_screen.tsv").open(
        encoding="utf-8", newline=""
    ) as handle:
        screen_rows = list(csv.DictReader(handle, delimiter="\t"))
    by_key = {
        (r["evidence_type"], r["body_site"], r["trait"]): r["display_status"] for r in screen_rows
    }
    assert by_key[(SITE_COMPOSITION, "Feces", "coccus_shaped")] == SITE_DRAWN
    assert by_key[(SITE_COMPOSITION, "Feces", "METPO:9000000")] == TRAIT_NOT_DRAWN
    assert by_key[(SITE_COMPOSITION, "Saliva", "coccus_shaped")] == SITE_NOT_DRAWN
    assert by_key[(CELL_COMPOSITION, "Feces", "METPO:9000000")] == TRAIT_NOT_DRAWN


def test_auto_discovered_invalid_enrichment_falls_back_while_explicit_raises(
    corpus: tuple[Path, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bad_sibling = corpus[0].with_name("trait_enrichment_all_results.tsv")
    bad_sibling.write_text("# Tail: lower\n# FDR: False\nstudy_id\ttrait\n", encoding="utf-8")

    output, marks = _run_main(corpus, tmp_path, monkeypatch)
    assert not (output / "table1_traits_cell_support.tsv").exists()
    assert (output / "table1_traits_composition_contrasts.tsv").is_file()
    prov = json.loads(
        (output / "table1_traits_evidence_provenance.json").read_text(encoding="utf-8")
    )
    assert prov["evidence_types"][SUPPORT] is None
    assert "auto-discovered trait_enrichment_all_results.tsv skipped" in str(
        prov["support_unavailable_reason"]
    )
    assert "enrichment_results" not in prov["input_sha256"]
    assert any("auto-discovered" in note for note in marks[0].notes)

    with pytest.raises(ValueError, match="missing required columns"):
        _run_main(corpus, tmp_path, monkeypatch, "--enrichment-results", str(bad_sibling))

    count_attempts = 0

    def fail_count_read(*_args: object) -> None:
        nonlocal count_attempts
        count_attempts += 1
        raise ValueError("invalid count matrix")

    monkeypatch.setattr("mtp.table1_evidence._read_count_matrix_with_population", fail_count_read)
    with pytest.raises(ValueError, match="invalid count matrix"):
        _run_main(corpus, tmp_path, monkeypatch)
    assert count_attempts == 1


def test_zero_row_table1_trait_and_pipe_suffix_matching_are_reported(tmp_path: Path) -> None:
    path = _enrichment_file(tmp_path / "pipe.tsv", [("s1", "e1", "inc", "GO:0030245", True)])
    calls = read_enrichment_calls(path, TABLE1_COLUMNS)
    assert calls.called[("s1", "e1", "inc", "cellulose_catabolic_process")] is True
    assert "cellulose_catabolic_process" not in calls.untested_table1_traits
    assert len(calls.untested_table1_traits) == 5

    pairs: list[Pair] = [("s1", "e1", "Asthma", "Feces"), ("s2", "e1", "Asthma", "Feces")]
    evidence = Table1Evidence(
        traits=TRAIT_ORDER,
        composition=[],
        support=aggregate_support(_profiles(pairs), calls, list(TRAIT_ORDER)),
        enrichment=calls,
        min_site_pairs=7,
    )
    marks = evidence_marks(evidence)
    assert any("zero ORA result rows" in note for note in marks.notes)
    assert any(
        "warning: Table 1 traits with zero ORA result rows" in ln
        for ln in report_lines(evidence, _matrix())
    )

    write_evidence_tables(
        evidence,
        tmp_path,
        "table1_traits",
        display_status=lambda cell: cell_display_status(_matrix(), cell),
        site_drawn=lambda site: site in _matrix().body_sites,
        provenance={"code_commit": "test"},
    )
    prov = json.loads(
        (tmp_path / "table1_traits_evidence_provenance.json").read_text(encoding="utf-8")
    )
    assert prov["evidence_types"][SITE_COMPOSITION]["min_site_pairs"] == 7
    assert prov["evidence_types"][SUPPORT]["untested_table1_traits"] == list(
        calls.untested_table1_traits
    )

    dup = _enrichment_file(
        tmp_path / "dup.tsv",
        [
            ("s1", "e1", "inc", "GO:0030245", True),
            ("s1", "e1", "inc", "METPO:2000103|GO:0030245", False),
        ],
    )
    with pytest.raises(ValueError, match="multiple columns"):
        read_enrichment_calls(dup, TABLE1_COLUMNS)


def test_degenerate_site_and_six_trait_sensitivity_with_unselected_trait() -> None:
    pairs = [
        *_site_corpus(),
        *((f"d{i}", f"d{i}-1", "Asthma", "DegenerateSite") for i in range(6)),
    ]
    counts = _counts(pairs, seed=19, shift={"s0": 20})
    feces_ids = [idx for idx in counts.index if idx.startswith("s")]
    counts.loc[feces_ids, TABLE1_COLUMNS["moderately_halophilic"]] = 0.0
    deg_ids = [idx for idx in counts.index if idx.startswith("d")]
    counts.loc[deg_ids, :] = 0.0
    counts.loc[deg_ids, FAC] = 5.0

    results = composition_contrasts(
        pair_metadata(_profiles(pairs)), counts, TABLE1_COLUMNS, min_site_pairs=5
    )
    deg_rows = [r for r in results if r.body_site == "DegenerateSite"]
    assert len(deg_rows) == 6
    assert {r.status for r in deg_rows} == {SITE_FEWER_THAN_TWO_TRAITS}
    assert all(r.q_value is None and r.table1_q_value is None for r in deg_rows)

    feces_site = [
        r
        for r in results
        if r.evidence_type == SITE_COMPOSITION
        and r.body_site == "Feces"
        and r.trait in TABLE1_COLUMNS
    ]
    assert len(feces_site) == 6
    by_trait = {r.trait: r for r in feces_site}
    assert by_trait["moderately_halophilic"].status == NOT_SELECTED
    assert by_trait["moderately_halophilic"].family_size == 0
    assert by_trait["moderately_halophilic"].table1_q_value is None
    assert {r.table1_family_size for r in feces_site} == {6}

    feces_cells = [
        r
        for r in results
        if r.evidence_type == CELL_COMPOSITION
        and r.body_site == "Feces"
        and r.trait in TABLE1_COLUMNS
        and r.condition in {"A", "B"}
    ]
    assert len(feces_cells) == 12
    assert {r.table1_family_size for r in feces_cells} == {12}


def test_blank_labels_zero_mean_direction_and_directionless_display_status(
    tmp_path: Path,
) -> None:
    pairs = [
        *_site_corpus(),
        ("b1", "b1-1", "   ", "Feces"),
        ("b2", "b2-1", "   ", "Feces"),
        ("b3", "b3-1", "Asthma", "  "),
        ("b4", "b4-1", "Asthma", ""),
    ]
    profiles = _profiles(pairs)
    counts = _counts(pairs, seed=23)
    comp = composition_contrasts(pair_metadata(profiles), counts, TABLE1_COLUMNS, min_site_pairs=2)
    assert all(r.body_site.strip() != "" for r in comp)
    assert all(r.condition is None or r.condition.strip() != "" for r in comp)
    named_conditions = {
        condition for _, _, condition, site in pairs if site == "Feces" and condition.strip()
    }
    assert {r.conditions for r in comp if r.body_site == "Feces" and r.condition is None} == {
        len(named_conditions)
    }

    calls = _calls(tmp_path, [("b1", "b1-1", "inc", FAC, True), ("b3", "b3-1", "inc", FAC, True)])
    support = aggregate_support(profiles, calls, list(TRAIT_ORDER))
    assert all(cond.strip() != "" and site.strip() != "" for cond, site, _, _ in support)

    zero_mean = CompositionResult(
        CELL_COMPOSITION,
        "Feces",
        "Colorectal cancer",
        "coccus_shaped",
        FAC,
        "all_tied",
        3,
        3,
        1,
        0.0,
    )
    assert zero_mean.direction is None

    base_matrix = _matrix()
    inc_idx = base_matrix.columns.index("Feces|coccus_shaped_inc")
    vals = [list(row) for row in base_matrix.values]
    no_sig = [list(row) for row in base_matrix.sampled_no_signal]
    vals[0][inc_idx] = None
    no_sig[0][inc_idx] = True
    asym_matrix = replace(base_matrix, values=vals, sampled_no_signal=no_sig)

    evidence = Table1Evidence(
        traits=TRAIT_ORDER, composition=[zero_mean], support=None, enrichment=None
    )
    write_evidence_tables(
        evidence,
        tmp_path,
        "table1_traits",
        display_status=lambda cell: cell_display_status(asym_matrix, cell),
        site_drawn=lambda site: site in asym_matrix.body_sites,
        provenance={"code_commit": "test"},
    )
    with (tmp_path / "table1_traits_composition_contrasts.tsv").open(
        encoding="utf-8", newline=""
    ) as handle:
        exported = list(csv.DictReader(handle, delimiter="\t"))
    assert exported[0]["display_status"] == "drawn"


def test_triangle_legend_corpus_total_glyph_key_and_masked_columns(tmp_path: Path) -> None:
    site_hit_feces = CompositionResult(
        SITE_COMPOSITION,
        "Feces",
        None,
        "facultatively_aerobic",
        FAC,
        TESTED,
        10,
        10,
        2,
        mean_contrast_z=0.3,
        p_value=0.001,
        q_value=0.002,
    )
    site_hit_saliva = replace(site_hit_feces, body_site="Saliva")
    evidence = Table1Evidence(
        traits=TRAIT_ORDER,
        composition=[site_hit_feces, site_hit_saliva],
        support=None,
        enrichment=None,
    )
    marks = evidence_marks(evidence)
    assert "\u25b2 higher share in increased signatures" in marks.column_legend
    assert "\u25bc higher share in decreased signatures" in marks.column_legend

    base = _matrix()
    masked_vals = [[None, None, *row[2:]] for row in base.values]
    masked_matrix = replace(base, values=masked_vals, row_clusters=[1, 2], mark_no_signal=True)
    fig = build_figure(
        masked_matrix, None, guild_order=TRAIT_ORDER, colorscales=SCALES, evidence=marks
    )
    glyphs = [a for a in fig.layout.annotations if a.text in COLUMN_MARK_GLYPH.values()]
    assert glyphs == []
    grey_flags = [list(row) for row in masked_matrix.sampled_no_signal]
    grey_flags[-1][0] = True
    grey_matrix = replace(masked_matrix, sampled_no_signal=grey_flags)
    for show_grey in (True, False):
        write_evidence_tables(
            evidence,
            tmp_path,
            "visibility",
            display_status=lambda cell: cell_display_status(grey_matrix, cell),
            site_drawn=lambda site: site in grey_matrix.body_sites,
            visible_columns=visible_columns(grey_matrix, mark_no_signal=show_grey),
            provenance={},
        )
        with (tmp_path / "visibility_composition_contrasts.tsv").open() as handle:
            feces = next(
                row for row in csv.DictReader(handle, delimiter="\t") if row["body_site"] == "Feces"
            )
        assert feces["display_status"] == (SITE_DRAWN if show_grey else TRAIT_NOT_DRAWN)
        grey_fig = build_figure(
            grey_matrix,
            None,
            guild_order=TRAIT_ORDER,
            colorscales=SCALES,
            evidence=marks,
            mark_no_signal=show_grey,
        )
        assert len(
            [a for a in grey_fig.layout.annotations if a.text in COLUMN_MARK_GLYPH.values()]
        ) == int(show_grey)
    subtitle = str(fig.layout.title.text).replace("<br>", " ")
    assert (
        "Drawn here: 0 triangles. Across the corpus, among the displayed traits, "
        "2 site-trait contrasts meet the rule." in subtitle
    )


@pytest.mark.parametrize(
    ("flags", "host_filter", "host_note"),
    [
        ([], "human_only", "paired profiles from human hosts"),
        (
            ["--include-non-human"],
            "all_hosts",
            "paired profiles without a host restriction (--include-non-human)",
        ),
    ],
)
def test_cli_host_filter_matches_provenance_and_shift_subtitle(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    flags: list[str],
    host_filter: str,
    host_note: str,
) -> None:
    from plotly import graph_objects as go

    profiles_tsv, experiments_tsv = corpus
    exp_lines = experiments_tsv.read_text(encoding="utf-8").splitlines()
    exp_lines[-1] = exp_lines[-1].replace("Homo sapiens", "Mus musculus")
    experiments_tsv.write_text("\n".join(exp_lines) + "\n", encoding="utf-8")

    titles: dict[str, str] = {}

    def capture_title(figure: Figure, path: str, **_kwargs: object) -> None:
        titles[Path(path).name] = str(figure.layout.title.text).replace("<br>", " ")

    monkeypatch.setattr(go.Figure, "write_image", capture_title)
    output = tmp_path / "maps"
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(profiles_tsv),
            "--experiments-input",
            str(experiments_tsv),
            "--full-dump-input",
            str(tmp_path / "no_dump.csv"),
            "--output-dir",
            str(output),
            *flags,
        ],
    )
    assert table1_trait_maps.main() == 0
    prov = json.loads(
        (output / "table1_traits_evidence_provenance.json").read_text(encoding="utf-8")
    )
    assert prov["human_only"] is (host_filter == "human_only")
    assert prov["host_filter"] == host_filter
    assert set(prov["input_sha256"]) >= {"profile_input", "experiments_input"}
    subtitle = titles["table1_traits_direction_shift.png"]
    assert host_note in subtitle
    assert "pinned" not in subtitle
    assert "KG-Microbe" not in subtitle


@pytest.mark.parametrize(
    ("custom", "declared", "vintage", "source"),
    [
        ("neither", False, "2020-01-01", "repository default"),
        ("profiles", False, None, "unknown"),
        ("experiments", False, None, "unknown"),
        ("both", False, None, "unknown"),
        ("both", True, "2025-04-06", "user-declared dump"),
    ],
)
def test_table1_dump_attribution(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    custom: str,
    declared: bool,
    vintage: str | None,
    source: str,
) -> None:
    """A local default must never date explicitly supplied tables (#2844)."""
    from plotly import graph_objects as go

    profiles, experiments = corpus
    default = tmp_path / "default.csv"
    default.write_text("# BugSigDB 2020-01-01, License: fixture\n")
    supplied = tmp_path / "supplied.csv"
    supplied.write_text("# BugSigDB 2025-04-06, License: fixture\n")
    monkeypatch.setattr(table1_trait_maps, "DEFAULT_PROFILE_PATH", profiles)
    monkeypatch.setattr(table1_trait_maps, "DEFAULT_EXPERIMENTS_PATH", experiments)
    monkeypatch.setattr(table1_trait_maps, "DEFAULT_FULL_DUMP_PATH", default)
    titles: dict[str, str] = {}

    def capture(figure: Figure, path: str, **_kwargs: object) -> None:
        titles[Path(path).name] = str(figure.layout.title.text)

    monkeypatch.setattr(go.Figure, "write_image", capture)
    output = tmp_path / "maps"
    argv = ["table1-trait-maps", "--output-dir", str(output)]
    if custom in {"profiles", "both"}:
        argv.extend(["--profile-input", str(profiles)])
    if custom in {"experiments", "both"}:
        argv.extend(["--experiments-input", str(experiments)])
    if declared:
        argv.extend(["--full-dump-input", str(supplied)])
    monkeypatch.setattr("sys.argv", argv)
    assert table1_trait_maps.main() == 0
    provenance = json.loads((output / "table1_traits_evidence_provenance.json").read_text())
    identity = json.loads((output / "corpus_identity.json").read_text())
    for record in (identity, provenance):
        assert record["bugsigdb_vintage"] == vintage
        assert record["bugsigdb_vintage_source"] == source
    if vintage is None:
        assert "full_dump_input" not in provenance["input_sha256"]
    else:
        expected = supplied if declared else default
        assert (
            provenance["input_sha256"]["full_dump_input"]
            == hashlib.sha256(expected.read_bytes()).hexdigest()
        )
    assert "table1_traits_direction_shift.png" in titles
    assert "table1_traits_condition_body_site_heatmap.png" in titles
    for title in titles.values():
        assert (vintage or "vintage unknown") in title
        assert source in title
        if custom != "neither":
            assert "2020-01-01" not in title


def test_core_run_without_bound_ora_profiles_rejects_sibling_lookup(
    tmp_path: Path,
) -> None:
    pairs: list[Pair] = [
        ("s1", "e1", "Asthma", "Feces"),
        ("s2", "e1", "Asthma", "Feces"),
    ]
    profiles = _profiles(pairs)
    keys = [(p.study_id, p.experiment_id, p.inc_dec) for p in profiles]
    profiles_tsv = tmp_path / "study_trait_profiles_wide.tsv"
    header = ["study_id", "experiment_id", "inc_dec", *COLUMNS]
    lines = ["\t".join(header)]
    for key in keys:
        lines.append("\t".join([*key, *(["2"] * len(COLUMNS))]))
    profiles_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
    _write_ora_inputs(tmp_path, keys)
    matched = _write_matched_enrichment(
        tmp_path / "matched.tsv", keys, total_profiles_input=len(keys)
    )
    # With allow_sibling_ora_lookup=False (core-run mode) and no bound ora_profiles_path, raises!
    with pytest.raises(ValueError, match=r"study_trait_profiles_ora_wide\.tsv"):
        build_evidence(
            profiles,
            profiles_tsv,
            TABLE1_TRAITS,
            enrichment_results=matched,
            allow_sibling_ora_lookup=False,
        )


def test_core_run_cli_records_both_profile_cohorts_with_enrichment(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fixture = REPO_ROOT / "tests/fixtures/workflow"
    nodes = (fixture / "merged-kg_nodes.tsv").read_text()
    edges = (fixture / "merged-kg_edges.tsv").read_text()
    for name, column in TABLE1_COLUMNS.items():
        if column == FAC:
            continue  # The unmodified fixture already supplies this trait.
        predicate, separator, term = column.partition("|")
        if not separator:
            predicate, term = "biolink:has_phenotype", column
        nodes += f"{term}\tbiolink:PhenotypicQuality\t{name}\n"
        edges += f"{name}\tNCBITaxon:300\t{predicate}\t{term}\tfixture:annotation\n"
    kg_nodes, kg_edges = tmp_path / "nodes.tsv", tmp_path / "edges.tsv"
    kg_nodes.write_text(nodes)
    kg_edges.write_text(edges)
    run = execute_workflow(
        REPO_ROOT / "workflows/bugsigdb_core.yaml",
        {"raw_dump": fixture / "full_dump.csv", "kg_nodes": kg_nodes, "kg_edges": kg_edges},
        tmp_path / "core",
        OPERATIONS,
        validator=validate_execution_product,
        repository_root=REPO_ROOT,
    )
    results = tmp_path / "all.tsv"
    producer = runpy.run_path(str(REPO_ROOT / "scripts/trait_enrichment.py"))["main"]
    producer(
        [
            "--core-run",
            str(run.manifest_path),
            "--output",
            str(tmp_path / "enrichment.txt"),
            "--all-results-output",
            str(results),
            "--fdr",
            "--fdr-scope",
            "global",
        ]
    )

    def render(_data: object, path: Path, *_args: object, **_kwargs: object) -> Path:
        path.write_bytes(b"rendered fixture")
        return path

    for renderer in ("write_figure", "write_body_site_panels", "write_shift_figure"):
        monkeypatch.setattr(table1_trait_maps, renderer, render)
    out = tmp_path / "maps"
    args = [
        "table1-trait-maps",
        "--core-run",
        str(run.manifest_path),
        "--output-dir",
        str(out),
        "--min-studies",
        "1",
        "--min-site-conditions",
        "1",
    ]
    monkeypatch.setattr("sys.argv", [*args, "--enrichment-results", str(results)])
    assert table1_trait_maps.main() == 0
    ora_path = out / "table1_traits_ora_core_consumption.json"
    ora = verify_consumer_record(ora_path)
    count_path = out / "core_consumption.json"
    count = verify_consumer_record(count_path)
    for filename in ("corpus_identity.json", "table1_traits_evidence_provenance.json"):
        assert (
            json.loads((out / filename).read_text())["bugsigdb_vintage_source"] == "verified core"
        )
    assert ora.cohort == "Homo sapiens"
    assert "ora_profiles" in ora.product_ids
    assert count.cohort == "all"
    assert "count_profiles" in count.product_ids
    assert str(ora_path.resolve()) in {item.path for item in count.outputs}
    bundle = open_core_bundle(Path(run.manifest_path))
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(bundle.path("count_profiles")),
            "--experiments-input",
            str(bundle.path("experiments")),
            "--output-dir",
            str(out),
        ],
    )

    def assert_raw_run_preserves_outputs() -> None:
        before = {path.name: path.read_bytes() for path in out.iterdir()}
        with pytest.raises(ValueError, match="fresh output directory"):
            table1_trait_maps.main()
        assert {path.name: path.read_bytes() for path in out.iterdir()} == before

    raw_args = list(sys.argv)
    assert_raw_run_preserves_outputs()
    for sidecar in (ora_path, ora_path.with_suffix(".coverage.tsv")):
        backup = sidecar.rename(tmp_path / sidecar.name)
        assert_raw_run_preserves_outputs()
        backup.rename(sidecar)
    original_count = count_path.read_bytes()
    saved_ora = ora_path.rename(tmp_path / "saved-ora.json")
    monkeypatch.setattr("sys.argv", args)
    ora_path.mkdir()
    with pytest.raises(ValueError, match="regular file"):
        table1_trait_maps.main()
    assert count_path.read_bytes() == original_count
    ora_path.rmdir()
    ora_path.symlink_to(saved_ora)
    with pytest.raises(ValueError, match="symlink"):
        table1_trait_maps.main()
    assert count_path.read_bytes() == original_count
    ora_path.unlink()
    saved_ora.rename(ora_path)
    assert table1_trait_maps.main() == 0
    assert not ora_path.exists()
    assert not ora_path.with_suffix(".coverage.tsv").exists()
    assert str(ora_path.resolve()) not in {
        item.path for item in verify_consumer_record(count_path).outputs
    }
    # #2836 covers the original count-only receipt, with neither ORA file.
    assert count_path.with_suffix(".coverage.tsv").is_file()
    monkeypatch.setattr("sys.argv", raw_args)
    assert_raw_run_preserves_outputs()
