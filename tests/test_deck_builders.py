"""The selected-figure deck builders in scripts/ (#556, #573)."""

import csv
import hashlib
import importlib.util
import itertools
import json
import re
import shutil
from collections.abc import Iterator
from dataclasses import replace
from pathlib import Path
from types import ModuleType
from typing import Any

import pandas as pd
import pytest

from mtp.table1_directions import ALL_STUDIES, CODES, ORIENTED, populations
from mtp.table1_directions import CELLULOSE as CELLULOSE_TRAIT

REPO = Path(__file__).resolve().parents[1]
CELLULOSE = REPO / "data" / "analysis" / "cellulose_decr"


def _load(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / f"{name}.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


deck = _load("build_slide_deck")
plates = _load("generate_tufte_plates")

COMMIT = "0123456789" * 4


# --------------------------------------------------------------------------- deck


@pytest.mark.parametrize(
    ("recorded", "expected"),
    [(COMMIT, COMMIT), (f"{COMMIT}+dirty", None), ("unrecorded", None), ("", None), (None, None)],
)
def test_cellulose_slides_link_only_a_clean_drawing_commit(
    tmp_path: Path, recorded: str | None, expected: str | None
) -> None:
    """A branch name moves and a modified tree has no commit to link (#556)."""
    figures = tmp_path / deck.CELLULOSE_DIR / "figures"
    figures.mkdir(parents=True)
    record = {"code_commit": recorded} if recorded != "" else {}
    (figures / "figures_provenance.json").write_text(json.dumps(record))
    assert deck.cellulose_revision(tmp_path) == expected


def test_cellulose_slides_carry_their_revision() -> None:
    caption = {"title": "t", "takeaway": "a", "caveat": "c", "evidence": "x.tsv"}
    captions = {"figures": {"figures/fig1_x.svg": caption}, "statements": {}}
    (slide,) = deck.cellulose_decr_slides(captions, "figures", "Appendix", "Marcin", COMMIT)
    assert slide["link_ref"] == COMMIT
    assert COMMIT[:12] in slide["source_note"]
    (slide,) = deck.cellulose_decr_slides(captions, "figures", "Appendix", "Marcin", None)
    assert slide["link_ref"] is None
    assert "no revision is linked" in slide["source_note"]


def test_stamp_names_the_drawing_commit_of_cellulose_figures() -> None:
    cellulose = "data/analysis/cellulose_decr/figures/fig1_x.svg"
    rerun = {"figure_file_path": "trait-visualization/x.png", "commit": deck.COMMIT}
    assert deck.revision_stamp(rerun) == f"Rerun revision {deck.SHORT_COMMIT}"
    drawn = {"figure_file_path": cellulose, "commit": COMMIT}
    assert deck.revision_stamp(drawn) == f"Figures drawn at {COMMIT[:12]}"
    unpinned = {"figure_file_path": cellulose, "commit": ""}
    assert deck.revision_stamp(unpinned) == "Figures drawn without a clean commit"


def test_plate_slides_stamp_the_drawing_commit() -> None:
    plate = {
        "figure_file_path": f"{deck.PLATES_DIR}tufte_plate2.png",
        "commit": deck.COMMIT,
        "code_commit": COMMIT,
    }
    assert deck.revision_stamp(plate) == (
        f"Rerun revision {deck.SHORT_COMMIT} · plates drawn at {COMMIT[:12]}"
    )
    assert deck.revision_stamp({**plate, "code_commit": ""}).endswith(
        "plates drawn without a clean commit"
    )


def test_figure_folders_match_whole_names() -> None:
    base = "data/analysis/cellulose_decr"
    assert f"{base}/figures/a.svg".startswith(deck.CELLULOSE_FIGURES)
    assert f"{base}/figures_graphical/a.svg".startswith(deck.CELLULOSE_FIGURES)
    assert not f"{base}/figures_tufte/a.svg".startswith(deck.CELLULOSE_FIGURES)
    assert f"{base}/figures_tufte/a.svg".startswith(deck.UNLINKED_FIGURES)
    assert not f"{base}/figures_extra/a.svg".startswith(deck.UNLINKED_FIGURES)


def test_cellulose_provenance_replaces_a_carried_over_record() -> None:
    """Records from the source YAML named a generator and tables that do not exist (#556)."""
    record = {
        "figure_id": "fig_slide_146",
        "generator_script_path": "data/analysis/cellulose_decr/plot_cellulose_decr_figures.py",
        "just_recipe": "uv run python data/analysis/cellulose_decr/plot_cellulose_decr_figures.py",
        "command_series": ["uv run python data/analysis/cellulose_decr/plot_cellulose_decr.py"],
        "pipeline_step_ids": [],
        "upstream_raw_inputs": ["data/raw/merged-kg_nodes.tsv"],
        "input_data_files": ["data/analysis/cellulose_decr/cellulose_decr_core17_taxa.tsv"],
        "input_data_sha256s": [],
        "methods_doc_path": "data/analysis/cellulose_decr/EXECUTIVE_SUMMARY.md",
    }
    deck.cellulose_figure_provenance(record, {"pairwise_jaccard_significance.tsv": "f" * 64})
    assert record["figure_id"] == "fig_slide_146"
    assert record["generator_script_path"] == "src/mtp/cellulose_decr/figures.py"
    assert record["just_recipe"] == "just cellulose-decr-figures"
    assert record["command_series"][-3:] == [
        "just contrast-orientation",
        "just cellulose-decr",
        "just cellulose-decr-figures",
    ]
    assert record["input_data_files"] == [
        "data/analysis/cellulose_decr/pairwise_jaccard_significance.tsv"
    ]
    assert record["input_data_sha256s"] == ["f" * 64]
    assert record["methods_doc_path"] == "methods/cellulose_decr.md"
    # `just taxa-trait-matrix` reads both KG files from data/kg-microbe (#609).
    assert record["upstream_raw_inputs"] == [
        "data/raw/full_dump.csv",
        "data/kg-microbe/merged-kg_nodes.tsv",
        "data/kg-microbe/merged-kg_edges.tsv",
    ]
    text = json.dumps(record)
    for stale in ("plot_cellulose_decr", "core17", "EXECUTIVE_SUMMARY", "data/raw/merged-kg"):
        assert stale not in text


def _paired(label: str, q: object, mean: float, **extra: str) -> dict[str, str]:
    return {
        "trait_label": label,
        "study_q_value": str(q),
        "study_mean_increased_minus_decreased": str(mean),
        **extra,
    }


def test_plate_two_text_reads_the_stratum_tables() -> None:
    pooled = [
        _paired("cellulose catabolic process GO:0030245", 0.01, -0.2),
        _paired("coccus shaped METPO:1000668", 0.02, 0.3),
        _paired("anaerobic METPO:1000603", 0.5, -0.4),
        _paired("euryhaline METPO:1000627", 0.04, 0.1),
        _paired("arsenate reduction arsenate_reduction", 0.03, 0.2),
        _paired("aerobic METPO:1000602", 0.01, 0.25),
    ]
    feces = [_paired("x X:1", 0.01, 0.1), _paired("y Y:1", 0.2, 0.1)]
    metrics = {"paired_contrasts": {"pooled": pooled, "feces": feces}}
    assert deck.paired_contrast_text(metrics) == (
        "Of 6 traits tested pooled, 5 pass study-level BH q ≤ 0.05 (1 in Feces): in 1 the "
        "annotation z-score is higher in decreased signatures (mean Δz < 0: cellulose catabolic "
        "process); in 4 it is higher in increased signatures (Δz > 0), led by coccus shaped, "
        "aerobic and arsenate reduction."
    )
    assert deck.paired_contrast_title(metrics) == (
        "Tufte Plate II: 5 traits pass study-level BH pooled, by direction and body site"
    )
    untested_pooled = [
        *pooled,
        _paired(
            "tied T:1",
            1.0,
            0.0,
            study_p_value="",
            study_test_status="all_tied",
        ),
    ]
    assert deck.paired_contrast_text(
        {"paired_contrasts": {"pooled": untested_pooled, "feces": feces}}
    ) == (
        "Of 7 traits in the pooled study BH family (1 not tested), 5 pass study-level BH q ≤ "
        "0.05 (1 in Feces): in 1 the annotation z-score is higher in decreased signatures "
        "(mean Δz < 0: cellulose catabolic process); in 4 it is higher in increased signatures "
        "(Δz > 0), led by coccus shaped, aerobic and arsenate reduction."
    )


def test_plate_two_text_edge_cases() -> None:
    """One side empty, one trait, a missing q and a zero mean Δz (#608)."""
    pooled = [_paired("aerobic METPO:1000602", 0.01, 0.25), _paired("x X:1", "", -0.3)]
    metrics = {"paired_contrasts": {"pooled": pooled, "feces": []}}
    assert deck.paired_contrast_text(metrics) == (
        "Of 1 trait tested pooled, 1 passes study-level BH q ≤ 0.05 (0 in Feces): in 1 the "
        "annotation z-score is higher in increased signatures (Δz > 0), led by aerobic."
    )
    level = {"paired_contrasts": {"pooled": [_paired("z Z:1", 0.01, 0.0)], "feces": []}}
    assert deck.paired_contrast_text(level).endswith(": in 1 the mean Δz is 0.")
    none = {"paired_contrasts": {"pooled": [_paired("z Z:1", 0.5, 0.2)], "feces": []}}
    assert deck.paired_contrast_text(none) == (
        "Of 1 trait tested pooled, 0 pass study-level BH q ≤ 0.05 (0 in Feces)."
    )
    # A literal NaN q is not a test, and one passing trait "passes" (#617).
    nan = {"paired_contrasts": {"pooled": [*pooled, _paired("n N:1", "NaN", 0.2)], "feces": []}}
    assert deck.paired_contrast_text(nan).startswith("Of 1 trait tested pooled, 1 passes")
    assert deck.paired_contrast_title(metrics).startswith("Tufte Plate II: 1 trait passes")
    # Slide 5 names a compound as Plate II does.
    raffinose = _paired("raffinose CHEBI:16634", 0.01, -0.2, trait="METPO:2000006|CHEBI:16634")
    compound = {"paired_contrasts": {"pooled": [raffinose], "feces": []}}
    assert "(mean Δz < 0: raffinose (carbon source))" in deck.paired_contrast_text(compound)


NITRATE = "METPO:2000103|pathways:nitrate_reduction"


def _nitrate(t: float, p: float, q: float, studies: int) -> list[dict[str, str]]:
    return [
        _paired(
            "nitrate reduction nitrate_reduction",
            q,
            t / 10,
            trait=NITRATE,
            study_t_statistic=str(t),
            study_p_value=str(p),
            study_count=str(studies),
        )
    ]


@pytest.mark.parametrize(
    ("saliva", "expected"),
    [
        (
            (-2.30, 0.0252, 0.979),
            "Saliva's nitrate reduction has the opposite sign to Feces' at a nominal p only "
            "(t = -2.30, nominal p = 0.025, q = 0.98 over 1 saliva test; Feces t = +3.97, "
            "q = 0.0013 over 1 feces test)",
        ),
        ((2.5, 0.001, 0.01), "the same sign as Feces' at BH q ≤ 0.05"),
        ((-1.0, 0.32, 0.99), "the opposite sign to Feces' without reaching nominal p ≤ 0.05"),
    ],
)
def test_plate_two_caveat_reads_saliva_and_feces(
    saliva: tuple[float, float, float], expected: str
) -> None:
    """A nominal saliva sign is not headlined as a site difference (#607, #1558)."""
    metrics = {
        "paired_contrasts": {
            "feces": _nitrate(3.97, 8.04e-5, 0.00126, 594),
            "feces_excluded": _nitrate(-1.14, 0.256, 0.994, 365),
            "saliva": _nitrate(*saliva, 55),
        }
    }
    caveat = deck.paired_contrast_caveat(metrics)
    assert caveat.startswith("Without Feces (365 studies), 0 of 1 trait pass study BH q ≤ 0.05")
    assert expected in caveat
    assert caveat.endswith("and no test compares the two sites.")

    multi_metrics = {
        "paired_contrasts": {
            "feces": [
                *_nitrate(3.97, 8.04e-5, 0.00126, 594),
                _paired(
                    "aerobic METPO:1000602", 0.01, 0.2, trait="METPO:1000602", study_count="594"
                ),
                _paired("coccus METPO:1000668", 0.5, 0.1, trait="METPO:1000668", study_count="594"),
                _paired("unrun U:1", "NaN", 0.0, trait="U:1", study_count="594"),
                _paired(
                    "padded F:1",
                    1.0,
                    0.0,
                    trait="F:1",
                    study_count="594",
                    study_p_value="1.0",
                    study_test_status="not_tested",
                ),
            ],
            "feces_excluded": [
                *_nitrate(-1.14, 0.256, 0.994, 365),
                _paired(
                    "padded E:1",
                    1.0,
                    0.0,
                    trait="E:1",
                    study_count="365",
                    study_p_value="1.0",
                    study_test_status="not_tested",
                ),
            ],
            "saliva": [
                *_nitrate(-2.30, 0.0252, 0.979, 55),
                _paired("aerobic METPO:1000602", 0.4, 0.1, trait="METPO:1000602", study_count="55"),
                _paired("unrun U:1", "NaN", 0.0, trait="U:1", study_count="55"),
                _paired(
                    "padded P:1",
                    1.0,
                    0.0,
                    trait="P:1",
                    study_count="55",
                    study_p_value="1.0",
                    study_test_status="not_tested",
                ),
                _paired(
                    "padded P:2",
                    1.0,
                    0.0,
                    trait="P:2",
                    study_count="55",
                    study_p_value="NaN",
                ),
            ],
        }
    }
    multi_caveat = deck.paired_contrast_caveat(multi_metrics)
    # The producer fills a missing study p with 1 before BH, so the padded traits stay in the
    # family the q was computed over; they are counted and flagged (#1568, #1586, #1589).
    assert multi_caveat.startswith(
        "Without Feces (365 studies), 0 of 2 traits (1 not tested) pass study BH q ≤ 0.05;"
    )
    assert "nominal p = 0.025, q = 0.98 over 4 saliva tests, 2 not tested;" in multi_caveat
    assert "Feces t = +3.97, q = 0.0013 over 4 feces tests, 1 not tested)" in multi_caveat
    assert "in Saliva (55 studies), 0 of 4 (2 not tested)." in multi_caveat


def test_plate_two_caveat_needs_the_nitrate_rows() -> None:
    metrics = {
        "paired_contrasts": {
            "feces": _nitrate(3.97, 8.04e-5, 0.00126, 594),
            "feces_excluded": _nitrate(-1.14, 0.256, 0.994, 365),
            "saliva": [],
        }
    }
    with pytest.raises(ValueError, match="saliva paired-contrast table needs one"):
        deck.paired_contrast_caveat(metrics)


def test_plate_five_text_names_the_exceptions() -> None:
    """Fecal strata are not all aerobe-up; the slide says which are not (#610)."""

    def stratum(condition: str, site: str, score: float, rank: float) -> dict[str, str]:
        return {
            "condition": condition,
            "body_site_display": site,
            "aerobe_up_anaerobe_down_score": str(score),
            "rank_score": str(rank),
        }

    rows = [
        stratum("C", "Lower airway / lung", 0.97, 2.0),
        stratum("D", "Oral cavity / dental", -1.01, 1.5),
        stratum("A", "Feces", 1.18, 3.0),
        stratum("B", "Feces", -0.51, 1.0),
        stratum("E", "Feces", 0.1, 0.5),
    ]
    assert deck.oxygen_switch_text({"oxygen_switch": rows}) == (
        "Of the 4 strata shown, 1 of 2 fecal strata score aerobe-up / anaerobe-down and 1 of 2 "
        "other strata score anaerobe-up / aerobe-down. The exceptions: B · Feces -0.51 and "
        "C · Lower airway / lung +0.97."
    )
    clean = {"oxygen_switch": [rows[2], rows[1]]}
    assert "exceptions" not in deck.oxygen_switch_text(clean)
    # The selection follows rank_score, not the table's row order (#617).
    up = [stratum(f"U{i}", "Feces", 0.5, float(i)) for i in range(12)]
    chosen = deck.oxygen_switch_strata(up)
    assert [r["condition"] for r in chosen] == [f"U{i}" for i in range(11, 1, -1)]
    only_other = {"oxygen_switch": [rows[1]]}
    assert deck.oxygen_switch_text(only_other) == (
        "Of the 1 stratum shown, 1 of 1 other stratum scores anaerobe-up / aerobe-down."
    )


def _model(coefficient: float, p: float) -> dict[str, str]:
    return {
        "coefficient": str(coefficient),
        "ci_low": str(coefficient - 0.46),
        "ci_high": str(coefficient + 0.46),
        "p_value": str(p),
    }


@pytest.mark.parametrize(
    ("model", "positive", "verdict"),
    [
        (
            (0.4098, 0.08004),
            (0.1859, 0.0553),
            "a PD-specific direction is not shown at nominal p < 0.05.",
        ),
        ((0.41, 0.01), (0.19, 0.02), "a PD-specific direction is shown at nominal p < 0.05."),
        ((0.41, 0.01), (0.19, 0.2), "is shown at nominal p < 0.05 for one measure only."),
        ((-0.41, 0.04), (0.19, 0.2), "points the other way."),
    ],
)
def test_pd_direction_caveat_quotes_the_clustered_model(
    model: tuple[float, float], positive: tuple[float, float], verdict: str
) -> None:
    """The figure's title says direction-specific; the clustered model decides (#590, #608,
    #1430, #1566)."""
    caveat = deck.pd_direction_caveat(_model(*model), _model(*positive))
    assert "(pd_cellulose_interaction_model.tsv, 2 nominal tests shown)" in caveat
    assert "of its" not in caveat
    assert f"{model[0]:+.2f} cellulose z" in caveat
    assert f"nominal p = {deck.p_text(model[1])}" in caveat
    assert f"nominal p = {deck.p_text(positive[1])}" in caveat
    assert "the share of profiles with cellulose z > 0" in caveat
    assert verdict in caveat
    assert ", p = " not in caveat
    assert "at p < 0.05" not in caveat

    eight_rows = [_model(0.1, 0.2) for _ in range(6)] + [_model(*model), _model(*positive)]
    caveat_eight = deck.pd_direction_caveat(_model(*model), _model(*positive), eight_rows)
    assert "(pd_cellulose_interaction_model.tsv, 2 of its 8 nominal tests shown)" in caveat_eight


def test_pd_direction_caveat_gives_the_share_in_percentage_points() -> None:
    """The positive-z outcome is 0/1, so its term is a share, with its interval (#617, #1430)."""
    model = {"coefficient": "0.4098", "ci_low": "-0.0492", "ci_high": "0.8687", "p_value": "0.08"}
    positive = {
        "coefficient": "0.1859",
        "ci_low": "-0.0042",
        "ci_high": "0.3761",
        "p_value": "0.0553",
    }
    caveat = deck.pd_direction_caveat(model, positive)
    assert "(pd_cellulose_interaction_model.tsv, 2 nominal tests shown)" in caveat
    assert "+0.41 cellulose z (95% CI -0.05 to +0.87, nominal p = 0.080)" in caveat
    assert "+18.6 percentage points (95% CI -0.4 to +37.6, nominal p = 0.055)" in caveat


@pytest.mark.parametrize(
    ("unrun", "expected_pos_clause", "expected_z_clause"),
    [
        (
            {
                "coefficient": "",
                "ci_low": "",
                "ci_high": "",
                "p_value": "",
                "p_value_type": "not_tested",
            },
            "and not estimable (not tested) in the share of profiles",
            "is not estimable for cellulose z (not tested), and ",
        ),
        (
            {
                "coefficient": "NaN",
                "ci_low": "NaN",
                "ci_high": "NaN",
                "p_value": "NaN",
                "p_value_type": "not_tested",
            },
            "and not estimable (not tested) in the share of profiles",
            "is not estimable for cellulose z (not tested), and ",
        ),
        (
            {
                "coefficient": "0.2334",
                "ci_low": "0.2334",
                "ci_high": "0.2334",
                "p_value": "",
                "p_value_type": "not_tested",
            },
            "and +23.3 percentage points (CI and test not estimable) in the share of profiles",
            "is +0.23 cellulose z (CI and test not estimable), and ",
        ),
        (
            {
                "coefficient": "0.2334",
                "ci_low": "0.03",
                "ci_high": "0.43",
                "p_value": "NA",
            },
            "and +23.3 percentage points (CI and test not estimable) in the share of profiles",
            "is +0.23 cellulose z (CI and test not estimable), and ",
        ),
        (
            {
                "coefficient": "0.1859",
                "ci_low": "-0.2741",
                "ci_high": "0.6459",
                "p_value": "0.01",
                "p_value_type": "not_tested",
            },
            "and +18.6 percentage points (CI and test not estimable) in the share of profiles",
            "is +0.19 cellulose z (CI and test not estimable), and ",
        ),
        (
            {
                "coefficient": "0.50",
                "ci_low": "",
                "ci_high": "",
                "p_value": "",
                "p_value_type": "not_tested",
            },
            "and +50.0 percentage points (CI and test not estimable) in the share of profiles",
            "is +0.50 cellulose z (CI and test not estimable), and ",
        ),
    ],
)
def test_pd_direction_caveat_excludes_unrun_test_from_count(
    unrun: dict[str, str],
    expected_pos_clause: str,
    expected_z_clause: str,
) -> None:
    """An unrun interaction test is excluded from the nominal test count (#1430, #1560, #1561,
    #1562, #1563, #1566, #1587, #1589)."""
    tested_nonsig = _model(0.4098, 0.08004)
    tested_sig = _model(0.41, 0.01)

    caveat_nonsig = deck.pd_direction_caveat(tested_nonsig, unrun)
    assert "(pd_cellulose_interaction_model.tsv, 1 nominal test shown)" in caveat_nonsig
    assert "of its" not in caveat_nonsig
    assert "nominal p = 0.080" in caveat_nonsig
    assert expected_pos_clause in caveat_nonsig
    assert caveat_nonsig.endswith("so only one measure was tested.")
    assert "nan" not in caveat_nonsig.lower()

    eight_with_one_unrun = [_model(0.1, 0.2) for _ in range(6)] + [tested_nonsig, unrun]
    caveat_seven = deck.pd_direction_caveat(tested_nonsig, unrun, eight_with_one_unrun)
    assert "(pd_cellulose_interaction_model.tsv, 1 of its 7 nominal tests shown)" in caveat_seven

    caveat_sig = deck.pd_direction_caveat(unrun, tested_sig)
    assert "(pd_cellulose_interaction_model.tsv, 1 nominal test shown)" in caveat_sig
    assert expected_z_clause in caveat_sig
    assert "nominal p = 0.010) in the share of profiles" in caveat_sig
    assert caveat_sig.endswith("so only one measure was tested.")

    caveat_none = deck.pd_direction_caveat(unrun, unrun)
    assert "(pd_cellulose_interaction_model.tsv, 0 nominal tests shown)" in caveat_none
    assert "of its" not in caveat_none
    assert "nominal p =" not in caveat_none
    assert "95% CI" not in caveat_none
    assert caveat_none.endswith("so neither measure was tested.")

    caveat_all_untested = deck.pd_direction_caveat(unrun, unrun, [unrun, unrun])
    assert "(pd_cellulose_interaction_model.tsv, 0 nominal tests shown)" in caveat_all_untested
    assert "of its" not in caveat_all_untested

    caveat_zero_n_tests = deck.pd_direction_caveat({**unrun, "n_tests": "0"}, unrun)
    assert "(pd_cellulose_interaction_model.tsv, 0 nominal tests shown)" in caveat_zero_n_tests
    assert "of its" not in caveat_zero_n_tests

    caveat_zero_of_one = deck.pd_direction_caveat(unrun, unrun, [tested_nonsig, unrun, unrun])
    assert "(pd_cellulose_interaction_model.tsv, 0 of its 1 nominal test shown)" in (
        caveat_zero_of_one
    )
    assert not deck._estimable_effect(
        {"coefficient": "0.5", "ci_low": "NaN", "ci_high": "0.6", "p_value": "0.01"}
    )
    assert not deck._estimable_effect(
        {"coefficient": "0.5", "ci_low": "0.4", "ci_high": "NaN", "p_value": "0.01"}
    )


def test_p_values_do_not_round_across_the_threshold() -> None:
    assert deck.p_text(0.08004) == "0.080"
    assert deck.p_text(0.0495) == "0.0495"
    assert deck.p_text(0.04996) == "0.04996"
    assert deck.p_text(0.049999) == "0.049999"
    assert deck.p_text(0.00126) == "0.0013"
    assert deck.p_text(0.979) == "0.98"
    assert deck.signed(-0.004) == "0.0"
    assert deck.signed(18.59) == "+18.6"
    assert deck.signed(-0.004, 2) == "0.00"


def test_plate_records_name_the_plate_script() -> None:
    """The source YAML named a plate script outside the repository (#621)."""
    old_script = "data/derived/figure_review_2026-09-21/slides/generate_tufte_plates.py"
    record = {
        "generator_script_path": old_script,
        "just_recipe": f"python {old_script}",
        "command_series": [*deck.UPSTREAM_COMMANDS, "just analyze", f"uv run python {old_script}"],
    }
    inputs = {"trait-visualization/a.tsv": "aa", "data/derived/b.tsv": "bb"}
    deck.plate_provenance(record, "methods/table1_paired_log_ratios.md", inputs)
    assert record["generator_script_path"] == "scripts/generate_tufte_plates.py"
    assert record["methods_doc_path"] == "methods/table1_paired_log_ratios.md"
    assert record["just_recipe"] == "just figure-review-plates"
    assert record["command_series"][-8:] == [
        "just analyze",
        "just analyze-depletion",
        "just guild-maps",
        "just calibration-report",
        "just contrast-orientation",
        "just cellulose-decr",
        "just cellulose-decr-figures",
        "just figure-review-plates",
    ]
    assert "data/derived/figure_review" not in json.dumps(record)
    assert record["input_data_files"] == list(inputs)
    assert record["input_data_sha256s"] == ["aa", "bb"]
    # A rebuild reads the previous build's record and must not append the recipes again (#639)
    before = json.dumps(record)
    deck.plate_provenance(record, "methods/table1_paired_log_ratios.md", inputs)
    assert json.dumps(record) == before
    # trait-profile-investigation reads what trait-heatmaps writes (#681)
    investigation = {"command_series": ["just trait-profile-investigation", "just analyze"]}
    deck.plate_provenance(investigation, "", {})
    assert investigation["command_series"][:2] == [
        "just trait-heatmaps",
        "just trait-profile-investigation",
    ]


def test_carried_over_records_get_the_current_commands() -> None:
    """The source YAML described the upstream recipes with a nonexistent mtp.cli (#621)."""
    series = [
        "just download  # uv run python -m mtp.cli download",
        "just ingest  # uv run python -m mtp.cli ingest",
        "just study-tsvs  # uv run python -m mtp.cli study-tsvs",
        "just taxa-trait-matrix  # uv run python -m mtp.cli taxa-trait-matrix",
        "just study-trait-profiles  # uv run python -m mtp.cli study-trait-profiles",
        "just analyze  # uv run python -m mtp.cli analyze --mode enrichment",
        "uv run python scripts/x.py",
    ]
    assert deck.current_commands(series) == [
        *deck.UPSTREAM_COMMANDS,
        "just analyze",
        "uv run python scripts/x.py",
    ]
    assert not any("mtp.cli" in command for command in deck.current_commands(series))


def test_plate_slides_link_their_code_at_the_drawing_commit(tmp_path: Path) -> None:
    """The plate script is not in the rerun revision the plates' tables come from (#613)."""
    plates_dir = tmp_path / deck.PLATES_DIR
    plates_dir.mkdir(parents=True)
    assert deck.plate_revision(tmp_path) is None
    (plates_dir / "plates_provenance.json").write_text(json.dumps({"code_commit": COMMIT}))
    assert deck.plate_revision(tmp_path) == COMMIT

    plate = {
        "code_path": "scripts/generate_tufte_plates.py",
        "methods_path": "methods/table1_paired_log_ratios.md",
        "evidence_path": "trait-visualization/x.tsv",
        "code_ref": COMMIT,
    }
    links = deck.slide_links(plate, f"{deck.PLATES_DIR}tufte_plate3.png")
    assert links["code_url"].endswith(f"/blob/{COMMIT}/scripts/generate_tufte_plates.py")
    assert links["methods_url"].endswith(f"/blob/{deck.COMMIT}/methods/table1_paired_log_ratios.md")
    assert links["figure_url"] == "NA"
    assert links["commit"] == deck.COMMIT
    unpinned = deck.slide_links({**plate, "code_ref": None}, "x.png")
    assert unpinned["code_url"] == ""
    assert deck.slide_links({"code_path": "a.py"}, "x.png")["code_url"].endswith(
        f"/blob/{deck.COMMIT}/a.py"
    )


@pytest.mark.parametrize("argv", [["--over"], ["--out", "x"], ["--prov", "x"]])
def test_deck_options_are_never_abbreviated(tmp_path: Path, argv: list[str]) -> None:
    """The recipe's guards match whole option names (#617)."""
    # Every folder is in tmp_path, so a regression cannot rebuild the real deck (#623).
    safe = ["--input-root", str(tmp_path), "--output-dir", str(tmp_path / "slides")]
    safe += ["--provenance-dir", str(tmp_path / "provenance")]
    with pytest.raises(SystemExit) as stopped:
        deck.main([*safe, *argv])
    # argparse's usage error, not a later guard
    assert stopped.value.code == 2


# --------------------------------------------------------------------------- plates


def _cellulose_repo(tmp_path: Path, fragile: str | None) -> Path:
    target = tmp_path / plates.CELLULOSE_DIR
    (target / "figures").mkdir(parents=True)
    for name in ("compartment_direction_interaction.tsv", "cellulose_decr_summary.json"):
        shutil.copy(CELLULOSE / name, target / name)
    if fragile is not None:
        captions = {"figures": {}, "statements": {"fragile": fragile}}
        (target / "figures" / "figure_captions.json").write_text(json.dumps(captions))
    return tmp_path


def test_plate_four_callout_names_definition_dependence_and_fits(tmp_path: Path) -> None:
    """Plate IV stars HIV cellulose, so its callout says when that depends on definitions."""
    fragile = (
        "the HIV result depends on the condition definition (study-level p 0.0020\N{EN DASH}0.18)"
    )
    notes = plates.cellulose_decr_notes(_cellulose_repo(tmp_path, fragile))
    callout = notes["plate4_callout"]
    lines = callout.splitlines()
    assert max(len(line) for line in lines) <= 88
    assert sum(line.startswith("• ") for line in lines) == 3
    joined = " ".join(line.strip() for line in lines)
    assert f"• Cellulose deep-dive: {fragile}" in joined
    assert "OR 13.6, nominal p=1.2e-04" in joined
    assert "disease-vs-healthy studies nominal p=0.0069 (2/56 tests)" in joined
    assert (
        "whole-signature null nominal p=0.19 (mean d_J), nominal p=0.73 (core; 2/5 tests)" in joined
    )
    assert notes["crc_source"] == (
        "CRC cellulose stool vs GI: OR 13.6, nominal p=1.2e-04; "
        "disease-vs-healthy studies nominal p=0.0069 (2/56 tests) (cellulose_decr)."
    )


# The one trait label the plates look up by id: METPO:1000608 unmerged (#2439)
RAW_FACULTATIVE_LABEL = {"METPO:1000608": "facultatively aerobic"}


def test_plate_four_callout_without_definition_dependence(tmp_path: Path) -> None:
    callout = plates.cellulose_decr_notes(_cellulose_repo(tmp_path, ""))["plate4_callout"]
    assert "deep-dive" not in callout
    assert sum(line.startswith("• ") for line in callout.splitlines()) == 2


def test_plate_labels_name_carbon_sources(tmp_path: Path) -> None:
    """A compound's object_name alone names no trait (#607)."""
    columns = tmp_path / plates.TRAIT_COLUMNS
    columns.parent.mkdir(parents=True)
    columns.write_text(
        "column_id\tobject_name\tpredicate_name\n"
        "METPO:2000006|CHEBI:16634\traffinose\tuses as carbon source\n"
        "METPO:2000103|pathways:nitrate_reduction\tnitrate_reduction\tcapable of\n"
        "METPO:1000606\tobligately aerobic\t\n"
    )
    assert plates.trait_labels(tmp_path) == {
        "METPO:2000006|CHEBI:16634": "raffinose (carbon source)",
        "METPO:2000103|pathways:nitrate_reduction": "nitrate reduction",
        "METPO:1000606": "obligately aerobic",
    }


def _facultative_columns(tmp_path: Path, members: str) -> Path:
    columns = tmp_path / plates.TRAIT_COLUMNS
    columns.parent.mkdir(parents=True, exist_ok=True)
    columns.write_text(
        "column_id\tobject_name\tpredicate_name\ttrait_member_ids_json\n"
        f"METPO:1000608\tfacultatively aerobic\t\t{members}\n"
        'METPO:1000606\tobligately aerobic\t\t["METPO:1000606"]\n'
    )
    return tmp_path


def test_plate_labels_name_the_merged_facultative_column(tmp_path: Path) -> None:
    """Plates name METPO:1000608 by its merged meaning, as Plates 1 and 4 do (#2439)."""
    merged = _facultative_columns(
        tmp_path / "merged", '["METPO:1000605","METPO:1000608","METPO:1000612"]'
    )
    raw = _facultative_columns(tmp_path / "raw", '["METPO:1000608"]')
    merged_labels = plates.trait_labels(merged)
    raw_labels = plates.trait_labels(raw)
    assert merged_labels["METPO:1000608"] == "facultative (aerobe or anaerobe)"
    assert merged_labels["METPO:1000606"] == "obligately aerobic"
    assert raw_labels["METPO:1000608"] == "facultatively aerobic"
    assert plates.facultative_is_merged(merged_labels)
    assert not plates.facultative_is_merged(raw_labels)

    assert plates.methods_table1_text(merged_labels) == (
        "• 5 Increased (↑): Facultative (aerobe or anaerobe),\n"
        "  Moderately halophilic, Arsenate reduction, Coccus,\n"
        "  Sphere shaped\n"
        "• 1 Decreased (↓): Cellulose catabolic process\n"
        "  (plus Ecological Composite = meanInc(5) \N{MINUS SIGN} Cellulose)"
    )
    assert plates.methods_table1_text(raw_labels).startswith(
        "• 5 Increased (↑): Facultatively aerobic, Moderately\n"
    )
    # Plate 2 relabels its fixed row text with the column label at draw time
    assert (
        plates.canonical_display("[O₂]  Facultatively aerobic ★", merged_labels["METPO:1000608"])
        == "[O₂]  Facultative (aerobe or anaerobe) ★"
    )


def test_plate_two_rows_must_be_in_the_pooled_table() -> None:
    plates.check_plate_two_rows(["a", "b"], {"a": {}, "b": {}})
    with pytest.raises(ValueError, match=r"missing from the pooled table: \['b'\]"):
        plates.check_plate_two_rows(["a", "b"], {"a": {}})


def test_plates_record_their_drawing_commit_and_inputs(tmp_path: Path) -> None:
    inputs = {"b.png": {"t/y.tsv": "2", "t/x.tsv": "1"}, "a.png": {}}
    outputs = {"b.png": "4", "a.png": "3"}
    legacy = {"old": {"value": 1, "source": "source not found"}}
    path = plates.write_plates_provenance(tmp_path, inputs, COMMIT, outputs, {"n": 17}, legacy)
    assert json.loads(path.read_text()) == {
        "script": "scripts/generate_tufte_plates.py",
        "code_commit": COMMIT,
        "rerun_commit": plates.RERUN_COMMIT,
        "plates": ["a.png", "b.png"],
        "inputs": {"a.png": {}, "b.png": {"t/x.tsv": "1", "t/y.tsv": "2"}},
        "outputs": {"a.png": "3", "b.png": "4"},
        "counts": {"n": 17},
        "legacy_figures": legacy,
    }


def test_methods_plate_two_legacy_counts_name_their_sources() -> None:
    """63,292 and 100,999 are typed into Methods Plate II with no input of the run (#1036):
    the plate labels them legacy and the provenance says where each comes from."""
    figures = plates.LEGACY_ORA_FIGURES
    # 63,292 is marked as having no source; 100,999 is what its source calls it, the
    # depletion calls of a 317-trait run, not "false" depletions (#2562)
    assert {key: f["drawn_as"] for key, f in figures.items()} == {
        "legacy_rollup_enrichments": "63,292 Enrich. (no recorded source)",
        "legacy_rollup_depletion_calls": "100,999 Depl. calls (317 traits)",
    }
    # No committed file holds 63,292; it is not replaced by a guess
    assert figures["legacy_rollup_enrichments"]["source"] == "source not found"
    assert figures["legacy_rollup_enrichments"]["scope"] == "unknown"
    depletions = figures["legacy_rollup_depletion_calls"]
    assert depletions["source"].startswith("c75744aa:data/derived/depletion_summary_top10.txt")
    assert depletions["source_label"] == "Total Depleted Traits across all profiles"
    assert depletions["scope"].startswith("317 traits")
    assert all(f["plate"] == "methods_plate2_three_arm_architecture.png" for f in figures.values())
    # The header claims no date the record cannot support
    assert plates.LEGACY_ORA_HEADER == "Legacy Rollup (not rerun):"
    assert all("False" not in f["drawn_as"] for f in figures.values())


def test_plates_and_deck_cite_one_rerun() -> None:
    """The plate footers and the deck stamps name the same revision (#637)."""
    assert plates.RERUN_COMMIT == deck.COMMIT


def test_plate_inputs_are_recorded_by_root(tmp_path: Path) -> None:
    table = tmp_path / "trait-visualization" / "t.tsv"
    table.parent.mkdir()
    table.write_text("a\tb\n1\t2\n")
    plates.INPUTS_READ.clear()
    plates.read_tsv(table)
    assert plates.input_record(tmp_path) == {
        "trait-visualization/t.tsv": hashlib.sha256(table.read_bytes()).hexdigest()
    }


def test_plate_and_figure_options_are_never_abbreviated(tmp_path: Path) -> None:
    """The recipes' guards match whole option names (#617)."""
    from mtp.cellulose_decr import figures

    with pytest.raises(SystemExit) as stopped:
        figures.parse_args(["--analysis", "/tmp/x"])
    assert stopped.value.code == 2
    with pytest.raises(SystemExit) as stopped:
        plates.main(["--input-root", str(tmp_path), "--output-dir", str(tmp_path), "--code", "x"])
    assert stopped.value.code == 2


def test_plates_need_the_cellulose_captions(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="just cellulose-decr-figures"):
        plates.cellulose_decr_notes(_cellulose_repo(tmp_path, None))


# --------------------------------------------------------------------------- final review


def test_a_missing_table_stops_the_text_that_quotes_it(tmp_path: Path) -> None:
    """An empty table gave slide text such as "the 0-test family" (#639)."""
    with pytest.raises(FileNotFoundError, match="missing"):
        deck.read_tsv(tmp_path / "absent.tsv")


def test_git_blob_id_of_known_content(tmp_path: Path) -> None:
    hello = tmp_path / "hello.txt"
    hello.write_text("hello\n")
    assert deck.git_blob_id(hello) == "ce013625030ba8dba906f756967f9e9ca394464a"


def _trees(tmp_path: Path, entries: dict[str, str], ref: str = COMMIT) -> dict[str, dict[str, str]]:
    folder = tmp_path / "trees"
    folder.mkdir(exist_ok=True)
    listing = "".join(f"100644 blob {blob}\t{name}\0" for name, blob in entries.items())
    (folder / f"{ref}.tree").write_text(listing)
    trees: dict[str, dict[str, str]] = deck.load_git_trees(folder)
    return trees


def test_revision_problems_name_what_differs(tmp_path: Path) -> None:
    """Slides were stamped and linked at a revision whatever the file was (#637)."""
    figure = tmp_path / "figure.png"
    figure.write_text("drawn\n")
    trees = _trees(tmp_path, {"t/figure.png": deck.git_blob_id(figure), "t/old.png": "0" * 40})
    assert deck.revision_problem(trees, COMMIT, "t/figure.png", figure) is None
    assert deck.revision_problem(trees, COMMIT, "t/old.png", figure) == (
        f"differs from {COMMIT[:12]}"
    )
    assert deck.revision_problem(trees, COMMIT, "t/new.png", figure) == (
        f"not committed at {COMMIT[:12]}"
    )
    assert deck.revision_problem(trees, "f" * 40, "t/figure.png", figure) == (
        f"no listing of {'f' * 12}"
    )
    assert deck.revision_problem(trees, None, "t/figure.png", figure) == (
        "drawn without a clean commit"
    )
    assert deck.revision_problem(trees, COMMIT, "t/figure.png", tmp_path / "gone") == "missing"


DRAWN = "d" * 40


def _plate_code(tmp_path: Path) -> Path:
    """A checkout whose plate script imports src/mtp/a.py, which imports src/mtp/b.py, with
    the listing of DRAWN holding the same files, so the plates were drawn by this code."""
    root = tmp_path / "code"
    files = {
        deck.PLATE_SCRIPT: "import json\nfrom mtp.a import x\n",
        "src/mtp/__init__.py": "",
        "src/mtp/a.py": "from mtp.b import y\n\nx = y\n",
        "src/mtp/b.py": "y = 1\n",
        "src/mtp/unused.py": "z = 2\n",
        "pyproject.toml": "[project]\n",
        "uv.lock": "version = 1\n",
    }
    for rel, text in files.items():
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        (root / rel).write_text(text)
    _trees(tmp_path, {rel: deck.git_blob_id(root / rel) for rel in files}, DRAWN)
    return root


def test_plate_code_is_the_script_and_the_mtp_modules_it_imports(tmp_path: Path) -> None:
    root = _plate_code(tmp_path)
    assert deck.plate_code_files(root) == [
        "pyproject.toml",
        deck.PLATE_SCRIPT,
        "src/mtp/__init__.py",
        "src/mtp/a.py",
        "src/mtp/b.py",
        "uv.lock",
    ]
    # The real script imports src/mtp modules, which count as plate code too (#2595).
    real = deck.plate_code_files()
    assert deck.PLATE_SCRIPT in real
    assert "src/mtp/quoted_results.py" in real
    assert {"pyproject.toml", "uv.lock", "src/mtp/__init__.py"} <= set(real)


def test_plate_code_follows_every_import_form(tmp_path: Path) -> None:
    """`from mtp import mod`, relative imports and the package __init__ files that importing
    a submodule runs are plate code too (#2602)."""
    files = {
        deck.PLATE_SCRIPT: "from mtp import a\nfrom mtp.pkg.sub import z, helper_name\n",
        "src/mtp/__init__.py": "",
        "src/mtp/a.py": "",
        "src/mtp/pkg/__init__.py": "from .init_dep import w\n",
        "src/mtp/pkg/init_dep.py": "w = 0\n",
        "src/mtp/pkg/sub.py": "from . import helper\nfrom ..b import y\nz = 1\n",
        "src/mtp/pkg/helper.py": "",
        "src/mtp/b.py": "y = 1\n",
        "src/mtp/unused.py": "",
    }
    for rel, text in files.items():
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text(text)
    assert deck.plate_code_files(tmp_path) == sorted(
        {*deck.PLATE_ENVIRONMENT, *files} - {"src/mtp/unused.py"}
    )


def test_plates_drawn_before_their_code_changed_must_be_redrawn(tmp_path: Path) -> None:
    """Plates whose recorded code_commit predates a change to the plate script or a module
    it imports fail, naming the file and the recipe that redraws them (#2595)."""
    root = _plate_code(tmp_path)
    trees = deck.load_git_trees(tmp_path / "trees")
    record = {"code_commit": DRAWN}
    assert deck.plate_code_problem(record, trees, root) is None
    (root / "src/mtp/b.py").write_text("y = 2\n")
    assert deck.plate_code_problem(record, trees, root) == (
        f"plates drawn at {DRAWN[:12]}, before the last change to src/mtp/b.py; "
        "run `just figure-review-plates`"
    )
    (root / "src/mtp/b.py").write_text("y = 1\n")
    (root / "src/mtp/unused.py").write_text("z = 3\n")
    assert deck.plate_code_problem(record, trees, root) is None
    # A dependency upgrade redraws the plates too (#2604).
    (root / "uv.lock").write_text("version = 2\n")
    assert "before the last change to uv.lock;" in str(deck.plate_code_problem(record, trees, root))
    (root / "uv.lock").write_text("version = 1\n")
    # A module the plate code imports now but did not when the plates were drawn.
    (root / "src/mtp/c.py").write_text("w = 0\n")
    (root / "src/mtp/b.py").write_text("from mtp.c import w\n\ny = 1\n")
    assert "src/mtp/b.py, src/mtp/c.py;" in str(deck.plate_code_problem(record, trees, root))
    assert deck.plate_code_problem({"code_commit": f"{DRAWN}+dirty"}, trees, root) == (
        f"plates drawn by code at {DRAWN}+dirty, not a clean commit; "
        "run `just figure-review-plates`"
    )
    assert deck.plate_code_problem({}, trees, root) == (
        "plates drawn by code at an unrecorded commit, not a clean commit; "
        "run `just figure-review-plates`"
    )
    assert deck.plate_code_problem({"code_commit": "e" * 40}, trees, root) == (
        f"no listing of {'e' * 12}, the commit that drew the plates; "
        "run `just figure-review-plates`"
    )


def test_plate_problems_need_the_rerun_and_unchanged_inputs(tmp_path: Path) -> None:
    code = _plate_code(tmp_path)
    table = tmp_path / "trait-visualization" / "t.tsv"
    table.parent.mkdir()
    table.write_text("a\n1\n")
    sha = hashlib.sha256(table.read_bytes()).hexdigest()
    ignored = tmp_path / "data" / "derived" / "d.tsv"
    ignored.parent.mkdir(parents=True)
    ignored.write_text("b\n2\n")
    inputs = {
        "trait-visualization/t.tsv": sha,
        "data/derived/d.tsv": hashlib.sha256(ignored.read_bytes()).hexdigest(),
    }
    plates_dir = tmp_path / "plates"
    plates_dir.mkdir()
    for name in ("p.png", "p.svg"):
        (plates_dir / name).write_text(name)
    outputs = {
        name: hashlib.sha256((plates_dir / name).read_bytes()).hexdigest()
        for name in ("p.png", "p.svg")
    }
    record = {
        "rerun_commit": deck.COMMIT,
        "code_commit": DRAWN,
        "plates": ["p.png"],
        "inputs": {"p.png": inputs},
        "outputs": outputs,
    }
    trees = _trees(tmp_path, {"trait-visualization/t.tsv": deck.git_blob_id(table)}, deck.COMMIT)
    assert deck.plate_problems(tmp_path, record, trees, None, plates_dir, code) == {}
    # A gitignored input is checked against the recorded hash only.
    ignored.write_text("changed\n")
    assert deck.plate_problems(tmp_path, record, trees, None, plates_dir, code) == {
        "p.png": ["data/derived/d.tsv: changed since the plate was drawn"]
    }
    other = {**record, "rerun_commit": COMMIT}
    assert deck.plate_problems(tmp_path, other, trees, None, plates_dir, code) == {
        "p.png": [f"plates drawn for rerun {COMMIT[:12]}, not {deck.SHORT_COMMIT}"]
    }
    # Plates drawn before their code changed fail before their inputs are checked (#2595).
    (code / deck.PLATE_SCRIPT).write_text("import json\nfrom mtp.a import x  # new\n")
    assert deck.plate_problems(tmp_path, record, trees, None, plates_dir, code) == {
        "p.png": [
            f"plates drawn at {DRAWN[:12]}, before the last change to {deck.PLATE_SCRIPT}; "
            "run `just figure-review-plates`"
        ]
    }


def test_plates_must_record_their_inputs_and_be_the_plates_drawn(tmp_path: Path) -> None:
    """A plate record written before #637, or a plate overwritten after drawing, is a
    problem before anything is written, not a crash after (#637)."""
    plates_dir = tmp_path / "plates"
    plates_dir.mkdir()
    for name in ("p.png", "p.svg"):
        (plates_dir / name).write_text(name)
    code = _plate_code(tmp_path)
    trees = deck.load_git_trees(tmp_path / "trees")
    old = {"rerun_commit": deck.COMMIT, "code_commit": DRAWN, "plates": ["p.png"]}
    assert deck.plate_problems(tmp_path, old, trees, None, plates_dir, code) == {
        "p.png": ["no inputs recorded", "PNG: no hash recorded", "SVG: no hash recorded"]
    }
    drawn = {"p.png": "0" * 64, "p.svg": hashlib.sha256(b"p.svg").hexdigest()}
    record = {**old, "inputs": {"p.png": {}}, "outputs": drawn}
    assert deck.plate_problems(tmp_path, record, trees, None, plates_dir, code) == {
        "p.png": ["PNG: not the plate that was drawn"]
    }


def test_gitignored_outputs_are_not_checked_against_a_revision() -> None:
    assert deck.committed("trait-visualization/x.tsv")
    assert deck.committed("data/analysis/cellulose_decr/pairwise_jaccard_significance.tsv")
    assert not deck.committed("data/derived/x.tsv")
    assert not deck.committed("data/analysis/cellulose_decr/figures/figure_captions.json")
    # A file the revision does commit under data/derived is checked (#637).
    assert deck.committed("data/derived/x.tsv", {"data/derived/x.tsv": "0" * 40})


def test_unverified_slides_say_so() -> None:
    row = {"figure_file_path": "trait-visualization/x.png", "commit": deck.COMMIT}
    assert deck.revision_stamp({**row, "unverified": "x.png: differs"}).endswith("NOT VERIFIED")
    assert "NOT VERIFIED" not in deck.revision_stamp({**row, "unverified": ""})


def _root(tmp_path: Path) -> Path:
    root = tmp_path / "root"
    root.mkdir()
    return root


def _same_classifier(root: Path) -> None:
    """The contrast classifier this checkout's cellulose_decr tables were built on."""
    provenance = REPO / "data/analysis/cellulose_decr/cellulose_decr_provenance.json"
    version = json.loads(provenance.read_text())["contrast_classifier_version"]
    contrasts = root / plates.CONTRAST_PROVENANCE
    contrasts.parent.mkdir(parents=True)
    contrasts.write_text(json.dumps({"classifier_version": version}))


def _deck_args(tmp_path: Path, root: Path) -> list[str]:
    return [
        "--input-root",
        str(root),
        "--output-dir",
        str(tmp_path / "slides"),
        "--provenance-dir",
        str(tmp_path / "provenance"),
    ]


def test_deck_refuses_to_replace_a_deck(tmp_path: Path) -> None:
    root = _root(tmp_path)
    existing = tmp_path / "slides" / "selected_figures_v6.html"
    existing.parent.mkdir()
    existing.write_text("old deck")
    with pytest.raises(SystemExit, match="--overwrite"):
        deck.main(_deck_args(tmp_path, root))
    assert existing.read_text() == "old deck"


def test_deck_needs_git_listings_or_a_review_build(tmp_path: Path) -> None:
    root = _root(tmp_path)
    with pytest.raises(SystemExit, match="--allow-unverified"):
        deck.main(_deck_args(tmp_path, root))
    assert not (tmp_path / "slides").exists()


def test_plates_refuse_to_replace_plates(tmp_path: Path) -> None:
    root = _root(tmp_path)
    out = tmp_path / "plates"
    out.mkdir()
    (out / "old.png").write_bytes(b"old")
    with pytest.raises(SystemExit, match="--overwrite"):
        plates.main(["--input-root", str(root), "--output-dir", str(out)])
    assert (out / "old.png").read_bytes() == b"old"


def test_a_failed_plate_run_drops_the_old_record(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """New plates must not sit beside the previous run's commit and inputs (#621)."""
    root = _root(tmp_path)
    _same_classifier(root)
    out = tmp_path / "plates"
    out.mkdir()
    (out / "plates_provenance.json").write_text("{}")

    def fail(_repo: Path, _out: Path) -> Path:
        raise RuntimeError("plate failed")

    monkeypatch.setattr(plates, "build_methods_plate1", fail)
    with pytest.raises(RuntimeError, match="plate failed"):
        plates.main(["--input-root", str(root), "--output-dir", str(out), "--overwrite"])
    assert not (out / "plates_provenance.json").exists()


def _oxygen_rows() -> list[dict[str, str]]:
    rows = []
    for index, (score, rank) in enumerate(
        [(0.9, 1.0), (0.5, 9.0), (0.25, 5.0), (0.21, 5.0), (0.19, 50.0), (-0.16, 2.0)]
        + [(-0.9 + i / 100, 1.0) for i in range(12)]
        + [(0.3 + i / 100, float(i)) for i in range(12)]
    ):
        rows.append(
            {
                "condition": f"c{index}",
                "body_site_display": "Feces" if index % 2 else "Saliva",
                "aerobe_up_anaerobe_down_score": str(score),
                "rank_score": str(rank),
            }
        )
    return rows


def test_slide_eight_and_plate_five_select_the_same_strata() -> None:
    """Slide 8's text is worded from the strata Plate V draws (#639)."""
    rows = _oxygen_rows()
    up, down = plates.plate5_strata(rows)
    assert deck.oxygen_switch_strata(rows) == up + down
    assert len(up) == 10
    assert len(down) == 10


def test_plate_p_values_do_not_round_across_the_threshold() -> None:
    assert plates.fmt_p(0.0496) == "0.0496"
    assert plates.fmt_p(0.04996) == "0.04996"
    assert plates.fmt_p(0.0561) == "0.056"
    assert plates.fmt_p(0.000167) == "1.7e-04"


def _plate_one_tables(halophily_selected: bool) -> tuple[Any, ...]:
    pooled = {
        tid: {
            "q_value": "0.001",
            "study_q_value": "0.002",
            "pair_count": "2335",
            "study_count": "959",
        }
        for tid, *_ in plates.TABLE1_TRAITS
    }
    feces = {
        tid: {"study_q_value": "0.01", "study_count": "594"} for tid, *_ in plates.TABLE1_TRAITS
    }
    sign = {
        label: {
            "bh_q": "0.001",
            "family_size": "6",
            "studies_up": "500",
            "studies_down": "400",
            "studies_tied": "39",
        }
        for _, label, *_ in plates.TABLE1_TRAITS
    }
    cell = {
        "view_key": "individual_conditions_direction_contrast",
        "passes_support": "True",
        "increased_profile_count": "40",
        "decreased_profile_count": "50",
        "body_site_group": "Feces",
    }
    ids = {label: tid for tid, label, *_ in plates.TABLE1_TRAITS}
    contrasts = [
        {
            **cell,
            "trait_id": ids["cellulose catabolic process"],
            "trait_label": "cellulose catabolic process",
            "condition": condition,
            "fisher_q_value": "0.008",
            "selected_after_bh": "True",
        }
        for condition in ("Parkinson's disease", "HIV infection")
    ] + [
        {
            **cell,
            "trait_id": ids["moderately halophilic"],
            "trait_label": "moderately halophilic",
            "condition": "Parkinson's disease",
            "fisher_q_value": "0.026",
            "selected_after_bh": str(halophily_selected),
        },
        {
            **cell,
            "trait_id": ids["coccus shaped"],
            "trait_label": "coccus shaped",
            "condition": "Aging",
            "passes_support": "False",
            "fisher_q_value": "0.007",
            "selected_after_bh": "False",
        },
    ]
    # Every Table 1 trait in the contrast table, which the plate requires (#2436)
    contrasts += [
        {
            **cell,
            "trait_id": tid,
            "trait_label": label,
            "condition": "Aging",
            "passes_support": "False",
            "fisher_q_value": "0.5",
            "selected_after_bh": "False",
        }
        for tid, label, *_ in plates.TABLE1_TRAITS
        if tid not in {row["trait_id"] for row in contrasts}
    ]
    wilcoxon = [
        {
            "trait_id": tid,
            "trait": label,
            "condition": "Parkinson's disease",
            "q_value": q,
            "paired_study_count": n,
            "selected_after_bh": "False",
        }
        for (tid, label, *_), q, n in zip(
            plates.TABLE1_TRAITS,
            ["0.6", "0.5", "0.4", "0.3", "0.2", "0.0561"],
            ["3", "45", "9", "9", "9", "45"],
            strict=True,
        )
    ]
    return pooled, feces, sign, contrasts, wilcoxon


def test_plate_one_counts_survivors_from_its_tables() -> None:
    """Plate I claimed survivors its own tables do not have (#636)."""
    summary = plates.plate1_summary(*_plate_one_tables(halophily_selected=True))
    assert summary["survivors"] == [6, 6, 6, 6, 2, 0]
    # 4 cells, and an unsupported one for each of the other 3 Table 1 traits
    assert summary["m"] == [6, 6, 6, 6, 7, 6]
    assert summary["wilcoxon_studies"] == (3, 45)
    # An unsupported cell's q is not plotted as the trait's best Scale 5 result.
    assert summary["points"]["METPO:1000668"][4] == 1.0
    assert plates.plate1_subtitle(summary) == (
        "All 6 pass Scales 1\N{EN DASH}4; 2 pass Scale 5 (cellulose: HIV, PD; halophily: PD); "
        "none passes Scale 6 (lowest q = 0.056, halophily in PD)"
    )
    unselected = plates.plate1_summary(*_plate_one_tables(halophily_selected=False))
    assert unselected["survivors"][4] == 1


def test_plate_one_names_a_shared_lowest_wilcoxon_q() -> None:
    """BH gave six cells q = 0.079 and the plate named the first in table order (#2550)."""
    pooled, feces, sign, contrasts, wilcoxon = _plate_one_tables(halophily_selected=True)
    halophily = next(r for r in wilcoxon if r["trait"] == "moderately halophilic")
    tied = [
        {**halophily, "trait_id": r["trait_id"], "trait": r["trait"], "condition": "COVID-19"}
        for r in wilcoxon
        if r["trait"] == "cellulose catabolic process"
    ]
    rows = [
        {**r, "q_value": "0.079", "p_value": p}
        for r, p in ((tied[0], "0.000977"), (halophily, "0.000207"))
    ] + [r for r in wilcoxon if r is not halophily]
    summary = plates.plate1_summary(pooled, feces, sign, contrasts, rows)
    assert summary["lowest_wilcoxon"] == (0.079, "halophily in PD", 2)
    assert plates.plate1_subtitle(summary).endswith(
        "none passes Scale 6 (lowest q = 0.079, shared by 2 tests; lowest p: halophily in PD)"
    )
    # A lone lowest q reads as before
    lone = plates.plate1_summary(pooled, feces, sign, contrasts, wilcoxon)
    assert lone["lowest_wilcoxon"][2] == 1
    assert plates.plate1_subtitle(lone).endswith("(lowest q = 0.056, halophily in PD)")
    lead, shared = plates.lowest_q_row([{"q_value": "0.1", "p_value": "NA"}, {"q_value": "NA"}])
    assert (lead["q_value"], shared) == ("0.1", 1)
    with pytest.raises(ValueError, match="no tested row"):
        plates.lowest_q_row([{"q_value": "NA"}])


def test_deck_names_a_shared_lowest_pd_network_q() -> None:
    """The PD network lead breaks a q tie on nominal p and says the q is shared (#2550)."""
    covid = {"condition": "COVID-19", "trait": "cellulose catabolic process", "p_value": "9.77e-4"}
    halophily = {
        "condition": "Parkinson's disease",
        "trait": "moderately halophilic",
        "mean_contrast": "0.403",
        "paired_study_count": "15",
        "positive_study_count": "13",
        "negative_study_count": "2",
        "p_value": "2.07e-4",
    }
    rows = [
        {**covid, "q_value": "0.079024321"},
        {**halophily, "q_value": "0.079024321"},
        {"condition": "HIV infection", "trait": "x", "p_value": "1e-5", "q_value": "0.2"},
    ]
    lead, shared = deck.lowest_q_lead(rows)
    assert lead is rows[1]
    assert shared == 2
    metrics = {
        "pd_net_total": 396,
        "pd_net_untested": 0,
        "pd_halo_wilcoxon": rows[1],
        "pd_net_lead": lead,
        "pd_net_lead_shared": shared,
    }
    assert deck.pd_net_lead_tie(metrics, rows[1]) == (
        " on nominal p",
        ", lowest q shared by 2 tests",
    )
    assert deck.pd_net_lead_tie(metrics, rows[0]) == ("", "")
    cover = deck.cover_wilcoxon_text(metrics)
    assert "PD moderately halophilic leads on nominal p (" in cover
    assert cover.endswith("BH q = 0.0790, lowest q shared by 2 tests).")
    alone = {**metrics, "pd_net_lead_shared": 1}
    assert deck.pd_net_lead_tie(alone, rows[1]) == ("", "")
    assert "halophilic leads (" in deck.cover_wilcoxon_text(alone)


def test_plate_one_slide_text_reads_the_tables() -> None:
    pooled = [
        {"trait": tid, "study_q_value": "0.01" if tid != "METPO:1000683" else "0.2"}
        for tid in deck.TABLE1_TRAIT_IDS
    ]
    metrics = {
        "paired_contrasts": {"pooled": pooled},
        "pd_halo_wilcoxon": {"p_value": "0.000167", "q_value": "0.0561"},
        "ind_sig_count": 1,
        "pooled_pairs": 2335,
        "pooled_studies": 959,
        "feces_studies": 602,
        "ind_total_tests": 3144,
        "pd_net_total": 408,
        "ind_conditions": 356,
        "ind_sites": 20,
        "ind_median_studies": 1,
    }
    takeaway, caveat = deck.plate_one_text(metrics)
    assert "602 fecal studies" in takeaway
    assert "408 fecal study Wilcoxon tests run" in takeaway
    assert caveat.startswith("5 of 6 traits pass study-level BH")
    assert "(median 1 study per cell), 1 individual profile cell is selected after BH" in caveat
    assert "nominal Wilcoxon p = 0.00017 (in the 408-test screen; BH q = 0.056)" in caveat

    with_untested = {**metrics, "pd_net_tested": 405, "pd_net_untested": 3}
    u_takeaway, u_caveat = deck.plate_one_text(with_untested)
    assert "405 fecal study Wilcoxon tests run" in u_takeaway
    assert (
        "nominal Wilcoxon p = 0.00017 (in the 408-test screen, 3 not tested; BH q = 0.056)"
        in u_caveat
    )


def test_prior_link_says_when_the_study_is_in_the_corpus() -> None:
    studies = {"28536926": {"publication_year": "2017", "doi": "10.1007/s11427-016-9001-4"}}
    url = "https://pubmed.ncbi.nlm.nih.gov/28536926/"
    assert deck.prior_label(url, studies) == (
        "PubMed 28536926 (2017) · DOI 10.1007/s11427-016-9001-4 · a study in the analysed "
        "corpus (bsdb:28536926)"
    )
    assert deck.prior_label("https://pubmed.ncbi.nlm.nih.gov/1/", studies) == "PubMed 1"


def test_crc_oxygen_split_reads_the_table() -> None:
    rows = [
        {
            "condition": "Colorectal cancer",
            "body_site_display": "Feces",
            "aerobe_up_anaerobe_down_score": "0.683",
        },
        {
            "condition": "Colorectal cancer",
            "body_site_display": "Lower GI tract",
            "aerobe_up_anaerobe_down_score": "-0.793",
        },
    ]
    assert "(Feces +0.68 vs Lower GI tract -0.79)" in deck.crc_oxygen_text(rows)
    assert plates.crc_oxygen_split(rows) == (
        "Feces +0.68 (aerobe↑) vs Lower GI tract -0.79 (anaerobe↑)"
    )
    assert deck.crc_oxygen_text(rows[:1]) == ""
    assert plates.crc_oxygen_split(rows[:1]) == ""


def test_lollipop_title_names_its_profiles() -> None:
    summary = [
        {"increased_profiles": "130", "decreased_profiles": "123"},
        {"increased_profiles": "130", "decreased_profiles": "123"},
    ]
    assert deck.pd_profiles_text({"pd_six_trait_summary": summary}) == (
        "130 increased vs 123 decreased fecal profiles"
    )


def test_slides_are_checked_link_by_link(tmp_path: Path) -> None:
    """Figure, evidence, code and methods links are each checked at their own revision;
    quoted tables at COMMIT (#637)."""
    good = tmp_path / "trait-visualization" / "good.png"
    good.parent.mkdir()
    good.write_text("good")
    stale = tmp_path / "trait-visualization" / "stale.tsv"
    stale.write_text("now")
    tree = {
        "trait-visualization/good.png": deck.git_blob_id(good),
        "trait-visualization/stale.tsv": "0" * 40,
    }
    trees = _trees(tmp_path, tree, deck.COMMIT)
    entry = {
        "figure_file_path": "trait-visualization/good.png",
        "evidence_path": "trait-visualization/stale.tsv",
        "code_path": "scripts/missing.py",
        "methods_path": "methods/missing.md",
    }
    unverified, quoted = deck.check_slides(tmp_path, [entry], trees, [stale])
    assert unverified == {
        "trait-visualization/good.png": [
            ("trait-visualization/stale.tsv", f"differs from {deck.SHORT_COMMIT}"),
            ("scripts/missing.py", f"not committed at {deck.SHORT_COMMIT}"),
            ("methods/missing.md", f"not committed at {deck.SHORT_COMMIT}"),
        ]
    }
    # A code or methods link only has to open: no local copy is compared.
    linked_only = {**entry, "code_path": "trait-visualization/stale.tsv"}
    found, _ = deck.check_slides(tmp_path, [{**linked_only, "evidence_path": ""}], trees, [])
    assert ("trait-visualization/stale.tsv", f"differs from {deck.SHORT_COMMIT}") not in found.get(
        "trait-visualization/good.png", []
    )
    assert quoted == [f"trait-visualization/stale.tsv: differs from {deck.SHORT_COMMIT}"]
    links = deck.slide_links(entry, entry["figure_file_path"])
    checked = deck.verified_links(links, unverified["trait-visualization/good.png"], entry)
    assert checked["figure_url"] == links["figure_url"]
    assert checked["figure_url"] != "NA"
    assert checked["evidence_url"] == "NA"
    assert checked["code_url"] == ""
    assert checked["methods_url"] == ""


# Main links no unmerged code since PR #315's last scripts were ported (#2599, #2634); these
# stand in for one, so the mechanism stays tested
UNMERGED_EXAMPLE_CODE = "scripts/unmerged_example.py"
UNMERGED_EXAMPLE = ("closed PR #999", "9" * 40)


@pytest.fixture
def unmerged_example(monkeypatch: pytest.MonkeyPatch) -> tuple[str, str]:
    monkeypatch.setitem(deck.UNMERGED_CODE, UNMERGED_EXAMPLE_CODE, UNMERGED_EXAMPLE)
    return UNMERGED_EXAMPLE


def test_no_pr315_code_is_linked_or_fetched() -> None:
    """PR #315's scripts were ported, so no slide links them and the deck recipe does not
    fetch PR #315's head for them (#2634)."""
    assert deck.UNMERGED_CODE == {}
    assert not [ref for ref in deck.cited_refs() if ref.startswith("d500113")]


def test_a_slide_not_rerun_is_checked_by_its_figure(
    tmp_path: Path, unmerged_example: tuple[str, str]
) -> None:
    """A figure that unmerged code drew and that is linked must be the pull request's
    committed file (#614)."""
    rel = "trait-visualization/pr_figure.png"
    figure = tmp_path / rel
    figure.parent.mkdir(parents=True)
    figure.write_text("pull request")
    code = UNMERGED_EXAMPLE_CODE
    ref = unmerged_example[1]
    trees = _trees(tmp_path, {rel: deck.git_blob_id(figure), code: "1" * 40}, ref)
    entry: dict[str, Any] = {
        "figure_file_path": rel,
        "code_path": code,
        "methods_path": "",
        "evidence_path": "",
    }
    deck.mark_unmerged(entry)
    assert entry["link_ref"] == entry["code_ref"] == ref
    unverified, _ = deck.check_slides(tmp_path, [entry], trees, [])
    assert unverified == {}
    figure.write_text("main's figure")
    unverified, _ = deck.check_slides(tmp_path, [entry], trees, [])
    assert unverified == {rel: [(rel, f"differs from {ref[:12]}")]}


def test_files_that_differ_stop_the_build_unless_it_is_a_review() -> None:
    assert deck.refuse_or_review([], allow_unverified=False) == []
    with pytest.raises(SystemExit, match="1 files differ"):
        deck.refuse_or_review(["x.png: differs from 402ef5c25b71"], allow_unverified=False)
    assert deck.refuse_or_review(["x.png: differs"], allow_unverified=True) == [
        "1 files differ from the revision their slides cite"
    ]


def test_a_missing_curated_figure_stops_the_build(tmp_path: Path) -> None:
    """A missing plate dropped its slide and moved its results to the next one (#638)."""
    (tmp_path / "a.png").write_text("a")
    items = [{"figure_file_path": "a.png"}, {"figure_file_path": "a.png"}]
    included: set[str] = set()
    placed = deck.placed_slides(items, tmp_path, included, "plate")
    assert [item["figure_file_path"] for item in placed] == ["a.png"]
    assert included == {"a.png"}
    with pytest.raises(FileNotFoundError, match="missing plate"):
        deck.placed_slides([{"figure_file_path": "b.png"}], tmp_path, set(), "plate")


def test_cellulose_figures_must_be_the_ones_drawn(tmp_path: Path) -> None:
    figure = f"{deck.CELLULOSE_DIR}/figures/fig1.svg"
    table = tmp_path / deck.CELLULOSE_DIR / "t.tsv"
    (tmp_path / deck.CELLULOSE_DIR / "figures").mkdir(parents=True)
    (tmp_path / figure).write_text("drawn")
    captions = tmp_path / deck.CELLULOSE_DIR / "figures" / "figure_captions.json"
    captions.write_text("{}")
    table.write_text("t")
    record = {
        "inputs": {"t.tsv": hashlib.sha256(b"t").hexdigest()},
        "outputs": {
            "figures/fig1.svg": hashlib.sha256(b"drawn").hexdigest(),
            "figures/figure_captions.json": hashlib.sha256(b"{}").hexdigest(),
        },
    }
    trees = _trees(tmp_path, {f"{deck.CELLULOSE_DIR}/t.tsv": deck.git_blob_id(table)}, COMMIT)
    assert deck.cellulose_problems(record, [figure], trees, COMMIT, tmp_path) == []
    (tmp_path / figure).write_text("redrawn")
    captions.write_text('{"edited": true}')
    assert deck.cellulose_problems(record, [figure], trees, COMMIT, tmp_path) == [
        f"{figure}: not the file that was drawn",
        f"{deck.CELLULOSE_DIR}/figures/figure_captions.json: not the file that was drawn",
    ]
    old = {**record, "outputs": ["figures/fig1.svg"]}
    assert deck.cellulose_problems(old, [figure], trees, COMMIT, tmp_path) == [
        "the figures' provenance records no output hashes"
    ]


def test_carried_over_hashes_are_refreshed_in_one_format(tmp_path: Path) -> None:
    """Records mixed "path:sha256" with bare hashes, and nothing checked them (#637)."""
    first = tmp_path / "trait-visualization" / "a.tsv"
    first.parent.mkdir()
    first.write_text("a")
    (tmp_path / "trait-visualization" / "b.tsv").write_text("b")
    sha_a = hashlib.sha256(b"a").hexdigest()
    files = ["trait-visualization/a.tsv", "trait-visualization/b.tsv", "trait-visualization/c.tsv"]
    recorded = [f"trait-visualization/a.tsv:{sha_a}", "0" * 64, "1" * 64]
    current, changed = deck.refreshed_hashes(tmp_path, files, recorded)
    assert current == [sha_a, hashlib.sha256(b"b").hexdigest(), "1" * 64]
    assert changed == ["trait-visualization/b.tsv", "trait-visualization/c.tsv"]


def test_slide_three_quotes_the_counts_methods_plate_two_draws() -> None:
    selected = [
        {"all3_concordant": True, "a1_st_q": 0.01, "a3_bh_q": 0.01, "a3_by_q": 0.01},
        {"all3_concordant": True, "a1_st_q": 0.01, "a3_bh_q": 0.01, "a3_by_q": 0.2},
        {"all3_concordant": False, "a1_st_q": 0.01, "a3_bh_q": 0.01, "a3_by_q": 0.01},
        # A Table 1 trait drawn on Plate VII without passing both arms
        {"all3_concordant": True, "a1_st_q": 0.3, "a3_bh_q": 0.01, "a3_by_q": 0.01},
    ]
    assert plates.three_arm_counts(selected) == (2, 1)


def test_plate_five_caveat_and_reason_follow_the_crc_strata_the_table_holds() -> None:
    """Neither claims a CRC split or polarity inversion the table does not hold (#2463)."""

    def crc(site: str, score: str) -> dict[str, str]:
        return {
            "condition": "Colorectal cancer",
            "body_site_display": site,
            "aerobe_up_anaerobe_down_score": score,
            "rank_score": "0",
        }

    feces_only = [*_oxygen_rows(), crc("Feces", "0.63")]
    caveat = deck.plate_five_caveat({"oxygen_switch": feces_only})
    assert "splits" not in caveat
    assert "does not score as both Lower GI tract and Intestinal / GI mucosa" in caveat
    assert "polarity inversion" not in deck.plate_five_selection_reason(feces_only)

    split = [
        *feces_only,
        crc("Lower GI tract", "-0.94"),
        crc("Intestinal / GI mucosa", "-1.03"),
    ]
    caveat = deck.plate_five_caveat({"oxygen_switch": split})
    assert caveat.startswith(
        "Colorectal cancer splits by sampling compartment in O₂ switch score "
        "(Feces +0.63 vs Lower GI tract -0.94). "
    )
    assert "the oxygen-switch table splits into Lower GI tract and Intestinal / GI mucosa" in (
        caveat
    )
    assert "polarity inversion" in deck.plate_five_selection_reason(split)

    # Both strata present but with the same sign: no split and no inversion (#2467)
    same_sign = [*feces_only, crc("Lower GI tract", "0.40"), crc("Intestinal / GI mucosa", "0.2")]
    caveat = deck.plate_five_caveat({"oxygen_switch": same_sign})
    assert not caveat.startswith("Colorectal cancer splits")
    assert deck.crc_oxygen_text(same_sign) == ""
    assert "polarity inversion" not in deck.plate_five_selection_reason(same_sign)


def test_slide_eight_says_whether_the_mucosa_stratum_is_shown() -> None:
    rows = _oxygen_rows()
    assert deck.crc_mucosa_shown({"oxygen_switch": rows}) == (
        "the second is not among the strata shown"
    )
    rows.append(
        {
            "condition": "Colorectal cancer",
            "body_site_display": "Intestinal / GI mucosa",
            "aerobe_up_anaerobe_down_score": "-2.0",
            "rank_score": "1",
        }
    )
    assert deck.crc_mucosa_shown({"oxygen_switch": rows}) == "the second is among the strata shown"


def test_plate_one_callouts_fit_the_plate(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The merged facultative callout ran off the right edge (#2445, #2549)."""
    pooled, feces, sign, contrasts, wilcoxon = _plate_one_tables(halophily_selected=True)
    wilcoxon = _label_facultative(wilcoxon, "trait", MERGED_FACULTATIVE)
    contrasts = _label_facultative(contrasts, "trait_label", MERGED_FACULTATIVE)
    tables = {
        "trait_profile_paired_contrast_trait_stats_pooled.tsv": [
            {"trait": tid, **row} for tid, row in pooled.items()
        ],
        "trait_profile_paired_contrast_trait_stats_feces.tsv": [
            {"trait": tid, **row} for tid, row in feces.items()
        ],
        "table1_traits_direction_shift.tsv": [
            {"trait": label, **row} for label, row in sign.items()
        ],
        "six_shared_trait_condition_body_site_direction_contrasts.tsv": contrasts,
        "pd_condition_taxon_trait_network_condition_trait_tests.tsv": [
            {**r, "q_value": "0.079"} for r in wilcoxon
        ],
    }
    monkeypatch.setattr(plates, "read_tsv", lambda path, **_kw: tables[path.name])
    closed: list[Any] = []
    real_close = plates.plt.close
    monkeypatch.setattr(plates.plt, "close", lambda fig: closed.append(fig))
    monkeypatch.setattr(
        plates.plt.Figure, "savefig", lambda _self, path, *_a, **_kw: Path(path).write_text("ok")
    )
    plates.build_plate1(tmp_path, tmp_path)
    fig = closed.pop()
    try:
        ax_slope = fig.axes[1]
        callouts = [t for t in ax_slope.texts if "q=" in t.get_text()]
        assert len(callouts) == 6
        facultative = next(t for t in callouts if t.get_text().startswith("Facultative"))
        assert facultative.get_text() == "Facultative (aerobe or\nanaerobe) · q=0.079"
        assert all("(q=" not in t.get_text() for t in callouts)
        for check_dpi in (100, 220):
            fig.set_dpi(check_dpi)
            fig.canvas.draw()
            renderer = fig.canvas.get_renderer()
            # The text alone: an annotation's extent also covers its leader line
            boxes = [plates.plt.Text.get_window_extent(t, renderer) for t in callouts]
            for box in boxes:
                assert fig.bbox.x0 <= box.x0
                assert box.x1 <= fig.bbox.x1
            for first, second in itertools.combinations(boxes, 2):
                assert not first.overlaps(second)
    finally:
        real_close(fig)


def test_plate_one_subtitle_grammar_for_one_survivor() -> None:
    summary = plates.plate1_summary(*_plate_one_tables(halophily_selected=False))
    assert "1 passes Scale 5 (cellulose: HIV, PD)" in plates.plate1_subtitle(summary)


# ------------------------------------------- Table 1 traits found by trait id (#2436)

FACULTATIVE = "METPO:1000608"
RAW_FACULTATIVE = "facultatively aerobic"
MERGED_FACULTATIVE = "facultative (aerobe or anaerobe)"


def _label_facultative(rows: list[dict[str, str]], column: str, label: str) -> list[dict[str, str]]:
    return [{**r, column: label} if r.get("trait_id") == FACULTATIVE else r for r in rows]


def test_table1_labels_read_either_policy_label() -> None:
    rows = [{"trait_id": tid, "trait": label} for tid, label, *_ in plates.TABLE1_TRAITS]
    assert plates.table1_labels(rows, "trait", "t")[FACULTATIVE] == RAW_FACULTATIVE
    merged = _label_facultative(rows, "trait", MERGED_FACULTATIVE)
    assert plates.table1_labels(merged, "trait", "t")[FACULTATIVE] == MERGED_FACULTATIVE


@pytest.mark.parametrize(
    "rows",
    [
        # METPO:1000608 is missing
        [
            {"trait_id": tid, "trait": label}
            for tid, label, *_ in plates.TABLE1_TRAITS
            if tid != FACULTATIVE
        ],
        # a label no trait-key policy gives it
        [
            {"trait_id": tid, "trait": "facultatively anaerobic" if tid == FACULTATIVE else label}
            for tid, label, *_ in plates.TABLE1_TRAITS
        ],
        # two labels for one id
        [{"trait_id": tid, "trait": label} for tid, label, *_ in plates.TABLE1_TRAITS]
        + [{"trait_id": FACULTATIVE, "trait": MERGED_FACULTATIVE}],
        # another trait is missing
        [
            {"trait_id": tid, "trait": label}
            for tid, label, *_ in plates.TABLE1_TRAITS
            if tid != "METPO:1000683"
        ],
        # no label column (#2447)
        [{"trait_id": tid} for tid, *_ in plates.TABLE1_TRAITS],
    ],
)
def test_table1_labels_stop_on_a_missing_or_unknown_trait(rows: list[dict[str, str]]) -> None:
    with pytest.raises(ValueError, match="t labels Table 1 trait METPO:10006"):
        plates.table1_labels(rows, "trait", "t")


@pytest.mark.parametrize("table", ["contrasts", "wilcoxon"])
def test_plate_one_stops_on_tables_of_two_policies(table: str) -> None:
    """A table missing a trait, or merged when the other is not, stops Plate 1 (#2436)."""
    pooled, feces, sign, contrasts, wilcoxon = _plate_one_tables(halophily_selected=True)
    column = "trait_label" if table == "contrasts" else "trait"
    merged = {
        "contrasts": contrasts,
        "wilcoxon": wilcoxon,
        table: _label_facultative(
            contrasts if table == "contrasts" else wilcoxon, column, MERGED_FACULTATIVE
        ),
    }
    with pytest.raises(ValueError, match="label Table 1 traits differently"):
        plates.plate1_summary(pooled, feces, sign, merged["contrasts"], merged["wilcoxon"])
    source = "The contrast table" if table == "contrasts" else "The fecal Wilcoxon table"
    missing = {
        "contrasts": contrasts,
        "wilcoxon": wilcoxon,
        table: [r for r in merged[table] if r["trait_id"] != FACULTATIVE],
    }
    with pytest.raises(ValueError, match=f"{source} labels Table 1 trait"):
        plates.plate1_summary(pooled, feces, sign, missing["contrasts"], missing["wilcoxon"])


def test_plate_one_reads_the_merged_facultative_trait_by_id() -> None:
    """Under facultative_union_v1 the raw label found none of its rows (#2436)."""
    pooled, feces, sign, contrasts, wilcoxon = _plate_one_tables(halophily_selected=True)
    contrasts = [
        *contrasts,
        {
            **contrasts[0],
            "trait_id": FACULTATIVE,
            "trait_label": RAW_FACULTATIVE,
            "condition": "Colorectal cancer",
            "fisher_q_value": "0.004",
        },
    ]
    raw = plates.plate1_summary(pooled, feces, sign, contrasts, wilcoxon)
    merged = plates.plate1_summary(
        pooled,
        feces,
        sign,
        _label_facultative(contrasts, "trait_label", MERGED_FACULTATIVE),
        _label_facultative(wilcoxon, "trait", MERGED_FACULTATIVE),
    )
    assert merged["points"] == raw["points"]
    assert merged["survivors"] == raw["survivors"] == [6, 6, 6, 6, 3, 0]
    # Its Wilcoxon q and supported Fisher q, not the 1.0 a missed lookup gave
    assert merged["points"][FACULTATIVE][4:] == [0.004, 0.6]
    assert merged["labels"][FACULTATIVE] == MERGED_FACULTATIVE
    assert "facultative aerobe: CRC" in plates.plate1_subtitle(raw)
    assert f"{MERGED_FACULTATIVE}: CRC" in plates.plate1_subtitle(merged)


def _plate_four(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    label: str,
    *,
    drop_reporter: bool = False,
    contrast_label: str | None = None,
) -> Any:
    """Draw Plate 4 from the committed tables with METPO:1000608 labelled ``label``."""
    closed: list[Any] = []
    monkeypatch.setattr(plates.plt, "close", lambda fig: closed.append(fig))
    monkeypatch.setattr(
        plates.plt.Figure, "savefig", lambda _self, path, *_a, **_kw: Path(path).write_text("ok")
    )
    run = tmp_path / ("raw" if label == RAW_FACULTATIVE else "merged")
    monkeypatch.setattr(plates, "REPO_ROOT", _cellulose_repo(run / "cell_root", "HIV x"))
    (run / "plates").mkdir()
    base_read_tsv = plates.read_tsv
    facultative = {RAW_FACULTATIVE, MERGED_FACULTATIVE}

    def relabelled(path: Path, *, adjusted_ora: bool = False) -> list[dict[str, str]]:
        rows: list[dict[str, str]] = base_read_tsv(path, adjusted_ora=adjusted_ora)
        if path.name == "pd_ecological_reporter_combined_condition_trait_summary.tsv":
            # This table records labels only
            return [
                {**r, "trait": label} if r["trait"] in facultative else r
                for r in rows
                if not (drop_reporter and r["trait"] in facultative)
            ]
        if path.name == "six_shared_trait_condition_body_site_direction_contrasts.tsv":
            return _label_facultative(rows, "trait_label", contrast_label or label)
        if path.name == "pd_condition_taxon_trait_network_condition_trait_tests.tsv":
            return _label_facultative(rows, "trait", label)
        return rows

    monkeypatch.setattr(plates, "read_tsv", relabelled)
    try:
        plates.build_plate4(REPO, run / "plates")
    finally:
        monkeypatch.setattr(plates, "read_tsv", base_read_tsv)
    return closed.pop()


def _figure_text(fig: Any) -> tuple[list[str], list[str]]:
    titles = [ax.get_title(loc) for ax in fig.axes for loc in ("center", "left", "right")]
    cells = [t.get_text() for ax in fig.axes for t in ax.texts]
    return [*titles, *(t.get_text() for t in fig.texts)], cells


def _tick_labels(fig: Any) -> list[str]:
    return [t.get_text() for ax in fig.axes for t in (*ax.get_xticklabels(), *ax.get_yticklabels())]


def test_plate_four_draws_the_merged_facultative_trait(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Plate 4 drew the merged trait's column empty and dropped its lead row (#2436)."""
    raw = _plate_four(tmp_path, monkeypatch, RAW_FACULTATIVE)
    merged = _plate_four(tmp_path, monkeypatch, MERGED_FACULTATIVE)
    try:
        # The same cells, counts and lead rows under either label
        assert _figure_text(merged) == _figure_text(raw)
        raw_ticks, merged_ticks = _tick_labels(raw), _tick_labels(merged)
        assert "Facultatively\naerobic" in raw_ticks
        assert "Facultative\n(aerobe or\nanaerobe)" in merged_ticks
        assert any(t.startswith("PD · Facultatively aerobic") for t in raw_ticks)
        # The merged label wraps, so Panel B's labels stay clear of Panel A (#2549)
        assert "PD · Facultative (aerobe or\nanaerobe) ↑" in merged_ticks
        assert len(merged_ticks) == len(raw_ticks)
        for fig in (raw, merged):
            for check_dpi in (100, 220):
                fig.set_dpi(check_dpi)
                fig.canvas.draw()
                heatmap = fig.axes[0].get_window_extent()
                for label in fig.axes[1].get_yticklabels():
                    assert label.get_window_extent().x0 > heatmap.x1
    finally:
        plates.plt.close(raw)
        plates.plt.close(merged)


def test_plate_four_stops_without_the_reporter_rows(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    with pytest.raises(ValueError, match="ecological-reporter table has no rows"):
        _plate_four(tmp_path, monkeypatch, MERGED_FACULTATIVE, drop_reporter=True)


def test_plate_four_stops_on_tables_of_two_policies(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    with pytest.raises(ValueError, match="label Table 1 traits differently"):
        _plate_four(tmp_path, monkeypatch, MERGED_FACULTATIVE, contrast_label=RAW_FACULTATIVE)


# ------------------------------------------------------------------------ Table 1 text (#579)

FA_CEL = ("facultatively_aerobic", "cellulose_catabolic_process")
CEL_SPH = ("cellulose_catabolic_process", "sphere_shaped")
CEL_ARS = ("cellulose_catabolic_process", "arsenate_reduction")
CEL_HAL = ("cellulose_catabolic_process", "moderately_halophilic")
ALL_PASSING = {FA_CEL, CEL_SPH, CEL_ARS}


def _comparison(
    population: str, studies: int, passing: set[tuple[str, str]], cellulose: tuple[int, int]
) -> list[dict[str, str]]:
    """disease_control_comparison.tsv rows: cellulose shifts down, the other five up, and
    the ``passing`` log-ratios at BY q = 0.01 (the rest 0.3). 20 studies have a zero
    annotation total; the rest are scored or tied in every fraction test."""
    up, down = cellulose
    tested = studies - 20
    rows = []
    for trait in CODES:
        shifted = (up, down) if trait == CELLULOSE_TRAIT else (60, 40)
        rows.append(
            {
                "population": population,
                "comparison": "fraction",
                "numerator": trait,
                "reference": "",
                "population_studies": str(studies),
                "studies_scored": str(sum(shifted)),
                "studies_up": str(shifted[0]),
                "studies_down": str(shifted[1]),
                "studies_tied": str(tested - sum(shifted)),
                "p_value": "4.1302e-06" if trait == CELLULOSE_TRAIT else "0.001",
                "q_value": "0.002",
            }
        )
    for numerator, reference in itertools.combinations(CODES, 2):
        rows.append(
            {
                "population": population,
                "comparison": "log_ratio",
                "numerator": numerator,
                "reference": reference,
                "population_studies": str(studies),
                "studies_scored": "237",
                "studies_up": "96",
                "studies_down": "141",
                "studies_tied": "0",
                "p_value": "0.004",
                "q_value": "0.01" if (numerator, reference) in passing else "0.3",
            }
        )
    return rows


def _signs(oriented: set[tuple[str, str]]) -> dict[str, Any]:
    return populations(
        _comparison(ALL_STUDIES, 959, ALL_PASSING, (333, 441))
        + _comparison(ORIENTED, 592, oriented, (187, 288))
    )


def test_ratio_text_names_what_the_oriented_subset_changes() -> None:
    same = deck.ratio_survivors_text({"table1": _signs(ALL_PASSING)})
    assert same == (
        "3 pairs pass 15-test BY q ≤ 0.05 across all 959 studies (FA/CEL, CEL/SPH and "
        "CEL/ARS) and 3 in the 592 oriented studies"
    )
    added = deck.ratio_survivors_text({"table1": _signs(ALL_PASSING | {CEL_HAL})})
    assert added.endswith(", adding CEL/HAL (96↑:141↓ [40.5%], BY q = 0.010)")
    lost = deck.ratio_survivors_text({"table1": _signs({FA_CEL, CEL_SPH})})
    assert lost.endswith("and 2 in the 592 oriented studies; CEL/ARS does not pass there")


def test_increased_side_caveat_counts_the_pairs_among_them() -> None:
    caveat = deck.increased_side_caveat({"table1": _signs(ALL_PASSING)})
    assert caveat.startswith("None of the 10 pairs among the 5 increased-side traits passes")
    coccus = ("facultatively_aerobic", "coccus_shaped")
    caveat = deck.increased_side_caveat({"table1": _signs(ALL_PASSING | {coccus})})
    assert caveat.startswith("Among the 5 increased-side traits, FA/COC passes BY q ≤ 0.05")


def test_cover_quotes_the_comparison_table() -> None:
    text = deck.cover_table1_text({"table1": _signs(ALL_PASSING)})
    assert text == (
        "Arm 3 study-level Table 1: all 6 traits pass BH q &lt; 0.01 across the 939 studies with "
        "a nonzero annotation total (in the 572 such disease-vs-healthy oriented studies, the "
        "cellulose annotation share is larger in the decreased signature in 288 of 475 scored "
        "studies (60.6%; 97 tied), nominal p = 4.1 \N{MULTIPLICATION SIGN} 10⁻⁶ (one of the 6 "
        "Table 1 sign tests), and 3 log-ratios pass BY q ≤ 0.05: FA/CEL, CEL/SPH and CEL/ARS)"
    )
    signs_five = _signs(ALL_PASSING)
    ori = signs_five[ORIENTED]
    ori_fracs = dict(ori.fractions)
    ori_fracs["coccus_shaped"] = replace(ori_fracs["coccus_shaped"], p_value=float("nan"))
    five_pop = {**signs_five, ORIENTED: replace(ori, fractions=ori_fracs)}
    assert "one of the 5 Table 1 sign tests" in deck.cover_table1_text({"table1": five_pop})


def test_mcnemar_text_labels_its_single_nominal_test() -> None:
    from mtp.quoted_results import McNemar

    test = McNemar(399, 255, 1.56, 1.95e-8)
    assert deck.mcnemar_text({"mcnemar": test}) == (
        "oxygen-guild McNemar OR = 1.560 (399 vs 255 discordant studies, "
        "nominal p = 1.9 \N{MULTIPLICATION SIGN} 10⁻⁸, 1 test)"
    )
    guild_slide = {
        "figure_file_path": "data/derived/guild_maps/guild_condition_body_site_heatmap.png",
        "title": "Oxygen-guild discordance is asymmetric across studies",
        "takeaway": (
            "Discordant study counts are 420 versus 290: paired odds ratio 1.448; "
            "exact McNemar p = 1.21 \N{MULTIPLICATION SIGN} 10⁻⁶."
        ),
        "caveat": "The saved image is an unversioned local output.",
    }
    title, takeaway, _ = deck.update_previous_slide_text(
        {**guild_slide, "title": ""}, {"contrasts_by_key": {}, "mcnemar": test}
    )
    assert title == "Oxygen-guild discordance is asymmetric across studies at nominal p < 0.05"
    assert takeaway == (
        "Discordant study counts are 399 versus 255: paired odds ratio 1.560; "
        "exact McNemar nominal p = 1.9 \N{MULTIPLICATION SIGN} 10⁻⁸, 1 test."
    )
    nonsig_title, _, _ = deck.update_previous_slide_text(
        guild_slide,
        {"contrasts_by_key": {}, "mcnemar": McNemar(260, 240, 260 / 240, 0.40)},
    )
    assert nonsig_title == "Oxygen-guild discordance across studies"
    # The title names its nominal threshold; p = 0.05 itself is not below it (#1701).
    boundary = {
        p: deck.update_previous_slide_text(
            guild_slide, {"contrasts_by_key": {}, "mcnemar": McNemar(300, 240, 1.25, p)}
        )[0]
        for p in (0.0499, 0.05)
    }
    assert boundary == {
        0.0499: "Oxygen-guild discordance is asymmetric across studies at nominal p < 0.05",
        0.05: "Oxygen-guild discordance across studies",
    }


def test_oriented_cellulose_text_reads_both_populations() -> None:
    assert deck.oriented_cellulose_text({"table1": _signs(ALL_PASSING)}) == (
        "the cellulose catabolism annotation share is larger in the decreased signature in "
        "57.0% of scored studies (BH q = 0.0020) and in 60.6% of the oriented ones (nominal p = "
        "4.1e-06, one of the 6 Table 1 sign tests; BH q = 0.0020), BH over the six Table 1 traits"
    )
    signs_five = _signs(ALL_PASSING)
    ori = signs_five[ORIENTED]
    ori_fracs = dict(ori.fractions)
    ori_fracs["coccus_shaped"] = replace(ori_fracs["coccus_shaped"], p_value=float("nan"))
    five_pop = {**signs_five, ORIENTED: replace(ori, fractions=ori_fracs)}
    assert "one of the 5 Table 1 sign tests" in deck.oriented_cellulose_text({"table1": five_pop})


def test_direction_shift_slide_quotes_its_map_and_the_oriented_subset() -> None:
    """The typed 283/465 matched no version of the table (#606)."""
    shift = {
        trait: {
            "trait": trait,
            "trait_label": (
                "facultative (aerobe or anaerobe) (METPO:1000608)"
                if trait == "facultatively_aerobic"
                else f"{trait.replace('_', ' ')} (X:1)"
            ),
            "studies_up": "532" if trait == "facultatively_aerobic" else "333",
            "studies_down": "383" if trait == "facultatively_aerobic" else "441",
            "studies_scored": "915" if trait == "facultatively_aerobic" else "774",
            "share_up": "0.581421" if trait == "facultatively_aerobic" else "0.430233",
            "bh_q": "0.03" if trait == "coccus_shaped" else "5.66164e-06",
        }
        for trait in CODES
    }
    signs = _signs(ALL_PASSING)
    metrics: dict[str, Any] = {
        "table1": signs,
        "table1_shift": shift,
        "contrast_classifier": "contrast-orientation-v4",
    }
    title, takeaway, caveat = deck.direction_shift_text(metrics)
    assert title.startswith("6 of the 6 Table 1 traits shift in one direction")
    assert takeaway.startswith(
        "The facultative (aerobe or anaerobe) share is larger in the increased signature in "
        "532/915 scored studies (58.1%, BH q = 5.7e-06)"
    )
    assert "decreased signature in 441/774 (43.0%↑ / 57.0%↓" in takeaway
    oriented = (
        "572 disease-vs-healthy oriented studies with a nonzero annotation total, not drawn "
        "here, the cellulose share is larger in the decreased signature in 288 of 475 scored "
        "studies (60.6%; 97 tied)"
    )
    assert (
        f"{oriented}, nominal p = 4.1e-06 (one of the 6 Table 1 sign tests), BH q = 0.0020."
        in takeaway
    )
    assert "contrast-orientation-v4" in caveat
    assert "317" not in takeaway + caveat

    ori = signs[ORIENTED]
    ori_fracs = dict(ori.fractions)
    ori_fracs["coccus_shaped"] = replace(ori_fracs["coccus_shaped"], p_value=float("nan"))
    five_metrics = {
        **metrics,
        "table1": {**signs, ORIENTED: replace(ori, fractions=ori_fracs)},
    }
    _, five_takeaway, _ = deck.direction_shift_text(five_metrics)
    assert "one of the 5 Table 1 sign tests" in five_takeaway


def test_sci_writes_out_powers_of_ten() -> None:
    assert deck.sci(4.1302e-06) == "4.1 \N{MULTIPLICATION SIGN} 10⁻⁶"
    assert deck.sci(0.0518) == "0.052"


def test_plate_seven_slide_reads_the_plate_counts() -> None:
    counts = {
        "table1_concordant": 6,
        "screened_traits": 317,
        "three_arm_additional": 11,
        "three_arm_concordant": 17,
        "three_arm_strict_by": 8,
        "ora_inverted": 2,
        "not_concordant": 0,
    }
    assert deck.three_arm_text({"plate_counts": counts}) == (
        "6 of the 6 original Table 1 traits (★) pass all 3 arms with concordant direction; "
        "screening all 317 traits finds 11 more 3-arm-concordant traits (17 in all at study BH "
        "q ≤ 0.05; 8 at strict BY q ≤ 0.05) plus 2 traits whose paired and sign-test "
        "directions agree while ORA points the other way."
    )
    counts["not_concordant"] = 1
    assert deck.three_arm_text({"plate_counts": counts}).endswith(
        "the other way and 1 trait whose arms disagree otherwise."
    )
    # Plates drawn before the counts were recorded say so rather than print a number
    assert deck.three_arm_text({"plate_counts": {}}).startswith("? of the 6 original")


def test_plates_count_plate_seven_groups() -> None:
    def trait(in_t1: bool, concordant: bool, group: str) -> dict[str, Any]:
        return {
            "in_t1": in_t1,
            "all3_concordant": concordant,
            "a1_st_q": 0.01,
            "a3_bh_q": 0.01,
            "group": group,
        }

    selected = [trait(True, True, "table1")] * 5 + [trait(True, False, "table1")]
    selected += [trait(False, True, "concordant")] * 3
    selected += [trait(False, False, "ora_inverted")] * 2
    selected += [trait(False, False, "not_concordant")]
    assert plates.plate_seven_groups(selected) == {
        "table1_traits": 6,
        "table1_concordant": 5,
        "three_arm_additional": 3,
        "ora_inverted": 2,
        "not_concordant": 1,
        "forest_traits": 12,
    }


def test_plate_three_labels_follow_the_table() -> None:
    signs = _signs(ALL_PASSING)
    every, oriented = signs[ALL_STUDIES], signs[ORIENTED]
    cellulose = [(CELLULOSE_TRAIT, trait) for trait in plates.increased_side(every)]
    increased = list(itertools.combinations(plates.increased_side(every), 2))
    assert plates.oriented_cellulose_pairs_text(every, oriented, cellulose) == (
        "Oriented subset: the same 3 of 5 Cellulose pairs pass BY; next CEL/COC at BY q = 0.30"
    )
    assert plates.increased_pairs_text(every, oriented, increased) == (
        "all BY q ≥ 0.30 in both all & oriented"
    )
    signs = _signs(ALL_PASSING | {CEL_HAL})
    assert plates.oriented_cellulose_pairs_text(signs[ALL_STUDIES], signs[ORIENTED], cellulose) == (
        "Oriented subset adds CEL/HAL (4 of 5 Cellulose pairs pass BY)"
    )
    assert plates.survivor_codes(signs[ORIENTED]) == "FA/CEL, CEL/SPH, CEL/ARS, CEL/HAL"


# ----------------------------------------------------------------------- links (#614, #661)


def test_the_table1_maps_move_to_mains() -> None:
    """Every September Table 1 map slide shows the map `just table1-trait-maps` draws on
    main, with the table its text is rebuilt from (#614, #2596)."""
    names = (
        "direction_shift",
        "condition_body_site_heatmap",
        "focus_feces",
        "focus_feces_other",
        "focus_cervical",
        "focus_oral",
    )
    # The maps in the version drawn for the slide's shape (#2637)
    expected = {
        f"methods/figures/table1_traits_{name}.png": (
            "data/derived/table1_traits/table1_traits_direction_shift.png"
            if name == "direction_shift"
            else f"data/derived/table1_map_slides/table1_map_{name}.png"
        )
        for name in names
    }
    assert expected == deck.MOVED_FIGURES
    for september, shown in deck.MOVED_FIGURES.items():
        row = {"figure_file_path": september}
        deck.moved_figure(row)
        assert row["figure_file_path"] == shown
        assert row["code_path"] == (
            "scripts/create_table1_trait_maps.py"
            if "direction_shift" in shown
            else "src/mtp/table1_map_slides.py"
        )
        evidence = (
            "table1_traits_direction_shift.tsv"
            if "direction_shift" in shown
            else "table1_traits_condition_body_site_matrix.tsv"
        )
        assert row["evidence_path"] == f"data/derived/table1_traits/{evidence}"
        for linked in (row["code_path"], row["methods_path"]):
            assert (REPO / linked).exists(), linked
        # The September record follows the slide to main's map
        assert deck.RENAMED_FIGURES[september] == shown
        if shown in deck.TABLE1_MAP_FIGURES:
            assert row["tag"].startswith("Noel · Table 1 trait map · ")
            assert "enrichment" not in row["tag"]


def test_the_table1_maps_are_rerun_on_main() -> None:
    """No slide shows or links PR #173's maps any more (#2596)."""
    entry: dict[str, Any] = {
        "figure_file_path": "data/derived/table1_map_slides/table1_map_focus_oral.png",
        "code_path": "src/mtp/table1_map_slides.py",
    }
    deck.mark_unmerged(entry)
    assert "not_rerun" not in entry
    # PR #173's head is no longer a revision the slides cite
    assert not [ref for ref in deck.cited_refs() if ref.startswith("bf235552")]
    assert set(deck.TABLE1_MAP_FIGURES.values()) == {
        "condition_body_site_heatmap",
        "focus_feces",
        "focus_feces_other",
        "focus_cervical",
        "focus_oral",
    }


def test_relinked_code_and_evidence_are_on_main() -> None:
    """The never-committed create_trait_Heatmaps.py and create_oral_six_trait_heatmap.py
    are replaced by the scripts main runs, with the tables they write (#614)."""
    for linked in (*deck.TRAIT_HEATMAP_CODE.values(), deck.ORAL_HEATMAP_CODE):
        assert (REPO / linked).exists(), linked
    assert (REPO / deck.ORAL_HEATMAP_EVIDENCE).exists()
    for figure in deck.TRAIT_HEATMAP_CODE:
        if "/bsdb-taxa-only/" in figure:
            assert (REPO / figure.replace(".png", "_matrix.tsv")).exists(), figure


def test_unmerged_code_is_linked_at_its_pull_request(unmerged_example: tuple[str, str]) -> None:
    entry: dict[str, Any] = {
        "figure_file_path": "data/derived/unmerged_example.png",
        "code_path": UNMERGED_EXAMPLE_CODE,
    }
    deck.mark_unmerged(entry)
    name, ref = unmerged_example
    assert entry["code_ref"] == ref
    assert entry["not_rerun"] == f"{name} at {ref[:12]}"
    # A gitignored figure is not linked at the pull request, only its code
    assert "link_ref" not in entry
    assert deck.slide_links(entry, entry["figure_file_path"])["code_url"].endswith(
        f"/blob/{ref}/{UNMERGED_EXAMPLE_CODE}"
    )
    row = {"figure_file_path": entry["figure_file_path"], "commit": deck.COMMIT, **entry}
    assert deck.revision_stamp(row) == f"Not rerun on main · code in {name} at {ref[:12]}"
    assert ref in deck.cited_refs()
    merged: dict[str, Any] = {"code_path": deck.ORAL_HEATMAP_CODE}
    deck.mark_unmerged(merged)
    assert "code_ref" not in merged


def test_unmerged_code_is_not_on_main() -> None:
    """Code merged into main is linked and rerun there, not at a pull request."""
    for code in deck.UNMERGED_CODE:
        assert not (REPO / code).exists(), code


def test_a_slide_shows_the_figure_it_records(tmp_path: Path) -> None:
    """A static svg_sources/ copy would show an older image than the PNG (#661)."""
    (tmp_path / "assets").mkdir()
    (tmp_path / "assets_svg").mkdir()
    png = tmp_path / "figure.png"
    png.write_bytes(b"png")
    assert deck.copy_asset(png, tmp_path, 2) == "assets/v6_slide_002_figure.png"
    png.with_suffix(".svg").write_text("<svg/>")
    assert deck.copy_asset(png, tmp_path, 2) == "assets_svg/v6_slide_002_figure.svg"
    assert (tmp_path / "assets/v6_slide_002_figure.png").read_bytes() == b"png"


# ----------------------------------------------------------------- provenance (#615, #622)


def _recipes() -> dict[str, str]:
    recipes: dict[str, str] = deck.justfile_recipes((REPO / "Justfile").read_text("utf-8"))
    return recipes


def test_pipeline_steps_name_real_recipes_and_code() -> None:
    recipes = _recipes()
    seen: set[str] = set()
    for step in deck.PIPELINE_STEPS:
        assert set(step["recipes"]) <= set(recipes), step["step_id"]
        assert (REPO / step["script_or_module"]).exists(), step["script_or_module"]
        assert set(step["prerequisite_step_ids"]) <= seen, step["step_id"]
        seen.add(step["step_id"])
    steps = deck.pipeline_steps()
    assert [step["step_order"] for step in steps] == list(range(1, len(steps) + 1))
    assert steps[3]["command_line"] == "just download-kg && just taxa-trait-matrix"
    assert "recipes" not in steps[0]


def test_recipes_are_found_by_the_code_they_run() -> None:
    by_code = deck.recipes_by_code(_recipes())
    assert by_code["scripts/create_table1_trait_maps.py"] == ["table1-trait-maps"]
    assert by_code["src/mtp/trait_screen.py"] == ["trait-direction-screen"]
    assert by_code[deck.ORAL_HEATMAP_CODE] == [
        "six-shared-trait-heatmaps",
        "oral-six-trait-heatmap",
    ]


def test_command_series_drop_what_no_longer_exists(unmerged_example: tuple[str, str]) -> None:
    recipes = _recipes()
    by_code = deck.recipes_by_code(recipes)
    series = [
        *deck.UPSTREAM_COMMANDS,
        "just trait-profile-investigation  # uv run python scripts/create_trait_Heatmaps.py",
        "uv run python scripts/create_trait_Heatmaps.py",
        "uv run python -m mtp.cli analyze --mode enrichment",
        "just no-such-recipe",
    ]
    assert deck.figure_commands(
        series, "scripts/create_taxa_guild_heatmap.py", recipes, by_code
    ) == [*deck.UPSTREAM_COMMANDS, "just trait-heatmaps"]
    name, ref = unmerged_example
    assert deck.figure_commands(series, UNMERGED_EXAMPLE_CODE, recipes, by_code) == [
        f"# not rerun on main: {UNMERGED_EXAMPLE_CODE} is only in {name}, at {ref}"
    ]


def test_command_series_do_not_repeat_the_drawing_step() -> None:
    recipes = _recipes()
    series = [*deck.UPSTREAM_COMMANDS, "just oral-six-trait-heatmap  # old note"]
    assert deck.figure_commands(
        series, deck.ORAL_HEATMAP_CODE, recipes, deck.recipes_by_code(recipes)
    ) == [
        *deck.UPSTREAM_COMMANDS,
        "just six-shared-trait-heatmaps && just oral-six-trait-heatmap",
    ]


@pytest.mark.usefixtures("unmerged_example")
def test_figure_records_name_their_code_and_existing_steps() -> None:
    recipes = _recipes()
    by_code = deck.recipes_by_code(recipes)
    row = {
        "code_path": "scripts/create_taxa_guild_heatmap.py",
        "figure_file_path": "trait-visualization/taxa_guild_discovery_clustered_heatmap.png",
        "evidence_path": "",
        "methods_path": "",
    }
    rec: dict[str, Any] = {"pipeline_step_ids": ["step_01_download", "step_99_gone"]}
    deck.drawn_provenance(rec, row, recipes, by_code)
    assert rec["generator_script_path"] == row["code_path"]
    assert rec["just_recipe"] == "just trait-heatmaps"
    assert rec["pipeline_step_ids"] == ["step_01_download"]
    unmerged = {**row, "code_path": UNMERGED_EXAMPLE_CODE}
    rec = {"pipeline_step_ids": ["step_01_download"]}
    deck.drawn_provenance(rec, unmerged, recipes, by_code)
    assert rec["just_recipe"].startswith("# not rerun on main")
    assert rec["pipeline_step_ids"] == []


def test_only_recipes_that_run_without_arguments_are_steps() -> None:
    """A command series names steps that run as written (#622): `core-screen run output`
    needs arguments, so it is not one, while defaults and *ARGS are fine."""
    text = (
        'deck_slides := "data/derived/x"\n'
        'set shell := ["bash", "-cu"]\n'
        "\n"
        "# Screen\n"
        "trait-direction-screen *ARGS:\n"
        "\tuv run python -m mtp.trait_screen --code-commit x $*\n"
        "\n"
        "core-screen run output:\n"
        '\tuv run python -m mtp.trait_screen --core-run "{{run}}"\n'
        "\n"
        "[positional-arguments]\n"
        'workflow-check spec="workflows/core.yaml":\n'
        '\tuv run python -m mtp.workflow check "{{spec}}"\n'
        "\n"
        "@quiet:\n"
        "\tuv run python scripts/quiet.py\n"
    )
    recipes = deck.justfile_recipes(text)
    assert set(recipes) == {"trait-direction-screen", "workflow-check", "quiet"}
    assert deck.recipes_by_code(recipes) == {
        "src/mtp/trait_screen.py": ["trait-direction-screen"],
        "src/mtp/workflow.py": ["workflow-check"],
        "scripts/quiet.py": ["quiet"],
    }


def test_exploratory_heatmap_slide_reads_its_manifest() -> None:
    """The September text typed 23 literature matches; after #584 there are 25 (#579)."""
    manifest = {
        "displayed_rows": 30,
        "taxonomic_ranks": ["species", "genus", "family"],
        "displayed_rows_with_literature_reference": 25,
        "literature_bug_sig_direction_agreement_counts": {"agrees": 22, "differs": 3},
        "cells": 180,
        "status_counts": {"mixed": 161, "low support": 12, "dec": 6, "inc": 1},
    }
    taxa = {
        "Escherichia coli": {"increased_profiles": "1", "decreased_profiles": "2"},
        "Escherichia": {"increased_profiles": "9", "decreased_profiles": "2"},
    }
    title, takeaway, caveat = deck.exploratory_heatmap_text(
        {"pd_exploratory": {"manifest": manifest, "taxa": taxa}}
    )
    assert title.startswith("30 PD taxa")
    assert takeaway == (
        "30 taxa across 3 ranks; 25 have a PD literature direction, which agrees with the "
        "BugSigDB direction for 22 and differs for 3. Recurrence: E. coli 1 increased / 2 "
        "decreased; Escherichia 9 increased / 2 decreased."
    )
    assert caveat.startswith("Influence is exploratory, non-additive and non-causal: 7 of 180")
    assert "161 are mixed and 12 low support" in caveat


def test_plate_four_arrows_follow_the_means() -> None:
    assert plates.lead_arrow({"study_weighted_mean_contrast": "-0.677"}) == "↓"
    assert plates.lead_arrow({"study_weighted_mean_contrast": "1.136"}) == "↑"
    assert plates.lead_arrow({"study_weighted_mean_contrast": "NA"}) == ""
    assert plates.lead_arrow({}) == ""


def test_appendix_skips_byte_identical_copies(tmp_path: Path) -> None:
    """Copies of one heatmap under several names became separate slides (#586)."""
    folder = tmp_path / "trait-visualization" / "trait-profile-investigation" / "taxa-coverage"
    folder.mkdir(parents=True)
    for name in ("a_heatmap.png", "b_heatmap.png"):
        (folder / name).write_bytes(b"same image")
    (folder / "c_heatmap.png").write_bytes(b"another image")
    slides = deck.get_remaining_appendix_slides(set(), tmp_path, {})
    assert [Path(slide["figure_file_path"]).name for slide in slides] == [
        "a_heatmap.png",
        "c_heatmap.png",
    ]


# ------------------------------------------------------------- review of #665 (#677-#686)


def test_kept_commands_run_in_pipeline_order() -> None:
    """trait-profile-investigation reads what trait-heatmaps writes (#681)."""
    recipes = _recipes()
    series = ["just trait-profile-investigation", "just analyze", "just trait-heatmaps"]
    by_code = deck.recipes_by_code(recipes)
    assert deck.figure_commands(series, "scripts/create_guild_maps.py", recipes, by_code)[
        -4:-1
    ] == [
        "just trait-heatmaps",
        "just trait-profile-investigation",
        "just analyze",
    ]
    assert deck.step_order("just no-such-recipe") == len(deck.PIPELINE_STEPS)


def test_plate_two_rows_keep_their_group_sign() -> None:
    pooled = {
        "a": {"study_mean_increased_minus_decreased": "0.2"},
        "b": {"study_mean_increased_minus_decreased": "-0.1"},
    }
    plates.check_plate_two_directions([("a", "A", "Redox"), ("b", "B", "Plant glycan ↓")], pooled)
    with pytest.raises(ValueError, match=r"other sign: \['b in Redox at -0.100'\]"):
        plates.check_plate_two_directions([("b", "B", "Redox")], pooled)


def test_pd_split_reads_the_switch_table() -> None:
    """The typed 23 and 32 matched only 402ef5c (#680)."""

    def genus(name: str, inc: str, dec: str) -> dict[str, str]:
        return {
            "taxon_name": name,
            "top_increased_conditions": inc,
            "top_decreased_conditions": dec,
        }

    pd = "Parkinson's disease ({} profiles, 15 studies); Obesity (3 profiles, 2 studies)"
    rows = [
        genus("Bifidobacterium", pd.format(26), "Eczema (8 profiles, 2 studies)"),
        genus("Roseburia", "Glaucoma (5 profiles, 2 studies)", pd.format(33)),
        genus("Lactobacillus", pd.format(16), ""),
        genus("Blautia", "", "COVID-19 (9 profiles, 7 studies); " + pd.format(17)),
        genus("Prevotella", pd.format(4), pd.format(2)),
    ]
    assert plates.pd_split(rows) == (
        "Bifidobacterium (26↑) & Lactobacillus (16↑) vs Roseburia (33↓) & Blautia (17↓)"
    )
    assert plates.pd_split(rows[:1]) == "Bifidobacterium (26↑) vs none"


def test_plate_three_pairs_follow_what_panel_b_draws() -> None:
    """Cellulose on the increased side made ratio(CEL, CEL) raise KeyError (#686)."""
    rows = _comparison(ALL_STUDIES, 959, ALL_PASSING, (441, 333)) + _comparison(
        ORIENTED, 592, ALL_PASSING, (288, 187)
    )
    signs = populations(rows)
    every, oriented = signs[ALL_STUDIES], signs[ORIENTED]
    assert CELLULOSE_TRAIT in plates.increased_side(every)
    others = [trait for trait in every.fractions if trait != CELLULOSE_TRAIT]
    pairs = [(CELLULOSE_TRAIT, trait) for trait in others]
    assert plates.oriented_cellulose_pairs_text(every, oriented, pairs).startswith(
        "Oriented subset: the same 3 of 5 Cellulose pairs pass BY"
    )
    assert plates.increased_pairs_text(every, oriented, []) == "no pairs"
    coccus = ("facultatively_aerobic", "coccus_shaped")
    one = populations(
        _comparison(ALL_STUDIES, 959, ALL_PASSING | {coccus}, (333, 441))
        + _comparison(ORIENTED, 592, ALL_PASSING, (187, 288))
    )
    assert plates.increased_pairs_text(one[ALL_STUDIES], one[ORIENTED], [coccus]) == (
        "FA/COC passes BY in all or oriented"
    )


def test_deck_text_counts_one_trait_and_one_pair() -> None:
    signs = _signs(ALL_PASSING)
    every = signs[ALL_STUDIES]
    fractions = dict(every.fractions)
    for trait in list(fractions)[1:]:
        fractions[trait] = replace(fractions[trait], q_value=0.2)
    single = {**signs, ALL_STUDIES: replace(every, fractions=fractions)}
    assert "1 of the 6 traits passes BH" in deck.cover_table1_text({"table1": single})
    # Two traits on the increased side (FA, COC) leave one pair; none leaves no pair to test
    for trait in list(fractions)[3:]:
        fractions[trait] = replace(fractions[trait], studies_up=10, studies_down=90)
    two = {**signs, ALL_STUDIES: replace(every, fractions=fractions)}
    assert deck.increased_side_caveat({"table1": two}).startswith(
        "The one pair of increased-side traits does not pass BY q ≤ 0.05"
    )
    for trait in list(fractions)[:3]:
        fractions[trait] = replace(fractions[trait], studies_up=10, studies_down=90)
    none = {**signs, ALL_STUDIES: replace(every, fractions=fractions)}
    assert deck.increased_side_caveat({"table1": none}) == (
        "0 Table 1 traits are on the increased side, so no pair among them is tested."
    )


def test_plates_refuse_mixed_contrast_classifiers(tmp_path: Path) -> None:
    """The cellulose_decr notes and the Table 1 text must define disease vs healthy alike
    (#679)."""
    root = _root(tmp_path)
    _same_classifier(root)
    plates.check_classifiers(REPO, root)
    (root / plates.CONTRAST_PROVENANCE).write_text(json.dumps({"classifier_version": "v0"}))
    with pytest.raises(SystemExit, match="Table 1 tables v0"):
        plates.check_classifiers(REPO, root)


def test_appendix_refuses_a_figure_it_cannot_credit(tmp_path: Path) -> None:
    """Any data/derived PNG used to be credited to PR #315's histogram script (#686); no
    PNG is credited to that script now (#2634)."""
    (tmp_path / "data/derived").mkdir(parents=True)
    assert deck.get_remaining_appendix_slides(set(), tmp_path, {}) == []
    unknown = tmp_path / "data/derived/new_figure.png"
    unknown.write_bytes(b"new")
    with pytest.raises(ValueError, match=r"no generator is known for data/derived/new_figure\.png"):
        deck.get_remaining_appendix_slides(set(), tmp_path, {})


@pytest.mark.parametrize(
    ("folder", "suffix"),
    [
        ("taxa-coverage", ""),
        ("taxa-coverage-tier1-2-subject-controls", " (tier 1-2 subject controls)"),
    ],
)
def test_appendix_credits_both_coverage_folders_to_the_coverage_script(
    folder: str, suffix: str, tmp_path: Path
) -> None:
    """The taxa-coverage-548 histograms fell through to the guild-assignment slide (#2419)."""
    figure = (
        tmp_path
        / "trait-visualization/trait-profile-investigation"
        / folder
        / "taxa_profile_distribution_by_rank.png"
    )
    figure.parent.mkdir(parents=True)
    figure.write_bytes(folder.encode())
    (slide,) = deck.get_remaining_appendix_slides(set(), tmp_path, {})
    assert slide["code_path"] == "scripts/create_taxa_coverage_histogram.py"
    assert (
        slide["title"]
        == f"Taxa trait coverage diagnostic{suffix}: taxa profile distribution by rank"
    )
    assert (
        slide["evidence_path"]
        == f"trait-visualization/trait-profile-investigation/{folder}/README.md"
    )


def test_the_svg_a_slide_shows_is_checked_like_its_png(tmp_path: Path) -> None:
    """The deck certified the PNG but showed whatever SVG sat beside it (#684)."""
    png = tmp_path / "trait-visualization" / "map.png"
    png.parent.mkdir()
    png.write_text("png")
    svg = png.with_suffix(".svg")
    svg.write_text("committed svg")
    tree = {
        "trait-visualization/map.png": deck.git_blob_id(png),
        "trait-visualization/map.svg": deck.git_blob_id(svg),
    }
    trees = _trees(tmp_path, tree, deck.COMMIT)
    entry = {"figure_file_path": "trait-visualization/map.png"}
    assert deck.check_slides(tmp_path, [entry], trees, [])[0] == {}
    svg.write_text("an older run's svg")
    unverified, _ = deck.check_slides(tmp_path, [entry], trees, [])
    assert unverified == {
        "trait-visualization/map.png": [
            ("trait-visualization/map.svg", f"differs from {deck.SHORT_COMMIT}")
        ]
    }


def test_carried_over_recipes_survive_their_september_notes() -> None:
    """The source YAML wrote the real recipe as `just trait-heatmaps  # uv run python
    scripts/create_trait_Heatmaps.py`; dropping it by its note left 78 records running
    trait-profile-investigation before trait-heatmaps (#704)."""
    recipes = _recipes()
    by_code = deck.recipes_by_code(recipes)
    series = [
        *deck.UPSTREAM_COMMANDS,
        "just trait-profile-investigation  # uv run python scripts/create_trait_Heatmaps.py",
        "just trait-heatmaps  # uv run python scripts/create_trait_Heatmaps.py",
    ]
    drawn_by_investigation = deck.figure_commands(
        series, "scripts/regenerate_trait_profile_investigation.py", recipes, by_code
    )
    assert drawn_by_investigation[-2:] == [
        "just trait-heatmaps",
        "just trait-profile-investigation",
    ]
    # Before a heatmap trait-heatmaps draws, the investigation is a later step, not an input
    drawn_by_heatmaps = deck.figure_commands(
        series, "scripts/create_taxa_guild_heatmap.py", recipes, by_code
    )
    assert drawn_by_heatmaps == [*deck.UPSTREAM_COMMANDS, "just trait-heatmaps"]


def test_record_gates_are_review_reasons_of_their_own() -> None:
    """The classifier and plate-count gates were worded as differing files (#704)."""
    counts = dict.fromkeys(deck.PLATE_COUNT_KEYS, 1)
    assert deck.record_problems(counts, "v4", "v4") == []
    del counts["forest_traits"]
    found = deck.record_problems(counts, "v3", "v4")
    missing = (
        'the plates record no forest_traits count, so its slides would print "?" (#682); '
        "redraw them with `just figure-review-plates`"
    )
    assert found == [missing, "the cellulose_decr tables use v3 and the Table 1 text v4 (#679)"]
    # Plate II must draw as many study-BH rows as the pooled table has survivors (#2548)
    assert deck.record_problems(counts, "v4", "v4", study_bh_traits=1) == [missing]
    assert deck.record_problems(counts, "v4", "v4", study_bh_traits=28)[1:] == [
        "Plate II draws 1 study-BH rows and the pooled table has 28 study-BH traits (#2548)"
    ]


def test_plates_drawn_before_the_plate_two_fixes_say_to_redraw_them() -> None:
    """Plates drawn at 3815ec0e lack Plate II's counts and carry Plates II's and VII's old
    names; the build says which recipe redraws them (#2563)."""
    counts = {key: 1 for key in deck.PLATE_COUNT_KEYS if not key.startswith("plate2_")}
    old = [
        "tufte_plate1_scale_attenuation_slopegraph.png",
        "tufte_plate2_317_trait_guild_dichotomy.png",
        "tufte_plate7_three_arm_317_trait_concordance.png",
    ]
    found = deck.record_problems(counts, "v4", "v4", plate_files=old)
    assert found == [
        'the plates record no plate2_bh_rows count, so its slides would print "?" (#682); '
        "redraw them with `just figure-review-plates`",
        'the plates record no plate2_comparators count, so its slides would print "?" (#682); '
        "redraw them with `just figure-review-plates`",
        "the plates carry the retired file names tufte_plate2_317_trait_guild_dichotomy.png, "
        "tufte_plate7_three_arm_317_trait_concordance.png, which the slides no longer show "
        "(#2459); redraw them with `just figure-review-plates`",
    ]
    # Plates drawn by the current generator raise neither
    current = [old[0], plates.PLATE2_FILE, plates.PLATE7_FILE]
    full = dict.fromkeys(deck.PLATE_COUNT_KEYS, 1)
    assert deck.record_problems(full, "v4", "v4", plate_files=current) == []


def test_plate_two_selection_reason_states_the_drawn_rows() -> None:
    """The manifest said Plate II shows all 28 study-significant traits; it showed 23 (#2548)."""
    pooled = [
        {"trait": f"t{i}", "study_q_value": q, "study_mean_increased_minus_decreased": "0.1"}
        for i, q in enumerate(["0.01", "0.04", "0.2"])
    ]
    metrics: dict[str, Any] = {
        "paired_contrasts": {"pooled": pooled},
        "plate_counts": {"plate2_comparators": 4},
    }
    assert deck.plate_two_selection_reason(metrics) == (
        "Tufte small-multiples forest plot of all 2 pooled study-BH traits (study q ≤ 0.05) "
        "plus 4 comparators not significant in the pooled study test (study q > 0.05), drawn "
        "in a separate block, across 4 anatomical strata."
    )
    metrics["plate_counts"] = {}
    assert "plus ? not significant in the pooled" in deck.plate_two_selection_reason(metrics)


def test_cover_date_is_the_rerun_records_date(tmp_path: Path) -> None:
    """The cover dates the run by the last commit that changed its record, not by the later
    commit the deck cites for code and tables (#2458, #2603)."""
    from git import Actor, Repo

    record = "docs/record.md"
    who = Actor("Test", "")
    with Repo.init(tmp_path) as repository:
        (tmp_path / "docs").mkdir()
        (tmp_path / record).write_text("run\n")
        repository.index.add([record])
        recorded = repository.index.commit(
            "record", author=who, committer=who, commit_date="Fri, 27 Nov 2026 21:39:17 -0800"
        ).hexsha
        (tmp_path / "code.py").write_text("x = 1\n")
        repository.index.add(["code.py"])
        cited = repository.index.commit(
            "later fix", author=who, committer=who, commit_date="Wed, 02 Dec 2026 15:51:07 -0800"
        ).hexsha
    assert deck.rerun_record_date(cited, record, tmp_path) == "27 November 2026"
    assert deck.rerun_record_date(recorded, record, tmp_path) == "27 November 2026"
    assert deck.cover_date_text(cited, record, tmp_path) == "final rerun recorded 27 November 2026"
    # No record at the cited commit, or no such commit here: the cover names the record.
    assert deck.rerun_record_date(cited, "docs/none.md", tmp_path) is None
    absent = "0" * 40
    assert deck.rerun_record_date(absent, record, tmp_path) is None
    assert deck.cover_date_text(absent, record, tmp_path) == "final rerun, record.md"


def test_the_deck_cites_the_final_rerun_record() -> None:
    """RERUN_RECORD is committed at COMMIT, so the cover can date the run by it (#2603)."""
    from git import Repo
    from git.exc import GitError

    with Repo(str(deck.REPO_ROOT), search_parent_directories=False) as repository:
        try:
            repository.commit(deck.COMMIT).tree[deck.RERUN_RECORD]
        except (GitError, ValueError) as error:
            pytest.skip(f"no {deck.SHORT_COMMIT} to read here ({error!r})")
    assert deck.cover_date_text(deck.COMMIT) == "final rerun recorded 27 November 2026"


def test_scripts_no_drawing_recipe_runs_are_kept() -> None:
    """Only the drawing recipe's own scripts go; another script may be a prerequisite (#716)."""
    recipes = _recipes()
    by_code = deck.recipes_by_code(recipes)
    series = [
        "uv run python scripts/create_guild_maps.py",
        "uv run python scripts/missing_but_named.py",
        "uv run python scripts/create_taxa_guild_heatmap.py",
    ]
    commands = deck.figure_commands(series, "scripts/create_guild_maps.py", recipes, by_code)
    # create_guild_maps.py is what `just guild-maps` runs; the missing script is not valid
    assert commands[-2:] == [
        "uv run python scripts/create_taxa_guild_heatmap.py",
        "just guild-maps",
    ]


def test_pd_six_shared_summary_readers_declare_their_prerequisite() -> None:
    """The PD scripts reading six_shared_trait_summary.tsv need `just six-shared-trait-sankeys`
    before them (#716)."""
    recipes = _recipes()
    by_code = deck.recipes_by_code(recipes)
    series = [
        *deck.UPSTREAM_COMMANDS,
        "just trait-heatmaps",
        "just trait-profile-investigation",
    ]
    for script, recipe in (
        ("scripts/create_pd_cellulose_analysis.py", "just pd-cellulose-analysis"),
        (
            "scripts/create_pd_significant_condition_taxon_trait_network.py",
            "just pd-significant-ecological-network",
        ),
    ):
        row = {
            "code_path": script,
            "figure_file_path": (
                "trait-visualization/trait-profile-investigation/PD-cellulose/x.png"
            ),
            "evidence_path": "",
            "methods_path": "",
        }
        rec: dict[str, Any] = {
            "command_series": list(series),
            "pipeline_step_ids": ["step_09_six_shared_traits", "step_10_pd_cellulose_and_switches"],
            "input_data_files": ["data/derived/study_trait_profiles_wide.tsv"],
        }
        deck.drawn_provenance(rec, row, recipes, by_code)
        assert rec["command_series"][-4:] == [
            "just trait-heatmaps",
            "just trait-profile-investigation",
            "just six-shared-trait-sankeys",
            recipe,
        ]
        assert deck.SIX_SHARED_SUMMARY in rec["input_data_files"]


def test_plate_seven_uses_study_mean_for_arm_one_direction() -> None:
    """Arm 1 tests the study-level mean difference, not the experiment-level one (#716)."""
    arm1 = {
        "t1": {
            "trait_label": "Trait one",
            "study_q_value": "0.01",
            "study_mean_increased_minus_decreased": "-0.12",
            "mean_increased_minus_decreased": "0.08",
        }
    }
    arm2 = {"t1": {"inc_hits": "2", "dec_hits": "9", "hit_rows": "11"}}
    arm3 = {
        "t1": {
            "bh_q_nominal": "0.01",
            "by_q_nominal": "0.02",
            "studies_up": "10",
            "studies_down": "30",
            "share_up": "0.25",
        }
    }
    (trait,) = plates.three_arm_traits(arm1, arm2, arm3, set())
    assert trait["a1_diff"] == pytest.approx(-0.12)
    assert trait["paired_dir"] == "dec"
    assert trait["all3_concordant"] is True


def test_plate_seven_draws_the_screen_exact_interval() -> None:
    """Panel B drew a Wald interval clamped to [31, 73]% beside the screen's exact one
    (#2551)."""
    arm1 = {"t1": {"trait_label": "Trait one", "study_q_value": "0.01"}}
    arm3 = {
        "t1": {
            "bh_q_nominal": "0.01",
            "by_q_nominal": "0.02",
            "studies_up": "40",
            "studies_down": "60",
            "share_up": "0.4",
            "ci_low": "0.303295",
            "ci_high": "0.502791",
        }
    }
    (trait,) = plates.three_arm_traits(arm1, {}, arm3, set())
    assert (trait["ci_low"], trait["ci_high"]) == (0.303295, 0.502791)
    low, high, cut_low, cut_high = plates.plate7_interval(trait)
    assert (low, high) == pytest.approx((30.3295, 50.2791))
    assert (cut_low, cut_high) == (False, False)
    # An interval that leaves the axis is marked, not shortened silently
    wide = {**trait, "ci_low": 0.2, "ci_high": 0.9}
    assert plates.plate7_interval(wide) == (*plates.PLATE7_CI_AXIS, True, True)
    # An interval wholly past one end stops the plate rather than drawing reversed (#2564)
    for past in ({"ci_low": 0.75, "ci_high": 0.8}, {"ci_low": 0.1, "ci_high": 0.2}):
        with pytest.raises(ValueError, match="lies outside Panel B's axis"):
            plates.plate7_interval({**trait, **past})
    del arm3["t1"]["ci_low"]
    (missing,) = plates.three_arm_traits(arm1, {}, arm3, set())
    with pytest.raises(ValueError, match="no ci_low/ci_high for t1"):
        plates.plate7_interval(missing)


def test_plate_seven_names_the_merged_facultative_trait() -> None:
    """The Arm 1 table keeps the raw label; the plate shows the merged one (#2439)."""
    tid = "METPO:1000608"
    arm1 = {
        tid: {
            "trait_label": "facultatively aerobic METPO:1000608",
            "study_q_value": "0.01",
            "study_mean_increased_minus_decreased": "0.2",
        }
    }
    arm2 = {tid: {"inc_hits": "9", "dec_hits": "2", "hit_rows": "11"}}
    arm3 = {
        tid: {
            "bh_q_nominal": "0.01",
            "by_q_nominal": "0.02",
            "studies_up": "30",
            "studies_down": "10",
            "share_up": "0.75",
        }
    }
    merged = {tid: "facultative (aerobe or anaerobe)"}
    raw = {tid: "facultatively aerobic"}
    names = {
        key: plates.three_arm_traits(arm1, arm2, arm3, {tid}, labels=labels)[0]
        for key, labels in (("merged", merged), ("raw", raw), ("none", None))
    }
    assert names["merged"]["label"] == "facultative (aerobe or anaerobe)"
    assert names["raw"]["label"] == "facultatively aerobic"
    assert names["none"]["label"] == "facultatively aerobic"


# --------------------------------------------------------------- Plate 6 & deck coverage (#864)


def _coverage_rank_rows(family_occ_pct: str = "96.4") -> list[dict[str, str]]:
    """Producer-schema rank coverage rows (#858, #956)."""
    return [
        {
            "taxonomic_rank": "species",
            "display_rank": "Species",
            "total_taxa": "2937",
            "trait_bearing_taxa": "1706",
            "zero_trait_taxa": "1231",
            "trait_bearing_pct": "58.1",
            "zero_trait_pct": "41.9",
            "total_occurrences": "15970",
            "trait_bearing_occurrences": "12399",
            "zero_trait_occurrences": "3571",
            "trait_bearing_occurrences_pct": "77.6",
            "zero_trait_occurrences_pct": "22.4",
            "mean_traits_per_taxon": "29.0",
            "median_traits_per_taxon": "18",
        },
        {
            "taxonomic_rank": "genus",
            "display_rank": "Genus",
            "total_taxa": "1260",
            "trait_bearing_taxa": "976",
            "zero_trait_taxa": "284",
            "trait_bearing_pct": "77.5",
            "zero_trait_pct": "22.5",
            "total_occurrences": "17972",
            "trait_bearing_occurrences": "17331",
            "zero_trait_occurrences": "641",
            "trait_bearing_occurrences_pct": "96.4",
            "zero_trait_occurrences_pct": "3.6",
            "mean_traits_per_taxon": "57.2",
            "median_traits_per_taxon": "47",
        },
        {
            "taxonomic_rank": "family",
            "display_rank": "Family",
            "total_taxa": "315",
            "trait_bearing_taxa": "239",
            "zero_trait_taxa": "76",
            "trait_bearing_pct": "75.9",
            "zero_trait_pct": "24.1",
            "total_occurrences": "4685",
            "trait_bearing_occurrences": "4516",
            "zero_trait_occurrences": "169",
            "trait_bearing_occurrences_pct": family_occ_pct,
            "zero_trait_occurrences_pct": "3.6",
            "mean_traits_per_taxon": "91.4",
            "median_traits_per_taxon": "98",
        },
        {
            "taxonomic_rank": "order",
            "display_rank": "Order",
            "total_taxa": "133",
            "trait_bearing_taxa": "109",
            "zero_trait_taxa": "24",
            "trait_bearing_pct": "82.0",
            "zero_trait_pct": "18.0",
            "total_occurrences": "2340",
            "trait_bearing_occurrences": "2294",
            "zero_trait_occurrences": "46",
            "trait_bearing_occurrences_pct": "98.0",
            "zero_trait_occurrences_pct": "2.0",
            "mean_traits_per_taxon": "116.5",
            "median_traits_per_taxon": "133",
        },
        {
            "taxonomic_rank": "class",
            "display_rank": "Class",
            "total_taxa": "60",
            "trait_bearing_taxa": "57",
            "zero_trait_taxa": "3",
            "trait_bearing_pct": "95.0",
            "zero_trait_pct": "5.0",
            "total_occurrences": "1535",
            "trait_bearing_occurrences": "1527",
            "zero_trait_occurrences": "8",
            "trait_bearing_occurrences_pct": "99.5",
            "zero_trait_occurrences_pct": "0.5",
            "mean_traits_per_taxon": "154.0",
            "median_traits_per_taxon": "167",
        },
        {
            "taxonomic_rank": "phylum",
            "display_rank": "Phylum",
            "total_taxa": "45",
            "trait_bearing_taxa": "43",
            "zero_trait_taxa": "2",
            "trait_bearing_pct": "95.6",
            "zero_trait_pct": "4.4",
            "total_occurrences": "4363",
            "trait_bearing_occurrences": "4347",
            "zero_trait_occurrences": "16",
            "trait_bearing_occurrences_pct": "99.6",
            "zero_trait_occurrences_pct": "0.4",
            "mean_traits_per_taxon": "173.4",
            "median_traits_per_taxon": "195",
        },
    ]


def _zero_trait_rows() -> list[dict[str, str]]:
    """Producer-schema zero-trait rows built via diagnose_zero_trait_taxon (#858, #956)."""
    producer = _load("create_taxa_coverage_histogram")
    specs = [
        ("1", "NCBITaxon:1898205", "Clostridiales bacterium", "species", "195", "100", "195"),
        ("2", "NCBITaxon:1940338", "Escherichia/Shigella", "genus", "111", "75", "111"),
        ("3", "NCBITaxon:541000", "Oscillospiraceae", "family", "69", "53", "69"),
        ("4", "NCBITaxon:508215", "Rothia", "genus", "24", "21", "24"),
        ("5", "NCBITaxon:5476", "Candida albicans", "species", "23", "19", "23"),
        ("6", "NCBITaxon:95818", "Candidatus Saccharibacteria", "phylum", "18", "16", "18"),
        ("7", "NCBITaxon:649746", "Enterorhabdus", "genus", "16", "15", "16"),
        ("8", "NCBITaxon:35493", "Streptophyta", "phylum", "14", "11", "14"),
        ("9", "NCBITaxon:81850", "Lactobacillaceae", "family", "12", "12", "12"),
    ]
    # Lineage is explicit; the producer has no default, so missing lineage is
    # never read as bacteria (#957, #1270).
    eukaryota = producer.TaxonomyState("eukaryota", "resolved_root", ("NCBITaxon:2759",))
    bacteria = producer.TaxonomyState("bacteria", "resolved_root", ("NCBITaxon:2",))
    eukaryotic_taxa = {"NCBITaxon:5476", "NCBITaxon:35493"}
    rows: list[dict[str, str]] = []
    for rank_idx, taxon_id, taxon_name, tax_rank, occs, studies, profiles in specs:
        taxonomy = eukaryota if taxon_id in eukaryotic_taxa else bacteria
        cat, rem = producer.diagnose_zero_trait_taxon(taxon_id, taxon_name, tax_rank, taxonomy)
        rows.append(
            {
                "zero_trait_rank": rank_idx,
                "taxon_id": taxon_id,
                "taxon_name": taxon_name,
                "taxonomic_rank": tax_rank,
                "signature_occurrences": occs,
                "study_count": studies,
                "profile_count": profiles,
                "diagnosis_category": cat,
                "suggested_remediation": rem,
            }
        )
    return rows


def _mock_rerun_repo_for_deck(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    rank_rows: list[dict[str, str]],
    zero_rows: list[dict[str, str]],
    matrix_taxa: int = 5829,
    trait_bearing_taxa: int = 3574,
    trait_count: int = 317,
    mediadive_trait_count: int = 2333,
    *,
    strain_rollup: str = "off",
    population: dict[str, Any] | None = None,
    n_profiles: int = 5629,
    n_studies: int = 932,
) -> dict[str, Any]:
    """Run deck.load_rerun_metrics against mocked TSV/JSON inputs (#755, #864, #956, #985, #988)."""
    pop = (
        population
        if population is not None
        else {"host_species": "Homo sapiens", "sequencing_types": ["16S", "WMS"]}
    )
    prov_path = tmp_path / deck.CONTRAST_PROVENANCE
    prov_path.parent.mkdir(parents=True, exist_ok=True)
    prov_path.write_text('{"classifier_version": "v2.0"}\n', encoding="utf-8")
    matrix_path = tmp_path / deck.TRAIT_MATRIX
    matrix_path.parent.mkdir(parents=True, exist_ok=True)
    matrix_path.write_text(
        "taxon_id\ttaxon_name\ttaxonomic_rank\tT0\tmediadive.medium:M0\n"
        + "".join(f"NCBITaxon:{i}\tTaxon {i}\tspecies\t1\t1\n" for i in range(trait_bearing_taxa))
        + "".join(
            f"NCBITaxon:{i}\tTaxon {i}\tspecies\t0\t0\n"
            for i in range(trait_bearing_taxa, matrix_taxa)
        ),
        encoding="utf-8",
    )
    columns_path = tmp_path / deck.TRAIT_COLUMNS
    columns_path.write_text(
        "column_id\n"
        + "".join(f"T{i}\n" for i in range(trait_count))
        + "".join(f"mediadive.medium:M{i}\n" for i in range(mediadive_trait_count)),
        encoding="utf-8",
    )
    comparison_rows = _comparison(ALL_STUDIES, 959, ALL_PASSING, (333, 441)) + _comparison(
        ORIENTED, 592, ALL_PASSING, (187, 288)
    )
    shift_rows = [
        {
            "trait": trait,
            "studies_up": "532" if trait == "facultatively_aerobic" else "333",
            "studies_down": "383" if trait == "facultatively_aerobic" else "441",
            "studies_scored": "915" if trait == "facultatively_aerobic" else "774",
            "share_up": "0.581421" if trait == "facultatively_aerobic" else "0.430233",
            "bh_q": "0.03" if trait == "coccus_shaped" else "5.66164e-06",
        }
        for trait in CODES
    ]

    def fake_read_tsv(path: Path, quoted: bool = True) -> list[dict[str, str]]:
        if quoted:
            deck.TABLES_READ.add(path)
        name = path.name
        if name == "taxa_coverage_by_rank.tsv":
            return rank_rows
        if name == "top_zero_trait_bugsigdb_taxa.tsv":
            return zero_rows
        if name == "profile_trait_mapping_summary.tsv":
            return list(
                csv.DictReader(path.read_text(encoding="utf-8").splitlines(), delimiter="\t")
            )
        if name == "study_trait_profile_study_metadata.tsv":
            if path.exists():
                return list(
                    csv.DictReader(path.read_text(encoding="utf-8").splitlines(), delimiter="\t")
                )
            return [{"study_id": f"S{i % n_studies}"} for i in range(n_profiles)]
        if name == "six_shared_trait_condition_body_site_direction_contrasts.tsv":
            return [
                {
                    "view_key": "individual_conditions_direction_contrast",
                    "condition": "Parkinson's disease",
                    "body_site_group": "Feces",
                    "trait_label": "cellulose catabolic process",
                    "selected_after_bh": "True",
                    "fisher_q_value": "0.008",
                    "study_count": "17",
                    "increased_minus_decreased_positive_fraction": "-0.25",
                }
            ]
        if name == "pd_condition_taxon_trait_network_condition_trait_tests.tsv":
            return [
                {
                    "condition": "Parkinson's disease",
                    "trait": "moderately halophilic",
                    "p_value": "0.000167",
                    "q_value": "0.0561",
                },
                {
                    "condition": "Parkinson's disease",
                    "trait": "cellulose catabolic process",
                    "p_value": "0.01",
                    "q_value": "0.10",
                },
            ]
        if name == "pd_condition_taxon_trait_network_condition_taxon_tests.tsv":
            return [{"passes_min_taxon_studies": "True", "selected_after_bh": "False"}]
        if name == "pd_cellulose_taxon_drivers.tsv":
            return [
                {
                    "taxon_name": "Roseburia",
                    "cellulose_catabolic_process_present": "True",
                    "net_decreased_minus_increased_profiles": "10",
                }
            ]
        if name == "pd_six_trait_direction_summary.tsv":
            return [
                {
                    "trait": "cellulose catabolic process",
                    "increased_profiles": "130",
                    "decreased_profiles": "123",
                    "increased_minus_decreased_mean_z": "-0.34",
                }
            ]
        if name == "pd_exploratory_taxa_six_traits_influence_heatmap_taxa.tsv":
            return [
                {
                    "taxon_name": "Escherichia coli",
                    "increased_profiles": "1",
                    "decreased_profiles": "2",
                },
                {
                    "taxon_name": "Escherichia",
                    "increased_profiles": "9",
                    "decreased_profiles": "2",
                },
            ]
        if name == "pd_cellulose_interaction_model.tsv":
            return [
                {
                    "outcome": "cellulose_z",
                    "term": "pd_x_decreased",
                    "coefficient": "0.4098",
                    "ci_low": "-0.0492",
                    "ci_high": "0.8687",
                    "p_value": "0.08004",
                },
                {
                    "outcome": "cellulose_positive_z",
                    "term": "pd_x_decreased",
                    "coefficient": "0.1859",
                    "ci_low": "-0.0042",
                    "ci_high": "0.3761",
                    "p_value": "0.0553",
                },
            ]
        if name == "pd_ecological_reporter_combined_condition_trait_summary.tsv":
            return [
                {
                    "condition": "Parkinson's disease",
                    "trait": "cellulose catabolic process",
                    "q_value": "0.01",
                },
                {
                    "condition": "Parkinson's disease",
                    "trait": "ecological-reporter composite",
                    "q_value": "0.01",
                },
            ]
        if name.startswith("trait_profile_paired_contrast_trait_stats_"):
            return [
                {
                    "trait": tid,
                    "trait_label": f"{tid} {tid}",
                    "pair_count": "2335",
                    "study_count": "594" if "feces" in name else "959",
                    "retained_trait_count": str(trait_count),
                    "study_q_value": "0.01",
                    "study_p_value": "0.001",
                    "study_t_statistic": "3.0",
                    "study_mean_increased_minus_decreased": (
                        "-0.2" if "GO:0030245" in tid else "0.2"
                    ),
                }
                for tid in (*deck.TABLE1_TRAIT_IDS, NITRATE)
            ]
        if name == "condition_trait_module_trait_metadata.tsv":
            return [{"trait_id": f"T{i}"} for i in range(60)]
        if name == "condition_oxygen_switch_scores.tsv":
            return _oxygen_rows()
        if name == "studies.tsv":
            return [{"pmid": "28536926", "publication_year": "2017", "doi": "10.1007/x"}]
        if name == "disease_control_comparison.tsv":
            return comparison_rows
        if name == "table1_traits_direction_shift.tsv":
            return shift_rows
        if name.startswith("table1_traits_condition_body_site_"):
            return _table1_map_tables()[
                name.removeprefix("table1_traits_condition_body_site_")[:-4]
            ]
        if name in {
            "enrichment_results.tsv",
            "depletion_results.tsv",
            "trait_enrichment_results.tsv",
            "trait_depletion_results.tsv",
        }:
            return [{"inc_dec": "inc"}, {"inc_dec": "dec"}]
        if name == "guild_aerobe_anaerobe_correlation.tsv":
            return [
                {
                    "statistic": "discordant_studies",
                    "comparison": "aerobe_up_anaerobe_down",
                    "value": "399",
                    "p_value": "",
                },
                {
                    "statistic": "discordant_studies",
                    "comparison": "anaerobe_up_aerobe_down",
                    "value": "255",
                    "p_value": "",
                },
                {
                    "statistic": "mcnemar_odds_ratio",
                    "comparison": "aerobe_up_anaerobe_down_vs_reverse",
                    "value": "1.56",
                    "p_value": "1.95e-08",
                },
            ]
        if name == "calibration_criteria.tsv":
            return [
                {
                    "criterion": "per_test_level",
                    "procedure": "screened_fraction_sign_test",
                    "replicates_recorded": "200",
                    "replicates_required": "200",
                    "estimate": "0.354",
                }
            ]
        return []

    cov_dir = tmp_path / "trait-visualization" / "trait-profile-investigation" / "taxa-coverage"
    cov_dir.mkdir(parents=True, exist_ok=True)
    (cov_dir / "profile_trait_mapping_summary.tsv").write_text(
        "study_id\texperiment_id\n"
        + "".join(f"S{i % n_studies}\tE{i}\n" for i in range(n_profiles)),
        encoding="utf-8",
    )
    (cov_dir / "provenance.json").write_text(
        json.dumps(
            {
                "strain_rollup": strain_rollup,
                "population": pop,
                "counts": {"selected_profiles": n_profiles, "selected_studies": n_studies},
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.setattr(deck, "read_tsv", fake_read_tsv)
    monkeypatch.setattr(
        deck,
        "read_json",
        lambda _p: {
            "displayed_rows": 30,
            "taxonomic_ranks": ["species", "genus", "family"],
            "displayed_rows_with_literature_reference": 25,
            "literature_bug_sig_direction_agreement_counts": {"agrees": 22, "differs": 3},
            "cells": 180,
            "status_counts": {"mixed": 161, "low support": 12, "dec": 6, "inc": 1},
        },
    )
    monkeypatch.setattr(
        deck,
        "ora_calls",
        lambda _p: deck.OraCalls(calls=62205, tests=2172718, p_threshold=0.001, fold=1.5),
    )
    loaded: dict[str, Any] = deck.load_rerun_metrics(tmp_path)
    loaded["plate_counts"] = {
        **dict.fromkeys(deck.PLATE_COUNT_KEYS, 5),
        "matrix_taxa": matrix_taxa,
        "trait_count": trait_count,
        # Plate II draws every pooled study-BH trait (#2548)
        "plate2_bh_rows": len(deck.study_bh_rows(loaded["paired_contrasts"]["pooled"])),
    }
    loaded["cellulose_statements"] = {"fragile": ""}
    return loaded


def test_deck_coverage_text_reads_the_coverage_tsvs(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Methods Plate I and Plate VI slide text derive from coverage TSVs (#864, #930, #982)."""
    rank_rows = _coverage_rank_rows()
    zero_rows = _zero_trait_rows()
    metrics = _mock_rerun_repo_for_deck(tmp_path, monkeypatch, rank_rows, zero_rows)
    assert metrics["coverage_total_occurrences"] == 46865
    assert metrics["coverage_total_taxa"] == 4750
    assert metrics["retained_profiles"] == 5629
    assert metrics["retained_studies"] == 932
    assert metrics["coverage_strain_rollup"] == "off"

    mp1_takeaway = deck.methods_plate_one_takeaway(metrics)
    assert mp1_takeaway == (
        "High-level visual overview of the data ingestion funnel: 932 BugSigDB v1.3.1 human "
        "studies (5,629 retained profiles, 46,865 all-profile taxon occurrences across "
        "4,750 unique NCBI TaxIDs; 2,335 paired experiments / 4,670 paired profiles) "
        "joined to 5,829 BugSigDB taxa (3,574 with any KG-Microbe annotation, incl. MediaDive) "
        "\N{MULTIPLICATION SIGN} 317 normalized traits via NCBI Taxonomy subtree rollup."
    )
    assert "41,279" not in mp1_takeaway
    assert "4,569" not in mp1_takeaway

    assert deck.methods_plate_one_caveat(metrics) == (
        "Highlights the rank-stratified coverage cliff (Genus/Family 96.4% vs Species 77.6% "
        "occurrences / 58.1% unique species; any annotation [incl. MediaDive], "
        "strain_rollup=off, all human 16S/WMS signatures in rank table) and defines the "
        "OR-rule oxygen/Gram guilds and 6 Table 1 focal traits."
    )
    distinct_fam = {
        **metrics,
        "taxa_coverage_by_rank": {
            r["taxonomic_rank"]: r for r in _coverage_rank_rows(family_occ_pct="95.2")
        },
    }
    assert "Genus/Family 96.4%/95.2% vs Species 77.6%" in deck.methods_plate_one_caveat(
        distinct_fam
    )

    takeaway, caveat = deck.plate_six_text(metrics)
    assert takeaway == (
        "Genus (96.4%) and Family (96.4%) occurrences in BugSigDB have high KG-Microbe coverage, "
        "whereas 41.9% of distinct species (1,231/2,937) and 22.4% of species occurrences "
        "(3,571/15,970) have zero traits (any annotation [incl. MediaDive], strain_rollup=off, "
        "all human 16S/WMS signatures in rank table)."
    )
    assert caveat == (
        "Auditing the top 9 zero-trait taxa (482 occurrences) identifies TaxID alias candidates "
        "for review (Oscillospiraceae (NCBITaxon:541000 → NCBITaxon:216572, 69 occs across 53 "
        "studies), Rothia (NCBITaxon:508215 → NCBITaxon:32207, 24 occs across 21 studies), and "
        "Lactobacillaceae (NCBITaxon:81850 → NCBITaxon:33958, 12 occs across 12 studies)) "
        "alongside Escherichia/Shigella slash bins (111 occs)."
    )
    assert "162 traits" not in caveat

    new_slides = deck.get_new_slides_metadata(metrics)
    mp1_slide = next(s for s in new_slides if s.get("analysis") == "methods_plate_1")
    p6_slide = next(s for s in new_slides if s.get("analysis") == "tufte_plate_6")
    assert mp1_slide["takeaway"] == mp1_takeaway
    assert mp1_slide["caveat"] == deck.methods_plate_one_caveat(metrics)
    assert (p6_slide["takeaway"], p6_slide["caveat"]) == (takeaway, caveat)

    slides = list(new_slides)
    deck.check_coverage_table_sync(metrics, slides)
    for bad_slide in (
        {**mp1_slide, "takeaway": mp1_slide["takeaway"].replace("46,865", "41,279")},
        {**mp1_slide, "takeaway": mp1_slide["takeaway"].replace("4,750", "4,569")},
        {**mp1_slide, "takeaway": mp1_slide["takeaway"].replace("5,629", "7,329")},
        {**mp1_slide, "caveat": mp1_slide["caveat"].replace("96.4%", "96.5%")},
        {**p6_slide, "takeaway": p6_slide["takeaway"].replace("41.9%", "54.1%")},
        {**p6_slide, "caveat": p6_slide["caveat"].replace("53 studies", "60 studies")},
    ):
        mutated = [bad_slide if s["analysis"] == bad_slide["analysis"] else s for s in slides]
        with pytest.raises(ValueError, match="out of sync with coverage"):
            deck.check_coverage_table_sync(metrics, mutated)

    # Non-default coverage provenance (strain_rollup="phenotype", mouse WMS, 4,321 profiles)
    # propagates into deck takeaway/caveat and is enforced by check_coverage_table_sync (#985):
    nondef_metrics = _mock_rerun_repo_for_deck(
        tmp_path / "nondef",
        monkeypatch,
        rank_rows,
        zero_rows,
        strain_rollup="phenotype",
        population={"host_species": "Mus musculus", "sequencing_types": ["WMS"]},
        n_profiles=4321,
        n_studies=777,
    )
    assert nondef_metrics["retained_profiles"] == 4321
    assert nondef_metrics["retained_studies"] == 777
    assert nondef_metrics["coverage_strain_rollup"] == "phenotype"
    assert "777 BugSigDB v1.3.1 human studies (4,321 retained profiles" in (
        deck.methods_plate_one_takeaway(nondef_metrics)
    )
    assert "strain_rollup=phenotype, all Mus musculus WMS signatures in rank table" in (
        deck.methods_plate_one_caveat(nondef_metrics)
    )
    assert (
        "strain_rollup=phenotype, all Mus musculus WMS signatures in rank table"
        in (deck.plate_six_text(nondef_metrics)[0])
    )
    nondef_slides = deck.get_new_slides_metadata(nondef_metrics)
    deck.check_coverage_table_sync(nondef_metrics, nondef_slides)

    # Builder-level rejection in deck.load_rerun_metrics on metadata/coverage mismatch,
    # provenance/summary mismatch, or missing count files (#985):
    nondef_cov_dir = (
        tmp_path
        / "nondef"
        / "trait-visualization"
        / "trait-profile-investigation"
        / "taxa-coverage"
    )
    nondef_meta_path = (
        tmp_path / "nondef" / "trait-visualization" / "study_trait_profile_study_metadata.tsv"
    )
    nondef_meta_path.write_text(
        "study_id\tprofile_id\n" + "".join(f"S{i % 932}\tP{i}\n" for i in range(7329)),
        encoding="utf-8",
    )
    with pytest.raises(
        ValueError,
        match=(
            r"profile_trait_mapping_summary\.tsv \(4321 profiles across 777 studies\) "
            r"disagrees with study_trait_profile_study_metadata\.tsv "
            r"\(7329 profiles across 932 studies\); rerun `just taxa-coverage`"
        ),
    ):
        deck.load_rerun_metrics(tmp_path / "nondef")
    nondef_meta_path.write_text(
        "study_id\tprofile_id\n" + "".join(f"S{i % 777}\tP{i}\n" for i in range(4321)),
        encoding="utf-8",
    )
    (nondef_cov_dir / "provenance.json").write_text(
        json.dumps({"strain_rollup": "phenotype", "counts": {"selected_profiles": 7329}}),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match=r"disagrees.*rerun `just taxa-coverage`"):
        deck.load_rerun_metrics(tmp_path / "nondef")
    (nondef_cov_dir / "profile_trait_mapping_summary.tsv").write_text("", encoding="utf-8")
    (nondef_cov_dir / "provenance.json").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match=r"has 0 rows; rerun `just taxa-coverage`"):
        deck.load_rerun_metrics(tmp_path / "nondef")
    with pytest.raises(
        ValueError, match=r"Cannot determine coverage profile count.*rerun `just taxa-coverage`"
    ):
        deck.load_rerun_metrics(tmp_path / "missing_counts")

    # Also verify get_new_slides_metadata invokes check_coverage_table_sync:
    monkeypatch.setattr(deck, "methods_plate_one_takeaway", lambda _m: "stale 41,279")
    with pytest.raises(ValueError, match="out of sync with coverage"):
        deck.get_new_slides_metadata(metrics)


def test_plate_six_text_and_remediation_labels_read_the_coverage_tsvs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Plate VI and Methods Plate I derive coverage labels from TSVs (#864, #930, #951, #982)."""
    rank_rows = _coverage_rank_rows()
    zero_rows = _zero_trait_rows()

    mp1_labels = plates.methods_plate1_coverage_labels(
        rank_rows,
        zero_rows,
        retained_profiles=5629,
        population={"host_species": "Homo sapiens", "sequencing_types": ["16S", "WMS"]},
    )
    assert mp1_labels["occurrences_title"] == "46,865 All-Profile Taxon Occurrences"
    assert mp1_labels["taxa_subtitle"] == (
        "4,750 unique NCBI TaxIDs across 5,629 retained profiles\n"
        "(all human 16S/WMS signatures in rank table)"
    )
    assert mp1_labels["species_gap_note"] == (
        "Species gap (22% of species occurrences): uncultivated MAGs & non-bacterial eukaryotes;\n"
        "All-rank NCBI TaxID desyncs: 3 (Oscillospiraceae, Rothia, Lactobacillaceae)"
    )

    text = plates.plate6_text(
        rank_rows,
        zero_rows,
        strain_rollup="off",
        population={"host_species": "Homo sapiens", "sequencing_types": ["16S", "WMS"]},
    )
    assert text["subtitle"] == (
        "Why Genus/Family signatures achieve 96.4% trait coverage while 41.9% of distinct "
        "Species (22.4% of species occurrences) have zero traits in KG-Microbe — and how "
        "TaxID alias review and LCA resolution address them."
    )
    assert (
        "any annotation [incl. MediaDive], strain_rollup=off, "
        "all human 16S/WMS signatures in rank table"
    ) in text["footer"]
    assert text["panel_a_title"] == (
        "A. The Species-Level Coverage Cliff\n"
        "Species: 58.1% unique / 77.6% occurrences vs Genus: 77.5% / 96.4%"
    )
    assert text["panel_b_title"] == (
        "B. Root-Cause Taxonomy of Top 9 Zero-Trait BugSigDB Taxa\n"
        "Actionable fixes: TaxID alias review, slash-bin LCA & curation"
    )
    assert text["panel_c_title"] == (
        "C. Top 9 Zero-Trait BugSigDB Taxa & Remediation Path\n"
        "Highlighting Oscillospiraceae (53 st.), Rothia (21 st.) & Lactobacillaceae (12 st.) "
        "TaxID alias candidates"
    )
    assert "Review possible alias before transferring traits" in text["footer"]
    assert "NCBITaxon:541000 → 216572 (53 studies, 69 occ.)" in text["footer"]
    assert "NCBITaxon:508215 → 32207 (21 studies, 24 occ.)" in text["footer"]
    assert "NCBITaxon:81850 → 33958 (12 studies, 12 occ.)" in text["footer"]

    assert plates.plate6_remediation_label(zero_rows[0]) == "Direct trait evidence needed"
    assert plates.plate6_remediation_label(zero_rows[1]) == "Multi-taxon LCA resolution"
    assert plates.plate6_remediation_label(zero_rows[2]) == "Review TaxID alias → NCBITaxon:216572"
    assert plates.plate6_remediation_label(zero_rows[4]) == "Non-bacterial eukaryote"
    assert plates.plate6_remediation_label(zero_rows[5]) == "Direct trait evidence needed"
    assert plates.plate6_remediation_label(zero_rows[6]) == "Curate in BacDive / KG-Microbe"
    assert plates.plate6_remediation_label(zero_rows[7]) == "Non-bacterial eukaryote (plant)"
    assert plates.plate6_remediation_label(zero_rows[8]) == "Review TaxID alias → NCBITaxon:33958"
    legacy_alias = {
        "diagnosis_category": "NCBI TaxID Desynchronization",
        "suggested_remediation": (
            "Remap to canonical KG-Microbe TaxID with traits: "
            "NCBITaxon:216572 (Oscillospiraceae; 162 traits in KG-Microbe)"
        ),
    }
    assert plates.plate6_remediation_label(legacy_alias) == "Review TaxID alias → NCBITaxon:216572"
    with pytest.raises(ValueError, match="Unknown zero-trait diagnosis_category"):
        plates.plate6_remediation_label(
            {
                "diagnosis_category": "Unexpected New Category",
                "suggested_remediation": "Some new remediation text",
            }
        )

    cov_dir = tmp_path / "trait-visualization" / "trait-profile-investigation" / "taxa-coverage"
    cov_dir.mkdir(parents=True)
    rank_cols = list(rank_rows[0])
    (cov_dir / "taxa_coverage_by_rank.tsv").write_text(
        "\t".join(rank_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in rank_cols) for r in rank_rows)
        + "\n",
        encoding="utf-8",
    )
    zero_cols = list(zero_rows[0])
    (cov_dir / "top_zero_trait_bugsigdb_taxa.tsv").write_text(
        "\t".join(zero_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in zero_cols) for r in zero_rows)
        + "\n",
        encoding="utf-8",
    )
    (cov_dir / "profile_trait_mapping_summary.tsv").write_text(
        "study_id\texperiment_id\n" + "".join(f"S{i % 777}\tE{i}\n" for i in range(4321)),
        encoding="utf-8",
    )
    (cov_dir / "provenance.json").write_text(
        json.dumps(
            {
                "strain_rollup": "phenotype",
                "population": {
                    "host_species": "Mus musculus",
                    "sequencing_types": ["WMS"],
                },
                "counts": {"selected_profiles": 4321, "selected_studies": 777},
            }
        ),
        encoding="utf-8",
    )
    # Also write minimal inputs for build_methods_plate1 so both Plate VI and Methods Plate I
    # are verified end-to-end against non-default coverage TSVs and provenance (#985):
    meta_path = tmp_path / "trait-visualization" / "study_trait_profile_study_metadata.tsv"
    meta_path.write_text(
        "study_id\tprofile_id\n" + "".join(f"S{i % 777}\tP{i}\n" for i in range(4321)),
        encoding="utf-8",
    )
    paired_dir = tmp_path / "trait-visualization" / "trait-profile-investigation"
    (paired_dir / "trait_profile_paired_contrast_trait_stats_pooled.tsv").write_text(
        "trait\tpair_count\tstudy_count\nT1\t2335\t959\n", encoding="utf-8"
    )
    (paired_dir / "trait_profile_paired_contrast_trait_stats_feces.tsv").write_text(
        "trait\tpair_count\tstudy_count\nT1\t1400\t594\n", encoding="utf-8"
    )
    (paired_dir / "trait_profile_paired_contrast_trait_stats_feces_excluded.tsv").write_text(
        "trait\tpair_count\tstudy_count\nT1\t935\t421\n", encoding="utf-8"
    )
    six_dir = paired_dir / "six-shared-traits"
    six_dir.mkdir(parents=True, exist_ok=True)
    (six_dir / "six_shared_trait_condition_body_site_direction_contrasts.tsv").write_text(
        "view_key\tcondition\tbody_site_group\n"
        "individual_conditions_direction_contrast\tParkinson's disease\tFeces\n",
        encoding="utf-8",
    )
    derived_dir = tmp_path / "data" / "derived"
    derived_dir.mkdir(parents=True, exist_ok=True)
    (derived_dir / "taxa_trait_matrix.tsv").write_text(
        "taxon_id\ttaxon_name\ttaxonomic_rank\tT0\tmediadive.medium:M0\n"
        + "".join(f"NCBITaxon:{i}\tTaxon {i}\tspecies\t1\t1\n" for i in range(3574))
        + "".join(f"NCBITaxon:{i}\tTaxon {i}\tspecies\t0\t0\n" for i in range(3574, 5829)),
        encoding="utf-8",
    )
    (derived_dir / "taxa_trait_matrix_columns.tsv").write_text(
        "column_id\tobject_name\tpredicate_name\n"
        + "".join(f"T{i}\ttrait_{i}\tcapable of\n" for i in range(317))
        + "".join(f"mediadive.medium:M{i}\tmedium_{i}\tgrows in\n" for i in range(2333)),
        encoding="utf-8",
    )

    real_close = plates.plt.close
    closed: list[Any] = []
    monkeypatch.setattr(plates.plt, "close", lambda fig: closed.append(fig))
    monkeypatch.setattr(plates, "trait_labels", lambda _repo: RAW_FACULTATIVE_LABEL)
    monkeypatch.setattr(plates, "guild_text", lambda _labels: "• Aerobes vs Anaerobes")

    mp1_out = tmp_path / "methods_plate1_data_architecture_funnel.png"
    assert plates.build_methods_plate1(tmp_path, tmp_path) == mp1_out
    assert len(closed) == 1
    mp1_fig = closed.pop()
    try:
        mp1_fig.canvas.draw()
        mp1_all_text = "\n".join(
            [
                *(t.get_text() for t in mp1_fig.texts),
                *(t.get_text() for ax in mp1_fig.axes for t in ax.texts),
            ]
        )
        assert mp1_labels["occurrences_title"] in mp1_all_text
        assert (
            "4,750 unique NCBI TaxIDs across 4,321 retained profiles\n"
            "(all Mus musculus WMS signatures in rank table)"
        ) in mp1_all_text
        assert (
            "any annotation [incl. MediaDive], strain_rollup=phenotype, "
            "all Mus musculus WMS signatures in rank table"
        ) in mp1_all_text
        assert mp1_labels["species_gap_note"] in mp1_all_text
        assert (
            "5,829 BugSigDB Taxa (3,574 with any\nKG-Microbe annotation, incl. MediaDive) "
            "\N{MULTIPLICATION SIGN} 317 Traits" in mp1_all_text
        )
        assert (
            "Filtered from 2,650 raw features by excluding\n"
            "2,333 MediaDive growth-media recipes" in mp1_all_text
        )
        assert "over M = 5,829 distinct BugSigDB taxa" in mp1_all_text
        # The pinned BugSigDB release and its Zenodo record, from mtp.download (#2546)
        assert "1. BugSigDB Literature Corpus (v1.3.1)" in mp1_all_text
        assert "BugSigDB v1.3.1 (Zenodo 10.5281/zenodo.19740674)" in mp1_all_text
        assert "10627578" not in mp1_all_text
        assert "5,829 Trait-Bearing Taxa" not in mp1_all_text
        assert "5,829 KG-Microbe Taxa" not in mp1_all_text
        for stale_mp1 in ("41,279", "4,569", "5,629", "932 Curated"):
            assert stale_mp1 not in mp1_all_text
        for t in (*mp1_fig.texts, *mp1_fig.axes[0].texts):
            if t.get_text():
                assert t.get_window_extent().x1 <= mp1_fig.bbox.x1 * 0.99
        # Verify the 4 funnel steps appear in top-to-bottom y order (#951, #982):
        ax_texts_by_str = {t.get_text(): t.get_position()[1] for t in mp1_fig.axes[0].texts}
        funnel_ys = [
            ax_texts_by_str["777 Curated Studies (4,321 Profiles)"],
            ax_texts_by_str["46,865 All-Profile Taxon Occurrences"],
            ax_texts_by_str["2,335 Paired Experiments"],
            ax_texts_by_str["4,670 Paired Directional Signatures"],
        ]
        assert funnel_ys == sorted(funnel_ys, reverse=True)
    finally:
        real_close(mp1_fig)

    out = tmp_path / "tufte_plate6_taxonomic_coverage_blindspots.png"
    assert plates.build_plate6(tmp_path, tmp_path) == out
    assert len(closed) == 1
    fig = closed.pop()
    try:
        for check_dpi in (100, 220):
            fig.set_dpi(check_dpi)
            fig.canvas.draw()
            for t in fig.axes[2].texts:
                assert t.get_window_extent().x1 <= fig.axes[2].get_window_extent().x1
            for ax in fig.axes:
                for title_artist in (ax.title, ax._left_title, ax._right_title):
                    if title_artist.get_text():
                        assert title_artist.get_window_extent().x1 <= fig.bbox.x1 * 0.99
            for t in fig.texts:
                assert t.get_window_extent().x1 <= fig.bbox.x1 * 0.99
            # Panel A's legend sits in the band below the last rank, so it covers no point
            # and no label whatever the coverage values (#2549)
            legend = fig.axes[0].get_legend().get_window_extent()
            assert legend.y1 <= fig.axes[0].transData.transform((0, -0.5))[1]
            for collection in fig.axes[0].collections:
                for x, y in collection.get_offset_transform().transform(collection.get_offsets()):
                    assert not legend.contains(x, y)
            for t in fig.axes[0].texts:
                assert not legend.overlaps(t.get_window_extent())
        rank_labels = [label.get_text() for label in fig.axes[0].get_yticklabels()]
        assert all("Other / unrecorded" not in lbl and "0/0" not in lbl for lbl in rank_labels)
        panel_b_labels = [label.get_text() for label in fig.axes[1].get_yticklabels()]
        assert "Non-Bacterial Eukaryote" in panel_b_labels
        assert "Fungal Eukaryote" not in panel_b_labels
        panel_c_texts = [t.get_text() for t in fig.axes[2].texts]
        assert any("Non-bacterial eukaryote (plant)" in t for t in panel_c_texts)
        assert any("Curate in BacDive / KG-Microbe" in t for t in panel_c_texts)
        assert all(
            forbidden not in t
            for t in panel_c_texts
            for forbidden in ("Propagate", "Review possible", "Remap")
        )
        all_fig_text = "\n".join(
            [
                *(t.get_text() for t in fig.texts),
                *(ax.get_title() for ax in fig.axes),
                *(ax.get_title(loc="left") for ax in fig.axes),
                *panel_c_texts,
            ]
        )
        assert text["subtitle"] in all_fig_text
        assert text["panel_a_title"] in all_fig_text
        assert text["panel_b_title"] in all_fig_text
        assert text["panel_c_title"] in all_fig_text
        assert (
            "any annotation [incl. MediaDive], strain_rollup=phenotype, "
            "all Mus musculus WMS signatures in rank table"
        ) in all_fig_text
        for stale in (
            "54.1%",
            "45.9%",
            "60 st.",
            "60 studies",
            "162 traits",
            "family rollup",
            "Remap",
            "strain_rollup=off",
        ):
            assert stale not in all_fig_text
    finally:
        real_close(fig)

    # Builder-level rejection when study_trait_profile_study_metadata.tsv has 7,329 profiles
    # while taxa-coverage has 4,321 profiles, or when coverage count artifacts are absent (#985):
    meta_path.write_text(
        "study_id\tprofile_id\n" + "".join(f"S{i % 932}\tP{i}\n" for i in range(7329)),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match=r"disagrees.*rerun `just taxa-coverage`"):
        plates.build_methods_plate1(tmp_path, tmp_path)
    (cov_dir / "profile_trait_mapping_summary.tsv").write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match=r"has 0 rows; rerun `just taxa-coverage`"):
        plates.build_methods_plate1(tmp_path, tmp_path)
    (cov_dir / "provenance.json").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match=r"has 0 rows; rerun `just taxa-coverage`"):
        plates.build_methods_plate1(tmp_path, tmp_path)


def test_plate_six_and_deck_handle_sparse_ranks_and_absent_alias_candidates(
    tmp_path: Path,
) -> None:
    """Sparse rank tables and absent alias candidates do not fabricate claims (#924, #951, #956)."""
    species_only_ranks = [
        {
            "taxonomic_rank": "species",
            "display_rank": "Species",
            "total_taxa": "4",
            "trait_bearing_taxa": "2",
            "zero_trait_taxa": "2",
            "trait_bearing_pct": "50.0",
            "zero_trait_pct": "50.0",
            "total_occurrences": "10",
            "trait_bearing_occurrences": "6",
            "zero_trait_occurrences": "4",
            "trait_bearing_occurrences_pct": "60.0",
            "zero_trait_occurrences_pct": "40.0",
            "mean_traits_per_taxon": "1.0",
            "median_traits_per_taxon": "1",
        }
    ]
    non_alias_zero = [
        {
            "zero_trait_rank": "1",
            "taxon_id": "NCBITaxon:999001",
            "taxon_name": "Candidatus test lineage",
            "taxonomic_rank": "species",
            "signature_occurrences": "4",
            "study_count": "2",
            "profile_count": "4",
            "diagnosis_category": "Candidatus Lineage",
            "suggested_remediation": (
                "Seek direct trait evidence; neighboring taxa do not establish this "
                "lineage's traits"
            ),
        }
    ]

    plate_text = plates.plate6_text(species_only_ranks, non_alias_zero)
    assert "Genus/Family 60.0%" not in plate_text["subtitle"]
    assert "Genus/Family ranks absent from table" in plate_text["subtitle"]
    assert "50.0% of distinct Species (40.0% of species occurrences)" in plate_text["subtitle"]
    assert "TaxID alias review" not in plate_text["subtitle"]
    assert "LCA resolution" not in plate_text["subtitle"]
    assert "how direct trait evidence addresses zero-trait taxa." in plate_text["subtitle"]
    assert "Genus: 50.0% / 60.0%" not in plate_text["panel_a_title"]
    assert plate_text["panel_a_title"] == (
        "A. The Species-Level Coverage Cliff\n"
        "Species: 50.0% unique / 60.0% occurrences (Genus absent)"
    )
    assert plate_text["panel_b_title"] == (
        "B. Root-Cause Taxonomy of 1 Zero-Trait BugSigDB Taxon\n"
        "Actionable fixes: direct trait evidence"
    )
    assert "TaxID alias review" not in plate_text["panel_b_title"]
    assert "slash-bin LCA" not in plate_text["panel_b_title"]
    assert "curation" not in plate_text["panel_b_title"]
    assert "strain_rollup=unrecorded" in plate_text["footer"]
    assert "Oscillospiraceae (0 st.)" not in plate_text["panel_c_title"]
    assert "Rothia (0 st.)" not in plate_text["panel_c_title"]
    assert "C. 1 Zero-Trait BugSigDB Taxon & Remediation Path" in plate_text["panel_c_title"]
    assert "No focal TaxID alias candidates present in table" in plate_text["panel_c_title"]
    assert "216572" not in plate_text["footer"]
    assert "32207" not in plate_text["footer"]
    assert "NCBITaxon:541000" not in plate_text["footer"]
    assert "NCBITaxon:508215" not in plate_text["footer"]

    sparse_mp1 = plates.methods_plate1_coverage_labels(
        species_only_ranks, non_alias_zero, retained_profiles=5629
    )
    assert sparse_mp1["species_gap_note"] == (
        "Species gap (40% of species occurrences): Candidatus lineages;\n"
        "All-rank: no focal NCBI TaxID desyncs in table"
    )
    for bad_retained in (None, 0, -1):
        with pytest.raises(ValueError, match="retained_profiles"):
            plates.methods_plate1_coverage_labels(
                species_only_ranks, non_alias_zero, retained_profiles=bad_retained
            )

    sparse_metrics = {
        "taxa_coverage_by_rank": {r["taxonomic_rank"]: r for r in species_only_ranks},
        "zero_trait_rows": non_alias_zero,
        "zero_trait_taxa": len(non_alias_zero),
        "zero_trait_occurrences": 4,
    }
    caveat_one = deck.methods_plate_one_caveat(sparse_metrics)
    assert "Species 60.0% occurrences / 50.0% unique species" in caveat_one
    assert "Genus/Family absent" in caveat_one
    assert "strain_rollup=unrecorded" in caveat_one
    assert "Genus/Family 60.0%" not in caveat_one

    takeaway_six, caveat_six = deck.plate_six_text(sparse_metrics)
    assert "50.0% of distinct species (2/4)" in takeaway_six
    assert "40.0% of species occurrences (4/10)" in takeaway_six
    assert "strain_rollup=unrecorded" in takeaway_six
    assert "Genus and Family ranks absent from rank table" in takeaway_six
    assert "Auditing the 1 zero-trait taxon (4 occurrences)" in caveat_six
    assert "finds no TaxID alias or Escherichia/Shigella slash-bin candidates" in caveat_six
    assert "216572" not in caveat_six
    assert "32207" not in caveat_six

    # Desync row without an NCBITaxon target is not listed as an alias candidate:
    targetless_desync = [
        {
            **non_alias_zero[0],
            "taxon_id": "NCBITaxon:777777",
            "taxon_name": "Targetless taxon",
            "diagnosis_category": "NCBI TaxID Desynchronization",
            "suggested_remediation": "Investigate taxonomy without target ID",
        }
    ]
    t_mp1 = plates.methods_plate1_coverage_labels(
        species_only_ranks, targetless_desync, retained_profiles=5629
    )
    assert "All-rank: no focal NCBI TaxID desyncs in table" in t_mp1["species_gap_note"]
    assert "Targetless taxon" not in t_mp1["species_gap_note"]
    t_plate = plates.plate6_text(species_only_ranks, targetless_desync)
    assert "No focal TaxID alias candidates present in table" in t_plate["panel_c_title"]
    assert "Targetless taxon" not in t_plate["footer"]
    _, t_caveat = deck.plate_six_text(
        {
            **sparse_metrics,
            "zero_trait_rows": targetless_desync,
        }
    )
    assert "Targetless taxon" not in t_caveat

    # Multi-word desync taxon name with parenthetical keeps full name without parenthetical (#982)
    # and species gap cause phrase does not fall back to NCBI TaxID Desynchronization or non-species
    # categories (#985):
    multiword_desync = [
        {
            **non_alias_zero[0],
            "taxon_id": "NCBITaxon:888888",
            "taxon_name": "Ruminococcus gnavus group (misassigned)",
            "taxonomic_rank": "species",
            "diagnosis_category": "NCBI TaxID Desynchronization",
            "suggested_remediation": (
                "Review possible TaxID alias before transferring traits: "
                "NCBITaxon:33038 (Ruminococcus gnavus)"
            ),
        },
        {
            **non_alias_zero[0],
            "taxon_id": "NCBITaxon:35493",
            "taxon_name": "Streptophyta",
            "taxonomic_rank": "phylum",
            "diagnosis_category": "Non-Bacterial / Fungal Eukaryote",
            "suggested_remediation": "Non-bacterial eukaryote (plant)",
        },
    ]
    mw_mp1 = plates.methods_plate1_coverage_labels(
        species_only_ranks, multiword_desync, retained_profiles=5629
    )
    assert mw_mp1["species_gap_note"] == (
        "Species gap (40% of species occurrences);\n"
        "All-rank NCBI TaxID desync: 1 (Ruminococcus gnavus group)"
    )

    # Three multi-word desync names wrap so Card 3 never overflows (#985):
    three_mw_desync = [
        {
            **multiword_desync[0],
            "taxon_id": f"NCBITaxon:{888880 + idx}",
            "taxon_name": name,
        }
        for idx, name in enumerate(
            (
                "Ruminococcus gnavus group (misassigned)",
                "Clostridium innocuum complex (alias)",
                "Eubacterium hallii group (synonym)",
            )
        )
    ]
    wrapped_mp1 = plates.methods_plate1_coverage_labels(
        species_only_ranks, three_mw_desync, retained_profiles=5629
    )
    assert max(len(line) for line in wrapped_mp1["species_gap_note"].splitlines()) <= 76
    normalized_note = " ".join(wrapped_mp1["species_gap_note"].split())
    assert "Ruminococcus gnavus group" in normalized_note
    assert "Clostridium innocuum complex" in normalized_note
    assert "Eubacterium hallii group" in wrapped_mp1["species_gap_note"]

    # Remedy clause helpers: host/diet filtering review, MAG+rare agreement, and targetless
    # desync taxonomy review (#985):
    euk_only_plate = plates.plate6_text(species_only_ranks, [multiword_desync[1]])
    assert "host/diet filtering review" in euk_only_plate["subtitle"]
    assert "host/diet filtering review" in euk_only_plate["panel_b_title"]
    assert "eukaryote filtering" not in euk_only_plate["subtitle"]
    assert "eukaryote filtering" not in euk_only_plate["panel_b_title"]

    mag_and_rare = [
        {
            **non_alias_zero[0],
            "taxon_id": "NCBITaxon:1898205",
            "taxon_name": "Clostridiales bacterium",
            "diagnosis_category": "Uncultivated / Metagenomic MAG",
            "suggested_remediation": "Seek direct trait evidence",
        },
        {
            **non_alias_zero[0],
            "taxon_id": "NCBITaxon:649746",
            "taxon_name": "Enterorhabdus",
            "diagnosis_category": "Rare / Novel Isolate (Lacks KG Phenotype)",
            "suggested_remediation": "Curate in BacDive / KG-Microbe",
        },
    ]
    mr_plate = plates.plate6_text(species_only_ranks, mag_and_rare)
    assert "trait curation and direct trait evidence" in mr_plate["subtitle"]
    assert "curation & direct trait evidence" in mr_plate["panel_b_title"]

    assert "taxonomy review" in t_plate["subtitle"]
    assert "taxonomy review" in t_plate["panel_b_title"]
    assert "direct trait evidence" not in t_plate["subtitle"]
    assert "direct trait evidence" not in t_plate["panel_b_title"]

    # An alias candidate at row 19 (index 18) is outside Panel C's top-18 bars (#982):
    nineteen_rows = [
        {**non_alias_zero[0], "zero_trait_rank": str(i), "taxon_id": f"NCBITaxon:{990000 + i}"}
        for i in range(1, 20)
    ]
    nineteen_rows[18] = {
        **multiword_desync[0],
        "zero_trait_rank": "19",
    }
    row19_plate = plates.plate6_text(species_only_ranks, nineteen_rows)
    assert "Ruminococcus gnavus" not in row19_plate["panel_c_title"]
    assert "No focal TaxID alias candidates present in table" in row19_plate["panel_c_title"]
    assert "NCBITaxon:888888 → 33038" in row19_plate["footer"]

    # Full ranks with each candidate row omitted independently:
    full_rank_map = {r["taxonomic_rank"]: r for r in _coverage_rank_rows()}
    full_zero = _zero_trait_rows()
    for omitted_id, omitted_name in (
        ("NCBITaxon:541000", "Oscillospiraceae"),
        ("NCBITaxon:508215", "Rothia"),
        ("NCBITaxon:81850", "Lactobacillaceae"),
        ("NCBITaxon:1940338", "Escherichia/Shigella"),
    ):
        subset_zero = [r for r in full_zero if r["taxon_id"] != omitted_id]
        sub_metrics = {
            "taxa_coverage_by_rank": full_rank_map,
            "zero_trait_rows": subset_zero,
            "zero_trait_taxa": len(subset_zero),
            "zero_trait_occurrences": sum(int(r["signature_occurrences"]) for r in subset_zero),
        }
        _, sub_caveat = deck.plate_six_text(sub_metrics)
        assert omitted_name not in sub_caveat
        assert omitted_id not in sub_caveat
        sub_plate = plates.plate6_text(_coverage_rank_rows(), subset_zero)
        if omitted_id in {"NCBITaxon:541000", "NCBITaxon:508215", "NCBITaxon:81850"}:
            assert omitted_name not in sub_plate["panel_c_title"]
            assert omitted_id not in sub_plate["footer"]

    # Genus-only and empty rank tables also succeed without borrowing ranks (#951, #982):
    genus_only_row = _coverage_rank_rows()[1]
    genus_only_metrics = {
        "taxa_coverage_by_rank": {"genus": genus_only_row},
        "zero_trait_rows": [],
        "zero_trait_taxa": 0,
        "zero_trait_occurrences": 0,
    }
    assert "Genus 96.4%; Species absent from rank table" in deck.methods_plate_one_caveat(
        genus_only_metrics
    )
    gen_takeaway, gen_caveat = deck.plate_six_text(genus_only_metrics)
    assert "Genus (96.4%) occurrences" in gen_takeaway
    assert "Species rank absent from rank table" in gen_takeaway
    assert "Auditing the zero-trait table (0 zero-trait taxa, 0 occurrences)" in gen_caveat
    assert "finds no TaxID alias" in gen_caveat
    gen_plate = plates.plate6_text([genus_only_row], [])
    assert "Family absent" in gen_plate["subtitle"]
    assert "Species rank absent from table." in gen_plate["subtitle"]
    assert "how " not in gen_plate["subtitle"]
    assert "(Species absent)" in gen_plate["panel_a_title"]
    assert "Zero-Trait BugSigDB Taxa (0 Taxa)" in gen_plate["panel_b_title"]
    assert "No zero-trait taxa present in table" in gen_plate["panel_b_title"]
    assert "Zero-Trait BugSigDB Taxa & Remediation Path (0 Taxa)" in gen_plate["panel_c_title"]

    gen_mp1 = plates.methods_plate1_coverage_labels(
        [genus_only_row], full_zero, retained_profiles=5629
    )
    assert (
        "Species coverage unavailable (species rank absent from table)"
        in (gen_mp1["species_gap_note"])
    )
    assert "Species gap (0%" not in gen_mp1["species_gap_note"]
    empty_mp1 = plates.methods_plate1_coverage_labels([], [])
    assert empty_mp1["occurrences_title"] == "All-Profile Taxon Occurrences Unavailable"
    assert empty_mp1["taxa_subtitle"] == "Unique NCBI TaxIDs unavailable (no rank rows in table)"
    assert "0 All-Profile" not in empty_mp1["occurrences_title"]
    assert "0 unique NCBI TaxIDs" not in empty_mp1["taxa_subtitle"]
    assert "Species coverage unavailable" in empty_mp1["species_gap_note"]

    # Render Plate 6 with sparse species-only table and 1 non-alias zero-trait taxon:
    cov_dir = tmp_path / "trait-visualization" / "trait-profile-investigation" / "taxa-coverage"
    cov_dir.mkdir(parents=True)
    (cov_dir / "profile_trait_mapping_summary.tsv").write_text(
        "study_id\texperiment_id\nS0\tE0\n",
        encoding="utf-8",
    )
    (tmp_path / "trait-visualization" / "study_trait_profile_study_metadata.tsv").write_text(
        "study_id\tprofile_id\nS0\tP0\n",
        encoding="utf-8",
    )
    rank_cols = list(species_only_ranks[0])
    (cov_dir / "taxa_coverage_by_rank.tsv").write_text(
        "\t".join(rank_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in rank_cols) for r in species_only_ranks)
        + "\n",
        encoding="utf-8",
    )
    zero_cols = list(non_alias_zero[0])
    (cov_dir / "top_zero_trait_bugsigdb_taxa.tsv").write_text(
        "\t".join(zero_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in zero_cols) for r in non_alias_zero)
        + "\n",
        encoding="utf-8",
    )
    assert plates.build_plate6(tmp_path, tmp_path).exists()

    # Unknown diagnosis_category at row > 18 fails in build_plate6 (#956):
    twenty_five_rows = [
        {**non_alias_zero[0], "zero_trait_rank": str(i), "taxon_id": f"NCBITaxon:{999000 + i}"}
        for i in range(1, 26)
    ]
    twenty_five_rows[24]["diagnosis_category"] = "Brand New Unmapped Category"
    (cov_dir / "top_zero_trait_bugsigdb_taxa.tsv").write_text(
        "\t".join(zero_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in zero_cols) for r in twenty_five_rows)
        + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Unknown zero-trait diagnosis_category"):
        plates.build_plate6(tmp_path, tmp_path)


def test_plate6_candidatus_label_preserves_direct_evidence_caution() -> None:
    """Candidatus producer diagnosis maps to direct-evidence caution, not MAG inference (#925)."""
    producer = _load("create_taxa_coverage_histogram")
    category, remediation = producer.diagnose_zero_trait_taxon(
        "fixture:candidatus",
        "Candidatus test lineage",
        "species",
        producer.TaxonomyState("bacteria", "resolved_root", ("NCBITaxon:2",)),
    )
    for row in (
        {"diagnosis_category": category, "suggested_remediation": remediation},
        {
            "diagnosis_category": "Candidatus Lineage",
            "suggested_remediation": (
                "Seek direct trait evidence; neighboring taxa do not establish this "
                "lineage's traits"
            ),
        },
    ):
        label = plates.plate6_remediation_label(row)
        assert label == "Direct trait evidence needed"
        assert "MAG metabolic model" not in label
        assert "neighbor" not in label.lower()


def test_plate6_new_diagnosis_categories_map_to_distinct_labels_and_remedy_clauses() -> None:
    """Three new #957/#1009/#1034 diagnosis categories map to distinct Plate I/VI labels."""
    cases = [
        (
            "Unresolved Taxonomic Label",
            (
                "Review the reported taxonomic label and source assignment before trait "
                "matching; an unresolved label does not establish a multi-taxon composite"
            ),
            "Review taxonomic label / source",
            "taxonomic label review",
            "unresolved taxon labels",
        ),
        (
            "Taxonomy Unresolved",
            (
                "Review placement in the supplied taxonomy; missing lineage does not "
                "establish rarity, novelty or a bacterial isolate"
            ),
            "Review taxonomy placement",
            "taxonomy placement review",
            "taxonomy-unresolved taxa",
        ),
        (
            "Non-Bacterial / Viral Taxon",
            (
                "Review viral annotation resources; missing retained annotations do not "
                "establish biological absence"
            ),
            "Review viral annotation resources",
            "viral annotation review",
            "viral taxa",
        ),
    ]
    rank_rows = _coverage_rank_rows()
    for cat, rem, expected_label, expected_clause, expected_mp1_cause in cases:
        row = {
            "zero_trait_rank": "1",
            "taxon_id": "NCBITaxon:155900",
            "taxon_name": "fixture taxon",
            "taxonomic_rank": "species",
            "signature_occurrences": "17",
            "profile_count": "17",
            "study_count": "8",
            "diagnosis_category": cat,
            "suggested_remediation": rem,
        }
        label = plates.plate6_remediation_label(row)
        assert label == expected_label
        assert "BacDive" not in label
        text = plates.plate6_text(rank_rows, [row])
        assert expected_clause in text["subtitle"]
        assert expected_clause in text["panel_b_title"]
        mp1 = plates.methods_plate1_coverage_labels(rank_rows, [row], retained_profiles=5629)
        assert f": {expected_mp1_cause};" in mp1["species_gap_note"]

    # A 2-occurrence unresolved-label species plus a 1-occurrence rare isolate ranks unresolved
    # first and includes both (#1034):
    mixed_species_rows = [
        {
            "zero_trait_rank": "1",
            "taxon_id": "NCBITaxon:155900",
            "taxon_name": "uncultured organism",
            "taxonomic_rank": "species",
            "signature_occurrences": "2",
            "profile_count": "2",
            "study_count": "2",
            "diagnosis_category": "Unresolved Taxonomic Label",
            "suggested_remediation": "Review taxonomic label / source",
        },
        {
            "zero_trait_rank": "2",
            "taxon_id": "NCBITaxon:649746",
            "taxon_name": "Novel isolate sp.",
            "taxonomic_rank": "species",
            "signature_occurrences": "1",
            "profile_count": "1",
            "study_count": "1",
            "diagnosis_category": "Rare / Novel Isolate (Lacks KG Phenotype)",
            "suggested_remediation": "Curate in BacDive / KG-Microbe",
        },
    ]
    mixed_mp1 = plates.methods_plate1_coverage_labels(
        rank_rows, mixed_species_rows, retained_profiles=5629
    )
    assert ": unresolved taxon labels & rare/novel isolates;" in mixed_mp1["species_gap_note"]

    # Unknown category in methods_plate1_coverage_labels raises ValueError (#1034):
    with pytest.raises(ValueError, match="Unknown zero-trait diagnosis_category"):
        plates.methods_plate1_coverage_labels(
            rank_rows,
            [{**mixed_species_rows[0], "diagnosis_category": "Unknown Future Category"}],
            retained_profiles=5629,
        )

    # Non-plant eukaryotes (Blastocystis, Trichomonas, Homo sapiens, Candida) use a
    # lineage-neutral eukaryote label rather than calling every eukaryote fungal (#1034):
    for taxon_id, taxon_name in (
        ("NCBITaxon:12967", "Blastocystis"),
        ("NCBITaxon:5721", "Trichomonas"),
        ("NCBITaxon:9606", "Homo sapiens"),
        ("NCBITaxon:5476", "Candida albicans"),
    ):
        euk_label = plates.plate6_remediation_label(
            {
                "taxon_id": taxon_id,
                "taxon_name": taxon_name,
                "diagnosis_category": "Non-Bacterial / Fungal Eukaryote",
                "suggested_remediation": (
                    "Integrate specialized microeukaryotic trait ontologies into KG-Microbe"
                ),
            }
        )
        assert euk_label == "Non-bacterial eukaryote"
        assert "fungal" not in euk_label.lower()


def test_coverage_run_info_validates_strain_rollup_and_profile_count_agreement(
    tmp_path: Path,
) -> None:
    """Coverage population helper validates strain_rollup and table profile counts (#982)."""
    from mtp.quoted_results import format_coverage_population, read_coverage_run_info

    summary_path = tmp_path / "profile_trait_mapping_summary.tsv"
    summary_path.write_text(
        "study_id\texperiment_id\n" + "".join(f"S{i % 932}\tE{i}\n" for i in range(5629)),
        encoding="utf-8",
    )
    meta_rows = [{"study_id": f"S{i % 932}", "profile_id": f"P{i}"} for i in range(5629)]
    prov_path = tmp_path / "provenance.json"
    prov_path.write_text(
        json.dumps(
            {
                "strain_rollup": "phenotype",
                "population": {
                    "host_species": "Homo sapiens",
                    "sequencing_types": ["16S", "WMS"],
                },
                "counts": {"selected_profiles": 5629},
            }
        ),
        encoding="utf-8",
    )
    info = read_coverage_run_info(tmp_path, study_meta_rows=meta_rows)
    assert info.retained_profiles == 5629
    assert info.retained_studies == 932
    assert info.strain_rollup == "phenotype"
    assert format_coverage_population(info.population) == (
        "all human 16S/WMS signatures in rank table"
    )
    assert format_coverage_population(None) == "population unrecorded in rank table"

    prov_path.write_text("{}", encoding="utf-8")
    info_unrecorded = read_coverage_run_info(tmp_path, study_meta_rows=meta_rows)
    assert info_unrecorded.strain_rollup == "unrecorded"

    prov_path.write_text(
        json.dumps({"strain_rollup": "bogus"}),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Unknown strain_rollup"):
        read_coverage_run_info(tmp_path, study_meta_rows=meta_rows)

    prov_path.write_text(
        json.dumps(
            {
                "strain_rollup": "off",
                "counts": {"selected_profiles": 9999},
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(
        ValueError,
        match=(
            r"disagrees with profile_trait_mapping_summary\.tsv "
            r"\(5629 rows\); rerun `just taxa-coverage`"
        ),
    ):
        read_coverage_run_info(tmp_path, study_meta_rows=meta_rows)

    no_summary_dir = tmp_path / "no_summary_dir_with_prov"
    no_summary_dir.mkdir(exist_ok=True)
    (no_summary_dir / "provenance.json").write_text(
        json.dumps(
            {
                "strain_rollup": "off",
                "counts": {"selected_profiles": 7329},
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(
        ValueError,
        match=(
            r"disagrees with study_trait_profile_study_metadata\.tsv "
            r"\(5629 rows\); rerun `just taxa-coverage`"
        ),
    ):
        read_coverage_run_info(no_summary_dir, study_meta_rows=meta_rows)

    prov_path.write_text(
        json.dumps({"strain_rollup": "off"}),
        encoding="utf-8",
    )
    summary_path.write_text(
        "study_id\texperiment_id\nS0\tE0\n",
        encoding="utf-8",
    )
    with pytest.raises(
        ValueError,
        match=(
            r"profile_trait_mapping_summary\.tsv \(1 profiles across 1 studies\) "
            r"disagrees.*rerun `just taxa-coverage`"
        ),
    ):
        read_coverage_run_info(tmp_path, study_meta_rows=meta_rows)

    # Empty (0-row) profile_trait_mapping_summary.tsv is rejected (#985):
    summary_path.write_text("study_id\texperiment_id\n", encoding="utf-8")
    with pytest.raises(
        ValueError,
        match=r"profile_trait_mapping_summary\.tsv has 0 rows; rerun `just taxa-coverage`",
    ):
        read_coverage_run_info(tmp_path, profile_summary_rows=[])

    # Missing coverage artifacts never silently fall back to
    # study_trait_profile_study_metadata.tsv (#985):
    empty_dir = tmp_path / "empty_cov_dir"
    empty_dir.mkdir(exist_ok=True)
    info_missing = read_coverage_run_info(empty_dir, study_meta_rows=meta_rows)
    assert info_missing.retained_profiles == 0
    assert info_missing.retained_studies == 0
    with pytest.raises(
        ValueError,
        match=r"Cannot determine coverage profile count.*rerun `just taxa-coverage`",
    ):
        read_coverage_run_info(empty_dir, study_meta_rows=meta_rows, require_counts=True)


def test_deck_and_plates_derive_corpus_and_trait_counts_from_tables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Deck and Methods Plates I/II derive corpus, organism, and trait counts (#755, #988)."""
    with pytest.raises(FileNotFoundError, match="taxa_trait_matrix"):
        plates.matrix_counts(tmp_path)

    derived = tmp_path / "data" / "derived"
    derived.mkdir(parents=True, exist_ok=True)
    matrix_path = derived / "taxa_trait_matrix.tsv"
    cols_path = derived / "taxa_trait_matrix_columns.tsv"
    matrix_path.write_text("taxon_id\n", encoding="utf-8")
    cols_path.write_text("column_id\n", encoding="utf-8")
    with pytest.raises(ValueError, match="0 organism rows"):
        plates.matrix_counts(tmp_path)
    matrix_path.write_text("taxon_id\nNCBITaxon:1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="0 trait column rows"):
        plates.matrix_counts(tmp_path)
    cols_path.write_text("column_id\nmediadive.medium:M0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="0 retained trait columns"):
        plates.matrix_counts(tmp_path)
    cols_path.write_text("column_id\nT0\n", encoding="utf-8")
    matrix_path.write_text("taxon_id\tT0\nNCBITaxon:1\t0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="0 trait-bearing"):
        plates.matrix_counts(tmp_path)

    rank_rows = _coverage_rank_rows()
    zero_rows = _zero_trait_rows()
    metrics = _mock_rerun_repo_for_deck(
        tmp_path,
        monkeypatch,
        rank_rows,
        zero_rows,
        matrix_taxa=6120,
        trait_bearing_taxa=3680,
        trait_count=344,
        mediadive_trait_count=2333,
    )
    assert metrics["matrix_taxa"] == 6120
    assert metrics["trait_bearing_taxa"] == 3680
    assert metrics["trait_count"] == 344
    assert metrics["raw_trait_count"] == 2677
    assert metrics["mediadive_trait_count"] == 2333
    tables_read = {p.name for p in deck.TABLES_READ}
    assert "taxa_trait_matrix.tsv" in tables_read
    assert "taxa_trait_matrix_columns.tsv" in tables_read
    assert "condition_trait_module_trait_metadata.tsv" in tables_read

    # Verify record_problems enforces matrix_taxa and trait_count presence & agreement (#988, #998):
    for missing_key in ("matrix_taxa", "trait_count"):
        reduced_counts = {k: v for k, v in metrics["plate_counts"].items() if k != missing_key}
        assert deck.record_problems(reduced_counts, "v2.0", "v2.0") == [
            f'the plates record no {missing_key} count, so its slides would print "?" (#682); '
            "redraw them with `just figure-review-plates`"
        ]
    assert (
        deck.record_problems(
            metrics["plate_counts"],
            "v2.0",
            "v2.0",
            matrix_taxa=6120,
            trait_count=344,
        )
        == []
    )
    assert deck.record_problems(
        {**metrics["plate_counts"], "matrix_taxa": 5829, "trait_count": 317},
        "v2.0",
        "v2.0",
        matrix_taxa=6120,
        trait_count=344,
    ) == [
        "the plates record matrix_taxa=5829 and the deck reads 6120 (#988)",
        "the plates record trait_count=317 and the deck reads 344 (#988)",
    ]

    # Verify load_rerun_metrics guards on missing/zero retained_studies/retained_profiles,
    # mismatched retained_trait_count, and empty condition_trait_module_trait_metadata.tsv (#998):
    from mtp.quoted_results import CoverageRunInfo

    real_cov_info = deck.read_coverage_run_info
    for bad_studies, bad_profiles, err_match in (
        (None, 5629, "missing retained_studies"),
        (0, 5629, "missing retained_studies"),
        (932, None, "missing retained_profiles"),
        (932, 0, "missing retained_profiles"),
    ):
        monkeypatch.setattr(
            deck,
            "read_coverage_run_info",
            lambda *_a, _s=bad_studies, _p=bad_profiles, **_kw: CoverageRunInfo(
                strain_rollup="off",
                population=None,
                selected_profiles=_p,
                retained_profiles=_p,
                retained_studies=_s,
            ),
        )
        with pytest.raises(ValueError, match=err_match):
            deck.load_rerun_metrics(tmp_path)
    monkeypatch.setattr(deck, "read_coverage_run_info", real_cov_info)

    base_read_tsv = deck.read_tsv
    monkeypatch.setattr(
        deck,
        "read_tsv",
        lambda p: (
            [{**r, "retained_trait_count": "317"} for r in base_read_tsv(p)]
            if p.name == "trait_profile_paired_contrast_trait_stats_pooled.tsv"
            else base_read_tsv(p)
        ),
    )
    with pytest.raises(ValueError, match="retained_trait_count"):
        deck.load_rerun_metrics(tmp_path)
    monkeypatch.setattr(
        deck,
        "read_tsv",
        lambda p: [] if p.name == "condition_trait_module_trait_metadata.tsv" else base_read_tsv(p),
    )
    with pytest.raises(ValueError, match="0 displayed trait rows"):
        deck.load_rerun_metrics(tmp_path)
    monkeypatch.setattr(deck, "read_tsv", base_read_tsv)

    # Verify build_deck stops when plates_provenance.json records stale matrix_taxa or trait_count:
    monkeypatch.setattr(deck, "load_rerun_metrics", lambda _r: dict(metrics))
    monkeypatch.setattr(
        deck,
        "load_cellulose_captions",
        lambda _r: {"statements": {"fragile": ""}},
    )
    monkeypatch.setattr(deck, "cellulose_revision", lambda _r: "deadbeef")
    monkeypatch.setattr(deck, "REPO_ROOT", tmp_path)
    plates_prov = tmp_path / deck.PLATES_DIR / "plates_provenance.json"
    plates_prov.parent.mkdir(parents=True, exist_ok=True)
    plates_prov.write_text(
        json.dumps(
            {
                "counts": {
                    **metrics["plate_counts"],
                    "matrix_taxa": 5829,
                    "trait_count": 317,
                }
            }
        ),
        encoding="utf-8",
    )
    cell_fig_prov = tmp_path / deck.CELLULOSE_DIR / "figures" / "figures_provenance.json"
    cell_fig_prov.parent.mkdir(parents=True, exist_ok=True)
    cell_fig_prov.write_text("{}", encoding="utf-8")
    cell_prov = tmp_path / deck.CELLULOSE_DIR / "cellulose_decr_provenance.json"
    cell_prov.write_text(
        json.dumps({"contrast_classifier_version": metrics["contrast_classifier"]}),
        encoding="utf-8",
    )
    with pytest.raises(
        SystemExit,
        match=(
            r"matrix_taxa=5829 and the deck reads 6120"
            r"[\s\S]*trait_count=317 and the deck reads 344"
        ),
    ):
        deck.build_deck(
            tmp_path,
            tmp_path / "slides",
            tmp_path / "prov",
            trees={},
        )

    # Verify build_deck calls check_coverage_table_sync with require_enrichment_infographic=True:
    plates_prov.write_text(json.dumps({"counts": metrics["plate_counts"]}), encoding="utf-8")
    monkeypatch.setattr(deck, "plate_revision", lambda _r: "deadbeef")
    monkeypatch.setattr(
        deck,
        "placed_slides",
        lambda items, _r, inc, _w: [
            dict(it) for it in items if not inc.add(it["figure_file_path"])
        ],
    )
    monkeypatch.setattr(deck, "cellulose_decr_slides", lambda *_a, **_kw: [])
    monkeypatch.setattr(deck, "get_remaining_appendix_slides", lambda *_a, **_kw: [])
    prev_slides_dir = tmp_path / deck.DECK_DIR / "slides"
    prev_slides_dir.mkdir(parents=True, exist_ok=True)
    for m_name in ("slide_manifest_v1.tsv", "slide_manifest_v2.tsv"):
        (prev_slides_dir / m_name).write_text(
            "slide\tfigure_file_path\tdeck_section\tcode_path\n",
            encoding="utf-8",
        )
    with pytest.raises(
        ValueError,
        match=r"Missing data/derived/ora_summary_figures/enrichment_infographic\.png slide",
    ):
        deck.build_deck(
            tmp_path,
            tmp_path / "slides",
            tmp_path / "prov",
            trees={},
        )

    # Verify Methods Plate I takeaway guards on missing/zero corpus or trait-bearing counts:
    for bad_key, bad_val in (
        ("retained_studies", None),
        ("retained_studies", 0),
        ("retained_profiles", None),
        ("retained_profiles", 0),
        ("trait_bearing_taxa", 0),
    ):
        with pytest.raises(ValueError, match=bad_key):
            deck.methods_plate_one_takeaway({**metrics, bad_key: bad_val})

    # Verify Methods Plate I takeaway, Methods Plate II caveat, Plate VII selection_reason,
    # condition_trait_module_clustered_heatmap title, and enrichment_infographic takeaway:
    new_slides = deck.get_new_slides_metadata(metrics)
    by_analysis = {s["analysis"]: s for s in new_slides}
    # Plates II and VII are shown under the names the generator draws them (#2459, #2564)
    assert by_analysis["tufte_plate_2"]["figure_file_path"] == (
        f"{deck.PLATES_DIR}{plates.PLATE2_FILE}"
    )
    assert by_analysis["tufte_plate_7"]["figure_file_path"] == (
        f"{deck.PLATES_DIR}{plates.PLATE7_FILE}"
    )
    # The guild Sankey is the redrawn combined figure; PR #315's are no slide (#2464)
    oxygen = by_analysis["oxygen_guild_sankey_combined"]
    assert oxygen["figure_file_path"] == deck.GUILD_SANKEY_COMBINED
    # The slide quotes its figure's provenance (#2492) and the #2506 test's (#2542)
    assert oxygen["quoted_tables"] == [
        deck.GUILD_SANKEYS_PROVENANCE,
        deck.COENRICHMENT_PROVENANCE,
        deck.COENRICHMENT_NULL,
    ]
    # The six-trait slides are the redrawn figures, credited to both (#2471)
    for direction, word in (("inc", "increased"), ("dec", "decreased")):
        six = by_analysis[f"six_trait_sankey_{word}"]
        assert six["figure_file_path"] == deck.SIX_SANKEYS[direction]
        assert six["code_path"] == "src/mtp/six_trait_sankeys.py"
        assert six["owner"] == "Ilyas / Marcin"
        assert six["tag"] == f"Six-trait ORA Sankey · {word}, redrawn from the final rerun"
        assert six["design_credit"] == "Ilyas, PR #315"
        assert six["caveat"].endswith("Design: Ilyas, PR #315.")
        assert six["quoted_tables"] == [deck.SIX_SANKEYS_PROVENANCE]
        assert deck.unmerged_source(six["code_path"]) is None
    # A redrawn Ilyas figure credits both (#2495)
    assert oxygen["owner"] == "Ilyas / Marcin"
    assert oxygen["tag"] == ("Oxygen-group ORA Sankey, redrawn from the final rerun")
    # The design is credited in the source note, not the header (#2512)
    assert oxygen["design_credit"] == "Ilyas, PR #315"
    assert "Ilyas" not in oxygen["tag"]
    assert oxygen["code_path"] == "src/mtp/guild_sankeys.py"
    assert deck.unmerged_source(oxygen["code_path"]) is None
    # The slides the paper does not cite are gone; the Feces-vs-Other slide shows main's map
    assert not [s for s in new_slides if s["figure_file_path"] in deck.UNCITED_FIGURES]
    feces_other = by_analysis["table1_traits_focus_feces_other"]
    assert feces_other["figure_file_path"] == (
        "data/derived/table1_map_slides/table1_map_focus_feces_other.png"
    )
    assert feces_other["code_path"] == "src/mtp/table1_map_slides.py"
    assert feces_other["quoted_tables"] == deck.table1_map_quoted_tables()
    assert not [
        s
        for s in new_slides
        if "Sankey_Diagrams/" in s["figure_file_path"] and "six_trait" not in s["figure_file_path"]
    ]
    assert (
        "6,120 BugSigDB taxa (3,680 with any KG-Microbe annotation, incl. MediaDive) "
        "\N{MULTIPLICATION SIGN} 344 normalized traits"
        in (by_analysis["methods_plate_1"]["takeaway"])
    )
    assert "how 344 KG-Microbe traits narrow to" in by_analysis["methods_plate_2"]["caveat"]
    assert (
        "all 344 traits across all three analytical arms"
        in (by_analysis["tufte_plate_7"]["selection_reason"])
    )
    assert by_analysis["condition_trait_module_clustered_heatmap"]["title"].endswith(
        "(top 60 of 344 traits)"
    )

    enr_row: dict[str, str] = {
        "figure_file_path": deck.SEPTEMBER_INFOGRAPHIC,
        "title": "",
        "takeaway": "",
        "caveat": "",
    }
    # The slide shows the infographic redrawn on main and stops without its provenance (#2599)
    with pytest.raises(FileNotFoundError, match="ora_summary_figures_provenance"):
        deck.update_previous_slide_text(dict(enr_row), metrics)
    with_record = {**metrics, "ora_summary_record": _ora_summary_record(4670, 344)}
    enr_row["title"], enr_row["takeaway"], enr_row["caveat"] = deck.update_previous_slide_text(
        enr_row, with_record
    )
    assert enr_row["figure_file_path"] == deck.ORA_SUMMARY_INFOGRAPHIC
    assert enr_row["code_path"] == "src/mtp/ora_summary_figures.py"
    assert deck.unmerged_source(enr_row["code_path"]) is None
    assert enr_row["code_ref"] == "c" * 40
    # A redrawn Ilyas figure credits both, the design in the caveat (#2495, #2512)
    assert enr_row["owner"] == "Ilyas / Marcin"
    assert "Ilyas" not in enr_row["tag"]
    assert enr_row["caveat"].endswith("Design: Ilyas, PR #315.")
    assert "(4,670 human profiles \N{MULTIPLICATION SIGN} 344 traits;" in enr_row["takeaway"]
    assert "317" not in enr_row["takeaway"]
    assert "September" not in enr_row["caveat"]
    # Panel B ranks BugSigDB conditions and says how many rest on one study (#2629)
    assert "BugSigDB conditions" in enr_row["caveat"]
    assert "two of them from a single study" in enr_row["caveat"]
    assert "diseases" not in enr_row["caveat"]

    all_slides = [*new_slides, enr_row]
    deck.check_coverage_table_sync(metrics, all_slides, require_enrichment_infographic=True)
    with pytest.raises(ValueError, match="enrichment_infographic"):
        deck.check_coverage_table_sync(metrics, new_slides, require_enrichment_infographic=True)

    # Restoring any of the old corpus/trait literals fails check_coverage_table_sync:
    mp1 = by_analysis["methods_plate_1"]
    mp2 = by_analysis["methods_plate_2"]
    tp1 = by_analysis["tufte_plate_1"]
    tp7 = by_analysis["tufte_plate_7"]
    hm = by_analysis["condition_trait_module_clustered_heatmap"]
    for mutated_slide in (
        {**mp1, "takeaway": mp1["takeaway"].replace("932 BugSigDB", "959 BugSigDB")},
        {**mp1, "takeaway": mp1["takeaway"].replace("5,629 retained", "6,356 retained")},
        {**mp1, "takeaway": mp1["takeaway"].replace("46,865 all-profile", "48,370 all-profile")},
        {**mp1, "takeaway": mp1["takeaway"].replace("4,750 unique", "1,039 unique")},
        {**mp1, "takeaway": mp1["takeaway"].replace("2,335 paired", "1,825 paired")},
        {**mp1, "takeaway": mp1["takeaway"].replace("4,670 paired", "3,650 paired")},
        {**mp1, "takeaway": mp1["takeaway"].replace("6,120 BugSigDB", "5,829 BugSigDB")},
        {**mp1, "takeaway": mp1["takeaway"].replace("3,680 with", "3,574 with")},
        {**mp1, "takeaway": mp1["takeaway"].replace("344 normalized", "317 normalized")},
        {**mp2, "takeaway": mp2["takeaway"].replace("all 959 studies", "all 999 studies")},
        {**mp2, "caveat": mp2["caveat"].replace("344 KG-Microbe", "317 KG-Microbe")},
        {**tp1, "takeaway": tp1["takeaway"].replace("2,335 paired", "1,999 paired")},
        {**tp7, "selection_reason": tp7["selection_reason"].replace("344 traits", "317 traits")},
        {
            **hm,
            "title": hm["title"].replace("(top 60 of 344 traits)", "(top 60 of 317 traits)"),
        },
        {**hm, "takeaway": hm["takeaway"].replace("5,629-profile", "6,356-profile")},
    ):
        broken = [
            mutated_slide if s.get("analysis") == mutated_slide.get("analysis") else s
            for s in all_slides
        ]
        with pytest.raises(ValueError, match="out of sync"):
            deck.check_coverage_table_sync(metrics, broken)

    for bad_enr_takeaway in (
        enr_row["takeaway"].replace("344 traits", "317 traits"),
        enr_row["takeaway"].replace("4,670 human profiles", "4,000 human profiles"),
    ):
        broken_enr = [
            {**enr_row, "takeaway": bad_enr_takeaway}
            if s.get("figure_file_path") == deck.ORA_SUMMARY_INFOGRAPHIC
            else s
            for s in all_slides
        ]
        with pytest.raises(ValueError, match="out of sync"):
            deck.check_coverage_table_sync(metrics, broken_enr, require_enrichment_infographic=True)
    # A figure drawn from another profile count than the rerun's is out of sync too (#2599)
    stale_row = deck.update_previous_slide_text(
        {**enr_row, "figure_file_path": deck.SEPTEMBER_INFOGRAPHIC},
        {**metrics, "ora_summary_record": _ora_summary_record(4700, 344)},
    )
    redrawn = dict(zip(("title", "takeaway", "caveat"), stale_row, strict=True))
    redrawn["figure_file_path"] = deck.ORA_SUMMARY_INFOGRAPHIC
    with pytest.raises(ValueError, match="out of sync"):
        deck.check_coverage_table_sync(
            metrics, [*new_slides, redrawn], require_enrichment_infographic=True
        )

    # Also verify Methods Plate I and Methods Plate II render dynamic organism (6,120),
    # trait-bearing (3,680), raw (2,677), MediaDive (2,333), and retained trait (344) counts:
    plate_repo = tmp_path / "plate_repo"
    cov_dir = plate_repo / "trait-visualization" / "trait-profile-investigation" / "taxa-coverage"
    cov_dir.mkdir(parents=True)
    rank_cols = list(rank_rows[0])
    (cov_dir / "taxa_coverage_by_rank.tsv").write_text(
        "\t".join(rank_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in rank_cols) for r in rank_rows)
        + "\n",
        encoding="utf-8",
    )
    zero_cols = list(zero_rows[0])
    (cov_dir / "top_zero_trait_bugsigdb_taxa.tsv").write_text(
        "\t".join(zero_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in zero_cols) for r in zero_rows)
        + "\n",
        encoding="utf-8",
    )
    (cov_dir / "profile_trait_mapping_summary.tsv").write_text(
        "study_id\texperiment_id\n" + "".join(f"S{i % 932}\tE{i}\n" for i in range(5629)),
        encoding="utf-8",
    )
    (cov_dir / "provenance.json").write_text(
        json.dumps(
            {
                "strain_rollup": "phenotype",
                "population": {
                    "host_species": "Homo sapiens",
                    "sequencing_types": ["16S", "WMS"],
                },
                "counts": {"selected_profiles": 5629},
            }
        ),
        encoding="utf-8",
    )
    (plate_repo / "trait-visualization" / "study_trait_profile_study_metadata.tsv").write_text(
        "study_id\tprofile_id\n" + "".join(f"S{i % 932}\tP{i}\n" for i in range(5629)),
        encoding="utf-8",
    )
    paired_dir = plate_repo / "trait-visualization" / "trait-profile-investigation"
    for stratum, studies_n in (("pooled", "908"), ("feces", "576"), ("feces_excluded", "390")):
        (paired_dir / f"trait_profile_paired_contrast_trait_stats_{stratum}.tsv").write_text(
            "trait\ttrait_label\tpair_count\tstudy_count\tstudy_q_value\t"
            "study_mean_increased_minus_decreased\n"
            + "".join(f"T{i}\ttrait_{i}\t2226\t{studies_n}\t0.01\t0.2\n" for i in range(344)),
            encoding="utf-8",
        )
    six_dir = paired_dir / "six-shared-traits"
    six_dir.mkdir(parents=True, exist_ok=True)
    (six_dir / "six_shared_trait_condition_body_site_direction_contrasts.tsv").write_text(
        "view_key\tcondition\tbody_site_group\tselected_after_bh\n"
        "individual_conditions_direction_contrast\tParkinson's disease\tFeces\tTrue\n",
        encoding="utf-8",
    )
    pd_dir = paired_dir / "PD-cellulose"
    pd_dir.mkdir(parents=True, exist_ok=True)
    (pd_dir / "pd_condition_taxon_trait_network_condition_trait_tests.tsv").write_text(
        "condition\ttrait\tp_value\tq_value\nParkinson's disease\tT0\t0.01\t0.05\n",
        encoding="utf-8",
    )
    p_derived = plate_repo / "data" / "derived"
    p_derived.mkdir(parents=True, exist_ok=True)
    (p_derived / "taxa_trait_matrix.tsv").write_text(
        "taxon_id\ttaxon_name\ttaxonomic_rank\tT0\tmediadive.medium:M0\n"
        + "".join(f"NCBITaxon:{i}\tTaxon {i}\tspecies\t1\t1\n" for i in range(3680))
        + "".join(f"NCBITaxon:{i}\tTaxon {i}\tspecies\t0\t0\n" for i in range(3680, 6120)),
        encoding="utf-8",
    )
    (p_derived / "taxa_trait_matrix_columns.tsv").write_text(
        "column_id\tobject_name\tpredicate_name\n"
        + "".join(f"T{i}\ttrait_{i}\tcapable of\n" for i in range(344))
        + "".join(f"mediadive.medium:M{i}\tmedium_{i}\tgrows in\n" for i in range(2333)),
        encoding="utf-8",
    )
    screen_dir = p_derived / "trait_screen"
    screen_dir.mkdir(parents=True, exist_ok=True)
    (screen_dir / "trait_direction_screen.tsv").write_text(
        "trait\tbh_q_nominal\tby_q_nominal\tstudies_up\tstudies_down\tshare_up\n"
        + "".join(f"T{i}\t0.01\t0.02\t300\t200\t0.6\n" for i in range(344)),
        encoding="utf-8",
    )
    (p_derived / "trait_enrichment_traits_overall_ranked.tsv").write_text(
        "# Stat-Type: fdr_q\ntrait\tinc_hits\tdec_hits\thit_rows\n"
        + "".join(f"T{i}\t10\t2\t12\n" for i in range(344)),
        encoding="utf-8",
    )
    for ora_name in (plates.ORA_ENRICHMENT, plates.ORA_DEPLETION):
        ora_p = plate_repo / ora_name
        ora_p.parent.mkdir(parents=True, exist_ok=True)
        ora_p.write_text("trait\tinc_dec\nT0\tinc\nT1\tdec\n", encoding="utf-8")
    guild_corr = plate_repo / plates.GUILD_CORRELATION
    guild_corr.parent.mkdir(parents=True, exist_ok=True)
    guild_corr.write_text(
        "statistic\tcomparison\tvalue\tp_value\n"
        "discordant_studies\taerobe_up_anaerobe_down\t399\t\n"
        "discordant_studies\tanaerobe_up_aerobe_down\t255\t\n"
        "mcnemar_odds_ratio\taerobe_up_anaerobe_down_vs_reverse\t1.56\t1.95e-08\n",
        encoding="utf-8",
    )
    comp_rows = [
        {**r, "p_value": "NaN", "q_value": "1.0"}
        if r["population"] == ORIENTED
        and r["comparison"] == "fraction"
        and r["numerator"] == "coccus_shaped"
        else r
        for r in (
            _comparison(ALL_STUDIES, 908, ALL_PASSING, (333, 441))
            + _comparison(ORIENTED, 570, ALL_PASSING, (187, 288))
        )
    ]
    comp_p = plate_repo / plates.COMPARISON
    comp_p.parent.mkdir(parents=True, exist_ok=True)
    comp_cols = list(comp_rows[0])
    comp_p.write_text(
        "\t".join(comp_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in comp_cols) for r in comp_rows)
        + "\n",
        encoding="utf-8",
    )
    cal_p = plate_repo / plates.CALIBRATION_CRITERIA
    cal_p.parent.mkdir(parents=True, exist_ok=True)
    cal_p.write_text(
        "criterion\tprocedure\treplicates_recorded\treplicates_required\testimate\n"
        "per_test_level\tscreened_fraction_sign_test\t200\t200\t0.354\n",
        encoding="utf-8",
    )

    real_close = plates.plt.close
    closed: list[Any] = []
    monkeypatch.setattr(plates.plt, "close", lambda fig: closed.append(fig))
    monkeypatch.setattr(plates, "guild_text", lambda _labels: "• Aerobes vs Anaerobes")
    real_trait_labels = plates.trait_labels
    # The synthetic columns table has no METPO:1000608; the real reads stay recorded
    monkeypatch.setattr(
        plates, "trait_labels", lambda repo: {**real_trait_labels(repo), **RAW_FACULTATIVE_LABEL}
    )
    monkeypatch.setattr(
        plates,
        "ora_calls",
        lambda _p: plates.OraCalls(calls=62205, tests=2172718, p_threshold=0.001, fold=1.5),
    )

    plates.INPUTS_READ.clear()
    plates.PLATE_COUNTS.clear()
    assert plates.build_methods_plate1(plate_repo, plate_repo).exists()
    assert plates.PLATE_COUNTS["matrix_taxa"] == 6120
    assert plates.PLATE_COUNTS["trait_count"] == 344
    recorded_inputs = plates.input_record(plate_repo)
    assert "data/derived/taxa_trait_matrix.tsv" in recorded_inputs
    assert "data/derived/taxa_trait_matrix_columns.tsv" in recorded_inputs
    mp1_fig = closed.pop()
    try:
        for check_dpi in (100, 220):
            mp1_fig.set_dpi(check_dpi)
            mp1_fig.canvas.draw()
            ax0 = mp1_fig.axes[0]
            kg_patch = next(
                p
                for p in ax0.patches
                if isinstance(p, plates.mpatches.FancyBboxPatch)
                and abs(p.get_x() - 36.8) < 1e-3
                and abs(p.get_y() - 71.5) < 1e-3
            )
            kg_bbox = kg_patch.get_window_extent()
            kg_title = next(t for t in ax0.texts if "BugSigDB Taxa (" in t.get_text())
            kg_sub = next(t for t in ax0.texts if "Filtered from " in t.get_text())
            t_bbox = kg_title.get_window_extent()
            s_bbox = kg_sub.get_window_extent()
            assert t_bbox.x0 >= kg_bbox.x0
            assert t_bbox.x1 <= kg_bbox.x1
            assert s_bbox.x0 >= kg_bbox.x0
            assert s_bbox.x1 <= kg_bbox.x1
            assert t_bbox.y1 <= kg_bbox.y1
            assert s_bbox.y0 >= kg_bbox.y0
            assert t_bbox.y0 > s_bbox.y1
        mp1_text = "\n".join(
            [
                *(t.get_text() for t in mp1_fig.texts),
                *(t.get_text() for ax in mp1_fig.axes for t in ax.texts),
            ]
        )
        assert (
            "6,120 BugSigDB Taxa (3,680 with any\nKG-Microbe annotation, incl. MediaDive) "
            "\N{MULTIPLICATION SIGN} 344 Traits" in mp1_text
        )
        assert (
            "Filtered from 2,677 raw features by excluding\n"
            "2,333 MediaDive growth-media recipes" in mp1_text
        )
        assert "over M = 6,120 distinct BugSigDB taxa" in mp1_text
        assert "2,226 Paired Experiments" in mp1_text
        assert "4,452 Paired Directional Signatures" in mp1_text
        assert "5,829" not in mp1_text
        assert "317" not in mp1_text
        assert "2,650" not in mp1_text
    finally:
        real_close(mp1_fig)

    # Verify build_methods_plate1 guards on missing/zero retained_studies/retained_profiles
    # and mismatched retained_trait_count (#998):
    real_plate_cov_info = plates.read_coverage_run_info
    for bad_studies, bad_profiles, err_match in (
        (None, 5629, "missing retained_studies"),
        (0, 5629, "missing retained_studies"),
        (932, None, "missing retained_profiles"),
        (932, 0, "missing retained_profiles"),
    ):
        monkeypatch.setattr(
            plates,
            "read_coverage_run_info",
            lambda *_a, _s=bad_studies, _p=bad_profiles, **_kw: CoverageRunInfo(
                strain_rollup="phenotype",
                population=None,
                selected_profiles=_p,
                retained_profiles=_p,
                retained_studies=_s,
            ),
        )
        with pytest.raises(ValueError, match=err_match):
            plates.build_methods_plate1(plate_repo, plate_repo)
    monkeypatch.setattr(plates, "read_coverage_run_info", real_plate_cov_info)

    pooled_stats_path = paired_dir / "trait_profile_paired_contrast_trait_stats_pooled.tsv"
    good_pooled = pooled_stats_path.read_text(encoding="utf-8")
    pooled_stats_path.write_text(
        "trait\ttrait_label\tpair_count\tstudy_count\tretained_trait_count\tstudy_q_value\t"
        "study_mean_increased_minus_decreased\n"
        "T0\ttrait_0\t2226\t908\t317\t0.01\t0.2\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="retained_trait_count"):
        plates.build_methods_plate1(plate_repo, plate_repo)
    pooled_stats_path.write_text(good_pooled, encoding="utf-8")

    # Verify build_methods_plate2 uses background_taxa_m from ORA header when present (#998):
    monkeypatch.setattr(
        plates,
        "ora_calls",
        lambda _p: plates.OraCalls(
            calls=62205,
            tests=2172718,
            p_threshold=0.001,
            fold=1.5,
            background_taxa_m=5999,
        ),
    )
    assert plates.build_methods_plate2(plate_repo, plate_repo).exists()
    mp2_fig = closed.pop()
    try:
        for check_dpi in (100, 220):
            mp2_fig.set_dpi(check_dpi)
            mp2_fig.canvas.draw()
            ax_mp2 = mp2_fig.axes[0]
            mc_patch = next(
                p
                for p in ax_mp2.patches
                if isinstance(p, plates.mpatches.FancyBboxPatch)
                and abs(p.get_x() - 69.8) < 1e-3
                and abs(p.get_y() - 53.5) < 1e-3
            )
            mc_bbox = mc_patch.get_window_extent()
            mc_sub = next(t for t in ax_mp2.texts if "discordant studies:" in t.get_text())
            mc_s_bbox = mc_sub.get_window_extent()
            assert mc_s_bbox.x0 >= mc_bbox.x0
            assert mc_s_bbox.x1 <= mc_bbox.x1
            # Arm 1's card subtitle and its normalization box fit their boxes (#2545)
            arm1_header = next(
                p
                for p in ax_mp2.patches
                if isinstance(p, plates.mpatches.FancyBboxPatch)
                and abs(p.get_x() - 1.5) < 1e-3
                and abs(p.get_y() - 83.5) < 1e-3
            ).get_window_extent()
            arm1_subtitle = next(
                t for t in ax_mp2.texts if t.get_text().startswith("Per-Trait z-Scores")
            ).get_window_extent()
            assert arm1_header.x0 <= arm1_subtitle.x0 <= arm1_subtitle.x1 <= arm1_header.x1
            norm_box = next(
                p
                for p in ax_mp2.patches
                if isinstance(p, plates.mpatches.FancyBboxPatch)
                and abs(p.get_x() - 3.3) < 1e-3
                and abs(p.get_y() - 68.5) < 1e-3
            ).get_window_extent()
            # The legacy labels fit the comparison box (#2562)
            ora_box = next(
                p
                for p in ax_mp2.patches
                if isinstance(p, plates.mpatches.FancyBboxPatch)
                and abs(p.get_x() - 36.55) < 1e-3
                and abs(p.get_y() - 38.5) < 1e-3
            ).get_window_extent()
            for figure in plates.LEGACY_ORA_FIGURES.values():
                label = next(
                    t for t in ax_mp2.texts if t.get_text() == figure["drawn_as"]
                ).get_window_extent()
                assert ora_box.x0 <= label.x0 <= label.x1 <= ora_box.x1
            for prefix in ("1. Compositional Normalization", "share of retained trait counts"):
                box = next(
                    t for t in ax_mp2.texts if t.get_text().startswith(prefix)
                ).get_window_extent()
                assert norm_box.x0 <= box.x0 <= box.x1 <= norm_box.x1
                assert norm_box.y0 <= box.y0 <= box.y1 <= norm_box.y1
        mp2_text = "\n".join(
            [
                *(t.get_text() for t in mp2_fig.texts),
                *(t.get_text() for ax in mp2_fig.axes for t in ax.texts),
            ]
        )
        # Arm 1's transform as native_composition.build_zscore_matrix computes it (#2545)
        assert "Per-Trait z-Scores of Compositional Shares & Stratified Contrasts" in mp2_text
        assert "1. Compositional Normalization (4,452 \N{MULTIPLICATION SIGN} 344)" in mp2_text
        assert (
            "share of retained trait counts per profile → log1p(1,000 \N{MULTIPLICATION SIGN} "
            "share)\n→ per-trait z-score across the 4,452 paired profiles" in mp2_text
        )
        for stale in ("Dual Normalization", "assertion count", "row z-score", "Row/Col"):
            assert stale not in mp2_text
        assert (
            "2\N{MULTIPLICATION SIGN}2 Hypergeometric Over-Representation (M = 5,999 Taxa)"
            in mp2_text
        )
        assert (
            "654 discordant studies: 399 Aerobe↑/Anaerobe↓\n"
            "vs 255 opposite (OR = 1.56, nominal p = 1.9 \N{MULTIPLICATION SIGN} "
            "10\N{SUPERSCRIPT MINUS}\N{SUPERSCRIPT EIGHT}, 1 test)" in mp2_text
        )
        assert "1.56, p =" not in mp2_text
        # The legacy bars are labelled as such (#1036)
        assert "Legacy Rollup (not rerun):" in mp2_text
        assert "pre-Oct." not in mp2_text
        assert "100,999 Depl. calls (317 traits)" in mp2_text
        assert "63,292 Enrich. (no recorded source)" in mp2_text
        assert "Legacy Assertion Rollup:" not in mp2_text
        assert "Pass conservative 344-trait\nBenjamini\N{EN DASH}Yekutieli q ≤ 0.05" in mp2_text
        assert "Aggregated across N = 908 unique studies" in mp2_text
        assert "344-trait BH/BY screen (fixes 0.354 screening bias)" in mp2_text
        assert "344 traits pass BH₃₄₄ ≤ 0.05" in mp2_text
        assert "+ Arm 3 BH₃₄₄ ≤ 0.05 + Arm 2 ORA" in mp2_text
        assert "344 Biological Traits" in mp2_text
        assert "Cellulose ↓ nominal p=4.1e-06 (1/5 tests)" in mp2_text
        assert "5,829" not in mp2_text
        # The only 317 on the plate is the legacy bar's scope (#2562)
        legacy = plates.LEGACY_ORA_FIGURES["legacy_rollup_depletion_calls"]["drawn_as"]
        assert "317" not in mp2_text.replace(legacy, "")
    finally:
        real_close(mp2_fig)

    # Exercise the real Plate II and VII call sites, not just read_tsv's guard
    # helper. Dropping adjusted_ora=True at either builder must fail (#1502).
    ranked_path = p_derived / "trait_enrichment_traits_overall_ranked.tsv"
    adjusted_rankings = ranked_path.read_text(encoding="utf-8")
    ranked_path.write_text(
        adjusted_rankings.replace("# Stat-Type: fdr_q", "# Stat-Type: p_value"),
        encoding="utf-8",
    )
    try:
        for builder in (plates.build_methods_plate2, plates.build_plate7):
            existing_figures = set(plates.plt.get_fignums())
            try:
                with pytest.raises(ValueError, match="Nominal ORA input is not FDR-controlled"):
                    builder(plate_repo, plate_repo)
            finally:
                for number in set(plates.plt.get_fignums()) - existing_figures:
                    real_close(number)
    finally:
        ranked_path.write_text(adjusted_rankings, encoding="utf-8")

    # Mismatched trait_direction_screen.tsv row count raises ValueError:
    (screen_dir / "trait_direction_screen.tsv").write_text(
        "trait\tbh_q_nominal\tby_q_nominal\tstudies_up\tstudies_down\tshare_up\n"
        "T0\t0.01\t0.02\t300\t200\t0.6\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match=r"trait_direction_screen\.tsv has 1 rows"):
        plates.build_methods_plate2(plate_repo, plate_repo)


def test_committed_phenotype_coverage_tables_drive_deck_and_plate6(tmp_path: Path) -> None:
    """Committed phenotype coverage tables drive Plate VI and deck text (#1015, #1009, #1035)."""
    cov_dir = REPO / "trait-visualization" / "trait-profile-investigation" / "taxa-coverage"
    rank_rows = deck.read_tsv(cov_dir / "taxa_coverage_by_rank.tsv")
    zero_rows = deck.read_tsv(cov_dir / "top_zero_trait_bugsigdb_taxa.tsv")
    summary_rows = deck.read_tsv(cov_dir / "profile_trait_mapping_summary.tsv")
    meta_rows = deck.read_tsv(
        REPO / "trait-visualization" / "study_trait_profile_study_metadata.tsv"
    )
    expected_profiles = len(summary_rows)
    expected_studies = len({r["study_id"] for r in summary_rows if r.get("study_id")})
    assert expected_profiles > 0
    assert expected_studies > 0
    assert len(meta_rows) == expected_profiles
    assert len({r["study_id"] for r in meta_rows if r.get("study_id")}) == expected_studies

    cov_info = deck.read_coverage_run_info(
        cov_dir,
        profile_summary_rows=summary_rows,
        study_meta_rows=meta_rows,
        require_counts=True,
    )
    assert cov_info.strain_rollup == "phenotype"
    assert cov_info.retained_profiles == expected_profiles
    assert cov_info.retained_studies == expected_studies

    present_ranks = [r for r in rank_rows if int(r[deck.COVERAGE_TOTAL_TAXA_COL]) > 0]
    by_rank = {r["taxonomic_rank"]: r for r in present_ranks}
    sp = by_rank["species"]
    gen = by_rank["genus"]
    fam = by_rank["family"]
    gen_occ = float(gen[deck.COVERAGE_TRAIT_BEARING_OCC_PCT_COL])
    fam_occ = float(fam[deck.COVERAGE_TRAIT_BEARING_OCC_PCT_COL])
    gen_unique = float(gen[deck.COVERAGE_TRAIT_BEARING_PCT_COL])
    sp_unique = float(sp[deck.COVERAGE_TRAIT_BEARING_PCT_COL])
    sp_occ = float(sp[deck.COVERAGE_TRAIT_BEARING_OCC_PCT_COL])
    sp_zero_pct = float(sp[deck.COVERAGE_ZERO_TRAIT_PCT_COL])
    sp_zero_occ_pct = float(sp[deck.COVERAGE_ZERO_TRAIT_OCC_PCT_COL])
    sp_zero_taxa = int(sp[deck.COVERAGE_ZERO_TRAIT_TAXA_COL])
    sp_total_taxa = int(sp[deck.COVERAGE_TOTAL_TAXA_COL])
    sp_zero_occ = int(sp[deck.COVERAGE_ZERO_TRAIT_OCC_COL])
    sp_total_occ = int(sp[deck.COVERAGE_TOTAL_OCC_COL])
    total_occ = sum(int(r[deck.COVERAGE_TOTAL_OCC_COL]) for r in present_ranks)
    total_taxa = sum(int(r[deck.COVERAGE_TOTAL_TAXA_COL]) for r in present_ranks)
    gen_fam_occ = (
        f"{gen_occ:.1f}%"
        if f"{gen_occ:.1f}" == f"{fam_occ:.1f}"
        else f"{gen_occ:.1f}%/{fam_occ:.1f}%"
    )

    p6 = plates.plate6_text(rank_rows, zero_rows)
    assert f"{gen_fam_occ} trait coverage" in p6["subtitle"]
    assert (
        f"{sp_zero_pct:.1f}% of distinct Species ({sp_zero_occ_pct:.1f}% of species occurrences)"
        in p6["subtitle"]
    )
    assert (
        f"Species: {sp_unique:.1f}% unique / {sp_occ:.1f}% occurrences vs Genus: "
        f"{gen_unique:.1f}% / {gen_occ:.1f}%" in p6["panel_a_title"]
    )
    mp1_cov = plates.methods_plate1_coverage_labels(
        rank_rows,
        zero_rows,
        retained_profiles=cov_info.retained_profiles,
        population=cov_info.population,
    )
    assert mp1_cov["occurrences_title"] == f"{total_occ:,} All-Profile Taxon Occurrences"
    assert mp1_cov["taxa_subtitle"].startswith(
        f"{total_taxa:,} unique NCBI TaxIDs across {expected_profiles:,} retained profiles"
    )
    assert (
        f"Species gap ({sp_zero_occ_pct:.0f}% of species occurrences)"
        in mp1_cov["species_gap_note"]
    )

    metrics = {
        "taxa_coverage_by_rank": {r["taxonomic_rank"]: r for r in rank_rows},
        "zero_trait_rows": zero_rows,
        "coverage_strain_rollup": cov_info.strain_rollup,
        "coverage_population": cov_info.population,
    }
    caveat = deck.methods_plate_one_caveat(metrics)
    assert (
        f"Genus/Family {gen_fam_occ} vs Species {sp_occ:.1f}% occurrences / "
        f"{sp_unique:.1f}% unique species" in caveat
    )
    assert f"strain_rollup={cov_info.strain_rollup}" in caveat
    p6_takeaway, p6_caveat = deck.plate_six_text(metrics)
    assert f"Genus ({gen_occ:.1f}%) and Family ({fam_occ:.1f}%) occurrences" in p6_takeaway
    assert (
        f"{sp_zero_pct:.1f}% of distinct species ({sp_zero_taxa:,}/{sp_total_taxa:,}) and "
        f"{sp_zero_occ_pct:.1f}% of species occurrences ({sp_zero_occ:,}/{sp_total_occ:,})"
        in p6_takeaway
    )
    assert f"strain_rollup={cov_info.strain_rollup}" in p6_takeaway

    active_zero_rows = [r for r in zero_rows if int(r.get("signature_occurrences", "0")) > 0]
    zero_taxa_count = len(active_zero_rows)
    zero_occ_count = sum(int(r["signature_occurrences"]) for r in active_zero_rows)
    assert (
        f"Auditing the top {zero_taxa_count} zero-trait taxa ({zero_occ_count:,} occurrences)"
        in p6_caveat
    )
    alias_rows = [
        r for r in active_zero_rows if r.get("diagnosis_category") == "NCBI TaxID Desynchronization"
    ]
    assert alias_rows
    for alias_row in alias_rows:
        target = deck._extract_alias_target(alias_row)
        assert target is not None
        name = alias_row.get("taxon_name") or alias_row["taxon_id"]
        occ = int(alias_row["signature_occurrences"])
        st = int(alias_row["study_count"])
        assert (
            f"{name} ({alias_row['taxon_id']} → {target}, {occ} occs across {st} studies)"
            in p6_caveat
        )
    assert plates.build_plate6(REPO, tmp_path).exists()

    # Committed trait metadata and pooled stats match their paired matrices and stats tables
    # (#1015, #1035):
    mod_traits = deck.read_tsv(
        REPO / "trait-visualization" / "condition_trait_module_trait_metadata.tsv"
    )
    mod_matrix = deck.read_tsv(
        REPO / "trait-visualization" / "condition_trait_module_clustered_heatmap_matrix.tsv"
    )
    pooled_stats = deck.read_tsv(
        REPO
        / "trait-visualization"
        / "trait-profile-investigation"
        / "trait_profile_paired_contrast_trait_stats_pooled.tsv"
    )
    all_stats = deck.read_tsv(
        REPO
        / "trait-visualization"
        / "trait-profile-investigation"
        / "trait_profile_paired_contrast_trait_stats.tsv"
    )
    assert mod_traits
    assert mod_matrix
    assert [r["display_label"] for r in mod_traits] == [col for col in mod_matrix[0] if col]
    expected_pooled_traits = [r["trait"] for r in all_stats if r.get("stratum") == "pooled"]
    assert expected_pooled_traits
    assert [r["trait"] for r in pooled_stats] == expected_pooled_traits
    assert {int(r["correction_family_size"]) for r in pooled_stats} == {len(pooled_stats)}
    retained_counts = {int(r["retained_trait_count"]) for r in pooled_stats}
    assert len(retained_counts) == 1
    assert next(iter(retained_counts)) >= len(pooled_stats)


WILCOXON = "two-sided Wilcoxon signed-rank test vs zero"


def test_pd_network_slide_and_cover_label_nominal_p_and_exclude_unrun_tests(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """PD network slide and cover label Wilcoxon p nominal and exclude unrun tests (#1430)."""
    rank_rows = _coverage_rank_rows()
    zero_rows = _zero_trait_rows()
    metrics = _mock_rerun_repo_for_deck(tmp_path, monkeypatch, rank_rows, zero_rows)

    base_read_tsv = deck.read_tsv
    # Place a tested row with q_value NaN FIRST in file order (#1562), outside the BH family:
    outside_nan_q_row = {
        "condition": "HIV infection",
        "trait": "rod shaped",
        "mean_contrast": "0.100",
        "paired_study_count": "3",
        "positive_study_count": "2",
        "negative_study_count": "1",
        "p_value": "0.03",
        "q_value": "NaN",
        "passes_min_paired_studies": "False",
        "test": WILCOXON,
    }
    net_rows = [
        outside_nan_q_row,
        {
            "condition": "Parkinson's disease",
            "trait": "moderately halophilic",
            "mean_contrast": "0.312",
            "paired_study_count": "17",
            "positive_study_count": "14",
            "negative_study_count": "3",
            "p_value": "0.000167",
            "q_value": "0.0561",
            "passes_min_paired_studies": "True",
            "test": WILCOXON,
        },
        {
            "condition": "Parkinson's disease",
            "trait": "cellulose catabolic process",
            "mean_contrast": "-0.120",
            "paired_study_count": "17",
            "positive_study_count": "5",
            "negative_study_count": "12",
            "p_value": "0.01",
            "q_value": "0.10",
            "passes_min_paired_studies": "True",
            "test": WILCOXON,
        },
    ]
    monkeypatch.setattr(
        deck,
        "read_tsv",
        lambda p, quoted=True: (
            list(net_rows)
            if p.name == "pd_condition_taxon_trait_network_condition_trait_tests.tsv"
            else base_read_tsv(p, quoted)
        ),
    )

    loaded = deck.load_rerun_metrics(tmp_path)
    loaded["plate_counts"] = metrics["plate_counts"]
    loaded["cellulose_statements"] = metrics["cellulose_statements"]
    assert loaded["pd_net_total"] == 2
    assert loaded["pd_net_tested"] == 2
    assert loaded["pd_net_untested"] == 0
    assert loaded["pd_net_lead"] is loaded["pd_halo_wilcoxon"]
    assert "(pd_cellulose_interaction_model.tsv, 2 of its 2 nominal tests shown)" in (
        deck.pd_direction_caveat(loaded["pd_interaction"], loaded["pd_interaction_positive"])
    )
    pd_app_png = (
        tmp_path
        / "trait-visualization"
        / "trait-profile-investigation"
        / "PD-cellulose"
        / "pd_custom_diag.png"
    )
    pd_app_png.parent.mkdir(parents=True, exist_ok=True)
    pd_app_png.write_bytes(b"png")
    pd_app_loaded = next(
        s
        for s in deck.get_remaining_appendix_slides(set(), tmp_path, loaded)
        if s["figure_file_path"].endswith("/PD-cellulose/pd_custom_diag.png")
    )
    assert pd_app_loaded["caveat"] == (
        "Exploratory PD diagnostic; evaluate alongside the 2-test study-level fecal Wilcoxon "
        "screen."
    )

    net_slide = {
        "figure_file_path": (
            "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_condition_taxon_trait_network.png"
        ),
        "title": "",
        "takeaway": "",
        "caveat": "",
    }
    title, takeaway, caveat = deck.update_previous_slide_text(net_slide, loaded)
    # The caveat counts the family from the table, not the September manifest (#2544)
    assert caveat == (
        f"Across 1 fecal condition: one study-level {WILCOXON} per tested condition and trait, "
        "BH over all 2 (2 traits \N{MULTIPLICATION SIGN} 1 condition; 2 tested, 0 not tested). "
        "These are annotation scores."
    )
    assert title == "PD halophily leads the 2-test study-level fecal screen (BH q = 0.0561)"
    assert takeaway == (
        "PD moderately halophilic scores change by +0.312 across 17 paired studies "
        "(14 up vs 3 down, nominal p = 1.67e-04, BH q = 0.0561); "
        "no taxon survives the separate 1-test family."
    )
    assert ", p = " not in takeaway

    cover_text = deck.cover_wilcoxon_text(loaded)
    assert cover_text == (
        "In the 2-test fecal study Wilcoxon screen, PD moderately halophilic leads "
        "(+0.312 mean contrast across 17 studies, 14↑:3↓, nominal p = 1.67e-04, BH q = 0.0561)."
    )
    assert ", p = " not in cover_text

    # An unrun test row inside the BH family is included in pd_net_total and reported as
    # "(1 not tested)" in the network title, the cover, and the PD caveat (#1559, #1562):
    for extra_tested, unrun_row in (
        (
            4,
            {
                "condition": "HIV infection",
                "trait": "coccus shaped",
                "p_value": "",
                "q_value": "",
                "test": WILCOXON,
            },
        ),
        (
            5,
            {
                "condition": "HIV infection",
                "trait": "coccus shaped",
                "p_value": "NA",
                "q_value": "",
                "test": WILCOXON,
            },
        ),
        (
            5,
            {
                "condition": "HIV infection",
                "trait": "coccus shaped",
                "p_value": "NaN",
                "p_value_type": "not_tested",
                "q_value": "NaN",
                "passes_min_paired_studies": "True",
                "test": WILCOXON,
            },
        ),
    ):
        net_rows_with_unrun = [*net_rows, unrun_row]
        model_extra = [
            *(
                {"outcome": "cellulose_z", "term": f"t{i}", "p_value": "0.2"}
                for i in range(extra_tested)
            ),
            {"outcome": "cellulose_z", "term": "extra_unrun", **unrun_row},
        ]
        monkeypatch.setattr(
            deck,
            "read_tsv",
            lambda p, quoted=True, _rows=net_rows_with_unrun, _me=model_extra: (
                list(_rows)
                if p.name == "pd_condition_taxon_trait_network_condition_trait_tests.tsv"
                else [*base_read_tsv(p, quoted), *_me]
                if p.name == "pd_cellulose_interaction_model.tsv"
                else base_read_tsv(p, quoted)
            ),
        )
        with_unrun = deck.load_rerun_metrics(tmp_path)
        with_unrun["plate_counts"] = metrics["plate_counts"]
        with_unrun["cellulose_statements"] = metrics["cellulose_statements"]
        assert with_unrun["pd_net_total"] == 3
        assert with_unrun["pd_net_tested"] == 2
        assert with_unrun["pd_net_untested"] == 1
        assert with_unrun["pd_net_lead"] is with_unrun["pd_halo_wilcoxon"]
        assert (
            f"(pd_cellulose_interaction_model.tsv, 2 of its {2 + extra_tested} nominal tests shown)"
            in deck.pd_direction_caveat(
                with_unrun["pd_interaction"], with_unrun["pd_interaction_positive"]
            )
        )
        pd_app_unrun = next(
            s
            for s in deck.get_remaining_appendix_slides(set(), tmp_path, with_unrun)
            if s["figure_file_path"].endswith("/PD-cellulose/pd_custom_diag.png")
        )
        assert pd_app_unrun["caveat"] == (
            "Exploratory PD diagnostic; evaluate alongside the 3-test study-level fecal Wilcoxon "
            "screen (1 not tested)."
        )
        u_title, u_takeaway, u_caveat = deck.update_previous_slide_text(dict(net_slide), with_unrun)
        assert "BH over all 3 (condition\N{EN DASH}trait pairs; 2 tested, 1 not tested)" in u_caveat
        assert u_title == (
            "PD halophily leads the 3-test study-level fecal screen (1 not tested; BH q = 0.0561)"
        )
        assert "nominal p = 1.67e-04, BH q = 0.0561" in u_takeaway
        assert (
            "In the 3-test fecal study Wilcoxon screen (1 not tested), PD moderately halophilic "
            "leads" in deck.cover_wilcoxon_text(with_unrun)
        )
        lollipop = next(
            s
            for s in deck.get_new_slides_metadata(with_unrun)
            if s.get("analysis") == "pd_six_trait_direction_lollipop"
        )
        assert (
            "In the 3-test study-level Wilcoxon screen (1 not tested), PD halophily has BH q ="
            in lollipop["caveat"]
        )
        p1_takeaway, p1_caveat = deck.plate_one_text(with_unrun)
        assert "2 fecal study Wilcoxon tests run" in p1_takeaway
        assert (
            "nominal Wilcoxon p = 0.00017 (in the 3-test screen, 1 not tested; BH q = 0.056)"
            in p1_caveat
        )

    all_untested_model = [
        {
            "outcome": "cellulose_z",
            "term": "pd_x_decreased",
            "coefficient": "0.50",
            "ci_low": "0.50",
            "ci_high": "0.50",
            "p_value": "",
            "p_value_type": "not_tested",
        },
        {
            "outcome": "cellulose_positive_z",
            "term": "pd_x_decreased",
            "coefficient": "0.0",
            "ci_low": "0.0",
            "ci_high": "0.0",
            "p_value": "",
            "p_value_type": "not_tested",
        },
    ]
    monkeypatch.setattr(
        deck,
        "read_tsv",
        lambda p, quoted=True: (
            list(all_untested_model)
            if p.name == "pd_cellulose_interaction_model.tsv"
            else base_read_tsv(p, quoted)
        ),
    )
    loaded_untested_model = deck.load_rerun_metrics(tmp_path)
    untested_model_caveat = deck.pd_direction_caveat(
        loaded_untested_model["pd_interaction"],
        loaded_untested_model["pd_interaction_positive"],
    )
    assert "(pd_cellulose_interaction_model.tsv, 0 nominal tests shown)" in untested_model_caveat
    assert "of its" not in untested_model_caveat
    assert "is +0.50 cellulose z (CI and test not estimable), and " in untested_model_caveat
    assert (
        "and 0.0 percentage points (CI and test not estimable) in the share of profiles"
        in untested_model_caveat
    )
    assert "95% CI" not in untested_model_caveat
    # A tested row without a CI keeps its test; only the CI is missing (#1702).
    tested_no_ci = [
        {**row, "ci_low": "", "ci_high": "", "p_value": p, "p_value_type": "nominal"}
        for row, p in zip(all_untested_model, ("0.012", "0.30"), strict=True)
    ]
    no_ci_caveat = deck.pd_direction_caveat(tested_no_ci[0], tested_no_ci[1], tested_no_ci)
    assert "is +0.50 cellulose z (CI not estimable, nominal p = 0.012), and " in no_ci_caveat
    assert "0.0 percentage points (CI not estimable, nominal p = 0.30)" in no_ci_caveat
    assert "test not estimable" not in no_ci_caveat

    net_rows_three = [
        *net_rows,
        {
            "condition": "HIV infection",
            "trait": "coccus shaped",
            "mean_contrast": "0.050",
            "paired_study_count": "10",
            "positive_study_count": "6",
            "negative_study_count": "4",
            "p_value": "0.20",
            "q_value": "0.40",
            "test": WILCOXON,
        },
    ]
    monkeypatch.setattr(
        deck,
        "read_tsv",
        lambda p, quoted=True: (
            list(net_rows_three)
            if p.name == "pd_condition_taxon_trait_network_condition_trait_tests.tsv"
            else base_read_tsv(p, quoted)
        ),
    )
    with_three = deck.load_rerun_metrics(tmp_path)
    assert with_three["pd_net_total"] == 3
    t_title, _, _ = deck.update_previous_slide_text(dict(net_slide), with_three)
    assert "3-test study-level fecal screen" in t_title
    assert "In the 3-test fecal study Wilcoxon screen" in deck.cover_wilcoxon_text(with_three)

    # When another row has a smaller q_value, halophily is "in" / "has" rather than "leads":
    not_lead = {**with_three, "pd_net_lead": net_rows_three[2]}
    nl_title, _, _ = deck.update_previous_slide_text(dict(net_slide), not_lead)
    assert nl_title == "PD halophily in the 3-test study-level fecal screen (BH q = 0.0561)"
    assert deck.cover_wilcoxon_text(not_lead).startswith(
        "In the 3-test fecal study Wilcoxon screen, PD moderately halophilic has ("
    )

    # Verify build_deck renders cover_wilcoxon_text into selected_figures_v6.html:
    monkeypatch.setattr(deck, "load_rerun_metrics", lambda _r: dict(loaded))
    monkeypatch.setattr(
        deck,
        "load_cellulose_captions",
        lambda _r: {"statements": {"overlap": "test overlap", "fragile": ""}},
    )
    monkeypatch.setattr(deck, "cellulose_revision", lambda _r: "deadbeef")
    monkeypatch.setattr(deck, "plate_revision", lambda _r: "deadbeef")
    monkeypatch.setattr(deck, "placed_slides", lambda *_a, **_kw: [])
    monkeypatch.setattr(deck, "cellulose_decr_slides", lambda *_a, **_kw: [])
    monkeypatch.setattr(deck, "get_remaining_appendix_slides", lambda *_a, **_kw: [])
    monkeypatch.setattr(deck, "check_coverage_table_sync", lambda *_a, **_kw: None)
    monkeypatch.setattr(deck, "REPO_ROOT", tmp_path)
    (tmp_path / "Justfile").write_text("", encoding="utf-8")
    plates_prov = tmp_path / deck.PLATES_DIR / "plates_provenance.json"
    plates_prov.parent.mkdir(parents=True, exist_ok=True)
    plates_prov.write_text(json.dumps({"counts": metrics["plate_counts"]}), encoding="utf-8")
    cell_fig_prov = tmp_path / deck.CELLULOSE_DIR / "figures" / "figures_provenance.json"
    cell_fig_prov.parent.mkdir(parents=True, exist_ok=True)
    cell_fig_prov.write_text("{}", encoding="utf-8")
    cell_prov = tmp_path / deck.CELLULOSE_DIR / "cellulose_decr_provenance.json"
    cell_prov.write_text(
        json.dumps({"contrast_classifier_version": loaded["contrast_classifier"]}),
        encoding="utf-8",
    )
    prev_slides_dir = tmp_path / deck.DECK_DIR / "slides"
    prev_slides_dir.mkdir(parents=True, exist_ok=True)
    for m_name in ("slide_manifest_v1.tsv", "slide_manifest_v2.tsv"):
        (prev_slides_dir / m_name).write_text(
            "slide\tfigure_file_path\tdeck_section\tcode_path\n",
            encoding="utf-8",
        )
    prov_src = tmp_path / deck.DECK_DIR / "provenance" / deck.PROVENANCE_NAME
    prov_src.parent.mkdir(parents=True, exist_ok=True)
    prov_src.write_text("figures: []\nstatistical_results: []\n", encoding="utf-8")
    # The provenance content check has its own tests (tests/test_figure_provenance.py)
    monkeypatch.setattr(deck, "refuse_stale_provenance", lambda *_a: None)
    deck.build_deck(
        tmp_path,
        tmp_path / "out_slides",
        tmp_path / "out_prov",
        trees={},
        allow_unverified=True,
    )
    rendered_html = (tmp_path / "out_slides" / "selected_figures_v6.html").read_text(
        encoding="utf-8"
    )
    assert deck.cover_wilcoxon_text(loaded) in rendered_html


def test_generate_tufte_plates_nominal_p_displays_state_computed_test_counts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every uncorrected p display in generate_tufte_plates.py states its test count (#1533)."""
    rows_a = {"a": {"study_p_value": "0.01", "study_q_value": "0.02"}}
    rows_b = {
        "a": {"study_p_value": "0.01", "study_q_value": "0.02"},
        "b": {"study_p_value": "0.20", "study_q_value": "0.40"},
        "c": {"study_p_value": "NaN", "study_q_value": "NaN"},
        "d": {"study_p_value": "", "study_q_value": "1.0", "study_test_status": "not_tested"},
    }
    assert plates.study_bh_family_size(rows_a) == 1
    assert plates.study_bh_family_size(rows_b) == 3

    real_close = plates.plt.close
    closed: list[Any] = []
    monkeypatch.setattr(plates.plt, "close", lambda fig: closed.append(fig))
    monkeypatch.setattr(
        plates.plt.Figure, "savefig", lambda _self, path, *_a, **_kw: Path(path).write_text("ok")
    )
    monkeypatch.setattr(plates, "trait_labels", lambda _repo: RAW_FACULTATIVE_LABEL)
    monkeypatch.setattr(
        plates, "REPO_ROOT", _cellulose_repo(tmp_path / "cell_root", "HIV definition-dependent")
    )
    base_read_tsv = plates.read_tsv

    def _assert_inside_canvas(fig: Any) -> None:
        fig.set_dpi(100)
        fig.canvas.draw()
        fig_box = fig.bbox
        for artist in [
            *fig.texts,
            *(
                getattr(ax, attr)
                for ax in fig.axes
                for attr in ("title", "_left_title", "_right_title")
            ),
        ]:
            if artist.get_text():
                box = artist.get_window_extent()
                assert box.x0 >= fig_box.x0 - 0.5, artist.get_text()
                assert box.x1 <= fig_box.x1 + 0.5, artist.get_text()
                assert box.y0 >= fig_box.y0 - 0.5, artist.get_text()
                assert box.y1 <= fig_box.y1 + 0.5, artist.get_text()

    # Plate 2 (1 untested padded-q trait in pooled BH family):
    def _p2_read_tsv(path: Path, *, adjusted_ora: bool = False) -> list[dict[str, str]]:
        rows: list[dict[str, str]] = base_read_tsv(path, adjusted_ora=adjusted_ora)
        if path.name == "trait_profile_paired_contrast_trait_stats_pooled.tsv":
            return [
                *rows,
                {
                    **rows[0],
                    "trait": "UNTESTED:1",
                    "study_mean_increased_minus_decreased": "",
                    "study_p_value": "",
                    "study_q_value": "1.0",
                    "study_test_status": "not_tested",
                },
            ]
        return rows

    monkeypatch.setattr(plates, "read_tsv", _p2_read_tsv)
    assert plates.build_plate2(REPO, tmp_path).exists()
    monkeypatch.setattr(plates, "read_tsv", base_read_tsv)
    p2_fig = closed.pop()
    try:
        p2_text = "\n".join(
            [
                *(t.get_text() for t in p2_fig.texts),
                *(ax.get_title(loc) for ax in p2_fig.axes for loc in ("center", "left", "right")),
                *(t.get_text() for ax in p2_fig.axes for t in ax.texts),
            ]
        )
        # Every pooled study-BH survivor of the committed table, then the comparators (#2548)
        assert "† nominal p ≤ 0.05 (28 study-BH rows + 4 comparators)" in p2_text
        # 338 pooled traits since the #2397 regeneration (340 before: facultative_union_v1
        # merges METPO:1000605 and METPO:1000612 into METPO:1000608) plus 1 padded row.
        assert "/339 traits study BH q ≤ 0.05)" in p2_text
    finally:
        real_close(p2_fig)

    # Plate 4 (10 of 11 lead rows; 1 drawn Panel A Wilcoxon row untested -> 82 cells, 391 tests).
    # Since the #2397 regeneration 4 of the 396 Wilcoxon rows have p_value NA (every paired
    # study's contrast is zero), so 392 are tested before the patch below (all 396 before it).
    def _p4_read_tsv(path: Path, *, adjusted_ora: bool = False) -> list[dict[str, str]]:
        rows: list[dict[str, str]] = base_read_tsv(path, adjusted_ora=adjusted_ora)
        if path.name == "pd_ecological_reporter_combined_condition_trait_summary.tsv":
            return [
                r
                for r in rows
                if not (
                    r.get("condition") == "HIV infection"
                    and r.get("trait") == "cellulose catabolic process"
                )
            ]
        if path.name == "pd_condition_taxon_trait_network_condition_trait_tests.tsv":
            out = []
            for r in rows:
                if (
                    r.get("condition") == "COVID-19"
                    and r.get("trait") == "cellulose catabolic process"
                ):
                    out.append({**r, "p_value": "0.020", "q_value": "0.250"})
                elif r.get("condition") == "Stroke" and r.get("trait") == "coccus shaped":
                    out.append({**r, "p_value": "", "q_value": "1.0"})
                else:
                    out.append(r)
            return out
        return rows

    monkeypatch.setattr(plates, "read_tsv", _p4_read_tsv)
    assert plates.build_plate4(REPO, tmp_path).exists()
    monkeypatch.setattr(plates, "read_tsv", base_read_tsv)
    p4_fig = closed.pop()
    try:
        _assert_inside_canvas(p4_fig)
        p4_text = "\n".join(
            [
                *(t.get_text() for t in p4_fig.texts),
                *(ax.get_title(loc) for ax in p4_fig.axes for loc in ("center", "left", "right")),
                *(t.get_text() for ax in p4_fig.axes for t in ax.texts),
            ]
        )
        assert "*nominal p≤0.05 (82 Wilcoxon tests) / CI≠0" in p4_text
        assert (
            "COVID-19; 10 shown)\nStudy win/loss, Profile Fisher FDR (★), "
            "Study Wilcoxon nominal p/BH q (391 tests)"
        ) in p4_text
        assert "Wilc nominal p=0.020" in p4_text
        assert "Wilc p=" not in p4_text
    finally:
        real_close(p4_fig)

    # Plate 5 (footer wrapped inside canvas and clear of xlabels):
    def _p5_read_tsv(path: Path, *, adjusted_ora: bool = False) -> list[dict[str, str]]:
        if path.name == "guild_aerobe_anaerobe_correlation.tsv":
            return [
                {
                    "statistic": "discordant_studies",
                    "comparison": "aerobe_up_anaerobe_down",
                    "value": "399",
                    "p_value": "",
                },
                {
                    "statistic": "discordant_studies",
                    "comparison": "anaerobe_up_aerobe_down",
                    "value": "255",
                    "p_value": "",
                },
                {
                    "statistic": "mcnemar_odds_ratio",
                    "comparison": "aerobe_up_anaerobe_down_vs_reverse",
                    "value": "1.56",
                    "p_value": "1.95e-08",
                },
            ]
        rows: list[dict[str, str]] = base_read_tsv(path, adjusted_ora=adjusted_ora)
        return rows

    monkeypatch.setattr(plates, "read_tsv", _p5_read_tsv)
    assert plates.build_plate5(REPO, tmp_path).exists()
    monkeypatch.setattr(plates, "read_tsv", base_read_tsv)
    p5_fig = closed.pop()
    try:
        _assert_inside_canvas(p5_fig)
        footer_box = p5_fig.texts[2].get_window_extent()
        for ax in p5_fig.axes:
            xlabel_box = ax.xaxis.label.get_window_extent()
            assert not footer_box.overlaps(xlabel_box)
            assert xlabel_box.y0 - footer_box.y1 >= 6.0
        assert "st., nominal p = 1.9e-08, 1 test);\n" in p5_fig.texts[2].get_text()
        assert "(2/56 tests) (cellulose_decr)." in p5_fig.texts[2].get_text()
    finally:
        real_close(p5_fig)

    # Plate 7 (5 of 6 oriented Table 1 fraction tests have non-NaN p_value):
    p7_repo = tmp_path / "p7_repo"
    p7_paired = p7_repo / "trait-visualization" / "trait-profile-investigation"
    p7_paired.mkdir(parents=True)
    t1_specs = [
        ("METPO:1000608", "facultatively aerobic", "4.0", "0.20"),
        ("METPO:2000103|GO:0030245", "cellulose catabolic process", "-3.5", "-0.18"),
        ("METPO:1000668", "coccus shaped", "3.2", "0.15"),
        ("METPO:1000683", "sphere shaped", "3.1", "0.14"),
        ("METPO:2000103|pathways:arsenate_reduction", "arsenate reduction", "2.9", "0.12"),
        ("METPO:1000623", "moderately halophilic", "2.8", "0.11"),
        ("METPO:1000603", "anaerobic", "-3.8", "-0.22"),
    ]
    (p7_paired / "trait_profile_paired_contrast_trait_stats_pooled.tsv").write_text(
        "trait\ttrait_label\tstudy_count\tstudy_t_statistic\tstudy_q_value\t"
        "study_mean_increased_minus_decreased\n"
        + "".join(
            f"{tid}\t{lbl}\t908\t{t_st}\t0.001\t{mean_d}\n" for tid, lbl, t_st, mean_d in t1_specs
        ),
        encoding="utf-8",
    )
    p7_derived = p7_repo / "data" / "derived"
    (p7_derived / "trait_screen").mkdir(parents=True)
    (p7_derived / "trait_enrichment_traits_overall_ranked.tsv").write_text(
        "# Stat-Type: fdr_q\ntrait\tinc_hits\tdec_hits\thit_rows\n"
        + "".join(
            f"{tid}\t{10 if float(t_st) > 0 else 2}\t{2 if float(t_st) > 0 else 10}\t12\n"
            for tid, _lbl, t_st, _mean_d in t1_specs
        ),
        encoding="utf-8",
    )
    (p7_derived / "trait_screen" / "trait_direction_screen.tsv").write_text(
        "trait\tbh_q_nominal\tby_q_nominal\tstudies_up\tstudies_down\tshare_up\tci_low\t"
        "ci_high\n"
        + "".join(
            f"{tid}\t0.001\t0.002\t{300 if float(t_st) > 0 else 200}\t"
            f"{200 if float(t_st) > 0 else 300}\t{0.60 if float(t_st) > 0 else 0.40}\t"
            # The exact 95% interval of 300 of 500 studies up, or of 200
            + ("0.5557\t0.6431\n" if float(t_st) > 0 else "0.3569\t0.4443\n")
            for tid, _lbl, t_st, _mean_d in t1_specs
        ),
        encoding="utf-8",
    )
    comp_rows = [
        {**r, "share_up": "0.393684", "p_value": "NaN", "q_value": "1.0"}
        if r["population"] == ORIENTED
        and r["comparison"] == "fraction"
        and r["numerator"] == "coccus_shaped"
        else {**r, "share_up": "0.393684"}
        for r in (
            _comparison(ALL_STUDIES, 908, ALL_PASSING, (333, 441))
            + _comparison(ORIENTED, 570, ALL_PASSING, (187, 288))
        )
    ]
    comp_p = p7_repo / plates.COMPARISON
    comp_p.parent.mkdir(parents=True, exist_ok=True)
    comp_cols = list(comp_rows[0])
    comp_p.write_text(
        "\t".join(comp_cols)
        + "\n"
        + "\n".join("\t".join(r[c] for c in comp_cols) for r in comp_rows)
        + "\n",
        encoding="utf-8",
    )
    cal_p = p7_repo / plates.CALIBRATION_CRITERIA
    cal_p.parent.mkdir(parents=True, exist_ok=True)
    cal_p.write_text(
        "criterion\tprocedure\treplicates_recorded\treplicates_required\testimate\n"
        "per_test_level\tscreened_fraction_sign_test\t200\t200\t0.354\n",
        encoding="utf-8",
    )

    assert plates.build_plate7(p7_repo, tmp_path).exists()
    p7_fig = closed.pop()
    try:
        _assert_inside_canvas(p7_fig)
        p7_text = "\n".join(
            [
                *(t.get_text() for t in p7_fig.texts),
                *(ax.get_title(loc) for ax in p7_fig.axes for loc in ("center", "left", "right")),
                *(t.get_text() for ax in p7_fig.axes for t in ax.texts),
            ]
        )
        assert "(nominal p = 4.1e-06, BH₆ q = 0.0020; 5 Table 1 tests)" in p7_text
        assert "○ Oriented 550-st. Table 1 (5 tests; Cell. ↓ nominal p=4.1e-06)" in p7_text
        assert "(nominal p=4.1e-06)" in p7_text
        assert (
            "Oriented 550-study filter (○, 5 Table 1 nominal tests): "
            "Cellulose 39.4%↑/60.6%↓ (nominal p=4.1e-06, BH₆ q=0.0020)"
        ) in p7_text
        # Panel B: the screen's exact intervals, and x ticks that clear each other (#2549, #2551)
        ax_forest = p7_fig.axes[1]
        assert "exact 95% CI" in ax_forest.get_xlabel()
        spans = sorted(
            tuple(round(x, 2) for x in line.get_xdata())
            for line in ax_forest.lines
            # The interval segments, not the axis-spanning rules (drawn from 0 to 1)
            if len(line.get_xdata()) == 2 and 30 <= min(line.get_xdata()) < max(line.get_xdata())
        )
        assert spans[0] == (35.69, 44.43)
        assert spans[-1] == (55.57, 64.31)
        ticks = [t for t in ax_forest.get_xticklabels() if t.get_text()]
        assert [t.get_text() for t in ticks] == ["35%", "50% (Null)", "65%"]
        boxes = [t.get_window_extent() for t in ticks]
        for first, second in itertools.pairwise(boxes):
            assert first.x1 < second.x0
    finally:
        real_close(p7_fig)


def test_plate5_labels_mcnemar_nominal_p_with_one_test(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#1462: Plate 5 footer labels McNemar p as 'nominal p = ..., 1 test' from the guild table."""
    guild_corr = tmp_path / plates.GUILD_CORRELATION
    guild_corr.parent.mkdir(parents=True, exist_ok=True)
    guild_corr.write_text(
        "statistic\tcomparison\tvalue\tp_value\n"
        "discordant_studies\taerobe_up_anaerobe_down\t412\t\n"
        "discordant_studies\tanaerobe_up_aerobe_down\t248\t\n"
        "mcnemar_odds_ratio\taerobe_up_anaerobe_down_vs_reverse\t1.661\t2.4e-07\n",
        encoding="utf-8",
    )
    sw_dir = (
        tmp_path / "trait-visualization" / "trait-profile-investigation" / "taxa-oxygen-switches"
    )
    sw_dir.mkdir(parents=True, exist_ok=True)
    (sw_dir / "condition_oxygen_switch_scores.tsv").write_text(
        "condition\tbody_site_display\taerobe_up_anaerobe_down_score\trank_score\t"
        "aerobic_only_study_count\tanaerobic_only_study_count\n"
        "Colorectal cancer\tFeces\t0.85\t1.50\t12\t10\n"
        "Periodontitis\tOral\t-0.65\t1.10\t4\t9\n",
        encoding="utf-8",
    )
    (sw_dir / "taxa_cross_disease_switch_summary.tsv").write_text(
        "taxon_name\ttaxonomic_rank\tincreased_side_profiles\tdecreased_side_profiles\t"
        "switch_score\ttop_increased_conditions\ttop_decreased_conditions\n"
        "Streptococcus\tgenus\t40\t30\t70\tParkinson's disease (12)\tColorectal cancer (9)\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(plates, "cellulose_decr_notes", lambda _r: {"crc_source": "CRC note"})
    monkeypatch.setattr(plates, "pd_split", lambda _rows: "PD split note")
    monkeypatch.setattr(plates, "crc_oxygen_split", lambda _rows: "CRC split")
    monkeypatch.setattr(
        plates.plt.Figure,
        "savefig",
        lambda _self, path, **_kw: Path(path).write_bytes(b""),
    )
    real_close = plates.plt.close
    closed: list[Any] = []
    monkeypatch.setattr(plates.plt, "close", lambda fig: closed.append(fig))
    assert plates.build_plate5(tmp_path, tmp_path).exists()
    p5_fig = closed.pop()
    try:
        p5_text = "\n".join(t.get_text() for t in p5_fig.texts)
        assert (
            "Pooled McNemar OR = 1.661 (412 vs 248 st., nominal p = 2.4e-07, 1 test);\nCRC note"
            in p5_text
        )
        assert "st., p =" not in p5_text
    finally:
        real_close(p5_fig)


# --------------------------------------------------------------------------- oxygen-group Sankeys


def _guild_record(
    png_sha: str = "a" * 64, table_sha: str = "b" * 64, commit: str = COMMIT
) -> dict[str, Any]:
    drawn = {
        "pairs_passing": 52,
        "conditions_passing": 46,
        "pairs": 25,
        "conditions": 20,
        "body_sites": 6,
        "tested_profiles": 1274,
    }
    return {
        "code_commit": commit,
        "inputs": {
            name: {"path": f"/x/{name}", "sha256": table_sha}
            for name in ("enrichment", "experiments", "column_metadata")
        },
        "ora_thresholds": {"q": "0.001", "fold": "1.5"},
        "support": {"min_profiles": 3, "min_studies": 2, "max_conditions": 20},
        "groups": [
            {"key": "aerobe", "label": "aerobe guild (aerobic, microaerophilic)"},
            {"key": "facultative", "label": "facultative (aerobe or anaerobe)"},
            {"key": "anaerobe", "label": "anaerobe guild (anaerobic, obligately anaerobic)"},
        ],
        "counts": {
            "enriched_profiles": {
                "aerobe": {"inc": 245, "dec": 203},
                "facultative": {"inc": 182, "dec": 133},
                "anaerobe": {"inc": 553, "dec": 1498},
            },
            "overlap": {
                "aerobe+facultative": 267,
                "aerobe+anaerobe": 263,
                "facultative+anaerobe": 150,
                "all": 120,
            },
            "figures": {
                "oxygen_guild_sankey_combined": {
                    **drawn,
                    "groups": {
                        "aerobe": {"enriched_inc_profiles": 56, "enriched_dec_profiles": 41},
                        "facultative": {"enriched_inc_profiles": 50, "enriched_dec_profiles": 22},
                        "anaerobe": {"enriched_inc_profiles": 188, "enriched_dec_profiles": 1180},
                    },
                }
            },
        },
        "outputs": {"oxygen_guild_sankey_combined.png": png_sha},
    }


def test_guild_sankey_text_quotes_drawn_and_total_counts() -> None:
    """The slide names the three panels with the merged label, separates what is drawn from
    the totals, and says the panels overlap (#2464, #2477, #2478)."""
    text = deck.guild_sankey_text(_guild_record())
    takeaway, caveat = text["takeaway"], text["caveat"]
    assert "facultative (aerobe or anaerobe)" in takeaway
    assert "facultatively aerobic" not in takeaway + caveat
    assert "245 / 182 / 553 increased and 203 / 133 / 1,498 decreased in all" in takeaway
    assert "56 / 50 / 188 and 41 / 22 / 1,180 fall in the 25 condition → body-site" in takeaway
    assert "top 20 of 46 conditions; 52 pairs pass support" in takeaway
    assert "BH q ≤ 0.001, fold ≥ 1.5" in takeaway
    assert "≥ 3 enriched profiles from ≥ 2 studies" in caveat
    # 267 of 182 + 133 facultative-enriched profiles, from the record (#2478)
    assert "267 of the 315 facultative-enriched profiles (85%) are also aerobe-enriched" in caveat
    assert "and 120 profiles are enriched for all three groups" in caveat


def test_guild_sankey_slide_text_before_drawing() -> None:
    assert deck.guild_sankey_commit(_guild_record()) == COMMIT
    assert deck.guild_sankey_commit(_guild_record(commit=COMMIT + "+dirty")) is None
    text = deck.guild_sankey_slide_text(None)
    assert text["takeaway"] == "Not drawn: run `just guild-sankeys` (#2464)."


def _guild_checkout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A checkout holding the drawn figure, and an input root holding its three tables."""
    monkeypatch.setattr(deck, "REPO_ROOT", tmp_path / "checkout")
    figure = tmp_path / "checkout" / deck.GUILD_SANKEY_COMBINED
    figure.parent.mkdir(parents=True)
    figure.write_bytes(b"png")
    for rel in deck.GUILD_SANKEY_INPUTS:
        table = tmp_path / "input" / rel
        table.parent.mkdir(parents=True, exist_ok=True)
        table.write_bytes(b"tsv")
    return tmp_path / "input"


def test_guild_sankey_problems_check_every_input_and_the_commit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The slide is unverified unless committed code drew the figure shown from the input
    root's three tables (#2464, #2476, #2481)."""
    root = _guild_checkout(tmp_path, monkeypatch)
    png, tsv = hashlib.sha256(b"png").hexdigest(), hashlib.sha256(b"tsv").hexdigest()
    shown = [deck.GUILD_SANKEY_COMBINED]
    assert deck.guild_sankey_problems(root, _guild_record(png, tsv), shown) == []
    (root / "data/derived/taxa_trait_matrix_columns.tsv").write_bytes(b"relabelled")
    assert deck.guild_sankey_problems(root, _guild_record(png, tsv), shown) == [
        "data/derived/taxa_trait_matrix_columns.tsv: not the table the Sankeys were drawn from"
    ]
    (root / "data/derived/taxa_trait_matrix_columns.tsv").write_bytes(b"tsv")
    assert deck.guild_sankey_problems(root, _guild_record(table_sha=tsv), shown) == [
        f"{deck.GUILD_SANKEY_COMBINED}: not the file that was drawn"
    ]
    dirty = _guild_record(png, tsv, commit=COMMIT + "+dirty")
    (reason,) = deck.guild_sankey_problems(root, dirty, shown)
    assert reason.startswith("drawn from uncommitted code")


def test_guild_sankey_record_names_its_commands_and_drawn_inputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The figure record says how to redraw it and which input hashes it was drawn from
    (#2475, #2476)."""
    _guild_checkout(tmp_path, monkeypatch)
    record = _guild_record()
    (tmp_path / "checkout" / deck.GUILD_SANKEYS_PROVENANCE).write_text(json.dumps(record))
    rec: dict[str, Any] = {"command_series": ["uv run python src/mtp/guild_sankeys.py"]}
    row = {
        "code_path": "src/mtp/guild_sankeys.py",
        "figure_file_path": deck.GUILD_SANKEY_COMBINED,
        "evidence_path": deck.GUILD_SANKEY_INPUT,
        "methods_path": "",
    }
    deck.drawn_provenance(rec, row, {}, {})
    assert rec["command_series"] == [
        *deck.UPSTREAM_COMMANDS,
        "just study-trait-profiles-ora",
        "just analyze",
        f"just guild-sankeys {deck.GUILD_SANKEY_INPUT} --overwrite",
    ]
    assert rec["just_recipe"] == rec["command_series"][-1]
    # Slides 44-46 named only steps 01-05 and no methods (#2594)
    assert rec["pipeline_step_ids"] == [
        *deck.UPSTREAM_STEPS,
        "step_06_study_trait_profiles_ora",
        "step_11_arm2_ora_analysis",
    ]
    assert rec["methods_doc_path"] == "methods/ora_enrichment.md"
    assert (Path(__file__).resolve().parents[1] / rec["methods_doc_path"]).is_file()
    assert rec["input_data_files"] == deck.GUILD_SANKEY_INPUTS
    assert rec["input_data_sha256s"] == [f"{rel}:{'b' * 64}" for rel in deck.GUILD_SANKEY_INPUTS]


def test_guild_sankey_stamp_names_the_drawing_commit() -> None:
    row = {
        "figure_file_path": deck.GUILD_SANKEY_COMBINED,
        "commit": COMMIT,
        "code_commit": "f" * 40,
    }
    assert deck.base_revision_stamp(row) == f"Rerun revision {COMMIT[:12]} · drawn at {'f' * 12}"
    row["code_commit"] = ""
    assert deck.base_revision_stamp(row).endswith("drawn without a clean commit")


def test_appendix_shows_no_guild_sankey(tmp_path: Path) -> None:
    """Neither PR #315's guild Sankeys nor the single-group panels become appendix slides
    (#2464, #2484)."""
    september = tmp_path / "data/derived/Sankey_Diagrams"
    september.mkdir(parents=True)
    for i, name in enumerate(
        (
            "facultative-aerobe_sankey_inc.png",
            "facultative-aerobe_sankey_inc_with_unenriched.png",
            "anaerobe_sankey_dec.png",
            "anaerobe_sankey_dec_with_unenriched.png",
            "combined_aerobe_anaerobe_sankey.png",
        )
    ):
        (september / name).write_bytes(f"september {i}".encode())
    panels = tmp_path / deck.GUILD_SANKEYS_DIR
    panels.mkdir(parents=True)
    (panels / "oxygen_guild_sankey_aerobe_inc.png").write_bytes(b"panel")
    assert deck.get_remaining_appendix_slides(set(), tmp_path, {}) == []


def test_guild_sankey_source_note_names_the_drawing_commit() -> None:
    note = deck.guild_sankey_source_note("f" * 40)
    assert note.startswith(f"Drawn at {'f' * 12} by `just guild-sankeys`")
    assert deck.GUILD_SANKEYS_PROVENANCE in note
    assert deck.guild_sankey_source_note("").startswith("Drawn without a clean commit")


def test_appendix_skips_hidden_folders(tmp_path: Path) -> None:
    """A crashed run's hidden staging folder never becomes a slide or stops the build (#2496)."""
    staging = tmp_path / "data/derived/.guild_sankeys.x.partial"
    staging.mkdir(parents=True)
    (staging / "oxygen_guild_sankey_aerobe_inc.png").write_bytes(b"half drawn")
    assert deck.get_remaining_appendix_slides(set(), tmp_path, {}) == []


def test_guild_sankey_record_says_how_to_redraw(tmp_path: Path) -> None:
    """A missing or older provenance names the recipe that draws it (#2499)."""
    with pytest.raises(FileNotFoundError, match="just guild-sankeys"):
        deck.guild_sankey_record(tmp_path)
    path = tmp_path / deck.GUILD_SANKEYS_PROVENANCE
    path.parent.mkdir(parents=True)
    older = _guild_record()
    del older["counts"]["overlap"]
    path.write_text(json.dumps(older), encoding="utf-8")
    with pytest.raises(ValueError, match=r"counts\.overlap.*--overwrite"):
        deck.guild_sankey_record(tmp_path)
    path.write_text(json.dumps(_guild_record()), encoding="utf-8")
    assert deck.guild_sankey_record(tmp_path)["code_commit"] == COMMIT


@pytest.mark.parametrize(
    ("part", "whole", "text"),
    [
        (267, 315, "85%"),
        (0, 315, "0%"),
        (1, 1000, "under 1%"),
        (999, 1000, "over 99%"),
        (5, 5, "100%"),
        (0, 0, "no profiles to compare"),
    ],
)
def test_share_text_never_misrounds_or_divides_by_zero(part: int, whole: int, text: str) -> None:
    """The slide's overlap share (#2511)."""
    assert deck.share_text(part, whole) == text


def _six_record() -> dict[str, Any]:
    figure = {
        "links_passing": 234,
        "conditions_passing": 70,
        "links": 153,
        "conditions": 25,
        "display_sites": 8,
        "memberships": 542,
        "fecal_memberships": 360,
        "by_trait": {},
    }
    return {
        "code_commit": COMMIT,
        "inputs": {},
        "ora_thresholds": {"q": "0.001", "fold": "1.5"},
        "support": {"min_profiles": 2, "min_studies": 1, "max_conditions": 25},
        "traits": [{"column": "METPO:1000608", "label": "facultative (aerobe or anaerobe)"}],
        "counts": {
            "figures": {
                "six_trait_sankey_increased": figure,
                "six_trait_sankey_decreased": {**figure, "memberships": 0, "fecal_memberships": 0},
            }
        },
        "outputs": {},
    }


def test_six_sankey_text_quotes_the_provenance() -> None:
    """The six-trait slides quote their counts and the merged label (#2471)."""
    text = deck.six_sankey_text(_six_record(), "inc")
    assert (
        "153 of 234 supported condition → body-site links drawn (25 of 70 conditions)"
        in (text["takeaway"])
    )
    assert "542 enriched-profile memberships, 66% fecal" in text["takeaway"]
    assert "'facultative (aerobe or anaerobe)'" in text["caveat"]
    # The figure no longer prints node counts; the caveat says where they are (#2533)
    assert "Each node's links, traits and profile-trait memberships are in " in text["caveat"]
    assert "six_trait_sankeys_provenance.json" in text["caveat"]
    assert "facultatively aerobic" not in text["takeaway"] + text["caveat"]
    assert "no profiles to compare fecal" in deck.six_sankey_text(_six_record(), "dec")["takeaway"]
    assert deck.six_sankey_text(None, "inc")["takeaway"].startswith("Not drawn")


def test_six_sankey_record_says_how_to_redraw(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="just six-trait-sankeys"):
        deck.six_sankey_record(tmp_path)
    path = tmp_path / deck.SIX_SANKEYS_PROVENANCE
    path.parent.mkdir(parents=True)
    older = _six_record()
    del older["counts"]["figures"]["six_trait_sankey_decreased"]
    path.write_text(json.dumps(older), encoding="utf-8")
    with pytest.raises(ValueError, match="six_trait_sankey_decreased"):
        deck.six_sankey_record(tmp_path)


def test_six_sankeys_are_checkout_drawn_and_september_ones_retired(tmp_path: Path) -> None:
    """The redrawn figures come from this checkout and are stamped with their drawing commit;
    PR #315's never return as slides (#2471)."""
    assert deck.figure_root(tmp_path, deck.SIX_SANKEYS["inc"]) == deck.REPO_ROOT
    row = {"figure_file_path": deck.SIX_SANKEYS["dec"], "commit": COMMIT, "code_commit": "e" * 40}
    assert deck.base_revision_stamp(row).endswith(f"drawn at {'e' * 12}")
    note = deck.drawn_source_note(
        "e" * 40, "just six-trait-sankeys", deck.SIX_SANKEYS_PROVENANCE, "#2471"
    )
    assert note.startswith(f"Drawn at {'e' * 12} by `just six-trait-sankeys`")
    assert note.endswith("(#2471).")
    assert "scripts/generate_six_trait_sankey.py" not in deck.UNMERGED_CODE
    september = tmp_path / "data/derived/Sankey_Diagrams"
    september.mkdir(parents=True)
    for word in ("increased", "decreased"):
        (september / f"six_trait_sankey_{word}.png").write_bytes(word.encode())
    redrawn = tmp_path / deck.SIX_SANKEYS_DIR
    redrawn.mkdir(parents=True)
    (redrawn / "six_trait_sankey_increased.png").write_bytes(b"new")
    assert deck.get_remaining_appendix_slides(set(), tmp_path, {}) == []


def test_plate_two_and_trait_sankey_text_use_the_merged_label() -> None:
    """Plate II's trait list and the facultative six-shared Sankey titles name METPO:1000608
    as the tables do (#2525, #2471)."""
    rows = [
        {"trait": "METPO:1000608", "trait_label": "facultatively aerobic METPO:1000608"},
        {"trait": "METPO:1000623", "trait_label": "moderately halophilic METPO:1000623"},
    ]
    members = {"METPO:1000608": ("METPO:1000605", "METPO:1000608", "METPO:1000612")}
    assert deck.trait_names(rows, members) == (
        "facultative (aerobe or anaerobe) and moderately halophilic"
    )
    # Without recorded members the column is not known to be merged
    assert deck.trait_names(rows) == "facultatively aerobic and moderately halophilic"


def test_six_sankey_problems_use_their_own_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The six-trait figures are checked against their own provenance's output hashes (#2534)."""
    monkeypatch.setattr(deck, "REPO_ROOT", tmp_path / "checkout")
    figure = tmp_path / "checkout" / deck.SIX_SANKEYS["inc"]
    figure.parent.mkdir(parents=True)
    figure.write_bytes(b"png")
    root = tmp_path / "input"
    for rel in deck.GUILD_SANKEY_INPUTS:
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        (root / rel).write_bytes(b"tsv")
    tsv = hashlib.sha256(b"tsv").hexdigest()
    record = {
        "code_commit": COMMIT,
        "inputs": {name: {"sha256": tsv} for name in deck.GUILD_SANKEY_INPUT_FILES},
        "outputs": {"six_trait_sankey_increased.png": hashlib.sha256(b"png").hexdigest()},
    }
    shown = [deck.SIX_SANKEYS["inc"]]
    assert deck.guild_sankey_problems(root, record, shown, deck.SIX_SANKEYS_DIR) == []
    record["outputs"] = {}
    assert deck.guild_sankey_problems(root, record, shown, deck.SIX_SANKEYS_DIR) == [
        f"{deck.SIX_SANKEYS['inc']}: not the file that was drawn"
    ]


def test_earlier_tags_name_the_merged_facultative_column() -> None:
    """Headers carried from the earlier manifests use the merged label (#2530)."""
    members = {"METPO:1000608": ("METPO:1000605", "METPO:1000608", "METPO:1000612")}
    tag = "Jed · Appendix · facultatively aerobic · increased profiles"
    assert deck.merged_facultative_text(tag, {"trait_member_ids": members}) == (
        "Jed · Appendix · facultative (aerobe or anaerobe) · increased profiles"
    )
    assert deck.merged_facultative_text(tag, {}) == tag


def test_design_credit_leads_the_note_and_ends_the_caveat_once() -> None:
    """The credit leads a credited slide's source note and ends its caveat, once (#2512, #2539)."""
    entry = {"design_credit": "Ilyas, PR #315", "caveat": "Profile-level ORA."}
    assert deck.credited_note(entry, "Drawn at abc.") == "Design: Ilyas, PR #315. Drawn at abc."
    assert deck.credited_note({}, "Drawn at abc.") == "Drawn at abc."
    slides = [entry, {"caveat": "Other."}]
    deck.credit_caveats(slides)
    deck.credit_caveats(slides)
    assert slides[0]["caveat"] == "Profile-level ORA. Design: Ilyas, PR #315."
    assert slides[1]["caveat"] == "Other."


def _coenrichment_record(
    commit: str = COMMIT, enrichment: str = "b" * 64, null_sha: str = "", all_three: int = 120
) -> dict[str, Any]:
    """A #2506 co-enrichment provenance with its null row for all three groups (#2542)."""
    return {
        "code_commit": commit,
        "inputs": {"enrichment": {"path": "x", "sha256": enrichment}},
        "null": {"method": "curveball, both margins fixed", "draws": 1000},
        "observed": {deck.COENRICHMENT_ALL: all_three, deck.COENRICHMENT_PAIR: 267},
        "correlations": {"spearman_hits_rho": 0.7645},
        "outputs": {"null_comparison.tsv": null_sha},
        "null_rows": {
            deck.COENRICHMENT_ALL: {
                "groups": deck.COENRICHMENT_ALL,
                "observed": str(all_three),
                "null_mean": "211.297",
                "null_low": "198.0",
                "null_high": "224.0",
                "p_greater": "1.0",
                "p_less": "0.000999000999000999",
            },
            deck.COENRICHMENT_PAIR: {
                "groups": deck.COENRICHMENT_PAIR,
                "observed": "267",
                "null_mean": "215.214",
                "null_low": "202.975",
                "null_high": "228.0",
                "p_greater": "0.000999000999000999",
                "p_less": "1.0",
            },
        },
    }


def test_guild_sankey_caveat_quotes_the_coenrichment_null() -> None:
    """Slide 44's caveat states the #2506 result for the all-three overlap and for the
    aerobe+facultative overlap it quotes, from the test's own table, with p as a bound at the
    floor of the draws, and draws no cause from it (#2542, #2554, #2556)."""
    caveat = deck.guild_sankey_text(_guild_record(), _coenrichment_record())["caveat"]
    assert (
        "and 120 profiles are enriched for all three groups. Under a null that keeps every "
        "profile's and every trait's number of significant calls (1,000 curveball draws, "
        "#2506), the 120 all-three profiles are fewer than the 211 (95% 198\N{EN DASH}224) "
        "expected (one-sided p ≤ 0.001), and the 267 aerobe+facultative profiles are more "
        "than the 215 (95% 203\N{EN DASH}228) expected (one-sided p ≤ 0.001). The "
        "facultative panel" in caveat
    )
    assert "joint oxygen" not in caveat
    assert "Spearman" not in caveat
    assert "curveball" not in deck.guild_sankey_text(_guild_record())["caveat"]
    above = _coenrichment_record(all_three=230)
    above["null_rows"][deck.COENRICHMENT_ALL]["p_greater"] = "0.002"
    assert "the 230 all-three profiles are more than the 211" in deck.coenrichment_text(above)
    assert "expected (one-sided p = 0.002), and" in deck.coenrichment_text(above)
    inside = _coenrichment_record(all_three=210)
    assert "the 210 all-three profiles are within the 211 (95%" in deck.coenrichment_text(inside)


def test_coenrichment_problems_tie_the_test_to_the_sankeys(tmp_path: Path) -> None:
    """The test slide 44 quotes must be committed code's run on the Sankeys' ORA table, with
    the Sankeys' all-three count, and its table the one it wrote (#2542)."""
    table = tmp_path / deck.COENRICHMENT_NULL
    table.parent.mkdir(parents=True)
    table.write_bytes(b"null")
    null_sha = hashlib.sha256(b"null").hexdigest()
    guild = _guild_record()
    assert (
        deck.coenrichment_problems(tmp_path, _coenrichment_record(null_sha=null_sha), guild) == []
    )
    found = deck.coenrichment_problems(
        tmp_path,
        _coenrichment_record(COMMIT + "+dirty", "c" * 64, "d" * 64, all_three=121),
        guild,
    )
    assert found == [
        f"run from uncommitted code ({COMMIT}+dirty)",
        "not run on the ORA table the oxygen-group Sankeys were drawn from",
        "its all-three count (121) is not the Sankeys' (120)",
        f"{deck.COENRICHMENT_NULL}: not the file that was written",
    ]
    other_pair = _coenrichment_record(null_sha=null_sha)
    other_pair["observed"][deck.COENRICHMENT_PAIR] = 266
    assert deck.coenrichment_problems(tmp_path, other_pair, guild) == [
        "its aerobe+facultative count (266) is not the Sankeys' (267)"
    ]


def test_coenrichment_record_reads_the_null_table(tmp_path: Path) -> None:
    """The record carries the null comparison by group, and says how to make it (#2542)."""
    with pytest.raises(FileNotFoundError, match="just oxygen-coenrichment"):
        deck.coenrichment_record(tmp_path)
    record = _coenrichment_record()
    rows = record.pop("null_rows")
    path = tmp_path / deck.COENRICHMENT_PROVENANCE
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps({key: value for key, value in record.items() if key != "null"}))
    with pytest.raises(ValueError, match="null"):
        deck.coenrichment_record(tmp_path)
    path.write_text(json.dumps(record))
    # A record without its null table says how to remake it (#2560)
    with pytest.raises(FileNotFoundError, match="just oxygen-coenrichment"):
        deck.coenrichment_record(tmp_path)
    header = list(rows[deck.COENRICHMENT_ALL])
    (tmp_path / deck.COENRICHMENT_NULL).write_text(
        "\t".join(header) + "\n" + "\t".join(rows[deck.COENRICHMENT_ALL][k] for k in header) + "\n"
    )
    loaded = deck.coenrichment_record(tmp_path)
    assert loaded["null_rows"][deck.COENRICHMENT_ALL]["null_low"] == "198.0"


# ------------------------------------------------- carried-over Main slides (#2544, #2547)

SIX = "trait-visualization/trait-profile-investigation/six-shared-traits/"
PD = "trait-visualization/trait-profile-investigation/PD-cellulose/"
# The September text these slides carried over, as the v6 deck at 463ab3d8 printed it
# (deck-builds/v6-main-463ab3d8/slides/slide_manifest_v6.tsv, slides 17-34) (#2570)
SEPTEMBER_TEXT = {
    "trait-visualization/trait-profile-investigation/"
    "trait_profile_paired_contrast_infographic.png": (
        "Six traits differ across 2,335 paired microbial signatures",
        "All six selected traits have pooled q ≤ 0.001 in this source branch; 2,335 experiment "
        "pairs are the test units.",
        "These pooled, experiment-level comparisons use the source "
        "branch\N{RIGHT SINGLE QUOTATION MARK}s original "
        "denominator; they do not isolate individual conditions.",
    ),
    f"{SIX}six_shared_traits_increased_shared_high_support_profile_sankey.png": (
        "Coccus traits favor increased fecal signatures in infectious disease",
        "Infectious-disease group: coccus z > 0 in 62% of increased and 39% of decreased fecal "
        "profiles (grouped-screen q = 0.0346).",
        "Six colored trait links per selected condition\N{EN DASH}site pair: 12 pairs, 72 links. "
        "Width is "
        "positive-z profile support; grouped BH family = 747.",
    ),
    f"{SIX}six_shared_traits_decreased_shared_high_support_profile_sankey.png": (
        "Cellulose favors decreased fecal signatures in neurologic disease",
        "Neurologic/cognitive group: cellulose z > 0 in 55% of decreased and 31% of increased "
        "fecal profiles (grouped-screen q = 0.00193).",
        "Six colored trait links per selected condition\N{EN DASH}site pair: 12 pairs, 72 links. "
        "Width is "
        "positive-z profile support; grouped BH family = 747.",
    ),
    f"{PD}pd_ecological_reporter_combined.png": (
        "PD\N{RIGHT SINGLE QUOTATION MARK}s cellulose\N{EN DASH}halophily pattern recurs in "
        "other fecal conditions",
        "PD's increased-minus-decreased paired contrast is -0.684 for cellulose and +1.124 for "
        "the reporter composite across 45 paired studies; other conditions share this pattern.",
        "Shown: 13 conditions with an unadjusted 95% interval excluding zero for ≥1 individual "
        "trait. The data-derived composite is exploratory.",
    ),
    f"{PD}pd_condition_taxon_trait_network.png": (
        "PD halophily in the 396-test study-level fecal screen (4 not tested; BH q = 0.079)",
        "PD moderately halophilic scores change by +0.515 across 45 paired studies (32 up vs 8 "
        "down, nominal p = 2.07e-04, BH q = 0.0790); no taxon survives the separate 288-test "
        "family.",
        "Across 56 fecal conditions: two-sided study-level Wilcoxon tests, global BH over six "
        "traits \N{MULTIPLICATION SIGN} 56 conditions. These are annotation scores.",
    ),
    f"{SIX}six_shared_traits_increased_individual_conditions_condition_body_site_trait_pattern_"
    "heatmap.png": (
        "PD facultative aerobiosis depends on the testing family",
        "PD facultative aerobiosis passes this 117-test, one-sided family (q = 0.0272).",
        "Its full-screen, two-sided q is 0.1232. Do not substitute the narrower-family call for "
        "the main analysis.",
    ),
    f"{SIX}six_shared_traits_decreased_individual_conditions_condition_body_site_trait_pattern_"
    "heatmap.png": (
        "COVID-19 cellulose passes only the narrower trait screen",
        "The selected-edge view uses 105 one-sided tests; it additionally flags COVID-19 "
        "cellulose (q = 0.0393).",
        "COVID-19 cellulose has q = 0.1935 in the full two-sided screen. These are overlapping "
        "analyses.",
    ),
    f"{SIX}six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_"
    "heatmap_page_04.png": (
        "The oral coccus contrast is large but misses FDR significance",
        "Squamous cell carcinoma \N{MULTIPLICATION SIGN} oral/dental: coccus effect "
        "\N{MINUS SIGN}60 percentage points, five "
        "studies; BH q = 0.2911.",
        "This raw condition label is distinct from \N{LEFT DOUBLE QUOTATION MARK}Oral squamous "
        "cell carcinoma.\N{RIGHT DOUBLE QUOTATION MARK} No adjusted oral association is "
        "established.",
    ),
    f"{PD}pd_species_six_traits_influence_heatmap.png": (
        "Five PD species change trait scores, with uncertain direction",
        "Five retained species span 30 trait cells; nine exceed the display threshold. All 30 "
        "descriptive 95% intervals include zero.",
        "Outlines mark direct annotation. Full-vector taxon removal changes numerator and "
        "denominator; contributions are not additive.",
    ),
    f"{PD}pd_trait_contributors_species_family_dot_heatmap.png": (
        "Eleven taxa show large PD contributor-share differences",
        "Eleven of 53 candidate taxa have an increased\N{EN DASH}decreased contributor-share "
        "difference of "
        "at least five percentage points for one trait.",
        "Grey retains unresolved mass. The specificity strip is PD minus other-feces prevalence "
        "in percentage points; counts remain descriptive.",
    ),
}
# The numbers only the September decks held, per slide: none may survive the rebuild (#2570)
SEPTEMBER_ONLY = {
    "trait_profile_paired_contrast_infographic.png": (r"2,335",),
    "six_shared_traits_increased_shared_high_support_profile_sankey.png": (r"\b747\b",),
    "six_shared_traits_decreased_shared_high_support_profile_sankey.png": (r"\b747\b",),
    "pd_ecological_reporter_combined.png": (r"\b13 conditions",),
    "pd_condition_taxon_trait_network.png": (r"\b56\b",),
    "six_shared_traits_increased_individual_conditions_condition_body_site_trait_pattern_"
    "heatmap.png": (r"\b117\b", r"0\.0272", r"0\.1232"),
    "six_shared_traits_decreased_individual_conditions_condition_body_site_trait_pattern_"
    "heatmap.png": (r"\b105\b", r"0\.0393", r"0\.1935"),
    "six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_"
    "heatmap_page_04.png": (r"\b60 percentage", r"0\.2911", r"(?i)\bfive\b"),
    "pd_species_six_traits_influence_heatmap.png": (r"(?i)\bfive\b", r"\b30\b", r"(?i)\bnine\b"),
    "pd_trait_contributors_species_family_dot_heatmap.png": (r"(?i)\beleven\b",),
}
FACULTATIVE = "METPO:1000608"
COCCUS = "METPO:1000668"
CELLULOSE_ID = "METPO:2000103|GO:0030245"
HALOPHILY = "METPO:1000623"


def _cell(
    view: str, condition: str, site: str, trait_id: str, label: str, **values: str
) -> dict[str, str]:
    return {
        "view_key": view,
        "condition": condition,
        "body_site_group": site,
        "trait_id": trait_id,
        "trait_label": label,
        "selected_after_bh": "False",
        **values,
    }


def _pooled_row(trait: str, label: str, q: str, study_q: str) -> dict[str, str]:
    return {
        "trait": trait,
        "trait_label": label,
        "pair_count": "2257",
        "n_nonzero_experiments": "2214",
        "study_count": "932",
        "correction_family_size": "338",
        "q_value": q,
        "study_q_value": study_q,
    }


def _eco_row(condition: str, trait: str, contrast: float, excludes: bool) -> dict[str, str]:
    return {
        "condition": condition,
        "trait": trait,
        "study_weighted_mean_contrast": str(contrast),
        "ci_excludes_zero": str(excludes),
        "paired_study_count": "45",
    }


def _eco_summary() -> list[dict[str, str]]:
    """PD's cellulose and composite contrasts, and 17 other conditions: 14 with PD's signs (4
    of them with both intervals excluding zero) and 3 with the opposite signs, as in the final
    run (#2569)."""
    rows = [
        _eco_row("Parkinson's disease", "cellulose catabolic process", -0.684, True),
        _eco_row("Parkinson's disease", "ecological-reporter composite", 1.124, True),
    ]
    for i in range(17):
        sign = 1 if i < 14 else -1
        rows += [
            _eco_row(f"Condition {i}", "cellulose catabolic process", -0.5 * sign, i < 4),
            _eco_row(f"Condition {i}", "ecological-reporter composite", 0.9 * sign, i < 4),
        ]
    return rows


def _inherited_metrics() -> dict[str, Any]:
    """Small tables holding the final run's values for the carried-over Main slides."""
    individual = "individual_conditions_direction_contrast"
    contrasts = [
        _cell(
            "grouped_direction_contrast",
            "Infectious disease",
            "Feces",
            COCCUS,
            "coccus shaped",
            increased_positive_fraction="0.62",
            decreased_positive_fraction="0.39",
            fisher_q_value="0.0346",
        ),
        _cell(
            "grouped_direction_contrast",
            "Neurologic / cognitive disease",
            "Feces",
            CELLULOSE_ID,
            "cellulose catabolic process",
            increased_positive_fraction="0.31",
            decreased_positive_fraction="0.55",
            fisher_q_value="0.00193",
        ),
        _cell(
            individual,
            "Parkinson's disease",
            "Feces",
            FACULTATIVE,
            "facultatively aerobic",
            fisher_p_value="0.00203206150547",
            fisher_q_value="0.478316015904",
        ),
        _cell(
            individual,
            "COVID-19",
            "Feces",
            CELLULOSE_ID,
            "cellulose catabolic process",
            fisher_p_value="0.00104959065829",
            fisher_q_value="0.351239669421",
        ),
        _cell(
            individual,
            "Squamous cell carcinoma",
            "Oral cavity / dental",
            COCCUS,
            "coccus shaped",
            study_count="5",
            increased_minus_decreased_positive_fraction="-0.625",
            fisher_p_value="0.00653594771242",
            fisher_q_value="0.8",
            heatmap_page="5",
        ),
    ]
    pattern = [
        _cell(
            "increased_individual_conditions",
            "Parkinson's disease",
            "Feces",
            FACULTATIVE,
            "facultatively aerobic",
            fisher_p_value="0.0010901585008",
            fisher_q_value="0.0681349062998",
        ),
        _cell(
            "increased_individual_conditions",
            "Parkinson's disease",
            "Feces",
            HALOPHILY,
            "moderately halophilic",
            fisher_p_value="0.000279571379688",
            fisher_q_value="0.034946422461",
            selected_after_bh="True",
        ),
        *(
            _cell(
                "increased_individual_conditions",
                f"Condition {i}",
                "Feces",
                COCCUS,
                "coccus shaped",
                fisher_p_value="0.5",
                fisher_q_value="1",
            )
            for i in range(123)
        ),
        *(
            _cell(
                "decreased_individual_conditions",
                condition,
                "Feces",
                CELLULOSE_ID,
                "cellulose catabolic process",
                fisher_p_value=p,
                fisher_q_value=q,
                selected_after_bh="True",
            )
            for condition, p, q in (
                ("Parkinson's disease", "2.86e-07", "3.20087555104e-05"),
                ("Colorectal cancer", "0.000110854330735", "0.00433556944498"),
                ("HIV infection", "0.000116131324419", "0.00433556944498"),
                ("COVID-19", "0.000930354439688", "0.0260499243113"),
            )
        ),
        *(
            _cell(
                "decreased_individual_conditions",
                f"Condition {i}",
                "Feces",
                COCCUS,
                "coccus shaped",
                fisher_p_value="0.5",
                fisher_q_value="1",
            )
            for i in range(108)
        ),
    ]
    traits = (FACULTATIVE, CELLULOSE_ID, COCCUS, HALOPHILY, "T5", "T6")
    pd_tests = [
        {
            "condition": f"Condition {c}",
            "trait_id": trait,
            "trait": trait,
            "test": "two-sided Wilcoxon signed-rank test vs zero",
        }
        for c in range(66)
        for trait in traits
    ]
    by_key = {
        (r["view_key"], r["condition"], r["body_site_group"], r["trait_label"]): r
        for r in contrasts
    }
    return {
        "contrasts": contrasts,
        "contrasts_by_key": by_key,
        "grouped_hiv": [
            {
                "view_key": "grouped_direction_contrast",
                "condition": "Infectious disease",
                "trait_label": trait,
                "fisher_q_value_all_contrasts": "0.0345763",
                "fisher_q_value_hiv_vs_control": q,
                "selected_after_bh_all_contrasts": "True",
                "selected_after_bh_hiv_vs_control": "False",
            }
            for trait, q in (
                ("coccus shaped", "0.0698"),
                ("cellulose catabolic process", "0.0644"),
            )
        ],
        "ind_total_tests": 3060,
        "grp_total_tests": 872,
        "ind_tested": 2792,
        "grp_tested": 811,
        "trait_member_ids": {FACULTATIVE: ["METPO:1000605", "METPO:1000612"]},
        "paired_contrasts": {
            "pooled": [
                _pooled_row(
                    FACULTATIVE, "facultatively aerobic METPO:1000608", "1.8e-10", "3.5e-07"
                ),
                _pooled_row(
                    "METPO:2000103|pathways:arsenate_reduction",
                    "arsenate reduction arsenate_reduction",
                    "4.5e-05",
                    "0.00037",
                ),
                _pooled_row(HALOPHILY, "moderately halophilic METPO:1000623", "4.5e-05", "0.00037"),
                _pooled_row(COCCUS, "coccus shaped METPO:1000668", "3.0e-06", "0.00088"),
                _pooled_row(
                    CELLULOSE_ID, "cellulose catabolic process GO:0030245", "1.2e-06", "0.0023"
                ),
                _pooled_row("METPO:1000683", "sphere shaped METPO:1000683", "2.4e-05", "0.0072"),
            ]
        },
        "shared_sankeys": {
            direction: {
                "selected_pairs": [{"condition": f"C{i}"} for i in range(12)],
                "display_edges": [{"trait_id": t} for _ in range(12) for t in traits],
            }
            for direction in ("increased", "decreased")
        },
        "pd_eco_cellulose": {"study_weighted_mean_contrast": "-0.684", "paired_study_count": "45"},
        "pd_eco_composite": {"study_weighted_mean_contrast": "1.124"},
        "eco_selection": [
            {
                "condition": condition,
                "selection_rule": "at least one of six individual traits has a descriptive 95% "
                "study-level t interval excluding zero",
                "is_parkinsons_disease": str(condition == "Parkinson's disease"),
            }
            for condition in ("Parkinson's disease", *(f"Condition {i}" for i in range(17)))
        ],
        "eco_summary": _eco_summary(),
        "pd_halo_wilcoxon": {
            "mean_contrast": "0.515",
            "q_value": "0.079",
            "p_value": "0.000207",
            "paired_study_count": "45",
            "positive_study_count": "32",
            "negative_study_count": "8",
        },
        "pd_net_total": 396,
        "pd_net_tested": 392,
        "pd_net_untested": 4,
        "pd_net_family_rows": pd_tests,
        "pd_taxon_family": 288,
        "pd_taxon_survivors": 0,
        "trait_pattern_matrix": pattern,
        "species_heatmap": {
            "manifest": {
                "species": 4,
                "cells": 24,
                "displayed_cells": 7,
                "absolute_influence_display_threshold_z": 0.01,
            },
            "cells": [{"ci95_low": "-0.1", "ci95_high": "0.2"} for _ in range(24)],
        },
        "contributors": {
            "heatmap_taxa": [
                {"rank": "species", "max_absolute_direction_share_difference": d}
                for d in ("0.406", "0.200", "0.070")
            ]
            + [
                {"rank": "family", "max_absolute_direction_share_difference": d}
                for d in ("0.436", "0.21", "0.20", "0.15", "0.15", "0.09", "0.09", "0.07", "0.051")
            ],
            "selected_taxa": [{"rank": "species"}] * 28 + [{"rank": "family"}] * 25,
        },
    }


def _carried_over(figure: str, metrics: dict[str, Any]) -> tuple[dict[str, str], tuple[str, ...]]:
    title, takeaway, caveat = SEPTEMBER_TEXT[figure]
    row = {"figure_file_path": figure, "title": title, "takeaway": takeaway, "caveat": caveat}
    return row, deck.update_previous_slide_text(row, metrics)


def test_carried_over_main_slides_read_their_numbers_from_the_tables(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The slides kept the v1/v2 manifests' numbers: 2,335 pairs, a 747-test grouped family,
    13 and 56 conditions, a passing PD facultative call, five species, eleven taxa (#2544)."""
    monkeypatch.setattr(deck, "GROUPS_HIV_VS_CONTROL_ONLY", False)
    metrics = _inherited_metrics()
    text = {figure: _carried_over(figure, metrics)[1] for figure in SEPTEMBER_TEXT}
    paired, inc_sankey, dec_sankey, eco, network, inc_view, dec_view, oral, species, contrib = (
        text[figure] for figure in SEPTEMBER_TEXT
    )
    assert paired == (
        "Six traits\N{RIGHT SINGLE QUOTATION MARK} annotation shares differ across 2,257 "
        "increased/decreased signature pairs",
        "Experiment level: all six traits have BH q ≤ 0.001 across 2,257 increased/decreased "
        "experiment pairs (2,214 with a nonzero annotation total) from 932 studies, BH over 338 "
        "traits. Study level: 4 of 6 have q ≤ 0.001 (cellulose catabolic process q = 0.0023; "
        "sphere shaped q = 0.0072).",
        "Pooled across conditions and body sites, so these comparisons do not isolate individual "
        "conditions; pairs from one study are not independent, which the study-level test "
        "addresses by averaging each study's pairs first.",
    )
    links = (
        "Six colored trait links per selected condition\N{EN DASH}site pair: 12 pairs, 72 "
        "links. Width is positive-z profile support; grouped BH family = 872 cells, 811 of "
        "them tested and the rest held at p = 1."
    )
    assert dec_sankey[2] == links
    assert inc_sankey[2] == (
        f"{links} The infectious-disease coccus and cellulose findings depend on the inclusion "
        "rule: without the HIV comparisons other than HIV versus control, 2 significant "
        "associations become 0; BH q rises from 0.035 to 0.070 for coccus and from 0.035 to 0.064 "
        "for cellulose."
    )
    assert inc_sankey[1].endswith(
        "62% of increased and 39% of decreased fecal profiles (grouped-screen q = 0.0346)."
    )
    assert eco == (
        "PD\N{RIGHT SINGLE QUOTATION MARK}s cellulose and reporter-composite signs recur in 14 "
        "of 17 other shown fecal conditions",
        "PD's increased-minus-decreased paired contrast is -0.684 for cellulose and +1.124 for "
        "the reporter composite across 45 paired studies. Of the 17 other conditions shown, 14 "
        "have the same signs, 3 the opposite signs; 4 of those 14 have both descriptive 95% "
        "intervals excluding zero.",
        "Shown: 18 conditions, selected because at least one of six individual traits has a "
        "descriptive 95% study-level t interval excluding zero. The intervals are unadjusted, "
        "and the data-derived composite is exploratory.",
    )
    assert network[2] == (
        "Across 66 fecal conditions: one study-level two-sided Wilcoxon signed-rank test vs zero "
        "per tested condition and trait, BH over all 396 (6 traits \N{MULTIPLICATION SIGN} 66 "
        "conditions; 392 tested, 4 not tested). These are annotation scores."
    )
    assert inc_view == (
        "PD facultative (aerobe or anaerobe) passes neither testing family",
        "This one-sided view (increased signatures, individual conditions) is a 125-test BH "
        "family: PD facultative (aerobe or anaerobe) has nominal p = 0.0011, q = 0.068, not "
        "selected; the only cell passing BH is PD halophily (q = 0.035).",
        "In the full two-sided screen (BH over 3,060 cells, 2,792 of them tested and the rest "
        "held at p = 1), PD facultative (aerobe or anaerobe) has nominal p = 0.0020, q = 0.48, "
        "not selected. These are overlapping analyses; do not substitute the narrower-family "
        "call for the main analysis.",
    )
    assert dec_view[0] == "COVID-19 cellulose passes only the narrower trait screen"
    assert dec_view[1].startswith(
        "This one-sided view (decreased signatures, individual conditions) is a 112-test BH "
        "family: COVID-19 cellulose has nominal p = 0.00093, q = 0.026, selected; 4 cells pass "
        "BH: PD cellulose"
    )
    assert "COVID-19 cellulose has nominal p = 0.0010, q = 0.35, not selected" in dec_view[2]
    assert oral[1] == (
        "Squamous cell carcinoma \N{MULTIPLICATION SIGN} oral/dental: coccus effect "
        "\N{MINUS SIGN}62.5 percentage points (increased minus decreased positive-profile share), "
        "5 studies; nominal p = 0.0065, BH q = 0.80 over 3,060 cells, 2,792 of them tested and "
        "the rest held at p = 1."
    )
    assert species[:2] == (
        "Leaving out any of four PD species: all 24 influence intervals include zero",
        "Four retained species span 24 trait cells; 7 exceed the display threshold (|mean "
        "influence| > 0.01 z). All 24 descriptive 95% intervals include zero.",
    )
    assert contrib[:2] == (
        "Twelve taxa differ by ≥ 5 percentage points in PD contributor share",
        "Twelve of 53 candidate taxa (3 of 28 species and 9 of 25 families) are shown: those "
        "whose largest increased\N{EN DASH}decreased contributor-share difference across the "
        "traits is ≥ 5 percentage points (range 5.1\N{EN DASH}43.6).",
    )


def test_grouped_hiv_text_follows_the_choice_of_experiments(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """If condition groups held HIV-vs-control experiments only, the slides would say what adding
    the others changes (#2660)."""
    monkeypatch.setattr(deck, "GROUPS_HIV_VS_CONTROL_ONLY", True)
    assert deck.group_hiv_text(_inherited_metrics()) == (
        "The infectious-disease coccus and cellulose findings depend on the inclusion rule: with "
        "the other HIV comparisons too, 0 significant associations become 2; BH q falls from "
        "0.070 to 0.035 for coccus and from 0.064 to 0.035 for cellulose."
    )


def _draws_hiv(rows: pd.DataFrame) -> bool:
    """Whether a table of drawn rows or nodes names HIV infection."""
    labels = rows.drop(columns="raw_conditions", errors="ignore").astype(str)
    return bool(labels.apply(lambda c: c.str.startswith("HIV infection")).any(axis=None))


def _drawn_rows() -> Iterator[tuple[str, pd.DataFrame]]:
    """Each figure whose drawn rows a committed table lists, by folder and name, and those rows."""
    root = deck.REPO_ROOT / "trait-visualization"
    endings = {
        "_display_edges": "",
        "_map_edges": "_map",
        "_map_v2_edges": "_map_v2",
        "_map_v3_individual_edges": "_map_v3_individual",
        "_nodes": "",
        "_heatmap_matrix": "_heatmap",
        "_top40x100_matrix": "_top40x100",
        "_scatter": "_scatter",
        "_six_trait_rows": "_six_trait_heatmap",
    }
    for table in root.rglob("*.tsv"):
        ending = next((e for e in endings if table.stem.endswith(e)), None)
        if ending is None:
            continue
        figure = f"{table.stem.removesuffix(ending)}{endings[ending]}.png"
        rows = pd.read_csv(table, sep="\t")
        if "_map" in ending:
            rows = rows[rows["displayed_in_map"]]
        elif ending == "_six_trait_rows":
            rows = rows[rows["in_main_figure"]]
        if table.with_name(figure).exists() and len(rows):
            yield f"{table.parent.name}/{figure}", rows

    prefix = "six-shared-traits/six_shared_traits_"
    suffix = "individual_conditions_condition_body_site_"
    folder = root / "trait-profile-investigation/six-shared-traits"
    cells = pd.read_csv(
        folder / "six_shared_trait_condition_body_site_trait_pattern_matrix.tsv", sep="\t"
    )
    for direction in ("increased", "decreased"):
        view = cells[cells["view_key"] == f"{direction}_individual_conditions"]
        figure = f"{prefix}{direction}_{suffix}trait_pattern_heatmap.png"
        yield figure, view[view["displayed_in_heatmap"]]
    cells = pd.read_csv(
        folder / "six_shared_trait_condition_body_site_direction_contrasts.tsv", sep="\t"
    )
    cells = cells[cells["view_key"] == "individual_conditions_direction_contrast"]
    cells = cells[cells["heatmap_page"].notna()]
    figure = f"{prefix}{suffix}signed_direction_contrast_"
    yield f"{figure}heatmap.png", cells
    yield f"{figure}clustered_heatmap.png", cells
    for page, rows in cells.groupby("heatmap_page"):
        yield f"{figure}heatmap_page_{page:02.0f}.png", rows


def test_slides_note_hiv_where_their_figure_draws_it() -> None:
    """HIV_FIGURES missed the oral heatmap and noted figures without an HIV row (#2658, #2667)."""
    drawn = {figure: _draws_hiv(rows) for figure, rows in _drawn_rows()}
    assert {figure for figure in deck.HIV_FIGURES if figure in drawn} == {
        figure for figure, hiv in drawn.items() if hiv
    }
    # No committed table lists what these draw
    assert deck.HIV_FIGURES - drawn.keys() == {
        "PD-cellulose/pd_condition_taxon_trait_network.png",
        "aerobe-enrichment-v2/condition_target_taxa_stacked_bar.png",
        "aerobe-enrichment-v2/target_taxa_condition_breakdown_bar.png",
        "anaerobe-depletion-v2/target_taxa_condition_breakdown_bar.png",
        "guild_maps/guild_condition_body_site_heatmap.png",
        "guild_sankeys/oxygen_guild_sankey_combined.png",
        "profile-condition-bars/condition_depleted_profile_signal_diagram.png",
        "six_trait_sankeys/six_trait_sankey_decreased.png",
        "six_trait_sankeys/six_trait_sankey_increased.png",
        "table1_map_slides/table1_map_condition_body_site_heatmap.png",
        "table1_map_slides/table1_map_focus_feces.png",
        "table1_map_slides/table1_map_focus_feces_other.png",
        "tufte_plates/tufte_plate4_diverging_condition_trait_triangulation.png",
        "tufte_plates/tufte_plate5_anatomical_oxygen_polarity_and_switchers.png",
    }


def test_no_carried_over_main_slide_keeps_inherited_numbers() -> None:
    """No number only the September decks held survives on a carried-over slide, and each
    slide lists the tables it reads (#2544, #2570)."""
    metrics = _inherited_metrics()
    assert {Path(figure).name for figure in SEPTEMBER_TEXT} == set(SEPTEMBER_ONLY)
    for figure, september in SEPTEMBER_TEXT.items():
        row, text = _carried_over(figure, metrics)
        for pattern in SEPTEMBER_ONLY[Path(figure).name]:
            assert re.search(pattern, " ".join(september)), (figure, pattern)
            assert not re.search(pattern, " ".join(text)), (figure, pattern, text)
        quoted = json.loads(row["quoted_tables"])
        assert quoted == deck.INHERITED_SLIDE_TABLES[Path(figure).name]
        assert all(not path.startswith("/") for path in quoted)


def test_paired_infographic_title_follows_the_experiment_level_calls() -> None:
    """The title said six traits differ whatever their q values were (#2567)."""
    metrics = _inherited_metrics()
    pooled = metrics["paired_contrasts"]["pooled"]
    weaker = [row | {"q_value": "0.2"} if i < 2 else row for i, row in enumerate(pooled)]
    title, _, _ = deck.paired_infographic_text({**metrics, "paired_contrasts": {"pooled": weaker}})
    assert title == (
        "4 of 6 traits\N{RIGHT SINGLE QUOTATION MARK} annotation shares differ across 2,257 "
        "increased/decreased signature pairs"
    )
    none = [row | {"q_value": "0.2"} for row in pooled]
    title, _, _ = deck.paired_infographic_text({**metrics, "paired_contrasts": {"pooled": none}})
    assert title.startswith("No trait\N{RIGHT SINGLE QUOTATION MARK}s annotation share differs")


def test_bh_family_text_says_how_many_cells_were_tested() -> None:
    """Untested cells enter the BH family at p = 1; the text says so only when there are any
    (#2572)."""
    assert deck.family_cells(872, 811) == "872 cells, 811 of them tested and the rest held at p = 1"
    assert deck.family_cells(125, 125) == "125 cells"


def test_eco_selection_caveat_counts_each_rule() -> None:
    """Several rules joined with "and" read as if every condition met all of them (#2573)."""
    rows = [{"selection_rule": "rule A"}] * 2 + [{"selection_rule": "rule B"}]
    caveat = deck.eco_selection_caveat({"eco_selection": rows})
    assert caveat.startswith(
        "Shown: 3 conditions, selected by one of these rules: rule A (2 conditions); rule B "
        "(1 condition)."
    )


def test_contributor_slide_states_the_generator_cut(monkeypatch: pytest.MonkeyPatch) -> None:
    """The slide reads the generator's cut, and a shown taxon below it stops the build
    (#2566)."""
    metrics = _inherited_metrics()
    monkeypatch.setattr(deck, "MIN_LARGE_DIRECTION_SHARE_DIFFERENCE", 0.04)
    title, takeaway, _ = deck.contributors_heatmap_text(metrics)
    assert title == "Twelve taxa differ by ≥ 4 percentage points in PD contributor share"
    assert "is ≥ 4 percentage points (range 5.1" in takeaway
    monkeypatch.setattr(deck, "MIN_LARGE_DIRECTION_SHARE_DIFFERENCE", 0.06)
    with pytest.raises(ValueError, match="below the 6-point cut"):
        deck.contributors_heatmap_text(metrics)


def test_oral_contrast_slide_shows_the_page_that_draws_its_cell(tmp_path: Path) -> None:
    """The slide showed heatmap page 4, which has no oral/dental row; the table places the cell
    on page 5 (#2544)."""
    metrics = _inherited_metrics()
    figure = deck.SEPTEMBER_ORAL_PAGE
    row, _ = _carried_over(figure, metrics)
    assert row["figure_file_path"] == figure.replace("page_04", "page_05")
    with pytest.raises(FileNotFoundError, match="page_05"):
        deck.redirect_figure(row, figure, tmp_path)
    shown = tmp_path / row["figure_file_path"]
    shown.parent.mkdir(parents=True)
    shown.write_bytes(b"page 5")
    deck.redirect_figure(row, figure, tmp_path)
    undrawn = metrics["contrasts"][-1] | {"heatmap_page": "NA"}
    with pytest.raises(ValueError, match="no heatmap page"):
        deck.oral_contrast_text({**metrics, "contrasts": [*metrics["contrasts"][:-1], undrawn]})


def test_carried_over_slide_text_stops_on_a_missing_table_row() -> None:
    """A slide whose table lacks its row stopped nothing and kept the September text (#2544)."""
    metrics = _inherited_metrics()
    without = {**metrics, "trait_pattern_matrix": metrics["trait_pattern_matrix"][1:]}
    figure = next(f for f in SEPTEMBER_TEXT if "increased_individual_conditions" in f)
    with pytest.raises(ValueError, match="0 rows match"):
        _carried_over(figure, without)
    sankey = next(f for f in SEPTEMBER_TEXT if "increased_shared_high_support" in f)
    with pytest.raises(ValueError, match="no infectious-disease fecal coccus row"):
        _carried_over(sankey, {**metrics, "contrasts_by_key": {}})
    eco = next(f for f in SEPTEMBER_TEXT if f.endswith("pd_ecological_reporter_combined.png"))
    with pytest.raises(ValueError, match="0 rows match"):
        _carried_over(eco, {**metrics, "eco_summary": metrics["eco_summary"][1:]})


# The column names of the final run's tables (regen-v5-2397 at 4c488fa7), so the loader and the
# text functions are tested on the headers the generators write (#2573)
PATTERN_COLUMNS = [
    "view_key",
    "view_label",
    "focus_direction",
    "condition_mode",
    "condition",
    "body_site_group",
    "condition_body_site_pair",
    "trait_id",
    "trait_label",
    "trait_rank",
    "focus_positive_profile_count",
    "focus_positive_study_count",
    "focus_profile_count",
    "comparator_positive_profile_count",
    "comparator_profile_count",
    "signal",
    "strength",
    "fisher_p_value",
    "passes_support",
    "fisher_q_value",
    "minus_log10_fisher_p_value",
    "plot_minus_log10_fisher_p_value",
    "passes_nominal_p_value_cutoff",
    "passes_p_value_cutoff",
    "nominal_p_value_selected",
    "displayed_in_heatmap",
    "significant_in_heatmap",
    "selected_after_bh",
    "blank_reason",
]
SELECTED_PAIR_COLUMNS = [
    "shared_pattern_rank",
    "condition",
    "body_site_group",
    "shared_pattern_trait_count",
    "shared_pattern_link_count",
    "shared_pattern_focus_profile_count",
    "shared_pattern_max_focus_profile_count",
    "shared_pattern_max_rank_score",
]
DISPLAY_EDGE_COLUMNS = [
    "analysis",
    "trait_id",
    "trait_label",
    "trait_slug",
    "trait_color",
    "trait_rank",
    "condition",
    "body_site_group",
    "raw_conditions",
    "raw_body_sites",
    "raw_body_site_groups",
    "profile_count",
    "study_count",
    "study_ids",
    "focus_direction",
    "comparator_direction",
    "focus_profile_count",
    "focus_study_count",
    "focus_study_ids",
    "focus_enriched_profile_count",
    "focus_enriched_study_count",
    "focus_enriched_study_ids",
    "focus_no_enriched_trait_profile_count",
    "comparator_profile_count",
    "comparator_study_count",
    "comparator_study_ids",
    "comparator_enriched_profile_count",
    "background_no_enriched_profile_count",
    "background_no_enriched_study_count",
    "background_no_enriched_study_ids",
    "increased_profile_count",
    "decreased_profile_count",
    "selected_guild_enriched_profile_count",
    "mean_guild_z",
    "focus_mean_guild_z",
    "focus_enriched_mean_guild_z",
    "comparator_mean_guild_z",
    "focus_enriched_minus_comparator_guild_z",
    "rank_signal",
    "rank_score",
    "displayed_in_map",
    "shared_pattern_rank",
    "shared_pattern_trait_count",
    "shared_pattern_link_count",
    "shared_pattern_focus_profile_count",
    "shared_pattern_max_focus_profile_count",
    "shared_pattern_max_rank_score",
]
ECO_SUMMARY_COLUMNS = [
    "condition",
    "condition_group",
    "trait",
    "study_weighted_mean_contrast",
    "study_weighted_median_contrast",
    "ci_low",
    "ci_high",
    "ci_excludes_zero",
    "paired_study_count",
    "positive_study_count",
    "negative_study_count",
    "zero_study_count",
    "majority_direction_fraction",
    "increased_profile_count",
    "decreased_profile_count",
    "contrast_definition",
]
ECO_SELECTION_COLUMNS = [
    "condition",
    "qualifying_significant_trait_count",
    "qualifying_significant_traits",
    "selection_rule",
    "is_parkinsons_disease",
]
SPECIES_CELL_COLUMNS = [
    "taxon_id",
    "taxon_name",
    "taxonomic_rank",
    "trait_id",
    "trait",
    "trait_direction",
    "trait_overall_direction",
    "trait_overall_mean_z_contrast",
    "annotation_count",
    "has_trait_annotation",
    "influence_basis",
    "paired_profiles",
    "paired_studies",
    "taxon_support_profiles",
    "taxon_support_studies",
    "mean_influence_contrast_z",
    "ci95_low",
    "ci95_high",
    "status",
    "passes_absolute_influence_filter",
    "displayed_in_heatmap",
    "heatmap_filter_reason",
]
CONTRIBUTOR_COLUMNS = [
    "scope",
    "rank",
    "taxon",
    "name",
    "display_name",
    "total_count",
    "filled_cells",
    "max_studies",
    "selection_reason",
    "pd_feces_profiles",
    "other_feces_profiles",
    "pd_other_feces_counts",
    "pd_feces_studies",
    "other_feces_studies",
    "pd_specificity_fraction",
    "pd_vs_other_feces_log2_ratio",
    "pd_feces_total_profiles",
    "other_feces_total_profiles",
    "pd_feces_prevalence",
    "other_feces_prevalence",
    "pd_minus_other_feces_prevalence_difference",
    "pd_other_feces_display",
    "pd_vs_other_feces_log2_prevalence_ratio",
]


def _write_table(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    """A TSV with every column the generator writes; columns a row omits are "NA"."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", restval="NA")
        writer.writeheader()
        for row in rows:
            assert set(row) <= set(columns), set(row) - set(columns)
            writer.writerow(row)


def test_inherited_tables_load_and_read_in_their_real_format(tmp_path: Path) -> None:
    """Every earlier test handed the text functions hand-built dicts; these tables carry the
    generators' headers and go through load_inherited_tables (#2573)."""
    metrics = _inherited_metrics()
    pattern = [
        {k: v for k, v in row.items() if k in PATTERN_COLUMNS}
        for row in metrics["trait_pattern_matrix"]
    ]
    _write_table(tmp_path / deck.TRAIT_PATTERN_MATRIX, PATTERN_COLUMNS, pattern)
    for direction in ("increased", "decreased"):
        _write_table(
            tmp_path / deck.shared_sankey_table(direction, "selected_pairs"),
            SELECTED_PAIR_COLUMNS,
            [{"shared_pattern_rank": str(i), "condition": f"C{i}"} for i in range(12)],
        )
        _write_table(
            tmp_path / deck.shared_sankey_table(direction, "display_edges"),
            DISPLAY_EDGE_COLUMNS,
            [
                {"trait_id": edge["trait_id"]}
                for edge in metrics["shared_sankeys"][direction]["display_edges"]
            ],
        )
    _write_table(tmp_path / deck.ECO_SUMMARY, ECO_SUMMARY_COLUMNS, metrics["eco_summary"])
    _write_table(tmp_path / deck.ECO_SELECTION, ECO_SELECTION_COLUMNS, metrics["eco_selection"])
    manifest = tmp_path / deck.SPECIES_MANIFEST
    manifest.write_text(json.dumps(metrics["species_heatmap"]["manifest"]), encoding="utf-8")
    _write_table(
        tmp_path / deck.SPECIES_CELLS, SPECIES_CELL_COLUMNS, metrics["species_heatmap"]["cells"]
    )
    _write_table(
        tmp_path / deck.CONTRIBUTOR_TAXA,
        [*CONTRIBUTOR_COLUMNS, "max_absolute_direction_share_difference"],
        metrics["contributors"]["heatmap_taxa"],
    )
    _write_table(
        tmp_path / deck.CONTRIBUTOR_CANDIDATES,
        CONTRIBUTOR_COLUMNS,
        metrics["contributors"]["selected_taxa"],
    )
    for kind, table in _table1_map_tables().items():
        _write_table(tmp_path / deck.TABLE1_MAP_TABLES[kind], list(table[0]), table)
    loaded = {
        **metrics,
        "shared_sankeys": None,
        "eco_summary": None,
        **deck.load_inherited_tables(tmp_path),
    }
    assert loaded["table1_maps"] == _table1_map_tables()
    for figure in SEPTEMBER_TEXT:
        assert _carried_over(figure, loaded)[1] == _carried_over(figure, metrics)[1], figure


def test_aerobe_v2_appendix_words_each_figure_by_its_guild_specificity(tmp_path: Path) -> None:
    """Every aerobe v2 slide said "Aerobe guild ... profile", also on the views that count fixed
    target taxa, and the guild's traits were a literal (#2565)."""
    selection = Path(deck.AEROBE_V2_SELECTION)
    table = tmp_path / selection
    table.parent.mkdir(parents=True)
    shutil.copyfile(REPO / selection, table)
    with table.open(encoding="utf-8") as handle:
        members = [
            f"{row['trait_name']} {row['trait_id']}"
            for row in csv.DictReader(handle, delimiter="\t")
        ]
    for name in ("anatomical_sites_diagram.png", "target_taxa_condition_breakdown_bar.png"):
        (table.parent / name).write_bytes(name.encode())  # distinct bytes: copies are skipped
    guild, counts = deck.get_remaining_appendix_slides(set(), tmp_path, {})
    assert guild["takeaway"] == (
        f"Aerobe v2 guild ({' and '.join(members)}): color encodes aerobe v2 trait enrichment by "
        "body-site group (anatomical_sites_diagram.png, rerun corpus)."
    )
    assert counts["title"].startswith("Aerobe v2 investigation, not a guild view")
    assert counts["takeaway"].startswith(
        "Not guild-specific: fixed target-taxon occurrence-count view"
    )
    assert counts["takeaway"].endswith(f"The aerobe v2 guild is {' and '.join(members)}.")
    assert "guild-level" not in counts["caveat"]
    assert all("facultative" not in slide["takeaway"] for slide in (guild, counts))
    (table.parent / "unlabelled.png").write_bytes(b"aerobe")
    with pytest.raises(KeyError, match="unlabelled"):
        deck.get_remaining_appendix_slides(set(), tmp_path, {})


def test_aerobe_v2_specificity_agrees_with_the_analysis_tables() -> None:
    """The deck words a slide by the specificity map; the analysis READMEs record the same
    calls (#2565)."""
    folder = REPO / deck.INVESTIGATION_DIR / "aerobe-enrichment-v2"
    rows = []
    for name in ("README.md", "autism_autoimmune_followup.md"):
        text = (folder / name).read_text(encoding="utf-8")
        rows += re.findall(r"^\| \x60([^\x60]+\.png)\x60 \| (yes|no) \|", text, re.MULTILINE)
    assert len(rows) == 7
    for figure, call in rows:
        specific, _ = deck.guild_specificity(Path("aerobe-enrichment-v2") / figure)
        assert specific == (call == "yes"), figure


# --------------------------------------------------------------- Plate file names (#2459)


def test_plates_two_and_seven_are_named_without_the_317_trait_run() -> None:
    """The plates show the 342-trait screen; their records under the old names carry over."""
    assert plates.PLATE2_FILE == "tufte_plate2_trait_guild_dichotomy.png"
    assert plates.PLATE7_FILE == "tufte_plate7_three_arm_trait_concordance.png"
    for name in (plates.PLATE2_FILE, plates.PLATE7_FILE):
        assert "317" not in name
    old = {
        f"{deck.PLATES_DIR}tufte_plate2_317_trait_guild_dichotomy.png": plates.PLATE2_FILE,
        f"{deck.PLATES_DIR}tufte_plate7_three_arm_317_trait_concordance.png": plates.PLATE7_FILE,
    }
    for path, name in old.items():
        assert deck.RENAMED_FIGURES[path] == f"{deck.PLATES_DIR}{name}"
    # The slides show the files the generator draws; their metadata is checked where the
    # deck's metrics are built (test_deck_and_plates_derive_corpus_and_trait_counts_from_tables)
    assert f"{deck.PLATES_DIR}{plates.PLATE2_FILE}" == deck.PLATE2_FIGURE
    assert f"{deck.PLATES_DIR}{plates.PLATE7_FILE}" == deck.PLATE7_FIGURE


# --------------------------------------------------------------- Plate 2 rows (#2548)


def _plate_two_pooled(q_of: dict[str, str] | None = None) -> dict[str, dict[str, str]]:
    """A pooled table with every display row; survivors at q = 0.01, comparators at 0.2."""
    rows = {}
    for trait, _, group in plates.PLATE2_TRAIT_ROWS:
        sign = -1 if group.endswith("↓") else 1
        q = "0.2" if trait in plates.PLATE2_COMPARATORS else "0.01"
        rows[trait] = {
            "trait": trait,
            "study_mean_increased_minus_decreased": str(0.1 * sign),
            "study_ci95_lower": str(0.1 * sign - 0.05),
            "study_ci95_upper": str(0.1 * sign + 0.05),
            "study_t_statistic": str(3.0 * sign),
            "study_p_value": "0.03" if q == "0.2" else "0.001",
            "study_q_value": (q_of or {}).get(trait, q),
            "study_count": "932",
            "pair_count": "2257",
        }
    rows["T:unshown"] = {**rows["METPO:1000602"], "trait": "T:unshown", "study_q_value": "0.5"}
    return rows


def test_plate_two_draws_every_study_bh_survivor_and_the_comparators() -> None:
    """Plate II drew 27 hand-picked rows: 23 of the 28 survivors and 4 that do not pass."""
    pooled = _plate_two_pooled()
    bh_rows, comparators = plates.plate_two_rows(pooled)
    survivors = {t for t, r in pooled.items() if float(r["study_q_value"]) <= 0.05}
    assert {trait for trait, _, _ in bh_rows} == survivors
    assert len(bh_rows) == len(plates.PLATE2_TRAIT_ROWS) - 4
    assert [trait for trait, _, _ in comparators] == [
        "METPO:1000606",
        "METPO:2000103|pathways:nitrate_reduction",
        "METPO:2000006|CHEBI:16634",
        "METPO:1000607",
    ]
    # Each group's tag sits on its first drawn row only
    tags = [label.split("]")[0] + "]" for _, label, _ in bh_rows if label.startswith("[")]
    assert tags == list(plates.PLATE2_GROUP_TAGS.values())
    assert all(not label.startswith("[") for _, label, _ in comparators)
    # A comparator that passes in a rerun is drawn with the survivors
    passing = _plate_two_pooled({"METPO:2000103|pathways:nitrate_reduction": "0.04"})
    bh_rows, comparators = plates.plate_two_rows(passing)
    assert "METPO:2000103|pathways:nitrate_reduction" in {t for t, _, _ in bh_rows}
    assert len(comparators) == 3
    # The O₂ tag moves to the first O₂ row drawn when METPO:1000608 no longer passes
    dropped = _plate_two_pooled({"METPO:1000608": "0.06"})
    bh_rows, _ = plates.plate_two_rows(dropped)
    assert ("METPO:1000602", "[O₂]  Aerobic", "O₂ / Aerotolerance") in bh_rows


def test_plate_two_stops_on_a_survivor_it_cannot_draw() -> None:
    pooled = _plate_two_pooled()
    pooled["T:new"] = {**pooled["METPO:1000602"], "trait": "T:new"}
    with pytest.raises(ValueError, match=r"no display row for \['T:new'\]"):
        plates.plate_two_rows(pooled)


def test_plate_two_sign_check_covers_the_study_bh_rows_only() -> None:
    """A study-BH row under the wrong direction tag stops the plate (#579); a comparator,
    drawn untagged, may cross zero in a rerun (#2564)."""
    pooled = _plate_two_pooled()
    bh_rows, comparators = plates.plate_two_rows(pooled)
    flipped = {
        trait: {**row, "study_mean_increased_minus_decreased": "-0.1"}
        for trait, row in pooled.items()
    }
    with pytest.raises(ValueError, match="pooled contrast has the other sign"):
        plates.check_plate_two_directions(bh_rows, flipped)
    assert {trait for trait, _, _ in comparators} == set(plates.PLATE2_COMPARATORS)


def test_plate_two_figure_states_what_it_draws(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pooled = _plate_two_pooled()
    tables = {
        f"trait_profile_paired_contrast_trait_stats_{stratum}.tsv": list(pooled.values())
        for stratum in ("pooled", "feces", "feces_excluded", "saliva")
    }
    monkeypatch.setattr(plates, "read_tsv", lambda path, **_kw: tables[path.name])
    monkeypatch.setattr(plates, "trait_labels", lambda _repo: {})
    closed: list[Any] = []
    real_close = plates.plt.close
    monkeypatch.setattr(plates.plt, "close", lambda fig: closed.append(fig))
    monkeypatch.setattr(
        plates.plt.Figure, "savefig", lambda _self, path, *_a, **_kw: Path(path).write_text("ok")
    )
    plates.PLATE_COUNTS.clear()
    assert plates.build_plate2(tmp_path, tmp_path).name == plates.PLATE2_FILE
    n_bh = len(plates.PLATE2_TRAIT_ROWS) - 4
    assert dict(plates.PLATE_COUNTS) == {"plate2_bh_rows": n_bh, "plate2_comparators": 4}
    fig = closed.pop()
    try:
        assert fig._suptitle.get_text().startswith(
            f"TUFTE PLATE 2 · Beyond Table 1: {n_bh} Study-BH Traits"
        )
        assert any(f"({n_bh} study-BH rows + 4 comparators)" in t.get_text() for t in fig.texts)
        y_of = {t.get_text(): t.get_position()[1] for t in fig.axes[0].texts}
        # The block is selected on the pooled test, not on every stratum's (#2561)
        assert "pooled study test" in plates.PLATE2_COMPARATOR_LABEL
        assert "BH-significant" not in plates.PLATE2_COMPARATOR_LABEL
        # The comparator block's label sits between the last survivor and the comparators
        assert y_of["Acetogenesis"] > y_of[plates.PLATE2_COMPARATOR_LABEL]
        assert y_of[plates.PLATE2_COMPARATOR_LABEL] > y_of["Obligately aerobic"]
        for check_dpi in (100, 220):
            fig.set_dpi(check_dpi)
            fig.canvas.draw()
            for t in (*fig.texts, fig._suptitle):
                box = t.get_window_extent()
                assert fig.bbox.x0 <= box.x0
                assert box.x1 <= fig.bbox.x1
    finally:
        real_close(fig)
    # A comparator is drawn untagged, so one that crosses zero in a rerun still draws (#2564):
    # METPO:1000607 sits in a "↓" group's display row
    crossed = {**pooled["METPO:1000607"], "study_mean_increased_minus_decreased": "0.1"}
    for name in tables:
        tables[name] = [crossed if r["trait"] == "METPO:1000607" else r for r in tables[name]]
    assert plates.build_plate2(tmp_path, tmp_path).name == plates.PLATE2_FILE
    real_close(closed.pop())


# ------------------------------------------------------- Table 1 maps from main (#2596)

TABLE1_MAP_SITES = ("Feces", "Uterine cervix", "Other")
TABLE1_MAP_CELLS = {
    # condition: {site: (studies, increased share, decreased share, cellulose inc, dec)}
    "Parkinson's disease": {"Feces": (10, "0.020000", "0.010000", "0.001000", "0.003000")},
    "Cervical glandular intraepithelial neoplasia": {
        "Uterine cervix": (4, "0.010000", "0.020000", "0.010000", "0.020000"),
        "Other": (3, "0.020000", "0.010000", "0.020000", "0.010000"),
    },
    "Human papilloma virus infection": {
        "Uterine cervix": (5, "0.010000", "0.020000", "0.010000", "0.020000")
    },
}


def _table1_map_tables() -> dict[str, list[dict[str, str]]]:
    """A small matrix and study-count table with the columns `just table1-trait-maps` writes."""
    columns = [
        f"{site}|{trait}_{side}"
        for site in TABLE1_MAP_SITES
        for trait in deck.TRAIT_ORDER
        for side in ("inc", "dec")
    ]
    matrix, counts = [], []
    for condition, sites in TABLE1_MAP_CELLS.items():
        values = {"condition": condition, **dict.fromkeys(columns, "")}
        studies = {"condition": condition, **dict.fromkeys(columns, "0")}
        for site, (n, inc, dec, cellulose_inc, cellulose_dec) in sites.items():
            for trait in deck.TRAIT_ORDER:
                cellulose = trait == "cellulose_catabolic_process"
                values[f"{site}|{trait}_inc"] = cellulose_inc if cellulose else inc
                values[f"{site}|{trait}_dec"] = cellulose_dec if cellulose else dec
                studies[f"{site}|{trait}_inc"] = studies[f"{site}|{trait}_dec"] = str(n)
        matrix.append(values)
        counts.append(studies)
    return {"matrix": matrix, "study_counts": counts}


def _table1_map_record() -> dict[str, Any]:
    """What the slides quote of table1_map_slides_provenance.json (#2637)."""
    figure = {
        "conditions": 2,
        "body_sites": ["Uterine cervix", "Other"],
        "layout": {"label_px": 17.5, "height_px": 570},
        "saturated": 2,
        "other_drawn": True,
        "missing_note": None,
        "left_out": {
            "condition": {"labels": 369, "total": 429, "profile_percent": 40},
            "body_site": {"labels": 139, "total": 147, "profile_percent": 21},
        },
    }
    figures = dict.fromkeys(deck.TABLE1_MAP_FIGURES.values(), figure)
    figures["focus_feces"] = {**figure, "body_sites": ["Feces"], "other_drawn": False}
    return {
        "code_commit": "c" * 40,
        "range_quantile": 0.98,
        "excluded_pairs": 43,
        "figures": figures,
    }


def _table1_map_metrics() -> dict[str, Any]:
    return {
        "table1_maps": _table1_map_tables(),
        "table1_map_record": _table1_map_record(),
        "contrasts_by_key": {},
        "trait_member_ids": {FACULTATIVE: ["METPO:1000605", "METPO:1000612"]},
    }


def _table1_map(name: str) -> str:
    return f"data/derived/table1_map_slides/table1_map_{name}.png"


def test_table1_map_slides_cut_the_matrix_as_the_maps_do() -> None:
    """A site panel keeps the conditions drawn in its sites, a condition panel the sites its
    conditions are drawn in, and the combined map everything (#2596)."""
    tables = _table1_map_tables()
    assert deck.table1_map_cut(_table1_map("focus_feces"), tables) == (
        ["Parkinson's disease"],
        ["Feces"],
        [("Parkinson's disease", "Feces")],
    )
    cervical = "Cervical glandular intraepithelial neoplasia"
    assert deck.table1_map_cut(_table1_map("focus_cervical"), tables) == (
        [cervical, "Human papilloma virus infection"],
        ["Uterine cervix", "Other"],
        [
            (cervical, "Uterine cervix"),
            (cervical, "Other"),
            ("Human papilloma virus infection", "Uterine cervix"),
        ],
    )
    conditions, sites, cells = deck.table1_map_cut(
        _table1_map("condition_body_site_heatmap"), tables
    )
    assert (len(conditions), sites, len(cells)) == (3, list(TABLE1_MAP_SITES), 4)
    # None of the oral cluster's conditions is drawn: the slide stops rather than says nothing
    with pytest.raises(ValueError, match="draw no cell"):
        deck.table1_map_cut(_table1_map("focus_oral"), tables)


def test_table1_map_slides_are_worded_from_their_tables() -> None:
    """The slides that showed PR #173's maps now count main's cells, under a neutral title
    that picks out no trait (#2596, #2635), with each trait's own denominator (#2632) and
    the trait names the map draws (#2618)."""
    metrics = _table1_map_metrics()
    title, takeaway, caveat = deck.table1_map_text(_table1_map("focus_cervical"), metrics)
    assert title == (
        "Cervical neoplasia and papilloma virus infection: Table 1 trait shares in increased "
        "and decreased signatures, 3 drawn condition\N{EN DASH}site cells"
    )
    assert takeaway == (
        "2 conditions \N{MULTIPLICATION SIGN} 2 body-site blocks (Uterine cervix and Other); 3 "
        "drawn condition\N{EN DASH}site cells, each from 3\N{EN DASH}5 studies. Of the cells "
        "holding both shares of a trait, those with the larger mean share in increased vs "
        "decreased signatures: facultative (aerobe or anaerobe) 1 vs 2 of 3; cellulose "
        "catabolic process 1 vs 2 of 3; coccus shaped 1 vs 2 of 3; sphere shaped 1 vs 2 of 3; "
        "arsenate reduction 1 vs 2 of 3; moderately halophilic 1 vs 2 of 3."
    )
    assert caveat.startswith("Descriptive map, not a test:")
    # What the publication map states in its header (#2637)
    for statement in (
        "study-level mean share of trait assertions",
        "not abundance or a patient trait",
        "cut at its 98% quantile (2 shares above it)",
        "Excluded: 43 experiment pairs without retained annotations on a side",
        # What the map draws, of everything its data hold (#2640, #2661)
        "Drawn: 2 of 429 conditions and 1 of 147 body sites in the data.",
        "369 rarer conditions (40% of profiles) are on no map",
        "Other pools 139 rarer sites (21%)",
    ):
        assert statement in caveat
    assert "Gaps" not in caveat
    unread = deck.table1_map_text(
        _table1_map("focus_cervical"), {**metrics, "table1_map_record": None}
    )
    assert unread[2] == "Not drawn: run `just table1-map-slides` (#2637)."
    title = deck.table1_map_text(_table1_map("condition_body_site_heatmap"), metrics)[0]
    assert title == (
        "Condition \N{MULTIPLICATION SIGN} body site: Table 1 trait shares in increased and "
        "decreased signatures, 4 drawn condition\N{EN DASH}site cells"
    )
    feces = deck.table1_map_text(_table1_map("focus_feces"), metrics)
    assert "1 drawn condition\N{EN DASH}site cell, each from 10 studies." in feces[1]
    assert "Other pools" not in feces[2]
    assert "are on no map; 139 rarer sites (21%) are not drawn." in feces[2]
    # The maps that keep one row per condition separate the row clusters (#2641)
    assert "Gaps split row clusters." in feces[2]


def test_table1_map_slides_name_traits_as_the_map_draws_them() -> None:
    """Slide and figure resolve names through the same function (#2618)."""
    metrics = _table1_map_metrics()
    takeaway = deck.table1_map_text(_table1_map("focus_cervical"), metrics)[1]
    for trait in deck.TRAIT_ORDER:
        assert deck.heatmap_axis_label(trait, metrics["trait_member_ids"]) in takeaway
    assert "facultatively aerobic" not in takeaway


def test_table1_map_slides_name_what_their_panel_leaves_out() -> None:
    """A condition panel says which of its conditions the map does not draw (#2596)."""
    metrics = _table1_map_metrics()
    tables = metrics["table1_maps"]
    for table in tables.values():
        for row in table:
            if row["condition"] == "Human papilloma virus infection":
                row["condition"] = "Rheumatoid arthritis"
    takeaway = deck.table1_map_text(_table1_map("focus_oral"), metrics)[1]
    assert takeaway.endswith("Not drawn: Gingivitis, Periodontitis and Smoking behavior.")
    # The reason the publication map's header gives (#2637)
    note = "Sampled in this export but outside the top-60 condition cut, so not drawn: Gingivitis."
    metrics["table1_map_record"]["figures"]["focus_oral"] = {
        **metrics["table1_map_record"]["figures"]["focus_oral"],
        "missing_note": note,
    }
    assert deck.table1_map_text(_table1_map("focus_oral"), metrics)[1].endswith(f". {note}")


# The PR #173 slides' September text, as the v6 deck at 701cc447 showed it
PR173_SEPTEMBER_TEXT = {
    "methods/figures/table1_traits_focus_cervical.png": (
        "Coccus enrichment recurs in decreased cervical-neoplasia signatures",
        "Coccus-shaped annotations meet the study-support rule in decreased cervical glandular "
        "intraepithelial neoplasia signatures from cervix and vagina.",
        "Outlines aggregate profile enrichment (BH q ≤ 0.001; fold ≥ 1.5) across studies. They "
        "do not establish a condition \N{MULTIPLICATION SIGN} site effect.",
    ),
    "methods/figures/table1_traits_focus_feces.png": (
        "No fecal condition\N{EN DASH}trait cell passes the study-level sign screen",
        "Triangles summarize tests pooled across conditions in Feces. Solid outlines summarize "
        "profile-enrichment support.",
        "No condition \N{MULTIPLICATION SIGN} site cell passes "
        "Noel\N{RIGHT SINGLE QUOTATION MARK}s 18,152-test sign screen; this is a different test "
        "and family from Jed\N{RIGHT SINGLE QUOTATION MARK}s fecal Wilcoxon analysis.",
    ),
    "methods/figures/table1_traits_condition_body_site_heatmap.png": (
        "No association survives the 18,152-test condition\N{EN DASH}site screen",
        "Reported study-level composition screen: zero of 18,152 condition "
        "\N{MULTIPLICATION SIGN} site \N{MULTIPLICATION SIGN} trait tests "
        "pass BH q ≤ 0.05.",
        "For the six selected traits, 410 cells meet the three-study floor; 1,800 do not. "
        "Missing support is not a zero effect.",
    ),
    "methods/figures/table1_traits_focus_oral.png": (
        "Salivary trait shifts show no adjusted evidence of change",
        "Saliva site-level tests are nonsignificant for all six traits (reported q = 0.96). "
        "This panel also includes Feces and Other.",
        "The saved gingivitis-width caption is obsolete: its exclusion can result from "
        "insufficient per-site study support.",
    ),
}
# Numbers and marks only PR #173's maps and screen had
PR173_ONLY = (
    r"18,152",
    r"0\.96",
    r"\b410\b",
    r"1,800",
    r"(?i)outline",
    r"(?i)triangle",
    r"q ≤ 0\.001",
)


def test_pr173_map_slides_keep_no_september_number() -> None:
    """Slides 24, 29, 31 and 32 move to main's maps and read their tables; nothing PR #173's
    screen or ORA outlines gave them survives (#2596)."""
    metrics = _table1_map_metrics()
    metrics["table1_maps"]["matrix"].append(
        {
            "condition": "Rheumatoid arthritis",
            **{
                f"{site}|{trait}_{side}": "0.010000" if site == "Feces" else ""
                for site in TABLE1_MAP_SITES
                for trait in deck.TRAIT_ORDER
                for side in ("inc", "dec")
            },
        }
    )
    metrics["table1_maps"]["study_counts"].append(
        {
            "condition": "Rheumatoid arthritis",
            **{
                f"{site}|{trait}_{side}": "3"
                for site in TABLE1_MAP_SITES
                for trait in deck.TRAIT_ORDER
                for side in ("inc", "dec")
            },
        }
    )
    for september, (title, takeaway, caveat) in PR173_SEPTEMBER_TEXT.items():
        row = {
            "figure_file_path": september,
            "title": title,
            "takeaway": takeaway,
            "caveat": caveat,
        }
        deck.moved_figure(row)
        text = deck.update_previous_slide_text(row, metrics)
        assert row["figure_file_path"] == deck.MOVED_FIGURES[september]
        assert json.loads(row["quoted_tables"]) == deck.table1_map_quoted_tables()
        for pattern in PR173_ONLY:
            assert not re.search(pattern, " ".join(text)), (september, pattern, text)
    slide = deck.table1_map_slide_text(_table1_map("focus_feces_other"), metrics)
    for pattern in PR173_ONLY:
        assert not re.search(pattern, " ".join(slide.values())), pattern


def test_uncited_figures_leave_the_deck() -> None:
    """The twelve PR #148 / #315 figures the paper does not cite leave the deck; the ones it
    cites stay for #2599 (#2596)."""
    assert len(deck.UNCITED_FIGURES) == 12
    for cited in (
        "data/derived/enrichment_infographic.png",
        "data/derived/profile_enrichment_y_histogram.png",
        "data/derived/trait_enrichment_x_histogram.png",
    ):
        assert cited not in deck.UNCITED_FIGURES


def test_uncited_figures_stay_out_of_the_appendix(tmp_path: Path) -> None:
    """A dropped figure on disk is not picked up again as an appendix slide (#2596)."""
    for rel in deck.UNCITED_FIGURES:
        figure = tmp_path / rel
        figure.parent.mkdir(parents=True, exist_ok=True)
        figure.write_bytes(rel.encode())
    assert deck.get_remaining_appendix_slides(set(), tmp_path, {}) == []


def test_table1_map_tallies_give_each_traits_denominator() -> None:
    """A side without trait signal is blank, so that cell is not compared, and equal shares
    are said to be equal rather than left to the reader (#2617, #2632)."""
    metrics = _table1_map_metrics()
    for row in metrics["table1_maps"]["matrix"]:
        if row["condition"] == "Cervical glandular intraepithelial neoplasia":
            row["Other|facultatively_aerobic_inc"] = ""
            row["Other|coccus_shaped_dec"] = row["Other|coccus_shaped_inc"]
    takeaway = deck.table1_map_text(_table1_map("focus_cervical"), metrics)[1]
    assert "facultative (aerobe or anaerobe) 0 vs 2 of 2;" in takeaway
    assert "coccus shaped 0 vs 2 of 3 (1 equal);" in takeaway


def test_table1_map_records_read_every_table_their_slides_quote() -> None:
    """The map records listed only the matrix (#2615)."""
    recipes = _recipes()
    row = {
        "code_path": "src/mtp/table1_map_slides.py",
        "figure_file_path": _table1_map("focus_oral"),
        "evidence_path": deck.TABLE1_MAP_TABLES["matrix"],
        "methods_path": deck.TABLE1_MAPS_METHODS,
    }
    rec: dict[str, Any] = {"input_data_files": ["methods/table1_trait_condition_body_site_maps.md"]}
    deck.drawn_provenance(rec, row, recipes, deck.recipes_by_code(recipes))
    assert rec["input_data_files"] == deck.table1_map_quoted_tables()
    assert rec["command_series"][-2:] == ["just table1-trait-maps", "just table1-map-slides"]
    assert rec["just_recipe"] == "just table1-map-slides"
    assert rec["methods_doc_path"] == deck.TABLE1_MAPS_METHODS


def test_table1_map_images_must_be_drawn_from_the_input_roots_tables(tmp_path: Path) -> None:
    """Missing images, other tables and replaced files are all reported (#2637)."""
    with pytest.raises(FileNotFoundError, match="just table1-map-slides"):
        deck.table1_map_record(tmp_path)
    figure = _table1_map("focus_oral")
    record: dict[str, Any] = {"inputs": {}, "outputs": {}}
    for name, rel in deck.TABLE1_MAP_INPUTS.items():
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text(name)
        record["inputs"][name] = {"sha256": deck.sha256_file(tmp_path / rel)}
    (tmp_path / deck.TABLE1_MAP_SLIDES).mkdir(parents=True)
    for shown in (figure, figure.replace(".png", ".svg")):
        (tmp_path / shown).write_text(shown)
        record["outputs"][Path(shown).name] = deck.sha256_file(tmp_path / shown)
    assert deck.table1_map_problems(tmp_path, record, [figure]) == []
    matrix = deck.TABLE1_MAP_TABLES["matrix"]
    (tmp_path / matrix).write_text("another run's table")
    (tmp_path / figure.replace(".png", ".svg")).unlink()
    assert deck.table1_map_problems(tmp_path, record, [figure]) == [
        f"{matrix}: not the file the maps were drawn from",
        f"{figure.replace('.png', '.svg')}: not the file that was drawn",
    ]


def test_table1_maps_drawn_by_older_code_must_be_redrawn(tmp_path: Path) -> None:
    """The maps' tables and slide images are checked like the plates, over what their module
    imports on loading (#2619, #2637)."""
    files = {
        "src/mtp/__init__.py": "",
        "src/mtp/maps.py": "from mtp.a import x\n\n\ndef main():\n    from mtp.record import y\n",
        "src/mtp/a.py": "x = 1\n",
        "src/mtp/record.py": "y = 1\n",
        "pyproject.toml": "[project]\n",
        "uv.lock": "version = 1\n",
    }
    for rel, text in files.items():
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text(text)
    trees = {DRAWN: {rel: deck.git_blob_id(tmp_path / rel) for rel in files}}

    def problem(drawn: str | None = DRAWN) -> str | None:
        found = deck.table1_code_problem(drawn, "mtp.maps", "just maps", trees, tmp_path)
        return None if found is None else str(found)

    assert problem() is None
    (tmp_path / "src/mtp/record.py").write_text("y = 2\n")
    assert problem() is None
    (tmp_path / "src/mtp/a.py").write_text("x = 2\n")
    assert problem() == (
        f"drawn at {DRAWN[:12]}, before the last change to src/mtp/a.py; run `just maps`"
    )
    assert "clean commit" in str(problem(None))
    assert "no listing" in str(problem("e" * 40))
    closure = deck._module_closure(deck.REPO_ROOT, ["mtp.table1_map_slides"], lazy=False)
    assert {f"src/mtp/{m}.py" for m in ("table1_trait_maps", "guild_maps", "trait_guilds")} <= (
        closure
    )


def test_longer_slide_text_must_not_shrink_a_maps_labels(monkeypatch: pytest.MonkeyPatch) -> None:
    """One more line of text leaves the image less room, and its labels fall under the caveat's
    size (#2643). Widths are counted in characters, so any font agrees."""
    monkeypatch.setattr(deck, "table1_map_text_width", lambda text, size, _weight: len(text) * size)
    line = "x" * 80  # 1360 of the note's 1486 px
    title = " ".join(["y" * 40] * 2)  # two lines of 1520 px
    drawn = {"layout": {"label_px": 17.5, "height_px": 570.0}}

    def entry(lines: int) -> dict[str, str]:
        return {
            "title": title,
            "takeaway": " ".join([line] * 3),
            "caveat": " ".join([line] * lines),
        }

    assert deck.figure_box_height(**entry(3)) == pytest.approx(573, abs=1)
    assert deck.table1_label_problem(entry(3), drawn) is None
    assert "labels are 16.9 px on the slide, under the caveat's 17 px" in str(
        deck.table1_label_problem(entry(4), drawn)
    )
    # A one-line title leaves room for the seventh line
    assert deck.table1_label_problem({**entry(4), "title": "y"}, drawn) is None
    # The sizes the box is worked out from are the slide's own
    source = (REPO / "scripts/build_slide_deck.py").read_text(encoding="utf-8")
    for css in (
        "@page{size:1600px 1000px",
        "padding:28px ",
        "86px;gap:10px;",
        ".tag{font-size:13px;",
        "margin-bottom:7px}",
        "h1{font-size:32px;line-height:1.13;",
        ".note{font-size:17px;line-height:1.35;border-left:4px solid #16798e;padding:9px ",
        ".note p+p{margin-top:3px;",
    ):
        assert css in source, css


def test_stale_table1_maps_are_reported_for_every_slide_that_shows_them(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Tables drawn by older code are reported for the five maps and the direction-shift
    figure, and only for those the deck shows (#2619, #2644)."""
    monkeypatch.setattr(deck, "table1_map_problems", lambda *_args: [])
    monkeypatch.setattr(deck, "table1_label_problem", lambda *_args: None)
    monkeypatch.setattr(deck, "table1_map_record", lambda _repo: _table1_map_record())
    monkeypatch.setattr(deck, "table1_map_revision", lambda _repo: "c" * 40)
    monkeypatch.setattr(deck, "table1_tables_revision", lambda _repo: "d" * 40)
    stale = {"mtp.table1_trait_maps": "tables predate their code"}
    monkeypatch.setattr(deck, "table1_code_problem", lambda _drawn, module, *_a: stale.get(module))
    figures = [*deck.TABLE1_MAP_FIGURES, deck.TABLE1_SHIFT_FIGURE]
    entries = [{"figure_file_path": figure} for figure in (*figures, "other.png")]
    reason = ("Table 1 trait maps", "tables predate their code")
    assert deck.table1_map_unverified(tmp_path, entries, {}) == {
        figure: [reason] for figure in figures
    }
    assert deck.table1_map_unverified(tmp_path, entries[-1:], {}) == {}
    # Older slide images, replaced files and small labels are reported for the maps only
    stale.clear()
    stale["mtp.table1_map_slides"] = "images predate their code"
    monkeypatch.setattr(deck, "table1_map_problems", lambda *_args: ["changed"])
    monkeypatch.setattr(deck, "table1_label_problem", lambda *_args: "small")
    found = deck.table1_map_unverified(tmp_path, entries, {})
    assert found.keys() == deck.TABLE1_MAP_FIGURES.keys()
    assert [text for _what, text in found[figures[0]]] == [
        "changed",
        "images predate their code",
        "small",
    ]
    stale.clear()
    monkeypatch.setattr(deck, "table1_map_problems", lambda *_args: [])
    monkeypatch.setattr(deck, "table1_label_problem", lambda *_args: None)
    assert deck.table1_map_unverified(tmp_path, entries, {}) == {}


def test_table1_map_images_stay_out_of_the_appendix(tmp_path: Path) -> None:
    """Neither the slide images nor the publication maps become extra slides (#2637)."""
    for name in deck.TABLE1_MAP_FIGURES.values():
        for rel in (_table1_map(name), f"{deck.TABLE1_MAPS}table1_traits_{name}.png"):
            (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / rel).write_bytes(rel.encode())
    assert deck.get_remaining_appendix_slides(set(), tmp_path, {}) == []


def _ora_summary_record(lists: int, traits: int, commit: str = "c" * 40) -> dict[str, Any]:
    """A provenance record of `just ora-summary-figures` with the counts the slides quote
    (#2599)."""
    return {
        "code_commit": commit,
        "inputs": {},
        "ora_thresholds": {"q": "0.001", "fold": "1.5"},
        "selection": {"min_condition_lists": 12, "min_body_site_lists": 20},
        "counts": {
            "tests": lists * traits,
            "traits_tested": traits,
            "lists": lists,
            "significant_calls": 62205,
            "calls_inc": 35000,
            "calls_dec": 27205,
            "active_lists": 1900,
            "active_lists_inc": 1000,
            "active_lists_dec": 900,
            "active_traits": traits - 10,
            "max_lists_per_trait": 800,
            "max_traits_per_list": 260,
            "figures": {
                "enrichment_infographic": {
                    "top_traits_drawn": 10,
                    "conditions_qualifying": 99,
                    "conditions_drawn": 10,
                    "conditions_single_study_drawn": 2,
                    "body_sites_qualifying": 20,
                    "body_sites_drawn": 10,
                },
                "trait_enrichment_x_histogram": {"bins": 30, "bin_width": 27},
                "profile_enrichment_y_histogram": {"bins": 30, "bin_width": 9},
            },
        },
        "top_traits": [],
        "outputs": {},
    }


def _drawn_ora_summary(root: Path) -> dict[str, Any]:
    """The ORA summary figures and their inputs in an input root, with a record that matches
    them (#2599)."""
    record = _ora_summary_record(4670, 344)
    for name, rel in deck.GUILD_SANKEY_INPUT_FILES.items():
        table = root / rel
        table.parent.mkdir(parents=True, exist_ok=True)
        table.write_text(f"{name}\n", encoding="utf-8")
        record["inputs"][name] = {"path": rel, "sha256": deck.sha256_file(table)}
    for rel in deck.ORA_SUMMARY.values():
        for shown in (rel, rel.removesuffix(".png") + ".svg"):
            path = root / shown
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(shown.encode())
            record["outputs"][shown.removeprefix(deck.ORA_SUMMARY_DIR)] = deck.sha256_file(path)
    (root / deck.ORA_SUMMARY_PROVENANCE).write_text(json.dumps(record), encoding="utf-8")
    return record


def test_ora_summary_slides_are_checked_against_their_provenance(tmp_path: Path) -> None:
    """The redrawn Figures 2B, 4A and 4B must be the files committed code drew from the input
    root's tables, counting the rerun's tests and calls (#2599)."""
    with pytest.raises(FileNotFoundError, match="just ora-summary-figures"):
        deck.ora_summary_record(tmp_path)
    record = _drawn_ora_summary(tmp_path)
    assert deck.ora_summary_record(tmp_path) == record
    assert "c" * 40 in deck.cited_refs(tmp_path)
    shown = list(deck.ORA_SUMMARY.values())
    metrics = {
        "ora_enrichment": deck.OraCalls(
            calls=62205, tests=4670 * 344, p_threshold=0.001, fold=1.5, input_profiles=4670
        ),
        "trait_count": 344,
    }
    assert deck.ora_summary_problems(tmp_path, record, shown, metrics) == []
    rerun = {
        **metrics,
        "ora_enrichment": deck.OraCalls(
            calls=1, tests=4670 * 344, p_threshold=0.001, fold=1.5, input_profiles=4670
        ),
    }
    assert deck.ora_summary_problems(tmp_path, record, shown, rerun) == [
        "its significant_calls count (62205) is not the rerun's (1)"
    ]
    # A missing reference is a problem, not the record compared with itself (#2630)
    unknown = {
        **metrics,
        "ora_enrichment": deck.OraCalls(
            calls=62205, tests=4670 * 344, p_threshold=0.001, fold=1.5, input_profiles=None
        ),
    }
    assert deck.ora_summary_problems(tmp_path, record, shown, unknown) == [
        "the rerun records no lists to compare with"
    ]
    assert deck.ora_summary_problems(tmp_path, record, shown, {"trait_count": 344}) == [
        "no ORA results header to compare its counts with"
    ]
    # The thresholds the slides print are the rerun's (#2630)
    looser = {
        **metrics,
        "ora_enrichment": deck.OraCalls(
            calls=62205, tests=4670 * 344, p_threshold=0.05, fold=1.5, input_profiles=4670
        ),
    }
    assert deck.ora_summary_problems(tmp_path, record, shown, looser) == [
        "its q threshold (0.001) is not the rerun's (0.05)"
    ]
    dirty = {**record, "code_commit": "c" * 40 + "+dirty"}
    assert "uncommitted" in deck.ora_summary_problems(tmp_path, dirty, shown, metrics)[0]
    (tmp_path / deck.GUILD_SANKEY_INPUT).write_text("changed\n", encoding="utf-8")
    (tmp_path / (deck.ORA_SUMMARY_INFOGRAPHIC.removesuffix(".png") + ".svg")).write_text("x")
    assert deck.ora_summary_problems(tmp_path, record, shown, metrics) == [
        f"{deck.GUILD_SANKEY_INPUT}: not the table the ORA summary figures were drawn from",
        f"{deck.ORA_SUMMARY_DIR}enrichment_infographic.svg: not the file that was drawn",
    ]
    (tmp_path / deck.ORA_SUMMARY_PROVENANCE).write_text(json.dumps({"code_commit": "c"}))
    with pytest.raises(ValueError, match="lacks"):
        deck.ora_summary_record(tmp_path)


def test_appendix_shows_the_redrawn_histograms_not_pr315s(tmp_path: Path) -> None:
    """Slides 76 and 80 show the histograms `just ora-summary-figures` draws, credited and
    linked at their drawing commit, and PR #315's September copies are no slide (#2599)."""
    record = _drawn_ora_summary(tmp_path)
    for september in deck.SEPTEMBER_ORA_SUMMARY:
        (tmp_path / september).write_bytes(b"september " + september.encode())
    slides = deck.get_remaining_appendix_slides(
        {deck.ORA_SUMMARY_INFOGRAPHIC}, tmp_path, {"ora_summary_record": record}
    )
    by_figure = {s["figure_file_path"]: s for s in slides}
    assert set(by_figure) == {
        deck.ORA_SUMMARY["trait_enrichment_x_histogram"],
        deck.ORA_SUMMARY["profile_enrichment_y_histogram"],
    }
    frequency = by_figure[deck.ORA_SUMMARY["trait_enrichment_x_histogram"]]
    assert frequency["code_path"] == "src/mtp/ora_summary_figures.py"
    assert frequency["code_ref"] == "c" * 40
    assert frequency["quoted_tables"] == [deck.ORA_SUMMARY_PROVENANCE]
    assert frequency["title"] == "334 of 344 traits are ORA-enriched in at least one profile"
    assert frequency["caveat"].endswith("Design: Ilyas, PR #315.")
    depth = by_figure[deck.ORA_SUMMARY["profile_enrichment_y_histogram"]]
    assert depth["title"] == "1,900 of 4,670 profiles carry at least one ORA-enriched trait"
    assert "(4,670 human profiles \N{MULTIPLICATION SIGN} 344 traits;" in depth["takeaway"]
    with pytest.raises(ValueError, match="not a figure"):
        deck.get_remaining_appendix_slides(set(), tmp_path, {})
