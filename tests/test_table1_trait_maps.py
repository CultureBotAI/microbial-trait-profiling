"""Table 1 trait selection, the paired directional shift, and its FDR control."""

from __future__ import annotations

import csv
from dataclasses import replace
from math import isnan
from pathlib import Path
from typing import TYPE_CHECKING

import pytest
from scipy.stats import binomtest, false_discovery_control

from bsdbng import table1_trait_maps
from bsdbng.guild_maps import (
    OTHER_LABEL,
    SIGN_TOLERANCE,
    GuildMatrix,
    build_figure_matrix,
    build_matrix,
    subset_matrix,
    write_body_site_panels,
    write_figure,
    write_matrix_outputs,
)
from bsdbng.table1_trait_maps import (
    ANALYSIS_LABEL,
    ANALYSIS_NOTE,
    TRAIT_ORDER,
    MissingConditions,
    build_shift_figure,
    compute_direction_shifts,
    missing_condition_note,
    missing_conditions,
    trait_colorscale,
    write_shift_table,
)
from bsdbng.trait_guilds import (
    TABLE1_TRAIT_COLORS,
    TABLE1_TRAIT_LABELS,
    TABLE1_TRAITS,
    CorpusStats,
    Profile,
    column_term_id,
    drop_zero_total_pairs,
    format_pair_exclusion,
    load_profiles,
)
from mtp.paths import REPO_ROOT

if TYPE_CHECKING:
    from collections.abc import Callable

    from plotly.graph_objects import Figure

# Two of the six traits reach the profile matrix behind a METPO qualifier, so the
# fixture uses the qualified spelling to prove the suffix lookup is what resolves
# them. The other four are bare CURIEs, as in the real header.
QUALIFIED_CELLULOSE = "METPO:2000103|GO:0030245"
QUALIFIED_ARSENATE = "METPO:2000103|pathways:arsenate_reduction"
TRAIT_COLUMNS = [
    "METPO:1000608",
    QUALIFIED_CELLULOSE,
    "METPO:1000668",
    "METPO:1000683",
    QUALIFIED_ARSENATE,
    "METPO:1000623",
]
OTHER_COLUMN = "METPO:1000615"
MEDIA_COLUMN = "METPO:2000517|mediadive.medium:J14"
#: How the maps' subtitles state their population, as the oxygen guild figure's does.
ZERO_TOTAL_NOTE = "experiment pairs with a zero retained-annotation total on a side are excluded"
# One annotated side of a pair, both totalling 25, and a side carrying no retained
# annotation: only the MediaDive column, which no total counts.
ANNOTATED_INC = [8, 1, 6, 2, 0, 3, 5, 100]
ANNOTATED_DEC = [2, 7, 2, 2, 0, 3, 9, 100]
EMPTY_SIDE = [0, 0, 0, 0, 0, 0, 0, 100]


def _write_profiles(path: Path, rows: list[tuple[str, str, str, list[int]]]) -> None:
    header = ["study_id", "experiment_id", "inc_dec", *TRAIT_COLUMNS, OTHER_COLUMN, MEDIA_COLUMN]
    lines = ["\t".join(header)]
    for study_id, experiment_id, inc_dec, values in rows:
        lines.append("\t".join([study_id, experiment_id, inc_dec, *[str(v) for v in values]]))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_experiments(path: Path, rows: list[tuple[str, str, str, str, str]]) -> None:
    header = ["study_id", "experiment_id", "condition", "body_site", "host_species"]
    lines = ["\t".join(header)]
    for row in rows:
        lines.append("\t".join(row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.fixture
def corpus(tmp_path: Path) -> tuple[Path, Path]:
    """Three paired human studies with a deliberate per-trait direction pattern.

    Cells are counts and the figure works in fractions, so the balancing
    non-guild column is set to give each study the same total on both sides.
    Otherwise a trait with identical counts either side would still register a
    shift, purely because the two denominators differ. That gives, per trait:
    facultatively aerobic up in all three studies, cellulose catabolic process
    down in all three, coccus shaped two up and one down, sphere shaped tied in
    every study, arsenate reduction one up and two ties, moderately halophilic
    one up, one down, and one tie.
    """
    profiles = tmp_path / "profiles.tsv"
    experiments = tmp_path / "experiments.tsv"
    _write_profiles(
        profiles,
        [
            # fac_aer, cellulose, coccus, sphere, arsenate, halophilic, other, media
            ("bsdb:1", "bsdb:1-1", "inc", [8, 1, 6, 2, 0, 3, 5, 100]),
            ("bsdb:1", "bsdb:1-1", "dec", [2, 7, 2, 2, 0, 3, 9, 100]),
            ("bsdb:2", "bsdb:2-1", "inc", [9, 0, 7, 1, 4, 2, 4, 100]),
            ("bsdb:2", "bsdb:2-1", "dec", [3, 6, 3, 1, 1, 5, 8, 100]),
            ("bsdb:3", "bsdb:3-1", "inc", [7, 2, 1, 3, 2, 4, 6, 100]),
            ("bsdb:3", "bsdb:3-1", "dec", [1, 9, 5, 3, 2, 1, 4, 100]),
            # Unpaired and non-human rows, dropped by the shared corpus filters.
            ("bsdb:4", "bsdb:4-1", "inc", [5, 5, 5, 5, 5, 5, 5, 100]),
            ("bsdb:5", "bsdb:5-1", "inc", [9, 0, 9, 0, 9, 0, 1, 100]),
            ("bsdb:5", "bsdb:5-1", "dec", [0, 9, 0, 9, 0, 9, 1, 100]),
        ],
    )
    _write_experiments(
        experiments,
        [
            ("bsdb:1", "bsdb:1-1", "Colorectal cancer", "Feces", "Homo sapiens"),
            ("bsdb:2", "bsdb:2-1", "Colorectal cancer", "Feces", "Homo sapiens"),
            ("bsdb:3", "bsdb:3-1", "Asthma", "Feces", "Homo sapiens"),
            ("bsdb:4", "bsdb:4-1", "Asthma", "Feces", "Homo sapiens"),
            ("bsdb:5", "bsdb:5-1", "Colitis", "Caecum", "Mus musculus"),
        ],
    )
    return profiles, experiments


def test_table1_definitions_cover_the_six_manuscript_traits() -> None:
    assert TRAIT_ORDER == (
        "facultatively_aerobic",
        "cellulose_catabolic_process",
        "coccus_shaped",
        "sphere_shaped",
        "arsenate_reduction",
        "moderately_halophilic",
    )
    assert set(TABLE1_TRAIT_LABELS) == set(TRAIT_ORDER)
    assert set(TABLE1_TRAIT_COLORS) == set(TRAIT_ORDER)
    # Every trait is a single term: these are traits, not pooled guilds.
    assert all(len(ids) == 1 for ids in TABLE1_TRAITS.values())
    assert trait_colorscale("coccus_shaped") == [[0.0, "#ffffff"], [1.0, "#009e73"]]


def test_qualified_columns_resolve_by_term_suffix(corpus: tuple[Path, Path]) -> None:
    """GO:0030245 reaches the matrix as METPO:2000103|GO:0030245 and must still match."""
    assert column_term_id(QUALIFIED_CELLULOSE) == "GO:0030245"
    assert column_term_id("METPO:1000608") == "METPO:1000608"

    profiles, stats = load_profiles(*corpus, TABLE1_TRAITS)
    inc = next(p for p in profiles if p.study_id == "bsdb:2" and p.inc_dec == "inc")

    assert inc.guild_counts["cellulose_catabolic_process"] == 0
    assert inc.guild_counts["arsenate_reduction"] == 4
    assert inc.guild_counts["facultatively_aerobic"] == 9
    # The MediaDive column is excluded from the denominator, the other trait is not.
    assert inc.total == 9 + 0 + 7 + 1 + 4 + 2 + 4
    assert inc.fraction("arsenate_reduction") == pytest.approx(4 / 27)
    assert stats.mediadive_columns_excluded == 1
    assert stats.dropped_non_human == 2
    assert stats.dropped_unpaired == 1


@pytest.mark.parametrize(
    ("include_non_human", "has_mouse_profiles", "expected_profiles"),
    [
        pytest.param(False, False, 2, id="default-human"),
        pytest.param(False, True, 2, id="default-mixed"),
        pytest.param(True, True, 4, id="include-mixed"),
        pytest.param(True, False, 0, id="refuse-human-with-mouse-metadata"),
    ],
)
def test_table1_cli_requires_nonhuman_rows_when_explicitly_requested(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    include_non_human: bool,
    has_mouse_profiles: bool,
    expected_profiles: int,
) -> None:
    """The real parser/loader guard must precede reporting, identity and rendering."""
    profiles = tmp_path / "profiles.tsv"
    experiments = tmp_path / "experiments.tsv"
    output = tmp_path / "output"
    studies = ("human", "mouse") if has_mouse_profiles else ("human",)
    _write_profiles(
        profiles,
        [
            (study, f"{study}-1", direction, values)
            for study in studies
            for direction, values in (("inc", ANNOTATED_INC), ("dec", ANNOTATED_DEC))
        ],
    )
    _write_experiments(
        experiments,
        [
            ("human", "human-1", "Colitis", "Feces", "Homo sapiens"),
            ("mouse", "mouse-1", "Colitis", "Feces", "Mus musculus"),
        ],
    )
    before = (profiles.read_bytes(), experiments.read_bytes())
    observed: list[CorpusStats] = []

    class LoadedBoundary(Exception):
        pass

    def stop_after_loading(stats: CorpusStats, _vintage: str | None) -> None:
        assert expected_profiles > 0, "Explicit non-human request crossed the loader guard"
        assert stats.kept_profiles == expected_profiles
        observed.append(stats)
        raise LoadedBoundary

    monkeypatch.setattr(table1_trait_maps, "write_stats_report", stop_after_loading)
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(profiles),
            "--experiments-input",
            str(experiments),
            "--full-dump-input",
            str(tmp_path / "absent-dump.csv"),
            "--output-dir",
            str(output),
            *(["--include-non-human"] if include_non_human else []),
        ],
    )
    if expected_profiles == 0:
        with pytest.raises(ValueError, match=r"no .*non-human.*all-host"):
            table1_trait_maps.main()
        assert observed == []
    else:
        with pytest.raises(LoadedBoundary):
            table1_trait_maps.main()
        assert len(observed) == 1
    assert not output.exists()
    assert (profiles.read_bytes(), experiments.read_bytes()) == before


def test_table1_cli_help_states_the_all_host_input_requirement() -> None:
    help_text = " ".join(table1_trait_maps.build_parser().format_help().split()).lower()
    assert "--include-non-human" in help_text
    assert "all-host profile table" in help_text


def test_ambiguous_term_lookup_raises(tmp_path: Path) -> None:
    """A term matching two columns would be summed twice; that must fail loudly."""
    profiles = tmp_path / "profiles.tsv"
    experiments = tmp_path / "experiments.tsv"
    header = ["study_id", "experiment_id", "inc_dec", "METPO:1000608", "METPO:9999|METPO:1000608"]
    profiles.write_text(
        "\t".join(header) + "\nbsdb:1\tbsdb:1-1\tinc\t3\t3\n",
        encoding="utf-8",
    )
    _write_experiments(experiments, [("bsdb:1", "bsdb:1-1", "Asthma", "Feces", "Homo sapiens")])

    with pytest.raises(ValueError, match="more than one profile column"):
        load_profiles(profiles, experiments, {"facultatively_aerobic": ("METPO:1000608",)})


def test_matrix_unrolls_six_traits_per_body_site(corpus: tuple[Path, Path]) -> None:
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    matrix = build_matrix(
        profiles,
        max_conditions=10,
        max_body_sites=10,
        min_studies=1,
        guild_order=TRAIT_ORDER,
    )

    # Two body sites survive (Feces and the Other bucket), each contributing six
    # traits times two directions.
    assert len(matrix.columns) == len(matrix.body_sites) * len(TRAIT_ORDER) * 2
    assert "Feces|facultatively_aerobic_inc" in matrix.columns
    assert "Feces|cellulose_catabolic_process_dec" in matrix.columns


def test_direction_shift_counts_studies_and_matches_scipy(corpus: tuple[Path, Path]) -> None:
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    result = compute_direction_shifts(profiles, TRAIT_ORDER)
    by_trait = {shift.trait: shift for shift in result.shifts}

    assert result.studies == 3

    aerobic = by_trait["facultatively_aerobic"]
    assert (aerobic.studies_up, aerobic.studies_down, aerobic.studies_tied) == (3, 0, 0)
    assert aerobic.share_up == pytest.approx(1.0)

    cellulose = by_trait["cellulose_catabolic_process"]
    assert (cellulose.studies_up, cellulose.studies_down) == (0, 3)
    assert cellulose.share_up == pytest.approx(0.0)

    coccus = by_trait["coccus_shaped"]
    assert (coccus.studies_up, coccus.studies_down) == (2, 1)

    # Sphere shaped holds the same fraction on both sides of every experiment, so
    # every study ties and none is scored; the trait must not silently vanish.
    sphere = by_trait["sphere_shaped"]
    assert (sphere.studies_up, sphere.studies_down, sphere.studies_tied) == (0, 0, 3)
    assert sphere.studies_scored == 0
    assert sphere.status == "all_tied"
    # Undefined, not a share of zero (which would read as every study down).
    assert sphere.share_up is None
    assert sphere.p_value is None
    assert sphere.q_value is None

    # Ties are excluded from the test rather than split between the two sides.
    arsenate = by_trait["arsenate_reduction"]
    assert (arsenate.studies_up, arsenate.studies_down, arsenate.studies_tied) == (1, 0, 2)
    assert arsenate.studies_scored == 1
    halophilic = by_trait["moderately_halophilic"]
    assert (halophilic.studies_up, halophilic.studies_down, halophilic.studies_tied) == (1, 1, 1)

    # Golden values: the p-values must equal scipy's exact binomial test, and the
    # q-values scipy's Benjamini-Hochberg over the same six p-values in order.
    expected_p = [
        float(binomtest(by_trait[t].studies_up, by_trait[t].studies_scored, p=0.5).pvalue)
        if by_trait[t].studies_scored
        else 1.0
        for t in TRAIT_ORDER
    ]
    expected_q = [float(q) for q in false_discovery_control(expected_p, method="bh")]
    # The untested trait holds its place in the family at p = 1 but reports neither.
    tested = [i for i, t in enumerate(TRAIT_ORDER) if by_trait[t].studies_scored]
    assert [by_trait[TRAIT_ORDER[i]].p_value for i in tested] == pytest.approx(
        [expected_p[i] for i in tested]
    )
    assert [by_trait[TRAIT_ORDER[i]].q_value for i in tested] == pytest.approx(
        [expected_q[i] for i in tested]
    )
    assert aerobic.p_value == pytest.approx(0.25)


def test_the_shift_table_leaves_undefined_values_blank(
    tmp_path: Path, corpus: tuple[Path, Path]
) -> None:
    """#165: an all-tied trait is written as blank with its status, not as share 0."""
    from bsdbng.table1_trait_maps import write_shift_table

    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    shifts_path, _ = write_shift_table(
        compute_direction_shifts(profiles, TRAIT_ORDER), tmp_path, "v"
    )
    header, *rows = shifts_path.read_text(encoding="utf-8").splitlines()
    columns = header.split("\t")
    sphere = dict(
        zip(
            columns, next(r for r in rows if r.startswith("sphere_shaped")).split("\t"), strict=True
        )
    )
    assert sphere["share_up"] == ""
    assert sphere["bh_q"] == ""
    assert sphere["status"] == "all_tied"


def test_every_shift_row_names_its_correction_family(
    corpus: tuple[Path, Path], tmp_path: Path
) -> None:
    """Each exported q says which family it was corrected in and its size (#289)."""
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    result = compute_direction_shifts(profiles, TRAIT_ORDER)
    shifts_path = write_shift_table(result, tmp_path, "v")[0]
    with shifts_path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == len(TRAIT_ORDER)
    assert {(r["family_id"], r["family_size"], r["correction_method"]) for r in rows} == {
        ("table1_six_fractions", str(len(TRAIT_ORDER)), "Benjamini-Hochberg")
    }


def test_contrast_correlation_is_computed_across_studies(corpus: tuple[Path, Path]) -> None:
    """Trait pairs correlate over per-study contrasts, not within a profile total."""
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    result = compute_direction_shifts(profiles, TRAIT_ORDER)

    key = "facultatively_aerobic~cellulose_catabolic_process"
    assert key in result.spearman
    rho, _, n_studies = result.spearman[key]
    assert n_studies == 3
    assert -1.0 <= rho <= 1.0

    # Sphere shaped has the same contrast in every study, so Spearman is
    # undefined against it; the pair is omitted rather than written as nan.
    assert not [k for k in result.spearman if "sphere_shaped" in k]


def test_panel_figure_rejects_a_body_site_it_cannot_draw(
    tmp_path: Path, corpus: tuple[Path, Path]
) -> None:
    """Naming an absent site would otherwise render a silently empty panel."""
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    matrix = build_matrix(
        profiles,
        max_conditions=10,
        max_body_sites=10,
        min_studies=1,
        guild_order=TRAIT_ORDER,
    )

    with pytest.raises(ValueError, match="Nowhere"):
        write_body_site_panels(
            matrix,
            tmp_path / "panels.png",
            None,
            sites=["Nowhere"],
            guild_order=TRAIT_ORDER,
        )


def _paired_profile(
    study: str, experiment: str, inc_dec: str, count: int, total: int = 10
) -> Profile:
    counts = dict.fromkeys(TRAIT_ORDER, 0)
    counts["facultatively_aerobic"] = count
    return Profile(
        study_id=study,
        experiment_id=experiment,
        inc_dec=inc_dec,
        condition="X",
        body_site="Feces",
        guild_counts=counts,
        total=total,
    )


def test_studies_are_scored_once_not_once_per_experiment() -> None:
    """The #133 collapse itself: a multi-experiment study contributes ONE sign.

    The two experiments disagree (+0.8 and -0.2), so per-experiment scoring
    would tally 1 up + 1 down; the study-level collapse averages first
    (mean inc 0.55, mean dec 0.25) and tallies a single up.
    """
    study = [
        _paired_profile("bsdb:1", "bsdb:1-1", "inc", 9),
        _paired_profile("bsdb:1", "bsdb:1-1", "dec", 1),
        _paired_profile("bsdb:1", "bsdb:1-2", "inc", 2),
        _paired_profile("bsdb:1", "bsdb:1-2", "dec", 4),
    ]
    result = compute_direction_shifts(study, ("facultatively_aerobic",))
    (shift,) = result.shifts
    assert (shift.studies_up, shift.studies_down, shift.studies_tied) == (1, 0, 0)
    assert result.studies == 1


def test_float_residue_contrasts_are_ties_not_signs() -> None:
    """A contrast below SIGN_TOLERANCE is summation noise, not a direction."""
    residue = SIGN_TOLERANCE / 10
    study = [
        _paired_profile("bsdb:1", "bsdb:1-1", "inc", 1, total=int(1 / residue)),
        _paired_profile("bsdb:1", "bsdb:1-1", "dec", 0, total=10),
    ]
    result = compute_direction_shifts(study, ("facultatively_aerobic",))
    (shift,) = result.shifts
    assert (shift.studies_up, shift.studies_down, shift.studies_tied) == (0, 0, 1)
    assert shift.p_value is None
    assert shift.status == "all_tied"


def test_zero_total_pairs_are_excluded_by_default_from_direction_shifts() -> None:
    """A pair with total=0 on a side has an undefined share and must be excluded (#228)."""
    profiles = [
        _paired_profile("bsdb:1", "bsdb:1-1", "inc", 8, total=10),
        _paired_profile("bsdb:1", "bsdb:1-1", "dec", 2, total=10),
        _paired_profile("bsdb:2", "bsdb:2-1", "inc", 0, total=0),
        _paired_profile("bsdb:2", "bsdb:2-1", "dec", 5, total=10),
    ]
    # Default exclude_zero_totals=True: bsdb:2 is excluded, bsdb:1 is scored as up.
    result = compute_direction_shifts(profiles, ("facultatively_aerobic",))
    assert result.studies == 1
    (shift,) = result.shifts
    assert (shift.studies_up, shift.studies_down, shift.studies_tied) == (1, 0, 0)

    # Historical exclude_zero_totals=False: bsdb:2 is included with fraction 0.0 on inc,
    # resulting in inc (0.0) - dec (0.5) = -0.5 (down).
    hist_result = compute_direction_shifts(
        profiles, ("facultatively_aerobic",), exclude_zero_totals=False
    )
    assert hist_result.studies == 2
    (hist_shift,) = hist_result.shifts
    assert (hist_shift.studies_up, hist_shift.studies_down, hist_shift.studies_tied) == (1, 1, 0)


def _single_pair_corpus(
    tmp_path: Path, blocks: list[tuple[str, str, list[int], list[int]]]
) -> tuple[Path, Path]:
    """One human study of one experiment per block: condition, body site, inc and dec."""
    profile_rows: list[tuple[str, str, str, list[int]]] = []
    experiment_rows: list[tuple[str, str, str, str, str]] = []
    for index, (condition, site, inc, dec) in enumerate(blocks, start=1):
        study = f"bsdb:{index}"
        profile_rows += [(study, f"{study}-1", "inc", inc), (study, f"{study}-1", "dec", dec)]
        experiment_rows.append((study, f"{study}-1", condition, site, "Homo sapiens"))
    profiles = tmp_path / "profiles.tsv"
    experiments = tmp_path / "experiments.tsv"
    _write_profiles(profiles, profile_rows)
    _write_experiments(experiments, experiment_rows)
    return profiles, experiments


#: Colitis in Feces has three annotated studies and one whose increased side carries
#: no retained annotation. Asthma's only pair in Saliva carries none on either side.
ZERO_TOTAL_BLOCKS: list[tuple[str, str, list[int], list[int]]] = [
    *(("Colitis", "Feces", ANNOTATED_INC, ANNOTATED_DEC) for _ in range(3)),
    *(("Asthma", "Feces", ANNOTATED_INC, ANNOTATED_DEC) for _ in range(3)),
    ("Colitis", "Feces", EMPTY_SIDE, ANNOTATED_DEC),
    ("Asthma", "Saliva", EMPTY_SIDE, EMPTY_SIDE),
]


@pytest.mark.parametrize("mark_no_signal", [False, True])
def test_no_zero_total_pair_reaches_the_maps(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    mark_no_signal: bool,
) -> None:
    """The maps leave out every pair with a zero retained-annotation total on a side (#811).

    They built their matrix from every paired profile, so such a pair's undefined
    share entered their cells as a measured 0. Here it would add a fourth study to
    each Colitis cell in Feces and pull the increased means down. With the shading
    on, it would also draw a Saliva block of cells sampled without signal.
    """
    profiles_path, experiments_path = _single_pair_corpus(tmp_path, ZERO_TOTAL_BLOCKS)
    output = tmp_path / "output"
    notes: list[object] = []

    def record_figure(*_args: object, **kwargs: object) -> Path:
        notes.append(kwargs.get("note"))
        return tmp_path / "all.png"

    monkeypatch.setattr(table1_trait_maps, "write_figure", record_figure)
    monkeypatch.setattr(
        table1_trait_maps, "write_shift_figure", lambda *_a, **_kw: tmp_path / "shift.png"
    )
    monkeypatch.setattr(table1_trait_maps, "read_bugsigdb_vintage", lambda _path: "fixture")
    monkeypatch.setattr(table1_trait_maps, "FOCUS_PANELS", ())
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(profiles_path),
            "--experiments-input",
            str(experiments_path),
            "--output-dir",
            str(output),
            "--max-conditions",
            "10",
            "--max-body-sites",
            "10",
            "--min-site-conditions",
            "1",
            *(["--mark-no-signal"] if mark_no_signal else []),
        ],
    )
    assert table1_trait_maps.main() == 0

    loaded, _ = load_profiles(profiles_path, experiments_path, TABLE1_TRAITS)
    exclusion = drop_zero_total_pairs(loaded)
    assert exclusion.zero_total_experiments == 2

    def build(profiles: list[Profile]) -> GuildMatrix:
        return build_matrix(
            profiles,
            max_conditions=10,
            max_body_sites=10,
            min_studies=3,
            guild_order=TRAIT_ORDER,
            include_other_conditions=False,
            mark_no_signal=mark_no_signal,
            min_site_conditions=1,
        )

    # The pairs would change the maps, so leaving them out is not a no-op.
    expected = build(exclusion.profiles)
    assert build(loaded) != expected
    for path in write_matrix_outputs(expected, tmp_path / "expected", "table1_traits"):
        assert (output / path.name).read_text(encoding="utf-8") == path.read_text(encoding="utf-8")
    counts_path = output / "table1_traits_condition_body_site_study_counts.tsv"
    with counts_path.open(encoding="utf-8") as handle:
        counts = {row["condition"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert counts["Colitis"]["Feces|facultatively_aerobic_inc"] == "3"
    assert not [column for column in counts["Colitis"] if column.startswith("Saliva|")]

    # The run states its population in its log, its shift table and its figure.
    assert format_pair_exclusion(exclusion) in capsys.readouterr().out
    with (output / "table1_traits_direction_shift.tsv").open(encoding="utf-8") as handle:
        shifts = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["excluded_experiment_pairs"] for row in shifts} == {"2"}
    assert notes == [f"2 {ZERO_TOTAL_NOTE} (studies 8 to 6): their share is undefined, not zero."]


def test_the_maps_builder_drops_zero_total_pairs_whatever_the_caller_passes() -> None:
    """The maps come from the oxygen guild figure's builder, and its exclusion (#783, #811)."""
    annotated = [
        _paired_profile(f"bsdb:{index}", f"bsdb:{index}-1", direction, count)
        for index in range(1, 4)
        for direction, count in (("inc", 8), ("dec", 2))
    ]
    zero_total = [
        _paired_profile("bsdb:4", "bsdb:4-1", "inc", 0, total=0),
        _paired_profile("bsdb:4", "bsdb:4-1", "dec", 5),
    ]

    def build(builder: Callable[..., GuildMatrix], profiles: list[Profile]) -> GuildMatrix:
        return builder(
            profiles,
            max_conditions=10,
            max_body_sites=10,
            min_studies=1,
            guild_order=TRAIT_ORDER,
            include_other_conditions=False,
            mark_no_signal=False,
            min_site_conditions=1,
        )

    assert build(build_figure_matrix, annotated + zero_total) == build(build_matrix, annotated)
    assert build(build_matrix, annotated + zero_total) != build(build_matrix, annotated)


@pytest.mark.parametrize("panel", [False, True])
def test_the_site_names_sit_below_the_last_subtitle_line(
    tmp_path: Path, rendered_title_clearance: Callable[[Path], float], panel: bool
) -> None:
    """Both real Table 1 layouts preserve measured clearance, including two-line notes."""
    matrix = build_matrix(
        [
            replace(
                _paired_profile(
                    f"bsdb:{condition}-{index}", f"bsdb:{condition}-{index}-1", direction, count
                ),
                condition=f"Condition {condition}",
            )
            for condition in range(8)
            for index in range(1, 4)
            for direction, count in (("inc", 8), ("dec", 2))
        ],
        max_conditions=10,
        max_body_sites=10,
        min_studies=1,
        guild_order=TRAIT_ORDER,
    )
    assert len(matrix.conditions) >= 8, (
        "Rendered layout fixture needs at least eight condition rows"
    )
    scales: dict[str, object] = {trait: trait_colorscale(trait) for trait in TRAIT_ORDER}

    clearances = []
    # A <br> inside one note entry reproduces the #849 line-counting regression.
    for name, note in (
        ("short", None),
        ("long", "A missing-condition note.<br>A population line."),
    ):
        path = tmp_path / f"{name}.png"
        if panel:
            write_body_site_panels(
                matrix,
                path,
                "v1.3.1",
                sites=("Feces",),
                guild_order=TRAIT_ORDER,
                colorscales=scales,
                note=note,
            )
        else:
            write_figure(
                matrix,
                path,
                "v1.3.1",
                guild_order=TRAIT_ORDER,
                colorscales=scales,
                separate_body_sites=True,
                note=note,
            )
        clearances.append(rendered_title_clearance(path))
    # The single-line Feces header accounts for this fixture's larger measured gap.
    # This 70-pixel bound is specific to that fixture, independent of margin math.
    assert min(clearances) >= 70, f"Title/header clearance below 70 layout px: {clearances}"
    assert abs(clearances[1] - clearances[0]) <= 4, (
        f"A two-line note changed title/header clearance by more than 4 layout px: {clearances}"
    )


def test_a_condition_only_in_zero_total_pairs_is_named_as_excluded() -> None:
    """Neither absent from the export nor cut by the display: its pairs were left out (#811)."""
    missing = missing_conditions(
        ("Asthma", "Never studied"),
        corpus_conditions={"Colitis"},
        drawn_conditions=["Colitis"],
        zero_total_conditions={"Asthma"},
    )
    assert missing.excluded_zero_total == ("Asthma",)
    assert missing.absent_from_corpus == ("Never studied",)
    assert not missing.cut_by_display
    assert missing_condition_note(missing, max_conditions=60, min_studies=3) == (
        "Not drawn because this BugSigDB export does not contain them: Never studied. "
        "In this export, but only in experiment pairs with a zero retained-annotation "
        "total on a side, which are excluded, so not drawn: Asthma."
    )


def test_undrawn_panel_conditions_separate_all_three_causes() -> None:
    missing = missing_conditions(
        ("Gingivitis", "Periodontitis", "Rheumatoid arthritis", "Never studied"),
        corpus_conditions={"Gingivitis", "Periodontitis", "Rheumatoid arthritis"},
        drawn_conditions=["Rheumatoid arthritis"],
        blank_conditions=["Gingivitis"],
    )
    assert missing.absent_from_corpus == ("Never studied",)
    assert missing.blank_after_masking == ("Gingivitis",)
    assert missing.cut_by_display == ("Periodontitis",)


def test_a_cut_condition_is_never_reported_as_missing_from_the_export() -> None:
    # v1.3.1 holds periodontitis; only the top-N cut drops it. Reporting that as
    # an absent condition states something false about the export, which is the
    # defect this pair of helpers exists to prevent.
    note = missing_condition_note(
        missing_conditions(
            ("Periodontitis",),
            corpus_conditions={"Periodontitis"},
            drawn_conditions=[],
        ),
        max_conditions=60,
        min_studies=3,
    )
    assert note is not None
    assert "does not contain" not in note
    assert "outside the top-60 condition cut, so not drawn: Periodontitis" in note


def test_a_blank_row_is_not_blamed_on_the_width_of_the_cut() -> None:
    # Gingivitis is inside the cut at this width and still undrawn, because every
    # cell is below min_studies. Calling that a top-N exclusion would be false --
    # at max_conditions=451 nothing is outside the cut at all.
    note = missing_condition_note(
        missing_conditions(
            ("Gingivitis",),
            corpus_conditions={"Gingivitis"},
            drawn_conditions=[],
            blank_conditions=["Gingivitis"],
        ),
        max_conditions=451,
        min_studies=3,
    )
    assert note is not None
    assert "outside the top-451" not in note
    assert "study-count masking (minimum 3 studies) and no-signal display settings" in note
    assert "Gingivitis" in note


def test_the_note_states_every_cause_in_its_own_words() -> None:
    note = missing_condition_note(
        MissingConditions(
            absent_from_corpus=("Never studied",),
            blank_after_masking=("Gingivitis",),
            cut_by_display=("Periodontitis",),
            dropped_with_body_sites=("Asthma",),
        ),
        max_conditions=60,
        min_studies=3,
    )
    assert note is not None
    assert "does not contain them: Never studied" in note
    assert "no-signal display settings, so not drawn: Gingivitis" in note
    assert "body-site blocks excluded from this figure, so not drawn: Asthma" in note
    assert "outside the top-60 condition cut, so not drawn: Periodontitis" in note


def test_no_note_when_every_requested_condition_is_drawn() -> None:
    assert (
        missing_condition_note(
            missing_conditions(
                ("Rheumatoid arthritis",),
                corpus_conditions={"Rheumatoid arthritis"},
                drawn_conditions=["Rheumatoid arthritis"],
            ),
            max_conditions=60,
            min_studies=3,
        )
        is None
    )


def _trait_profile(study: str, direction: str, counts: dict[str, int], total: int = 100) -> Profile:
    """One profile on a fixed denominator, so a trait contrast can be held constant."""
    return Profile(
        study_id=study,
        experiment_id=f"{study}-1",
        inc_dec=direction,
        condition="X",
        body_site="Feces",
        guild_counts={**dict.fromkeys(TRAIT_ORDER, 0), **counts},
        total=total,
    )


# Per study: (facultatively_aerobic, cellulose, coccus) increased then decreased
# counts on a total of 100. The facultatively aerobic contrast is +0.10 in every
# study - constant but NOT zero and NOT absent - while the other two vary.
_FLAT_CONTRAST_STUDIES = {
    "bsdb:1": ((30, 10, 5), (20, 40, 20)),
    "bsdb:2": ((30, 20, 15), (20, 30, 20)),
    "bsdb:3": ((30, 30, 25), (20, 20, 10)),
    "bsdb:4": ((30, 40, 35), (20, 10, 5)),
}


def _flat_contrast_profiles(*, hold_facultative_flat: bool) -> list[Profile]:
    rows = dict(_FLAT_CONTRAST_STUDIES)
    if not hold_facultative_flat:
        # One study's increased facultative count differs, so its contrast varies.
        (_, cellulose_inc, coccus_inc), decreased = rows["bsdb:1"]
        rows["bsdb:1"] = ((45, cellulose_inc, coccus_inc), decreased)
    keys = ("facultatively_aerobic", "cellulose_catabolic_process", "coccus_shaped")
    profiles: list[Profile] = []
    for study, (increased, decreased) in rows.items():
        profiles.append(_trait_profile(study, "inc", dict(zip(keys, increased, strict=True))))
        profiles.append(_trait_profile(study, "dec", dict(zip(keys, decreased, strict=True))))
    return profiles


def test_a_constant_trait_contrast_is_omitted_from_the_correlations_not_written_as_nan() -> None:
    """The Table 1 copy of the constant-series skip, on a non-zero flat series (#289).

    ``test_contrast_correlation_is_computed_across_studies`` reaches this branch
    through a trait that is absent from the whole fixture, where a flat series and
    an unmeasured one look alike. Here the flat trait is measured in every study
    and shifts up in every study; only its *variance* is zero. The fixture carries
    four studies, so the pair clears the ``len(paired) < 3`` sample-size guard,
    and the control run varies the same trait and recovers its pairs at the same n.
    """
    result = compute_direction_shifts(
        _flat_contrast_profiles(hold_facultative_flat=True), TRAIT_ORDER
    )

    assert result.studies == 4
    assert set(result.spearman) == {"cellulose_catabolic_process~coccus_shaped"}
    assert result.spearman["cellulose_catabolic_process~coccus_shaped"][2] == 4
    assert not [key for key, (rho, _p, _n) in result.spearman.items() if isnan(rho)]

    # The skip is confined to the correlation panel: the flat trait is still
    # tested and still reported, with every one of the four studies scored up.
    flat = next(s for s in result.shifts if s.trait == "facultatively_aerobic")
    assert (flat.studies_up, flat.studies_down, flat.studies_tied) == (4, 0, 0)
    assert flat.status == "tested"
    assert flat.q_value is not None

    control = compute_direction_shifts(
        _flat_contrast_profiles(hold_facultative_flat=False), TRAIT_ORDER
    )

    assert set(control.spearman) == {
        "cellulose_catabolic_process~coccus_shaped",
        "facultatively_aerobic~cellulose_catabolic_process",
        "facultatively_aerobic~coccus_shaped",
    }
    assert {n for _rho, _p, n in control.spearman.values()} == {4}
    assert not [key for key, (rho, _p, _n) in control.spearman.items() if isnan(rho)]


def _shift_annotations(figure: Figure) -> dict[str, str]:
    """The per-trait annotation column, keyed by the trait label it sits beside.

    The subplot titles are annotations too, but they are placed against the paper
    rather than the left panel's axes, so the axis reference separates them.
    """
    return {a.y: a.text for a in figure.layout.annotations if a.xref == "x" and a.yref == "y"}


def _annotation_column_x(figure: Figure) -> float:
    """The single x the per-trait annotations share, asserted to be shared."""
    xs = sorted({a.x for a in figure.layout.annotations if a.xref == "x"})
    assert len(xs) == 1, f"annotations spread across {len(xs)} columns: {xs}"
    return float(xs[0])


def test_an_unscored_trait_gets_no_marker_and_an_undefined_share_annotation() -> None:
    """A cut selecting no study still has to draw its rows, with no marker (#289).

    A body-site or condition cut can select an empty profile list, which is the
    only way a trait reaches ``studies_scored == 0`` with no tie either: the
    per-study means fill every trait key, so a trait present in the corpus always
    lands up, down or tied. The state is taken from ``compute_direction_shifts``
    rather than built here, so the figure is checked against what the production
    statistic actually produces.
    """
    from bsdbng.table1_trait_maps import build_shift_figure

    result = compute_direction_shifts([], TRAIT_ORDER)

    assert result.studies == 0
    assert {s.status for s in result.shifts} == {"no_studies"}
    assert {s.share_up for s in result.shifts} == {None}
    assert result.spearman == {}

    figure = build_shift_figure(result, "v1.3.1", TRAIT_ORDER)
    scatter = figure.data[0]

    # No marker anywhere: a point at 0 would read as every study shifting down.
    assert list(scatter.x) == [None] * len(TRAIT_ORDER)
    assert list(scatter.error_x.array) == [None] * len(TRAIT_ORDER)
    assert list(scatter.error_x.arrayminus) == [None] * len(TRAIT_ORDER)

    # Every ci_high is None, so the annotation column falls back to its default
    # position instead of collapsing onto the axis origin.
    annotations = _shift_annotations(figure)
    assert set(annotations) == {TABLE1_TRAIT_LABELS[t] for t in TRAIT_ORDER}
    assert set(annotations.values()) == {"no scored study (0 tied); share undefined"}
    assert _annotation_column_x(figure) == pytest.approx(0.512)


def test_only_the_all_tied_trait_loses_its_marker(corpus: tuple[Path, Path]) -> None:
    """The undefined-share branches are per trait, not per figure.

    On the shared fixture sphere shaped ties in every study while the other five
    are scored, so the same figure must carry five markers and one gap, and the
    annotation column must still be placed from the scored traits' intervals.
    """
    from bsdbng.table1_trait_maps import build_shift_figure

    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    result = compute_direction_shifts(profiles, TRAIT_ORDER)
    by_trait = {s.trait: s for s in result.shifts}
    assert by_trait["sphere_shaped"].status == "all_tied"
    assert by_trait["sphere_shaped"].studies_tied == 3

    figure = build_shift_figure(result, "v1.3.1", TRAIT_ORDER)
    scatter = figure.data[0]
    missing = [t for t, value in zip(TRAIT_ORDER, scatter.x, strict=True) if value is None]
    assert missing == ["sphere_shaped"]
    assert [t for t, v in zip(TRAIT_ORDER, scatter.error_x.array, strict=True) if v is None] == [
        "sphere_shaped"
    ]
    assert [
        t for t, v in zip(TRAIT_ORDER, scatter.error_x.arrayminus, strict=True) if v is None
    ] == ["sphere_shaped"]

    annotations = _shift_annotations(figure)
    assert (
        annotations[TABLE1_TRAIT_LABELS["sphere_shaped"]]
        == "no scored study (3 tied); share undefined"
    )
    scored = annotations[TABLE1_TRAIT_LABELS["facultatively_aerobic"]]
    assert scored.startswith("3/3 studies, q=")

    # The column sits past the widest scored interval, not at the no-data default.
    widest = max(s.ci_high for s in result.shifts if s.ci_high is not None)
    column_x = _annotation_column_x(figure)
    assert column_x == pytest.approx(widest + 0.012)
    assert column_x != pytest.approx(0.512)


def test_repeated_requests_preserve_first_occurrence_order_in_every_category() -> None:
    missing = missing_conditions(
        (
            "B",
            "A",
            "B",
            "Blank",
            "Blank",
            "Absent",
            "Absent",
            "Pooled",
            "Pooled",
            "Site B",
            "Site A",
            "Site B",
        ),
        corpus_conditions={"A", "B", "Blank", "Pooled", "Site A", "Site B"},
        drawn_conditions=[OTHER_LABEL],
        blank_conditions=["Blank"],
        pooled_conditions=["Pooled"],
        site_dropped_conditions=["Site A", "Site B"],
    )
    assert missing.cut_by_display == ("B", "A")
    assert missing.blank_after_masking == ("Blank",)
    assert missing.absent_from_corpus == ("Absent",)
    assert missing.pooled_in_other == ("Pooled",)
    assert missing.dropped_with_body_sites == ("Site B", "Site A")
    note = missing_condition_note(missing, max_conditions=1, min_studies=3)
    assert note is not None
    assert "B, A." in note
    assert note.count("Pooled") == 1
    assert "Site B, Site A." in note


def test_site_drops_do_not_override_actual_other_membership() -> None:
    missing = missing_conditions(
        ("Asthma", OTHER_LABEL),
        corpus_conditions={"Asthma"},
        drawn_conditions=[],
        pooled_conditions=["Asthma"],
        site_dropped_conditions=["Asthma", OTHER_LABEL],
    )
    assert missing.pooled_not_drawn == ("Asthma",)
    assert missing.other_not_drawn
    assert not missing.dropped_with_body_sites
    assert not missing.blank_after_masking
    assert not missing.cut_by_display


def test_hidden_no_signal_row_is_not_described_as_low_study_support() -> None:
    profiles = [
        _paired_profile(f"bsdb:{study}", f"bsdb:{study}-1", direction, count=0)
        for study in (1, 2)
        for direction in ("inc", "dec")
    ]
    matrix = build_matrix(
        profiles,
        max_conditions=60,
        max_body_sites=10,
        min_studies=2,
        mark_no_signal=False,
        guild_order=TRAIT_ORDER,
        include_other_conditions=False,
        include_other_body_sites=False,
    )
    assert matrix.dropped_empty_conditions == ["X"]
    missing = missing_conditions(
        ("X",),
        corpus_conditions={"X"},
        drawn_conditions=matrix.conditions,
        blank_conditions=matrix.dropped_empty_conditions,
    )
    note = missing_condition_note(missing, max_conditions=60, min_studies=2)
    assert note is not None
    assert "fewer than" not in note
    assert "study-count masking (minimum 2 studies) and no-signal display settings" in note


@pytest.mark.parametrize("min_studies", [1, 2])
def test_other_membership_comes_from_build_even_when_pool_is_masked(
    corpus: tuple[Path, Path], min_studies: int
) -> None:
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    matrix = build_matrix(
        profiles,
        max_conditions=1,
        max_body_sites=1,
        min_studies=min_studies,
        guild_order=TRAIT_ORDER,
        mark_no_signal=False,
    )
    pool = next(pool for pool in matrix.pooled if pool.kind == "condition")
    assert pool.pooled_names == ("Asthma",)
    missing = missing_conditions(
        ("Asthma", "Asthma"),
        corpus_conditions={p.condition for p in profiles},
        drawn_conditions=matrix.conditions,
        blank_conditions=matrix.dropped_empty_conditions,
        pooled_conditions=pool.pooled_names,
    )
    assert not missing.cut_by_display
    assert not missing.blank_after_masking
    note = missing_condition_note(missing, max_conditions=1, min_studies=min_studies)
    assert note is not None
    assert "outside the top" not in note
    if min_studies == 1:
        assert missing.pooled_in_other == ("Asthma",)
        assert "Assigned to the pooled Other row rather than drawn" in note
    else:
        assert OTHER_LABEL in matrix.dropped_empty_conditions
        assert missing.pooled_not_drawn == ("Asthma",)
        assert "Other row, which is not drawn in this panel" in note


def test_focus_cut_does_not_claim_to_draw_the_combined_figures_pool(
    corpus: tuple[Path, Path],
) -> None:
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    matrix = build_matrix(
        profiles, max_conditions=1, max_body_sites=1, min_studies=1, guild_order=TRAIT_ORDER
    )
    assert OTHER_LABEL in matrix.conditions
    requested = ("Colorectal cancer", "Asthma")
    cut = subset_matrix(matrix, conditions=requested)
    assert OTHER_LABEL not in cut.conditions
    pool = next(pool for pool in matrix.pooled if pool.kind == "condition")
    missing = missing_conditions(
        requested,
        corpus_conditions={p.condition for p in profiles},
        drawn_conditions=cut.conditions,
        pooled_conditions=pool.pooled_names,
    )
    assert missing.pooled_not_drawn == ("Asthma",)
    assert not missing.pooled_in_other
    assert not missing.cut_by_display


def test_other_row_alone_does_not_make_an_individually_blank_condition_pooled() -> None:
    missing = missing_conditions(
        ("Gingivitis",),
        corpus_conditions={"Gingivitis"},
        drawn_conditions=[OTHER_LABEL],
        blank_conditions=["Gingivitis"],
        pooled_conditions=["Periodontitis"],
    )
    assert missing.blank_after_masking == ("Gingivitis",)
    assert not missing.pooled_in_other


def test_empty_request_has_no_note_even_when_other_is_drawn() -> None:
    missing = missing_conditions(
        (),
        corpus_conditions={"Asthma"},
        drawn_conditions=[OTHER_LABEL],
        pooled_conditions=["Asthma"],
    )
    assert missing_condition_note(missing, max_conditions=1, min_studies=3) is None


@pytest.mark.parametrize("include_other", [False, True])
def test_cli_focus_note_uses_actual_pooling_state(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    include_other: bool,
) -> None:
    notes: list[str | None] = []

    def record_panel(*_args: object, **kwargs: object) -> Path:
        note = kwargs["note"]
        assert note is None or isinstance(note, str)
        title = str(kwargs["title"])
        assert "Colorectal cancer" in title
        assert "Asthma" not in title
        notes.append(note)
        return tmp_path / "panel.png"

    monkeypatch.setattr(table1_trait_maps, "write_body_site_panels", record_panel)
    monkeypatch.setattr(table1_trait_maps, "write_figure", lambda *_a, **_kw: tmp_path / "all.png")
    monkeypatch.setattr(
        table1_trait_maps, "write_shift_figure", lambda *_a, **_kw: tmp_path / "shift.png"
    )
    monkeypatch.setattr(table1_trait_maps, "read_bugsigdb_vintage", lambda _path: "fixture")
    monkeypatch.setattr(
        table1_trait_maps,
        "FOCUS_PANELS",
        (table1_trait_maps.FocusPanel("test", "test", conditions=("Colorectal cancer", "Asthma")),),
    )
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(corpus[0]),
            "--experiments-input",
            str(corpus[1]),
            "--output-dir",
            str(tmp_path / "output"),
            "--max-conditions",
            "1",
            "--min-studies",
            "1",
            "--min-site-conditions",
            "1",
            *(["--include-other-conditions"] if include_other else []),
        ],
    )
    assert table1_trait_maps.main() == 0
    (note,) = notes
    assert note is not None
    if include_other:
        assert "Assigned to the pooled Other row, which is not drawn in this panel: Asthma" in note
        assert "outside the top" not in note
    else:
        assert "outside the top-1 condition cut, so not drawn: Asthma" in note


def test_row_left_out_of_a_panel_is_not_blamed_on_the_width_cut() -> None:
    # Both rows are visible in the combined figure, but B was sampled only at
    # Saliva, so the Feces panel legitimately excludes it.
    matrix = GuildMatrix(
        conditions=["A", "B"],
        body_sites=["Feces", "Saliva"],
        columns=["Feces|g", "Saliva|g"],
        values=[[0.5, None], [None, 0.5]],
        study_counts=[[3, 0], [0, 3]],
        row_clusters=[1, 1],
        pooled=[],
        dropped_empty_conditions=[],
        dropped_body_sites=[],
        sampled_no_signal=[[False, False], [False, False]],
    )
    cut = subset_matrix(matrix, sites=("Feces",))
    missing = missing_conditions(
        ("A", "B"),
        corpus_conditions={"A", "B"},
        drawn_conditions=cut.conditions,
        combined_conditions=matrix.conditions,
    )
    assert missing.left_out_of_panel == ("B",)
    assert not missing.cut_by_display
    note = missing_condition_note(missing, max_conditions=60, min_studies=3)
    assert note == "Drawn in the combined figure but left out of this panel's cut: B."


def _run_cli_with_panel(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    conditions: tuple[str, ...],
    extra_args: tuple[str, ...] = (),
) -> tuple[list[str | None], str]:
    """Run main() with one condition-focused panel; return its notes and stdout.

    Every cut states its population on its last line (#811). That line is checked
    here and split off, so each note is the missing-condition note alone.
    """
    notes: list[str | None] = []

    def record_panel(*_args: object, **kwargs: object) -> Path:
        note = kwargs["note"]
        assert isinstance(note, str)
        *lines, population = note.split("<br>")
        assert ZERO_TOTAL_NOTE in population
        notes.append("<br>".join(lines) or None)
        return tmp_path / "panel.png"

    monkeypatch.setattr(table1_trait_maps, "write_body_site_panels", record_panel)
    monkeypatch.setattr(table1_trait_maps, "write_figure", lambda *_a, **_kw: tmp_path / "all.png")
    monkeypatch.setattr(
        table1_trait_maps, "write_shift_figure", lambda *_a, **_kw: tmp_path / "shift.png"
    )
    monkeypatch.setattr(table1_trait_maps, "read_bugsigdb_vintage", lambda _path: "fixture")
    monkeypatch.setattr(
        table1_trait_maps,
        "FOCUS_PANELS",
        (table1_trait_maps.FocusPanel("test", "test", conditions=conditions),),
    )
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(corpus[0]),
            "--experiments-input",
            str(corpus[1]),
            "--output-dir",
            str(tmp_path / "output"),
            "--max-conditions",
            "1",
            "--min-studies",
            "1",
            "--min-site-conditions",
            "1",
            "--include-other-conditions",
            *extra_args,
        ],
    )
    assert table1_trait_maps.main() == 0
    return notes, capsys.readouterr().out


@pytest.mark.parametrize(("min_site_conditions", "max_body_sites"), [(2, 10), (3, 10), (1, 0)])
def test_cli_conditions_lost_with_body_sites_report_the_site_exclusion(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    min_site_conditions: int,
    max_body_sites: int,
) -> None:
    # Every cell has two studies. Feces has two conditions and Saliva has one,
    # so only the site threshold can remove them; the study threshold cannot.
    conditions = ("Colorectal cancer", "Asthma", "Gingivitis")
    profile_rows: list[tuple[str, str, str, list[int]]] = []
    experiment_rows: list[tuple[str, str, str, str, str]] = []
    for index, condition in enumerate(conditions):
        for replicate in (1, 2):
            study = f"bsdb:{index * 2 + replicate}"
            experiment = f"{study}-1"
            profile_rows.extend(
                [
                    (study, experiment, "inc", [8, 1, 6, 2, 0, 3, 5, 100]),
                    (study, experiment, "dec", [2, 7, 2, 2, 0, 3, 9, 100]),
                ]
            )
            experiment_rows.append(
                (
                    study,
                    experiment,
                    condition,
                    "Saliva" if condition == "Gingivitis" else "Feces",
                    "Homo sapiens",
                )
            )
    profiles_path = tmp_path / "profiles.tsv"
    experiments_path = tmp_path / "experiments.tsv"
    _write_profiles(profiles_path, profile_rows)
    _write_experiments(experiments_path, experiment_rows)

    notes, out = _run_cli_with_panel(
        (profiles_path, experiments_path),
        tmp_path,
        monkeypatch,
        capsys,
        conditions,
        extra_args=(
            "--max-conditions",
            "10",
            "--min-studies",
            "2",
            "--min-site-conditions",
            str(min_site_conditions),
            "--max-body-sites",
            str(max_body_sites),
            "--drop-other-body-sites",
        ),
    )
    dropped = ("Gingivitis",) if min_site_conditions == 2 else conditions
    reason = f"focus panel test: body-site blocks excluded, so not drawn: {', '.join(dropped)}"
    assert reason in out
    assert "focus panel test: blank after" not in out
    assert "focus panel test: sampled but blank" not in out
    assert "focus panel test: in the corpus but outside" not in out
    if min_site_conditions == 2:
        assert notes == [
            "Sampled in this export, but its visible cells were in body-site blocks "
            "excluded from this figure, so not drawn: Gingivitis."
        ]
    else:
        assert notes == []
        assert out.index(reason) < out.index("focus panel test: nothing drawn, skipped")


def test_cli_panel_naming_other_does_not_call_it_absent(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # The only way main() can draw Other in a focus cut is a panel naming it (#321).
    notes, out = _run_cli_with_panel(corpus, tmp_path, monkeypatch, capsys, ("Asthma", OTHER_LABEL))
    (note,) = notes
    assert note == (
        "Assigned to the pooled Other row rather than drawn as a row of its own: Asthma."
    )
    assert "absent from the corpus" not in out
    assert "focus panel test: assigned to Other: Asthma" in out


def test_cli_skipped_panel_still_reports_why(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    skipped = tmp_path / "output" / "table1_traits_focus_test.png"
    skipped.parent.mkdir()
    skipped.write_bytes(b"old focus plot")
    notes, out = _run_cli_with_panel(
        corpus, tmp_path, monkeypatch, capsys, ("Asthma", "Not a condition")
    )
    assert notes == []
    assert not skipped.exists()
    assert "focus panel test: absent from the corpus: Not a condition" in out
    assert "focus panel test: assigned to Other, not drawn in this panel: Asthma" in out
    assert out.index("assigned to Other") < out.index("focus panel test: nothing drawn, skipped")


def test_cli_panel_names_a_condition_left_out_with_its_zero_total_pairs(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A condition whose only pair has a zero total is in the export, not cut by width (#811)."""
    corpus = _single_pair_corpus(
        tmp_path,
        [
            *(("Colitis", "Feces", ANNOTATED_INC, ANNOTATED_DEC) for _ in range(3)),
            ("Asthma", "Feces", EMPTY_SIDE, ANNOTATED_DEC),
        ],
    )
    notes, out = _run_cli_with_panel(
        corpus,
        tmp_path,
        monkeypatch,
        capsys,
        ("Colitis", "Asthma"),
        extra_args=("--max-conditions", "10"),
    )
    assert notes == [
        "In this export, but only in experiment pairs with a zero retained-annotation "
        "total on a side, which are excluded, so not drawn: Asthma."
    ]
    assert "focus panel test: only in excluded zero-total pairs: Asthma" in out
    assert "absent from the corpus" not in out
    assert "outside the top" not in out


def test_requested_other_that_is_not_drawn_is_named_once() -> None:
    missing = missing_conditions(
        (OTHER_LABEL, "Asthma"),
        corpus_conditions={"Asthma"},
        drawn_conditions=[],
        pooled_conditions=["Asthma"],
    )
    assert not missing.absent_from_corpus
    assert missing.other_not_drawn
    note = missing_condition_note(missing, max_conditions=1, min_studies=1)
    assert note == (
        "Assigned to the pooled Other row, which is not drawn in this panel: Asthma. "
        "The pooled Other row is not drawn in this panel."
    )


def _run_cli_with_shipped_panels(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    extra_args: list[str],
) -> list[str]:
    """Run main() with the shipped FOCUS_PANELS; return the panel files drawn."""
    drawn: list[str] = []

    def record_panel(_matrix: object, path: Path, *_args: object, **_kwargs: object) -> Path:
        drawn.append(path.name)
        return path

    monkeypatch.setattr(table1_trait_maps, "write_body_site_panels", record_panel)
    monkeypatch.setattr(table1_trait_maps, "write_figure", lambda *_a, **_kw: tmp_path / "all.png")
    monkeypatch.setattr(
        table1_trait_maps, "write_shift_figure", lambda *_a, **_kw: tmp_path / "shift.png"
    )
    monkeypatch.setattr(table1_trait_maps, "read_bugsigdb_vintage", lambda _path: "fixture")
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(corpus[0]),
            "--experiments-input",
            str(corpus[1]),
            "--output-dir",
            str(tmp_path / "output"),
            "--min-studies",
            "1",
            *extra_args,
        ],
    )
    assert table1_trait_maps.main() == 0
    return drawn


def test_cli_drop_other_body_sites_skips_panels_naming_other(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # The shipped feces_other panel names Other; without Other in the matrix,
    # subset_matrix used to raise "body sites absent from the matrix" (#324).
    skipped = tmp_path / "output" / "table1_traits_focus_feces_other.png"
    skipped.parent.mkdir()
    skipped.write_bytes(b"old focus plot")
    unrelated = skipped.with_name("table1_traits_focus_custom.png")
    unrelated.write_bytes(b"manually drawn figure")
    drawn = _run_cli_with_shipped_panels(
        corpus, tmp_path, monkeypatch, ["--min-site-conditions", "1", "--drop-other-body-sites"]
    )
    out = capsys.readouterr().out
    assert (
        f"focus panel feces_other: names body sites this figure does not draw, skipped: "
        f"{OTHER_LABEL} (not in this figure's body sites)"
    ) in out
    assert not any("feces_other" in name for name in drawn)
    assert not skipped.exists()
    assert unrelated.read_bytes() == b"manually drawn figure"
    assert any(name.endswith("_focus_feces.png") for name in drawn)


def test_cli_reports_a_site_dropped_below_min_site_conditions(
    corpus: tuple[Path, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # Two conditions reach Feces in the fixture, so a threshold of 3 drops it (#413).
    drawn = _run_cli_with_shipped_panels(
        corpus, tmp_path, monkeypatch, ["--min-site-conditions", "3"]
    )
    out = capsys.readouterr().out
    assert (
        "focus panel feces: names body sites this figure does not draw, skipped: "
        "Feces (dropped: fewer than 3 conditions)"
    ) in out
    assert not any(name.endswith("_focus_feces.png") for name in drawn)


@pytest.mark.parametrize(
    ("dropped", "pooled", "other_drawn", "reason"),
    [
        (True, False, True, "Gut (dropped: fewer than 2 conditions)"),
        (False, True, True, f"Gut (pooled into {OTHER_LABEL} by the top-4 body-site cut)"),
        (False, True, False, "Gut (outside the top-4 body-site cut)"),
        (False, False, True, "Gut (not in this figure's body sites)"),
    ],
)
def test_absent_site_reason_names_the_actual_cause(
    dropped: bool, pooled: bool, other_drawn: bool, reason: str
) -> None:
    assert (
        table1_trait_maps._absent_site_reason(
            "Gut",
            dropped=dropped,
            pooled=pooled,
            other_drawn=other_drawn,
            max_body_sites=4,
            min_site_conditions=2,
        )
        == reason
    )


def test_public_labels_call_this_a_matched_corpus_analog(corpus: tuple[Path, Path]) -> None:
    assert ANALYSIS_LABEL == "Matched-corpus Table 1-trait analog"
    assert "not a reproduction of the published Table 1 baseline" in ANALYSIS_NOTE
    parser = table1_trait_maps.build_parser()
    assert parser.description is not None
    assert "matched-corpus table 1-trait analog" in parser.description.lower()
    assert "not a reproduction of the published table 1 baseline" in parser.description.lower()

    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    result = compute_direction_shifts(profiles, TRAIT_ORDER)
    figure = build_shift_figure(result, "v1.3.1", TRAIT_ORDER)
    assert figure.layout.title.text is not None
    assert ANALYSIS_LABEL in figure.layout.title.text
    assert ANALYSIS_NOTE in figure.layout.title.text
    assert "paired profiles from human hosts" in figure.layout.title.text
    assert "pinned" not in figure.layout.title.text
    assert "KG-Microbe" not in figure.layout.title.text


@pytest.mark.parametrize(
    "relative_doc_path",
    [
        "methods/table1_trait_condition_body_site_maps.md",
        "methods/table1_log_ratio_validation.md",
        "methods/table1-native-results/README.md",
        "methods/table1_native_influence.md",
        "methods/table1_taxon_influence_results.md",
        "methods/table1_taxon_influence.md",
    ],
)
def test_methods_with_table1_numbers_carry_the_analog_label(relative_doc_path: str) -> None:
    doc_path = REPO_ROOT / relative_doc_path
    assert doc_path.exists(), f"Expected documentation file {relative_doc_path} to exist"
    content = doc_path.read_text(encoding="utf-8").lower()
    assert "matched-corpus table 1-trait analog" in content
    assert "not a reproduction of the published table 1 baseline" in content


def test_contrast_correlation_table_and_figure_label_nominal_spearman_p_values(
    tmp_path: Path, corpus: tuple[Path, Path]
) -> None:
    """#1411: contrast correlation TSV and figure label uncorrected Spearman p as nominal."""
    profiles, _ = load_profiles(*corpus, TABLE1_TRAITS)
    result = compute_direction_shifts(profiles, TRAIT_ORDER)
    assert len(result.spearman) == 10

    _, spearman_path = write_shift_table(result, tmp_path, "v1.3.1")
    with spearman_path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == [
            "trait_a",
            "trait_b",
            "spearman_rho",
            "p_value",
            "studies",
            "bugsigdb_vintage",
            "p_value_type",
            "n_tests",
        ]
        rows = list(reader)
    assert len(rows) == 10
    assert {(row["p_value_type"], row["n_tests"]) for row in rows} == {("nominal", "10")}

    figure = build_shift_figure(result, "v1.3.1", TRAIT_ORDER)
    assert figure.layout.title.text is not None
    assert (
        "Trait-trait correlations (companion TSV reports nominal Spearman p across "
        "10 tested trait pairs)" in figure.layout.title.text
    )

    partial = replace(
        result,
        spearman={
            "aerobic~anaerobic": (-0.5, 0.25, 3),
            "aerobic~gram_positive": (0.4, 0.5, 3),
            "anaerobic~gram_positive": (0.0, float("nan"), 3),
        },
    )
    _, partial_path = write_shift_table(partial, tmp_path / "partial", "v1.3.1")
    with partial_path.open(encoding="utf-8") as handle:
        partial_rows = {
            f"{row['trait_a']}~{row['trait_b']}": (
                row["p_value"],
                row["p_value_type"],
                row["n_tests"],
            )
            for row in csv.DictReader(handle, delimiter="\t")
        }
    assert partial_rows == {
        "aerobic~anaerobic": ("0.25", "nominal", "2"),
        "aerobic~gram_positive": ("0.5", "nominal", "2"),
        "anaerobic~gram_positive": ("", "not_tested", "2"),
    }
    partial_figure = build_shift_figure(partial, "v1.3.1", TRAIT_ORDER)
    assert partial_figure.layout.title.text is not None
    assert (
        "companion TSV reports nominal Spearman p across 2 tested trait pairs"
        in partial_figure.layout.title.text
    )

    methods_text = " ".join(
        (Path(__file__).resolve().parents[1] / "methods/table1_trait_condition_body_site_maps.md")
        .read_text(encoding="utf-8")
        .split()
    )
    assert (
        "`table1_traits_contrast_correlation.tsv` appends `p_value_type` "
        "(`nominal` when tested, `not_tested` when no finite p-value exists) "
        "and `n_tests` (the number of finite Spearman p-values in the table)."
    ) in methods_text


@pytest.mark.parametrize("n_tests", [1, 10, 15, 99, 999])
def test_spearman_subtitle_sentence_stays_on_one_line(n_tests: int) -> None:
    """The #1520 sentence must not wrap and orphan a word on the real figure (#1750)."""
    import textwrap

    from mtp.table1_trait_maps import _SUBTITLE_WRAP_WIDTH, _spearman_subtitle_sentence

    sentence = _spearman_subtitle_sentence(n_tests)
    assert f"across {n_tests} tested trait pairs" in sentence
    assert len(textwrap.wrap(sentence, _SUBTITLE_WRAP_WIDTH)) == 1, (len(sentence), sentence)


def _write_union_column_metadata(path: Path) -> Path:
    """One recorded facultative column whose members include the union additions."""
    path.write_text(
        "column_id\tobject_id\tobject_name\tcolumn_label\ttrait_member_ids_json\n"
        "METPO:1000608\tMETPO:1000608\tfacultatively aerobic\tfacultatively aerobic\t"
        '["METPO:1000608","METPO:1000605","METPO:1000612"]\n',
        encoding="utf-8",
    )
    return path


def test_heatmap_axes_use_the_left_panel_display_name_without_the_id(tmp_path: Path) -> None:
    """Both heatmap axes carry the merged facultative name the left panel shows (#2547)."""
    result = compute_direction_shifts([], TRAIT_ORDER)
    columns = _write_union_column_metadata(tmp_path / "columns.tsv")

    figure = build_shift_figure(result, "v1.3.1", TRAIT_ORDER, column_metadata_path=columns)
    heatmap = next(trace for trace in figure.data if trace.type == "heatmap")
    scatter = figure.data[0]

    union = "facultative (aerobe or anaerobe)"
    assert list(heatmap.x) == list(heatmap.y)
    assert heatmap.x[TRAIT_ORDER.index("facultatively_aerobic")] == union
    assert scatter.y[TRAIT_ORDER.index("facultatively_aerobic")] == f"{union} (METPO:1000608)"
    for trait, axis_label, left_label in zip(TRAIT_ORDER, heatmap.x, scatter.y, strict=True):
        assert left_label == f"{axis_label} ({TABLE1_TRAITS[trait][0]})"
    assert "facultatively aerobic" not in " ".join(heatmap.x)


def test_heatmap_axes_keep_the_raw_name_without_recorded_union_members() -> None:
    """A run with no recorded members keeps the KG node name on every axis (#1250)."""
    result = compute_direction_shifts([], TRAIT_ORDER)

    figure = build_shift_figure(result, "v1.3.1", TRAIT_ORDER)
    heatmap = next(trace for trace in figure.data if trace.type == "heatmap")

    assert list(heatmap.x) == [t.replace("_", " ") for t in TRAIT_ORDER]


def test_the_maps_draw_every_trait_by_its_display_name(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The combined map and the focus panels named METPO:1000608 by its trait key,
    "facultatively aerobic", beside a shift figure and slide text that use the merged name.
    Every figure label now comes from heatmap_axis_label; the tables keep the keys (#2618)."""
    profiles_path, experiments_path = _single_pair_corpus(tmp_path, ZERO_TOTAL_BLOCKS)
    columns = _write_union_column_metadata(tmp_path / "columns.tsv")
    drawn: list[dict[str, str]] = []

    def record(*_args: object, **kwargs: object) -> Path:
        labels = kwargs["colorbar_labels"]
        assert isinstance(labels, dict)
        drawn.append(labels)
        return tmp_path / "map.png"

    monkeypatch.setattr(table1_trait_maps, "write_figure", record)
    monkeypatch.setattr(table1_trait_maps, "write_body_site_panels", record)
    monkeypatch.setattr(
        table1_trait_maps, "write_shift_figure", lambda *_a, **_kw: tmp_path / "shift.png"
    )
    monkeypatch.setattr(table1_trait_maps, "read_bugsigdb_vintage", lambda _path: "fixture")
    monkeypatch.setattr(
        "sys.argv",
        [
            "table1-trait-maps",
            "--profile-input",
            str(profiles_path),
            "--experiments-input",
            str(experiments_path),
            "--columns",
            str(columns),
            "--output-dir",
            str(tmp_path / "output"),
            "--max-conditions",
            "10",
            "--max-body-sites",
            "10",
            "--min-site-conditions",
            "1",
        ],
    )
    assert table1_trait_maps.main() == 0
    assert drawn, "no map was drawn"
    for labels in drawn:
        assert labels["facultatively_aerobic"] == "facultative (aerobe or anaerobe)"
        assert set(labels) == set(TRAIT_ORDER)
    # The recorded matrix keeps the trait keys (#1250)
    header = (tmp_path / "output/table1_traits_condition_body_site_matrix.tsv").read_text(
        encoding="utf-8"
    )
    assert "Feces|facultatively_aerobic_inc" in header


def test_the_combined_map_ticks_carry_the_display_names() -> None:
    """The combined map's column ticks read "site|label direction", with the categories
    left as the matrix columns (#2618)."""
    from mtp.guild_maps import _column_tick

    labels = {"facultatively_aerobic": "facultative (aerobe or anaerobe)"}
    assert _column_tick("Feces|facultatively_aerobic_inc", labels) == (
        "Feces|facultative (aerobe or anaerobe) inc"
    )
    assert _column_tick("Other|coccus_shaped_dec", labels) == "Other|coccus_shaped dec"


def test_long_colour_bar_titles_break_in_two() -> None:
    """The merged facultative name ran into the next colour bar's title (#2618)."""
    from mtp.guild_maps import COLORBAR_TITLE_WIDTH, _wrapped

    assert _wrapped("facultative (aerobe or anaerobe)", COLORBAR_TITLE_WIDTH) == (
        "facultative (aerobe<br>or anaerobe)"
    )
    assert _wrapped("moderately halophilic", COLORBAR_TITLE_WIDTH) == "moderately halophilic"
