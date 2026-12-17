"""Gram-stain directional Sankey: paired contrasts, sign tests, McNemar, edge table (#147, #223)."""

import csv
import json
from dataclasses import replace
from pathlib import Path

import pytest

import mtp.gram_sankey as gram_sankey
from mtp.gram_sankey import (
    EDGES_FILENAME,
    GRAM_NEGATIVE,
    GRAM_POSITIVE,
    IDENTITY_FILENAME,
    MCNEMAR_FAMILY_ID,
    STATUS_BELOW_MIN,
    STATUS_BELOW_MIN_DISCORDANT,
    STATUS_TESTED,
    SUMMARY_FILENAME,
    Complementarity,
    build_flows,
    build_parser,
    build_sankey_figure,
    complementarity,
    drop_unplaced_experiments,
    figure_subtitle,
    main,
    sign_family_id,
    site_contrasts,
)
from mtp.guild_maps import SIGN_TOLERANCE, contrast_sign, exact_mcnemar_p
from mtp.paths import file_sha256
from mtp.table1_trait_maps import tally_direction_signs
from mtp.trait_guilds import (
    DEFAULT_EXPERIMENTS_PATH,
    DEFAULT_PROFILE_PATH,
    GRAM_GUILDS,
    Profile,
)

POSITIVE_TERM, NEGATIVE_TERM = "METPO:1000698", "METPO:1000699"
OTHER_TERM = "METPO:1000615"
GRAM_TERMS = (POSITIVE_TERM, NEGATIVE_TERM, OTHER_TERM)
#: Two-sided exact binomial p for 9 of 10 against one half: 2 * (1 + 10) / 2**10.
P_9_OF_10 = 22 / 1024
#: BH over [P_9_OF_10, 1.0]: the smaller p times 2 / 1.
BH_9_OF_10_IN_TWO = 2 * P_9_OF_10
#: BY multiplies BH by the harmonic number of the family size, 1 + 1/2.
BY_9_OF_10_IN_TWO = 1.5 * BH_9_OF_10_IN_TWO

#: One study per entry: (condition, body site, gram positive shifts up).
STUDIES = (
    *[("Colorectal cancer", "Feces", True)] * 9,
    ("Colorectal cancer", "Feces", False),
    *[("Asthma", "Feces", True)] * 2,
    ("Asthma", "Feces", False),
    *[("Autism", "Feces", True)] * 2,
)


def _sides(positive_up: bool) -> dict[str, list[int]]:
    """Gram positive, gram negative, other counts per side; totals are equal."""
    up, down = [6, 2, 2], [2, 6, 2]
    return {"inc": up, "dec": down} if positive_up else {"inc": down, "dec": up}


def _profiles() -> list[Profile]:
    profiles = []
    for index, (condition, body_site, positive_up) in enumerate(STUDIES):
        for inc_dec, (pos, neg, other) in _sides(positive_up).items():
            profiles.append(
                Profile(
                    study_id=f"bsdb:{index}",
                    experiment_id=f"bsdb:{index}-1",
                    inc_dec=inc_dec,
                    condition=condition,
                    body_site=body_site,
                    guild_counts={GRAM_POSITIVE: pos, GRAM_NEGATIVE: neg},
                    total=pos + neg + other,
                )
            )
    return profiles


def _write_corpus(tmp_path: Path) -> tuple[Path, Path]:
    profile_path = tmp_path / "profiles.tsv"
    experiments_path = tmp_path / "experiments.tsv"
    profile_lines = ["\t".join(["study_id", "experiment_id", "inc_dec", *GRAM_TERMS])]
    experiment_lines = [
        "\t".join(["study_id", "experiment_id", "condition", "body_site", "host_species"])
    ]
    for index, (condition, body_site, positive_up) in enumerate(STUDIES):
        study, experiment = f"bsdb:{index}", f"bsdb:{index}-1"
        for inc_dec, counts in _sides(positive_up).items():
            profile_lines.append("\t".join([study, experiment, inc_dec, *map(str, counts)]))
        experiment_lines.append(
            "\t".join([study, experiment, condition, body_site, "Homo sapiens"])
        )
    profile_path.write_text("\n".join(profile_lines) + "\n", encoding="utf-8")
    experiments_path.write_text("\n".join(experiment_lines) + "\n", encoding="utf-8")
    return profile_path, experiments_path


def test_gram_classes_read_the_two_gram_stain_terms() -> None:
    assert GRAM_GUILDS == {GRAM_POSITIVE: (POSITIVE_TERM,), GRAM_NEGATIVE: (NEGATIVE_TERM,)}


def test_default_input_is_the_shared_human_16s_shotgun_profile_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    class Loading(Exception):
        pass

    def stop_at_loading(
        profile_path: Path,
        experiments_path: Path,
        _guilds: object,
        *,
        experiments_bytes: bytes,
        profile_bytes: bytes | None,
    ) -> None:
        assert (profile_path, experiments_path) == (DEFAULT_PROFILE_PATH, DEFAULT_EXPERIMENTS_PATH)
        assert experiments_bytes == b"fixture"
        assert profile_bytes is None
        raise Loading

    monkeypatch.setattr(Path, "read_bytes", lambda _path: b"fixture")
    monkeypatch.setattr(gram_sankey, "load_profiles", stop_at_loading)
    with pytest.raises(Loading):
        main(["--output-dir", str(tmp_path / "out")])


@pytest.mark.parametrize("value", ["0", "-1"])
def test_a_support_floor_below_one_is_a_usage_error(
    value: str, capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as stopped:
        build_parser().parse_args([f"--min-studies={value}"])
    assert stopped.value.code == 2
    assert "must be at least 1" in capsys.readouterr().err


def test_sign_and_mcnemar_tests_agree_that_the_tolerance_itself_is_a_tie() -> None:
    contrasts = {"bsdb:1": {GRAM_POSITIVE: SIGN_TOLERANCE, GRAM_NEGATIVE: -SIGN_TOLERANCE}}
    assert tally_direction_signs(contrasts, (GRAM_POSITIVE,))[GRAM_POSITIVE] == (0, 0, 1)
    assert contrast_sign(SIGN_TOLERANCE) == contrast_sign(-SIGN_TOLERANCE) == 0
    assert contrast_sign(2 * SIGN_TOLERANCE) == 1
    with pytest.raises(ValueError, match="NaN"):
        contrast_sign(float("nan"))


def test_site_contrasts_excludes_zero_total_pairs_for_direct_callers() -> None:
    profiles = _profiles()
    empty = [
        replace(p, study_id="bsdb:empty", experiment_id="bsdb:empty-1")
        for p in profiles
        if p.study_id == "bsdb:0"
    ]
    empty = [
        replace(p, guild_counts={GRAM_POSITIVE: 0, GRAM_NEGATIVE: 0}, total=0)
        if p.inc_dec == "dec"
        else p
        for p in empty
    ]
    assert site_contrasts([*profiles, *empty]) == site_contrasts(profiles)


def test_exact_mcnemar_matches_the_binomial_on_discordant_pairs() -> None:
    assert exact_mcnemar_p(9, 1) == pytest.approx(P_9_OF_10)
    assert exact_mcnemar_p(6, 0) == pytest.approx(2 / 64)
    assert exact_mcnemar_p(0, 0) is None


def test_sign_tests_and_mcnemar_match_known_values() -> None:
    flows = {(f.gram_class, f.condition): f for f in build_flows(site_contrasts(_profiles()))}

    colorectal = flows[(GRAM_POSITIVE, "Colorectal cancer")]
    assert (colorectal.studies_up, colorectal.studies_down, colorectal.studies_tied) == (9, 1, 0)
    assert colorectal.sign_p_nominal == pytest.approx(P_9_OF_10)
    assert colorectal.sign_bh_q == pytest.approx(BH_9_OF_10_IN_TWO)
    assert colorectal.sign_by_q == pytest.approx(BY_9_OF_10_IN_TWO)
    assert colorectal.direction == "inc"
    assert colorectal.significant
    assert flows[(GRAM_NEGATIVE, "Colorectal cancer")].direction == "dec"

    asthma = flows[(GRAM_POSITIVE, "Asthma")]
    assert asthma.sign_p_nominal == pytest.approx(1.0)
    assert asthma.sign_bh_q == pytest.approx(1.0)
    assert not asthma.significant

    mcnemar = colorectal.mcnemar
    assert (mcnemar.positive_up_negative_down, mcnemar.negative_up_positive_down) == (9, 1)
    assert mcnemar.p_nominal == pytest.approx(P_9_OF_10)
    assert mcnemar.bh_q == pytest.approx(BH_9_OF_10_IN_TWO)
    assert (mcnemar.family_size, mcnemar.unfiltered_size) == (2, 3)


def test_flows_below_the_support_floor_are_reported_untested_outside_the_family() -> None:
    flows = build_flows(site_contrasts(_profiles()), min_studies=3)
    autism = next(f for f in flows if f.gram_class == GRAM_POSITIVE and f.condition == "Autism")
    assert autism.status == STATUS_BELOW_MIN
    assert autism.sign_p_nominal is None
    assert autism.sign_bh_q is None
    assert autism.direction is None
    assert (autism.sign_family_size, autism.sign_unfiltered_size) == (2, 3)
    assert autism.mcnemar.status == STATUS_BELOW_MIN_DISCORDANT
    assert autism.mcnemar.bh_q is None


def test_one_study_votes_once_per_flow_even_with_repeated_experiments() -> None:
    profiles = _profiles()
    repeat = [
        Profile(
            study_id=p.study_id,
            experiment_id=f"{p.experiment_id}-repeat",
            inc_dec=p.inc_dec,
            condition=p.condition,
            body_site=p.body_site,
            guild_counts=p.guild_counts,
            total=p.total,
        )
        for p in profiles
        if p.study_id == "bsdb:0"
    ]
    flows = build_flows(site_contrasts(profiles + repeat))
    colorectal = next(
        f for f in flows if f.gram_class == GRAM_POSITIVE and f.condition == "Colorectal cancer"
    )
    assert colorectal.studies_scored == 10


def test_an_unpaired_study_is_refused_rather_than_averaged() -> None:
    profiles = _profiles()
    extra = next(p for p in profiles if p.study_id == "bsdb:0" and p.inc_dec == "inc")
    unpaired = Profile(
        study_id=extra.study_id,
        experiment_id="bsdb:0-2",
        inc_dec="inc",
        condition=extra.condition,
        body_site=extra.body_site,
        guild_counts=extra.guild_counts,
        total=extra.total,
    )
    with pytest.raises(ValueError, match="paired"):
        site_contrasts([*profiles, unpaired])


def test_unplaced_experiments_are_dropped_whole() -> None:
    profiles = _profiles()
    first = profiles[0]
    blank = [
        Profile(
            study_id="bsdb:x",
            experiment_id="bsdb:x-1",
            inc_dec=side,
            condition="",
            body_site="Feces",
            guild_counts=first.guild_counts,
            total=first.total,
        )
        for side in ("inc", "dec")
    ]
    placed = drop_unplaced_experiments([*profiles, *blank])
    assert placed.missing_site_experiments == 1
    assert placed.profiles == profiles


def test_complementarity_counts_opposite_gram_shifts() -> None:
    balance = complementarity(site_contrasts(_profiles()))
    assert balance == Complementarity(
        units=len(STUDIES), opposite=len(STUDIES), same=0, either_tied=0
    )


def test_subtitle_scopes_significance_and_width_to_displayed_direction() -> None:
    """#2745: a zero-pass panel never claims the whole family failed, and names |up - down|."""
    studies = [
        *[("Colorectal cancer", "Feces", True)] * 9,
        ("Colorectal cancer", "Feces", False),
        ("Asthma", "Feces", True),
        *[("Asthma", "Feces", False)] * 2,
    ]
    profiles = [
        Profile(
            study_id=f"bsdb:{index}",
            experiment_id=f"bsdb:{index}-1",
            inc_dec=inc_dec,
            condition=condition,
            body_site=body_site,
            guild_counts={GRAM_POSITIVE: pos, GRAM_NEGATIVE: neg},
            total=pos + neg + other,
        )
        for index, (condition, body_site, positive_up) in enumerate(studies)
        for inc_dec, (pos, neg, other) in _sides(positive_up).items()
    ]
    contrasts = site_contrasts(profiles)
    balance = complementarity(contrasts)
    flows = build_flows(contrasts)

    pos_inc = [f for f in flows if f.gram_class == GRAM_POSITIVE and f.direction == "inc"]
    pos_dec = [f for f in flows if f.gram_class == GRAM_POSITIVE and f.direction == "dec"]
    assert len(pos_inc) == 1
    assert pos_inc[0].significant
    assert len(pos_dec) == 1
    assert not pos_dec[0].significant

    dec_subtitle = figure_subtitle(pos_dec, GRAM_POSITIVE, "dec", balance, "v1", family_flows=flows)
    assert "No flow passes its sign test" not in dec_subtitle
    assert "No net-decreased flow passes BH q <= 0.05" in dec_subtitle
    assert (
        f"1 of 2 tested in {sign_family_id(GRAM_POSITIVE)} passes in the increased panel"
        in dec_subtitle
    )
    assert "link width = |up - down| (down - up studies)" in dec_subtitle
    assert "up minus down" not in dec_subtitle

    inc_subtitle = figure_subtitle(pos_inc, GRAM_POSITIVE, "inc", balance, "v1", family_flows=flows)
    assert (
        f"1 of 1 net-increased flows shown; 1 of 2 tested in "
        f"{sign_family_id(GRAM_POSITIVE)} overall" in inc_subtitle
    )
    assert "link width = |up - down| (up - down studies)" in inc_subtitle

    dec_figure = build_sankey_figure(flows, GRAM_POSITIVE, "dec", vintage="v1", balance=balance)
    assert dec_figure is not None
    assert list(dec_figure.data[0].link.value) == [1]
    assert "|up - down|=1" in dec_figure.data[0].link.label[0]
    assert dec_subtitle in dec_figure.layout.title.text


def test_subtitle_reports_zero_family_passes_when_neither_direction_passes() -> None:
    """When 0 tested flows pass in either direction, both panel and family counts say 0."""
    studies = [
        *[("Colorectal cancer", "Feces", True)] * 2,
        ("Colorectal cancer", "Feces", False),
        ("Asthma", "Feces", True),
        *[("Asthma", "Feces", False)] * 2,
    ]
    profiles = [
        Profile(
            study_id=f"bsdb:z{index}",
            experiment_id=f"bsdb:z{index}-1",
            inc_dec=inc_dec,
            condition=condition,
            body_site=body_site,
            guild_counts={GRAM_POSITIVE: pos, GRAM_NEGATIVE: neg},
            total=pos + neg + other,
        )
        for index, (condition, body_site, positive_up) in enumerate(studies)
        for inc_dec, (pos, neg, other) in _sides(positive_up).items()
    ]
    flows = build_flows(site_contrasts(profiles))
    failing = [f for f in flows if f.gram_class == GRAM_POSITIVE and f.direction == "inc"]
    text = figure_subtitle(
        failing, GRAM_POSITIVE, "inc", Complementarity(6, 6, 0, 0), "v", family_flows=flows
    )
    assert f"0 of 1 shown; 0 of 2 tested in {sign_family_id(GRAM_POSITIVE)}" in text
    assert "not abundance" in text


def test_condition_harmonization_merges_aliases_and_excludes_ineligible_hiv_pairs() -> None:
    """#2743: HIV aliases merge into HIV infection and disallowed HIV pairs exit before tests."""
    specs = [
        # Three direct HIV-vs-control studies under canonical + alias labels -> 1 tested flow
        ("bsdb:26962942", "bsdb:26962942-1", "Human immunodeficiency virus", "Feces", True),
        ("bsdb:24451087", "bsdb:24451087-1", "HIV infection", "Feces", True),
        ("bsdb:27477587", "bsdb:27477587-1", "HIV infection", "Feces", True),
        # Disallowed HIV pairs at Feces (within_hiv, multiclass_unverified, mixed_support)
        ("bsdb:26258571", "bsdb:26258571-1", "HIV infection", "Feces", False),
        ("bsdb:29411528", "bsdb:29411528-2", "HIV infection", "Feces", False),
        ("bsdb:31078141", "bsdb:31078141-1", "HIV infection", "Feces", False),
        # Three disallowed HIV studies at Saliva -> must NOT create a tested or unfiltered site
        ("bsdb:28743816", "bsdb:28743816-1", "HIV infection", "Saliva", False),
        ("bsdb:29874201", "bsdb:29874201-1", "HIV infection", "Saliva", False),
        ("bsdb:32024712", "bsdb:32024712-1", "HIV infection", "Saliva", False),
        # Non-HIV condition retains all contrasts and declared inc - dec orientation
        ("bsdb:a1", "bsdb:a1-1", "Asthma", "Feces", True),
        ("bsdb:a2", "bsdb:a2-1", "Asthma", "Feces", True),
        ("bsdb:a3", "bsdb:a3-1", "Asthma", "Feces", False),
    ]
    profiles = [
        Profile(
            study_id=study_id,
            experiment_id=experiment_id,
            inc_dec=inc_dec,
            condition=condition,
            body_site=body_site,
            guild_counts={GRAM_POSITIVE: pos, GRAM_NEGATIVE: neg},
            total=pos + neg + other,
        )
        for study_id, experiment_id, condition, body_site, positive_up in specs
        for inc_dec, (pos, neg, other) in _sides(positive_up).items()
    ]
    contrasts = site_contrasts(profiles)
    assert sorted(contrasts) == [("Asthma", "Feces"), ("HIV infection", "Feces")]
    assert sorted(contrasts[("HIV infection", "Feces")]) == [
        "bsdb:24451087",
        "bsdb:26962942",
        "bsdb:27477587",
    ]

    flows = {(f.gram_class, f.condition, f.body_site): f for f in build_flows(contrasts)}
    assert ("gram positive", "Human immunodeficiency virus", "Feces") not in flows
    assert ("gram positive", "HIV infection", "Saliva") not in flows

    hiv = flows[(GRAM_POSITIVE, "HIV infection", "Feces")]
    assert hiv.status == STATUS_TESTED
    assert (hiv.studies_up, hiv.studies_down, hiv.studies_tied) == (3, 0, 0)
    assert (hiv.sign_family_size, hiv.sign_unfiltered_size) == (2, 2)
    assert hiv.mcnemar.status == STATUS_TESTED
    assert (
        hiv.mcnemar.positive_up_negative_down,
        hiv.mcnemar.negative_up_positive_down,
    ) == (3, 0)
    assert (hiv.mcnemar.family_size, hiv.mcnemar.unfiltered_size) == (2, 2)


def test_site_contrasts_resolves_custom_methods_dir(tmp_path: Path) -> None:
    """Custom methods_dir resolves condition_aliases.tsv and hiv_contrast_audit.tsv cleanly."""
    methods_dir = tmp_path / "methods"
    methods_dir.mkdir()
    (methods_dir / "condition_aliases.tsv").write_text(
        "condition\tharmonized_condition\n"
        "HIV infection\tHIV infection\n"
        "Human immunodeficiency virus\tHIV infection\n",
        encoding="utf-8",
    )
    (methods_dir / "hiv_contrast_audit.tsv").write_text(
        "study_id\texperiment_id\tcondition\tefo_id\tbody_site\tgroup_0_name\t"
        "group_1_name\tdescription\tscope\tdirect_direction\tdirect_signature_id\treason\n"
        "bsdb:1\tbsdb:1-1\tHuman immunodeficiency virus\tNCBITAXON:12721\tFeces\tctrl\thiv\t"
        "d\thiv_vs_control\t\t\tdirect\n"
        "bsdb:2\tbsdb:2-1\tHIV infection\tEFO:0000764\tFeces\thiv1\thiv2\t"
        "d\twithin_hiv\t\t\twithin\n",
        encoding="utf-8",
    )
    profiles = [
        Profile(
            study_id=study_id,
            experiment_id=experiment_id,
            inc_dec=inc_dec,
            condition=condition,
            body_site="Feces",
            guild_counts={GRAM_POSITIVE: pos, GRAM_NEGATIVE: neg},
            total=pos + neg + other,
        )
        for study_id, experiment_id, condition, positive_up in (
            ("bsdb:1", "bsdb:1-1", "Human immunodeficiency virus", True),
            ("bsdb:2", "bsdb:2-1", "HIV infection", False),
        )
        for inc_dec, (pos, neg, other) in _sides(positive_up).items()
    ]
    contrasts = site_contrasts(profiles, methods_dir=methods_dir)
    assert list(contrasts) == [("HIV infection", "Feces")]
    assert list(contrasts[("HIV infection", "Feces")]) == ["bsdb:1"]


def test_experiments_digest_describes_the_parsed_snapshot(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    profile, experiments = _write_corpus(tmp_path)
    expected = file_sha256(experiments)
    output = tmp_path / "results"
    read = Path.read_bytes

    def replace_after_read(path: Path) -> bytes:
        data = read(path)
        if path == experiments:
            path.write_text("replacement\n", encoding="utf-8")
        return data

    monkeypatch.setattr(Path, "read_bytes", replace_after_read)
    assert (
        main(
            [
                "--profile-input",
                str(profile),
                "--experiments-input",
                str(experiments),
                "--output-dir",
                str(output),
                "--no-figures",
            ]
        )
        == 0
    )
    assert file_sha256(experiments) != expected
    assert json.loads((output / SUMMARY_FILENAME).read_bytes())["experiments_sha256"] == expected
    assert (
        json.loads((output / IDENTITY_FILENAME).read_bytes())["experiments"]["sha256"] == expected
    )


def test_main_writes_the_statistics_into_the_edge_table(tmp_path: Path) -> None:
    profile_path, experiments_path = _write_corpus(tmp_path)
    output_dir = tmp_path / "out"
    assert (
        main(
            [
                "--profile-input",
                str(profile_path),
                "--experiments-input",
                str(experiments_path),
                "--full-dump-input",
                str(tmp_path / "absent.csv"),
                "--output-dir",
                str(output_dir),
                "--no-figures",
            ]
        )
        == 0
    )
    with (output_dir / EDGES_FILENAME).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 6
    row = next(
        r
        for r in rows
        if r["gram_class"] == GRAM_POSITIVE and r["condition"] == "Colorectal cancer"
    )
    assert row["status"] == STATUS_TESTED
    assert row["drawn_direction"] == "increased"
    assert (row["studies_up"], row["studies_down"], row["net_studies"]) == ("9", "1", "8")
    assert float(row["sign_test_p_nominal"]) == pytest.approx(P_9_OF_10, rel=1e-5)
    assert float(row["sign_test_bh_q"]) == pytest.approx(BH_9_OF_10_IN_TWO, rel=1e-5)
    assert float(row["sign_test_by_q"]) == pytest.approx(BY_9_OF_10_IN_TWO, rel=1e-5)
    assert row["sign_test_family_id"] == sign_family_id(GRAM_POSITIVE)
    assert (row["sign_test_family_size"], row["sign_test_unfiltered_flows"]) == ("2", "3")
    assert (
        row["mcnemar_positive_up_negative_down"],
        row["mcnemar_negative_up_positive_down"],
    ) == ("9", "1")
    assert float(row["mcnemar_p_nominal"]) == pytest.approx(P_9_OF_10, rel=1e-5)
    assert float(row["mcnemar_bh_q"]) == pytest.approx(BH_9_OF_10_IN_TWO, rel=1e-5)
    assert row["mcnemar_family_id"] == MCNEMAR_FAMILY_ID
    assert row["primary_correction"] == "BH"

    untested = next(r for r in rows if r["condition"] == "Autism")
    assert untested["status"] == STATUS_BELOW_MIN
    assert untested["sign_test_p_nominal"] == untested["sign_test_bh_q"] == ""

    summary = json.loads((output_dir / SUMMARY_FILENAME).read_text(encoding="utf-8"))
    assert summary["sign_test"][GRAM_POSITIVE]["bh_q_passing"] == 1
    assert summary["complementarity"]["opposite"] == len(STUDIES)
    assert {r["excluded_unplaced_experiments"] for r in rows} == {"0"}
    assert {r["excluded_ineligible_hiv_experiments"] for r in rows} == {"0"}
    identity = json.loads((output_dir / IDENTITY_FILENAME).read_text(encoding="utf-8"))
    assert identity["experiments"]["sha256"] == file_sha256(experiments_path)
    assert summary["experiments_sha256"] == file_sha256(experiments_path)
    assert summary["figures_enabled"] is False
    assert summary["figures"] == []


def _stub_sankey_export(monkeypatch: pytest.MonkeyPatch) -> None:
    """Write deterministic placeholder PNG bytes without requiring headless Chrome in CI."""

    def fake_export(figure: object, output_path: Path) -> None:
        assert figure is not None
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_bytes(f"png:{output_path.name}".encode())

    monkeypatch.setattr(gram_sankey, "_export_sankey_image", fake_export)


def test_high_threshold_rerun_removes_stale_figures_and_preserves_unrelated_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#2744(a): an empty-flow rerun clears stale owned figures while keeping unrelated files."""
    _stub_sankey_export(monkeypatch)
    profile_path, experiments_path = _write_corpus(tmp_path)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    # Pre-seed stale owned .svg/.html files and unrelated files
    (output_dir / "gram_positive_dec_sankey.svg").write_text("<svg/>", encoding="utf-8")
    (output_dir / "gram_negative_inc_sankey.html").write_text("<html/>", encoding="utf-8")
    (output_dir / "unrelated_note.txt").write_text("keep me", encoding="utf-8")
    (output_dir / "other_figure.png").write_bytes(b"unrelated-png")

    base_args = [
        "--profile-input",
        str(profile_path),
        "--experiments-input",
        str(experiments_path),
        "--full-dump-input",
        str(tmp_path / "absent.csv"),
        "--output-dir",
        str(output_dir),
    ]
    assert main(base_args) == 0

    expected_first = ["gram_positive_inc_sankey.png", "gram_negative_dec_sankey.png"]
    for name in expected_first:
        assert (output_dir / name).is_file()
    assert not (output_dir / "gram_positive_dec_sankey.svg").exists()
    assert not (output_dir / "gram_negative_inc_sankey.html").exists()
    assert (output_dir / "unrelated_note.txt").read_text(encoding="utf-8") == "keep me"
    assert (output_dir / "other_figure.png").read_bytes() == b"unrelated-png"

    first_summary = json.loads((output_dir / SUMMARY_FILENAME).read_text(encoding="utf-8"))
    first_identity = json.loads((output_dir / IDENTITY_FILENAME).read_text(encoding="utf-8"))
    assert first_summary["figures"] == expected_first
    assert first_identity["figures"] == expected_first
    assert set(expected_first) <= set(first_identity["outputs"])

    # Rerun with --min-studies above every group -> 0 tested flows, 0 figures emitted
    assert main([*base_args, "--min-studies", "99"]) == 0

    for name in expected_first:
        assert not (output_dir / name).exists()
    assert (output_dir / "unrelated_note.txt").read_text(encoding="utf-8") == "keep me"
    assert (output_dir / "other_figure.png").read_bytes() == b"unrelated-png"

    second_summary = json.loads((output_dir / SUMMARY_FILENAME).read_text(encoding="utf-8"))
    second_identity = json.loads((output_dir / IDENTITY_FILENAME).read_text(encoding="utf-8"))
    assert second_summary["figures_enabled"] is True
    assert second_summary["figures"] == []
    assert second_identity["figures_enabled"] is True
    assert second_identity["figures"] == []
    assert set(second_identity["outputs"]) == {EDGES_FILENAME, SUMMARY_FILENAME}


def test_no_figures_rerun_removes_stale_figures_and_updates_provenance(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#2744(b): a --no-figures rerun into a populated directory removes earlier PNGs."""
    _stub_sankey_export(monkeypatch)
    profile_path, experiments_path = _write_corpus(tmp_path)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    (output_dir / "keep.txt").write_text("unrelated", encoding="utf-8")

    base_args = [
        "--profile-input",
        str(profile_path),
        "--experiments-input",
        str(experiments_path),
        "--full-dump-input",
        str(tmp_path / "absent.csv"),
        "--output-dir",
        str(output_dir),
    ]
    assert main(base_args) == 0
    assert (output_dir / "gram_positive_inc_sankey.png").is_file()
    assert (output_dir / "gram_negative_dec_sankey.png").is_file()

    assert main([*base_args, "--no-figures"]) == 0
    assert not (output_dir / "gram_positive_inc_sankey.png").exists()
    assert not (output_dir / "gram_negative_dec_sankey.png").exists()
    assert (output_dir / "keep.txt").read_text(encoding="utf-8") == "unrelated"

    summary = json.loads((output_dir / SUMMARY_FILENAME).read_text(encoding="utf-8"))
    identity = json.loads((output_dir / IDENTITY_FILENAME).read_text(encoding="utf-8"))
    assert summary["figures_enabled"] is False
    assert summary["figures"] == []
    assert identity["figures_enabled"] is False
    assert identity["figures"] == []
    assert set(identity["outputs"]) == {EDGES_FILENAME, SUMMARY_FILENAME}


def test_render_failure_preserves_earlier_outputs_and_cleans_staging(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Staging keeps a failed rerun from leaving stale PNGs beside rewritten tables."""
    _stub_sankey_export(monkeypatch)
    profile_path, experiments_path = _write_corpus(tmp_path)
    output_dir = tmp_path / "out"
    base_args = [
        "--profile-input",
        str(profile_path),
        "--experiments-input",
        str(experiments_path),
        "--full-dump-input",
        str(tmp_path / "absent.csv"),
        "--output-dir",
        str(output_dir),
    ]
    assert main(base_args) == 0
    before = {p.name: p.read_bytes() for p in output_dir.iterdir()}

    def broken_export(_figure: object, _output_path: Path) -> None:
        raise RuntimeError("kaleido export failed")

    monkeypatch.setattr(gram_sankey, "_export_sankey_image", broken_export)
    with pytest.raises(RuntimeError, match="kaleido export failed"):
        main([*base_args, "--min-studies", "1"])

    assert {p.name: p.read_bytes() for p in output_dir.iterdir()} == before
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".out.")]
