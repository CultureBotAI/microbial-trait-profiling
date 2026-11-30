"""The oxygen-group Sankeys' data step: which groups, labels and profiles each panel draws (#2464).

Rendering is not tested here: CI installs no Chrome for kaleido (#2457); the images are
checked by rendering them.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import pandas as pd
import pytest

from mtp import guild_sankeys as gs
from mtp.trait_guilds import OXYGEN_GUILDS
from mtp.trait_key_policy import FACULTATIVE_TRAIT_ID, FACULTATIVE_UNION_LABEL

NAMES = {
    "METPO:1000602": "aerobic",
    "METPO:1000604": "microaerophilic",
    "METPO:1000603": "anaerobic",
    "METPO:1000607": "obligately anaerobic",
    FACULTATIVE_TRAIT_ID: "facultatively aerobic",
}
UNION_MEMBERS = {FACULTATIVE_TRAIT_ID: ("METPO:1000605", FACULTATIVE_TRAIT_ID, "METPO:1000612")}
ALL_TERMS = sorted(NAMES)


def groups() -> tuple[gs.OxygenGroup, ...]:
    return gs.oxygen_groups(UNION_MEMBERS, NAMES)


def test_panels_use_shared_guilds_and_the_merged_facultative_column() -> None:
    aerobe, facultative, anaerobe = groups()
    assert [g.key for g in groups()] == list(gs.GROUP_ORDER)
    assert aerobe.terms == OXYGEN_GUILDS["aerobe"]
    assert anaerobe.terms == OXYGEN_GUILDS["anaerobe"]
    assert facultative.terms == (FACULTATIVE_TRAIT_ID,)
    assert FACULTATIVE_TRAIT_ID not in aerobe.terms + anaerobe.terms
    assert facultative.label == FACULTATIVE_UNION_LABEL
    assert aerobe.label == "aerobe guild (aerobic, microaerophilic)"
    assert anaerobe.label == "anaerobe guild (anaerobic, obligately anaerobic)"


def test_facultative_label_stays_raw_without_merged_members() -> None:
    _, facultative, _ = gs.oxygen_groups({FACULTATIVE_TRAIT_ID: (FACULTATIVE_TRAIT_ID,)}, NAMES)
    assert facultative.label == "facultatively aerobic"


def test_oxygen_guilds_is_not_extended() -> None:
    groups()
    assert set(OXYGEN_GUILDS) == {"aerobe", "anaerobe"}


def test_read_term_names(tmp_path: Path) -> None:
    path = tmp_path / "cols.tsv"
    path.write_text("column_id\tobject_id\tobject_name\nX\tMETPO:1\tthing\n", encoding="utf-8")
    assert gs.read_term_names(path) == {"METPO:1": "thing"}
    path.write_text("column_id\tobject_id\nX\tMETPO:1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="object_name"):
        gs.read_term_names(path)


# Profiles: (study, experiment, direction, condition, body site, significant traits)
PROFILES = [
    ("s1", "e1", "inc", "PD", "Feces", {"METPO:1000602"}),
    ("s1", "e1", "dec", "PD", "Feces", {"METPO:1000603"}),
    ("s2", "e2", "inc", "PD", "Feces", {FACULTATIVE_TRAIT_ID, "METPO:1000604"}),
    ("s2", "e2", "dec", "PD", "Feces", set()),
    ("s3", "e3", "inc", "PD", "Feces", {"METPO:1000604"}),
    ("s3", "e3", "dec", "PD", "Feces", {"METPO:1000607"}),
    ("s4", "e4", "inc", "PD", "Feces", set()),
    ("s4", "e4", "dec", "PD", "Feces", set()),
    ("s5", "e5", "inc", "CRC", "Feces", {FACULTATIVE_TRAIT_ID}),
    ("s5", "e5", "dec", "CRC", "Feces", set()),
]


def frames(
    profiles: list[tuple[str, str, str, str, str, set[str]]] = PROFILES,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, experiments = [], {}
    for study, experiment, direction, condition, site, significant in profiles:
        for trait in ALL_TERMS:
            rows.append(
                {
                    "study_id": study,
                    "experiment_id": experiment,
                    "inc_dec": direction,
                    "profile_id": f"{study}|{experiment}|{direction}",
                    "trait": trait,
                    "is_significant": str(trait in significant),
                }
            )
        experiments[(study, experiment)] = {
            "study_id": study,
            "experiment_id": experiment,
            "condition": condition,
            "body_site": site,
            "host_species": "Homo sapiens",
        }
    return pd.DataFrame(rows), pd.DataFrame(list(experiments.values()))


def ora() -> gs.OraInput:
    return gs.ora_from_frames(*frames())


def test_only_significant_calls_count_as_enriched() -> None:
    aerobe, facultative, anaerobe = groups()
    data = ora()
    assert data.counts["profiles"] == 10
    assert data.counts["rows_read"] == 10 * len(ALL_TERMS)
    assert gs.enriched_profiles(data, aerobe) == {"s1|e1|inc", "s2|e2|inc", "s3|e3|inc"}
    assert gs.enriched_profiles(data, facultative) == {"s2|e2|inc", "s5|e5|inc"}
    assert gs.enriched_profiles(data, anaerobe) == {"s1|e1|dec", "s3|e3|dec"}


def test_panel_counts_one_direction_and_applies_support() -> None:
    aerobe, facultative, _ = groups()
    table = gs.panel_table(ora(), aerobe, "inc")
    assert table.to_dict("records") == [
        {
            "group": "aerobe",
            "direction": "inc",
            "condition": "PD",
            "body_site": "Feces",
            "tested_profiles": 4,
            "tested_studies": 4,
            "enriched_profiles": 3,
            "enriched_studies": 3,
            "unenriched_profiles": 1,
        }
    ]
    # Two facultative hits in different pairs: neither reaches MIN_PROFILES
    assert gs.panel_table(ora(), facultative, "inc").empty


def test_combined_shares_pairs_across_groups() -> None:
    table = gs.combined_table(ora(), groups())
    assert list(table["group"]) == list(gs.GROUP_ORDER)
    assert set(zip(table["condition"], table["body_site"], strict=True)) == {("PD", "Feces")}
    by_group = table.set_index("group")
    assert by_group.loc["facultative", "enriched_inc_profiles"] == 1
    assert by_group.loc["anaerobe", "enriched_dec_profiles"] == 2
    assert (by_group["tested_profiles"] == 8).all()
    assert (
        by_group["enriched_inc_profiles"]
        + by_group["enriched_dec_profiles"]
        + by_group["unenriched_profiles"]
        == by_group["tested_profiles"]
    ).all()


def test_max_conditions_keeps_the_largest() -> None:
    many = [
        (f"s{c}{i}", f"e{c}{i}", "inc", f"C{c}", "Feces", {"METPO:1000602"})
        for c in range(3)
        for i in range(3 + c)
    ]
    aerobe = groups()[0]
    table = gs.panel_table(gs.ora_from_frames(*frames(many)), aerobe, "inc", max_conditions=2)
    assert list(table["condition"]) == ["C2", "C1"]


def test_sankey_links_skip_empty_bands() -> None:
    table = gs.panel_table(ora(), groups()[0], "inc")
    links = gs.sankey_links(table, gs.panel_bands("inc"))
    assert links.labels == ["PD<br>n=4", "Feces<br>n=4"]
    assert links.value == [3, 1]
    assert links.color == [gs.COLOR_INC, gs.COLOR_NONE]


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda t, e: (t, e.assign(host_species="Mus musculus")), "host other than"),
        (lambda t, e: (t, e.iloc[1:]), "no row in the experiments table"),
        (lambda t, e: (t, e.assign(body_site=" ")), "blank body_site"),
        (lambda t, e: (t.assign(is_significant="yes"), e), "is_significant holds"),
        (lambda t, e: (t.assign(inc_dec="up"), e), "unknown profile directions"),
    ],
)
def test_rejects_inputs_that_would_drop_profiles(
    change: Callable[[pd.DataFrame, pd.DataFrame], tuple[pd.DataFrame, pd.DataFrame]],
    message: str,
) -> None:
    table, experiments = change(*frames())
    with pytest.raises(ValueError, match=message):
        gs.ora_from_frames(table, experiments)


def test_untested_group_term_is_an_error() -> None:
    table, experiments = frames()
    data = gs.ora_from_frames(table[table["trait"] != FACULTATIVE_TRAIT_ID], experiments)
    with pytest.raises(ValueError, match="tests none of"):
        gs.enriched_profiles(data, groups()[1])


def test_thresholds_read_from_table_header(tmp_path: Path) -> None:
    path = tmp_path / "ranked.tsv"
    path.write_text("# Stat-Threshold: 0.001\n# Min-Fold: 1.5\nrank\n", encoding="utf-8")
    assert gs.read_thresholds(path) == {"q": "0.001", "fold": "1.5"}
    path.write_text("# Stat-Threshold: 0.001\nrank\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Min-Fold"):
        gs.read_thresholds(path)


def test_refuses_non_empty_output_dir(tmp_path: Path) -> None:
    (tmp_path / "old.png").write_bytes(b"x")
    assert gs.main(["--enrichment", str(tmp_path / "x.tsv"), "--output-dir", str(tmp_path)]) == 2
