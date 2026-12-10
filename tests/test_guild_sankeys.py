"""The oxygen-group Sankeys' data step: which groups, labels and profiles each panel draws (#2464).

Rendering is not tested here: CI installs no Chrome for kaleido (#2457); the images are
checked by rendering them.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from mtp import guild_sankeys as gs
from mtp.provenance_paths import resolve_reference
from mtp.trait_guilds import OXYGEN_GUILDS
from mtp.trait_key_policy import FACULTATIVE_TRAIT_ID, FACULTATIVE_UNION_LABEL

HEADER = (
    "# Tail: upper\n# Stat-Threshold: 0.001\n# Min-Fold: 1.5\n"
    "# Total-Tests-Performed: 50\n# Exported-Rows: 50\n"
)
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


def test_hiv_pairs_hold_hiv_vs_control_profiles_of_both_labels() -> None:
    """A CD4 comparison is tested and stays in the pooled profiles, but is in no pair (#2605)."""
    virus = "Human immunodeficiency virus"
    aerobic = {"METPO:1000602"}
    profiles = [
        ("bsdb:26962942", "bsdb:26962942-1", "inc", virus, "Feces", aerobic),
        ("bsdb:26962942", "bsdb:26962942-3", "inc", virus, "Feces", aerobic),
        ("bsdb:24451087", "bsdb:24451087-1", "inc", "HIV infection", "Feces", aerobic),
        ("bsdb:27477587", "bsdb:27477587-1", "inc", "HIV infection", "Feces", aerobic),
    ]
    data = gs.ora_from_frames(*frames(profiles))
    assert len(data.profiles) == 4
    table = gs.panel_table(data, groups()[0], "inc")
    assert table[["condition", "tested_profiles"]].to_numpy().tolist() == [["HIV infection", 3]]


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
    path.write_text(HEADER + "rank\n", encoding="utf-8")
    assert gs.read_thresholds(path) == {"q": "0.001", "fold": "1.5"}
    path.write_text("# Stat-Threshold: 0.001\nrank\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Min-Fold"):
        gs.read_thresholds(path)


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("# Tail: upper", "# Tail: lower", "lower-tail table"),
        ("# Exported-Rows: 50", "# Exported-Rows: 3", "exports 3 of 50 tests"),
    ],
)
def test_only_the_complete_enrichment_table_passes(
    tmp_path: Path, old: str, new: str, message: str
) -> None:
    """A depletion or discoveries-only export would corrupt every denominator (#2490)."""
    path = tmp_path / "ranked.tsv"
    path.write_text(HEADER.replace(old, new) + "rank\n", encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        gs.read_thresholds(path)


def test_refuses_non_empty_output_dir(tmp_path: Path) -> None:
    (tmp_path / "old.png").write_bytes(b"x")
    assert gs.main(["--enrichment", str(tmp_path / "x.tsv"), "--output-dir", str(tmp_path)]) == 2


def test_two_studies_are_needed_even_with_enough_profiles() -> None:
    """Three enriched profiles from one study do not pass support (MIN_STUDIES)."""
    one_study = [("s1", f"e{i}", "inc", "PD", "Feces", {"METPO:1000602"}) for i in range(4)]
    data = gs.ora_from_frames(*frames(one_study))
    assert gs.panel_table(data, groups()[0], "inc").empty
    assert gs.combined_table(data, groups()).empty


def test_untruncated_tables_keep_every_passing_pair() -> None:
    many = [
        (f"s{c}{i}", f"e{c}{i}", "inc", f"C{c}", "Feces", {"METPO:1000602"})
        for c in range(3)
        for i in range(3 + c)
    ]
    data = gs.ora_from_frames(*frames(many))
    aerobe = groups()[0]
    assert len(gs.panel_table(data, aerobe, "inc", max_conditions=None)) == 3
    assert len(gs.combined_table(data, groups(), max_conditions=1)) == len(gs.GROUP_ORDER)


def test_overlaps_count_profiles_in_several_groups() -> None:
    sets = {"a": {"p1", "p2"}, "b": {"p2", "p3"}, "c": {"p2"}}
    assert gs.overlaps(sets) == {"a+b": 1, "a+c": 1, "b+c": 1, "all": 1}


def _inputs(tmp_path: Path) -> list[str]:
    """The three input tables of the fixture corpus, as the recipe passes them."""
    table, experiments = frames()
    enrichment = tmp_path / "in" / "trait_enrichment_trait_study_pairs_ranked.tsv"
    enrichment.parent.mkdir()
    enrichment.write_text(
        HEADER.replace("50", str(len(table))) + table.to_csv(sep="\t", index=False),
        encoding="utf-8",
    )
    experiments.to_csv(enrichment.with_name(gs.EXPERIMENTS_NAME), sep="\t", index=False)
    rows = ["column_id\tobject_id\tobject_name\ttrait_member_ids_json"]
    for term, name in NAMES.items():
        members = UNION_MEMBERS.get(term, (term,))
        rows.append(f"{term}\t{term}\t{name}\t{json.dumps(list(members))}")
    enrichment.with_name(gs.COLUMN_METADATA_NAME).write_text(
        "\n".join(rows) + "\n", encoding="utf-8"
    )
    return ["--enrichment", str(enrichment)]


def _no_render(monkeypatch: pytest.MonkeyPatch) -> dict[str, str]:
    """Stub out kaleido: each figure file holds its own name; returns each figure's note."""
    notes: dict[str, str] = {}

    def fake(*args: Any) -> None:
        path = next(arg for arg in args if isinstance(arg, Path))
        path.write_bytes(path.name.encode())
        notes[path.name] = args[-1]

    monkeypatch.setattr(gs, "render_panel", fake)
    monkeypatch.setattr(gs, "render_combined", fake)
    return notes


def test_main_writes_figures_tables_and_provenance(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The provenance names the code commit, each input's path and SHA-256, the groups, what
    is drawn and what is not, and every output's hash (#2464, #2477, #2478, #2484)."""
    drawn = _no_render(monkeypatch)
    out = tmp_path / "out"
    args = [*_inputs(tmp_path), "--output-dir", str(out), "--code-commit", "c" * 40]
    assert gs.main(args) == 0
    assert len(drawn) == 7
    assert drawn["oxygen_guild_sankey_aerobe_inc.png"].startswith(
        "Drawn: 3 of 3 enriched increased profiles, in 1 of 1 pairs (1 of 1 conditions)"
    )
    assert drawn["oxygen_guild_sankey_combined.png"].startswith(
        "Drawn: 1 of 1 pairs (1 of 1 conditions) that pass support. Panels overlap"
    )
    assert not (tmp_path / ".out.partial").exists()
    record = json.loads((out / gs.PROVENANCE_NAME).read_text(encoding="utf-8"))
    assert record["code_commit"] == "c" * 40
    for name, file_name in (
        ("enrichment", "trait_enrichment_trait_study_pairs_ranked.tsv"),
        ("experiments", gs.EXPERIMENTS_NAME),
        ("column_metadata", gs.COLUMN_METADATA_NAME),
    ):
        path = tmp_path / "in" / file_name
        # Relative to a root declared beside the record, never absolute (#2543)
        assert record["inputs"][name] == {
            "path": f"in/{file_name}",
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }
        assert (
            resolve_reference(
                out / gs.PROVENANCE_NAME,
                record["inputs"][name]["path"],
                path_basis=record["path_basis"],
            )
            == path.resolve()
        )
    assert str(tmp_path) not in (out / gs.PROVENANCE_NAME).read_text(encoding="utf-8")
    assert record["ora_thresholds"] == {"q": "0.001", "fold": "1.5"}
    assert [g["label"] for g in record["groups"]][1] == FACULTATIVE_UNION_LABEL
    counts = record["counts"]
    assert counts["enriched_profiles"]["facultative"] == {"inc": 2, "dec": 0}
    assert counts["overlap"]["aerobe+facultative"] == 1
    aerobe_inc = counts["figures"]["oxygen_guild_sankey_aerobe_inc"]
    assert aerobe_inc["pairs"] == aerobe_inc["pairs_passing"] == 1
    assert aerobe_inc["enriched_profiles"] == 3
    assert counts["figures"]["oxygen_guild_sankey_facultative_inc"]["pairs"] == 0
    for name, digest in record["outputs"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    assert set(record["outputs"]) | {gs.PROVENANCE_NAME} == {p.name for p in out.iterdir()}


def test_overwrite_replaces_only_own_outputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--overwrite clears this module's earlier outputs, stale ones too, and refuses a folder
    holding anything else (#2480)."""
    _no_render(monkeypatch)
    out = tmp_path / "out"
    out.mkdir()
    stale = out / "oxygen_guild_sankey_retired_inc.png"
    stale.write_bytes(b"old")
    args = [*_inputs(tmp_path), "--output-dir", str(out)]
    assert gs.main(args) == 2
    assert gs.main([*args, "--overwrite"]) == 0
    assert not stale.exists()
    (out / "notes.txt").write_text("keep", encoding="utf-8")
    assert gs.main([*args, "--overwrite"]) == 2
    assert (out / gs.PROVENANCE_NAME).exists()


def test_failed_run_leaves_earlier_outputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Inputs are validated before anything in the folder is touched (#2480)."""
    _no_render(monkeypatch)
    out = tmp_path / "out"
    args = [*_inputs(tmp_path), "--output-dir", str(out)]
    assert gs.main(args) == 0
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    experiments = tmp_path / "in" / gs.EXPERIMENTS_NAME
    experiments.write_text(experiments.read_text(encoding="utf-8").replace("Homo sapiens", "Mus"))
    with pytest.raises(ValueError, match="host other than"):
        gs.main([*args, "--overwrite"])
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


def test_render_failure_leaves_earlier_outputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Figures are drawn in staging, so a failed drawing never empties the folder (#2485)."""
    _no_render(monkeypatch)
    out = tmp_path / "out"
    args = [*_inputs(tmp_path), "--output-dir", str(out)]
    assert gs.main(args) == 0
    before = {p.name: p.read_bytes() for p in out.iterdir()}

    def broken(*_args: Any) -> None:
        raise RuntimeError("kaleido failed")

    monkeypatch.setattr(gs, "render_combined", broken)
    with pytest.raises(RuntimeError, match="kaleido"):
        gs.main([*args, "--overwrite"])
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


def test_empty_panels_draw_a_note_not_a_sankey() -> None:
    """kaleido cannot export a Sankey with no links; an empty panel says why it is empty
    (#2485)."""
    aerobe, facultative, _ = groups()
    empty = gs.panel_table(ora(), facultative, "inc")
    assert empty.empty
    figure = gs.panel_figure(empty, facultative, "inc", {"q": "0.001", "fold": "1.5"})
    assert not [trace for trace in figure.data if trace.type == "sankey"]
    assert [a.text for a in figure.layout.annotations] == [gs.NO_PAIR_NOTE]
    drawn = gs.panel_figure(
        gs.panel_table(ora(), aerobe, "inc"), aerobe, "inc", {"q": "1", "fold": "1"}
    )
    assert [trace.type for trace in drawn.data] == ["sankey"]
    no_pairs = gs.combined_table(ora(), groups()).iloc[0:0]
    combined = gs.combined_figure(no_pairs, groups(), {"q": "0.001", "fold": "1.5"})
    assert not combined.data
    assert gs.NO_PAIR_NOTE in [a.text for a in combined.layout.annotations]


def test_output_folder_rules(tmp_path: Path) -> None:
    """Finder's .DS_Store is left alone; a directory is never this module's output (#2494)."""
    out = tmp_path / "out"
    out.mkdir()
    (out / ".DS_Store").write_bytes(b"finder")
    assert gs.output_dir_problem(out, overwrite=False) is None
    (out / "oxygen_guild_sankey_x.png").mkdir()
    problem = gs.output_dir_problem(out, overwrite=True)
    assert problem is not None
    assert "oxygen_guild_sankey_x.png" in problem


def test_conflicting_experiment_rows_are_an_error() -> None:
    table, experiments = frames()
    twin = experiments.iloc[[0]].assign(body_site="Saliva")
    with pytest.raises(ValueError, match="conflicting rows"):
        gs.ora_from_frames(table, pd.concat([experiments, twin]))
    # An exact duplicate row is not a conflict
    gs.ora_from_frames(table, pd.concat([experiments, experiments.iloc[[0]]]))


def test_staging_is_removed_after_a_failed_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A run that fails while drawing leaves no hidden staging folder behind (#2496), and a
    folder that only looks like staging is never touched (#2500)."""
    _no_render(monkeypatch)
    out = tmp_path / "out"
    mine = tmp_path / ".out.partial"
    mine.mkdir()
    (mine / "notes.txt").write_text("keep", encoding="utf-8")

    def broken(*_args: Any) -> None:
        raise RuntimeError("kaleido failed")

    monkeypatch.setattr(gs, "render_combined", broken)
    with pytest.raises(RuntimeError, match="kaleido"):
        gs.main([*_inputs(tmp_path), "--output-dir", str(out)])
    hidden = sorted(p.name for p in tmp_path.iterdir() if p.name.startswith("."))
    assert hidden == [".out.partial"]
    assert (mine / "notes.txt").read_text(encoding="utf-8") == "keep"
    assert not out.exists() or not any(out.iterdir())


def test_a_truncated_body_is_refused(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A copy that kept its header but lost rows fails, not draws smaller figures (#2497)."""
    _no_render(monkeypatch)
    args = _inputs(tmp_path)
    path = Path(args[1])
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    path.write_text("".join(lines[: -len(ALL_TERMS)]), encoding="utf-8")
    with pytest.raises(ValueError, match="rows; the header records"):
        gs.main([*args, "--output-dir", str(tmp_path / "out")])


def test_group_terms_must_be_tested_on_every_profile() -> None:
    table, experiments = frames()
    keep = ~((table["trait"] == "METPO:1000603") & (table["profile_id"] == "s1|e1|inc"))
    data = gs.ora_from_frames(table[keep], experiments)
    header = {"Exported-Rows": str(int(keep.sum()))}
    with pytest.raises(ValueError, match="not tested on all 10 profiles"):
        gs.check_complete(data, header, groups())
    gs.check_complete(ora(), {"Exported-Rows": str(len(table))}, groups())


def test_subtitle_lines_fit_the_panel() -> None:
    """At 11 px a 1,200-px panel holds about 190 characters a line; a longer one is clipped
    at the right edge (#2498)."""
    aerobe = groups()[0]
    note = (
        "Drawn: 1,000 of 1,000 enriched increased profiles, in 20 of 20 pairs (20 of 20 "
        "conditions) that pass support. A profile can be enriched for more than one group."
    )
    figure = gs.panel_figure(
        gs.panel_table(ora(), aerobe, "inc"), aerobe, "inc", {"q": "0.001", "fold": "1.5"}, note
    )
    text = figure.layout.title.text.split("<span", 1)[1].split(">", 1)[1]
    lines = text.removesuffix("</span>").split("<br>")
    assert max(len(line) for line in lines) <= 180


def _three_pairs() -> gs.OraInput:
    """Two conditions at two sites, enriched differently per group, so plotly's own layout
    would order the panels differently (#2505)."""
    rows = []
    for c, site, n, traits in (
        ("PD", "Feces", 6, {"METPO:1000603"}),
        ("CRC", "Feces", 4, {"METPO:1000602", FACULTATIVE_TRAIT_ID}),
        ("CRC", "Stomach", 3, {"METPO:1000602", "METPO:1000603", FACULTATIVE_TRAIT_ID}),
    ):
        for i in range(n):
            rows.append((f"s{c}{site}{i}", f"e{c}{site}{i}", "inc", c, site, traits))
    return gs.ora_from_frames(*frames(rows))


def test_every_panel_shares_one_layout_and_labels_once() -> None:
    """Conditions and body sites sit in the same rows in every panel; each is labelled once,
    conditions left of the first panel and sites right of the last (#2483, #2505)."""
    table = gs.combined_table(_three_pairs(), groups())
    figure = gs.combined_figure(table, groups(), {"q": "0.001", "fold": "1.5"})
    sankeys = [trace for trace in figure.data if trace.type == "sankey"]
    assert len(sankeys) == len(gs.GROUP_ORDER)
    assert all(trace.arrangement == "fixed" for trace in sankeys)
    assert len({tuple(trace.node.y) for trace in sankeys}) == 1
    assert all(set(trace.node.label) == {""} for trace in sankeys)
    texts = [a.text for a in figure.layout.annotations]
    assert texts.count("PD (n=6)") == 1
    assert texts.count("CRC (n=7)") == 1
    assert texts.count("Feces (n=10)") == 1
    assert texts.count("Stomach (n=3)") == 1
    by_text = {a.text: a for a in figure.layout.annotations}
    first, last = (
        gs.panel_domains(len(gs.GROUP_ORDER))[0],
        gs.panel_domains(len(gs.GROUP_ORDER))[-1],
    )
    assert by_text["PD (n=6)"].x < first[0]
    assert by_text["Feces (n=10)"].x > last[1]


def test_shared_layout_stacks_nodes_like_plotly() -> None:
    """Rows go top to bottom in table order without overlapping, sized by tested profiles."""
    part = gs.combined_table(_three_pairs(), groups())
    part = part[part["group"] == "aerobe"]
    layout = gs.shared_layout(part, plot_height=600.0, pad=10.0)
    assert layout.conditions == ["CRC", "PD"]
    assert layout.sites == ["Feces", "Stomach"]
    assert layout.condition_y == sorted(layout.condition_y)
    assert layout.site_y == sorted(layout.site_y)
    assert all(0.0 < y < 1.0 for y in layout.condition_y + layout.site_y)
    assert layout.condition_labels == ["CRC (n=7)", "PD (n=6)"]


def test_panel_titles_put_members_on_a_second_line() -> None:
    assert gs.panel_title("aerobe guild (aerobic, microaerophilic)") == (
        "aerobe guild<br>(aerobic, microaerophilic)"
    )
    assert gs.panel_title("anaerobe guild (anaerobic, obligately anaerobic)") == (
        "anaerobe guild<br>(anaerobic,<br>obligately anaerobic)"
    )
    assert (
        gs.panel_title("facultative (aerobe or anaerobe)") == "facultative<br>(aerobe or anaerobe)"
    )
    assert gs.panel_title("plain") == "plain"


def test_label_size_fits_the_closest_rows() -> None:
    """Labels shrink only as far as the closest adjacent rows need (#2508)."""
    assert gs.label_font([0.1, 0.5, 0.9], 600.0, 20) == 20
    assert gs.label_font([0.10, 0.12, 0.14], 600.0, 20) == 10
    assert gs.label_font([0.5], 600.0, 20) == 20


def test_a_panel_with_other_rows_is_refused() -> None:
    """Positions come from the first panel, so another panel's rows must match (#2510)."""
    table = gs.combined_table(_three_pairs(), groups())
    shuffled = table.copy()
    aerobe = shuffled["group"] == "aerobe"
    shuffled.loc[aerobe] = shuffled.loc[aerobe].iloc[::-1].to_numpy()
    with pytest.raises(ValueError, match="rows differ"):
        gs.combined_figure(shuffled, list(reversed(groups())), {"q": "0.001", "fold": "1.5"})
    missing = table.drop(table.index[(table["group"] == "anaerobe")][:1])
    with pytest.raises(ValueError, match="rows differ"):
        gs.combined_figure(missing, groups(), {"q": "0.001", "fold": "1.5"})


def test_layout_edge_cases_are_refused() -> None:
    """Zero panels, and more rows than the height holds with plotly's padding (#2514)."""
    with pytest.raises(ValueError, match="at least one panel"):
        gs.panel_domains(0)
    part = gs.combined_table(_three_pairs(), groups())
    part = part[part["group"] == "aerobe"]
    with pytest.raises(ValueError, match="do not fit"):
        gs.shared_layout(part, plot_height=5.0, pad=10.0)


def test_nodes_keep_hover_names() -> None:
    """Labels are drawn beside the panels, but hover still names each node (#2513)."""
    table = gs.combined_table(_three_pairs(), groups())
    figure = gs.combined_figure(table, groups(), {"q": "0.001", "fold": "1.5"})
    (first, *_) = [trace for trace in figure.data if trace.type == "sankey"]
    assert list(first.node.customdata) == ["CRC n=7", "PD n=6", "Feces n=10", "Stomach n=3"]
