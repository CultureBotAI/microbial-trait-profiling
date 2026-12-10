"""The six-trait ORA Sankeys' data step: traits, labels, calls and links (#2471).

Rendering runs through matplotlib and is checked by drawing the figures; these tests cover
what goes into them.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from mtp import guild_sankeys as gs
from mtp import six_trait_sankeys as st
from mtp.provenance_paths import resolve_reference
from mtp.trait_key_policy import FACULTATIVE_TRAIT_ID, FACULTATIVE_UNION_LABEL

NAMES = {
    FACULTATIVE_TRAIT_ID: "facultatively aerobic",
    "GO:0030245": "cellulose catabolic process",
    "METPO:1000668": "coccus shaped",
    "METPO:1000683": "sphere shaped",
    "pathways:arsenate_reduction": "arsenate_reduction",
    "METPO:1000623": "moderately halophilic",
}
UNION = {FACULTATIVE_TRAIT_ID: ("METPO:1000605", FACULTATIVE_TRAIT_ID, "METPO:1000612")}
COLUMNS = [column for column, _ in st.TRAITS]


def test_six_traits_use_the_table_labels() -> None:
    traits = st.six_traits(UNION, NAMES)
    assert [t.column for t in traits] == COLUMNS
    assert traits[0].label == FACULTATIVE_UNION_LABEL
    assert traits[4].label == "arsenate reduction"
    assert st.six_traits({}, NAMES)[0].label == "facultatively aerobic"


def test_display_sites_group_by_longest_key() -> None:
    assert st.display_site("Feces") == "Feces"
    assert st.display_site("Gastric mucosa") == "Stomach /\nesophagus"
    assert st.display_site("Colonic mucosa") == "Intestinal / GI\nmucosa"
    assert st.display_site("Blood") == "Blood"


def test_z_equivalent_is_capped() -> None:
    z = st.z_equivalent(pd.Series(["1.0", "1e-30"]))
    assert z.iloc[0] == 0.0
    assert z.iloc[1] == st.Z_CAP


def _calls(rows: list[tuple[str, str, str, str, str]]) -> pd.DataFrame:
    """(profile, study, direction, condition, trait) significant calls on Feces."""
    frame = pd.DataFrame(rows, columns=["profile_id", "study_id", "inc_dec", "condition", "trait"])
    frame["display_site"] = "Feces"
    frame["z"] = 1.0
    return frame


def test_links_need_support_and_keep_the_top_conditions() -> None:
    calls = _calls(
        [
            ("p1", "s1", "inc", "PD", COLUMNS[0]),
            ("p2", "s2", "inc", "PD", COLUMNS[0]),
            ("p3", "s3", "inc", "CRC", COLUMNS[1]),
            ("p4", "s4", "dec", "PD", COLUMNS[0]),
        ]
    )
    links = st.link_table(calls, "inc")
    assert links[["condition", "trait", "n_profiles"]].to_dict("records") == [
        {"condition": "PD", "trait": COLUMNS[0], "n_profiles": 2}
    ]
    many = _calls(
        [
            (f"p{c}{i}", f"s{c}{i}", "inc", f"C{c}", COLUMNS[0])
            for c in range(3)
            for i in range(2 + c)
        ]
    )
    assert list(st.link_table(many, "inc", max_conditions=2)["condition"]) == ["C2", "C1"]
    assert len(st.link_table(many, "inc", max_conditions=None)) == 3


def test_ribbon_width_is_bounded() -> None:
    assert st.ribbon_width(0) == pytest.approx(0.05)
    assert st.ribbon_width(10_000) == pytest.approx(0.55)
    assert st.ribbon_width(10) < st.ribbon_width(50)


def _inputs(tmp_path: Path) -> Path:
    rows, experiments = [], []
    for i in range(6):
        study, experiment = f"s{i}", f"e{i}"
        experiments.append((study, experiment, "PD" if i < 4 else "CRC", "Feces", "Homo sapiens"))
        for direction in ("inc", "dec"):
            for trait in COLUMNS:
                significant = direction == "inc" and trait in COLUMNS[:2]
                rows.append(
                    (
                        study,
                        experiment,
                        direction,
                        f"{study}|{experiment}|{direction}",
                        trait,
                        "1e-6" if significant else "0.5",
                        str(significant),
                    )
                )
    root = tmp_path / "in"
    root.mkdir()
    table = pd.DataFrame(rows, columns=[*gs.ENRICHMENT_COLUMNS, "p_value", gs.SIGNIFICANCE_COLUMN])
    ranked = root / "trait_enrichment_trait_study_pairs_ranked.tsv"
    header = (
        "# Tail: upper\n# Stat-Threshold: 0.001\n# Min-Fold: 1.5\n"
        f"# Total-Tests-Performed: {len(table)}\n# Exported-Rows: {len(table)}\n"
    )
    ranked.write_text(header + table.to_csv(sep="\t", index=False), encoding="utf-8")
    pd.DataFrame(experiments, columns=list(gs.EXPERIMENT_COLUMNS)).to_csv(
        root / gs.EXPERIMENTS_NAME, sep="\t", index=False
    )
    meta = ["column_id\tobject_id\tobject_name\ttrait_member_ids_json"]
    for column in COLUMNS:
        term = column.rsplit("|", 1)[-1]
        members = list(UNION.get(term, (term,)))
        meta.append(f"{column}\t{term}\t{NAMES[term]}\t{json.dumps(members)}")
    (root / gs.COLUMN_METADATA_NAME).write_text("\n".join(meta) + "\n", encoding="utf-8")
    return ranked


def test_main_writes_figures_links_and_provenance(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    drawn: list[str] = []
    layouts: list[tuple[object, object]] = []

    def fake(*args: object, **kwargs: object) -> dict[str, float]:
        note, png, svg = args[4], args[5], args[6]
        assert isinstance(note, str)
        assert isinstance(png, Path)
        assert isinstance(svg, Path)
        png.write_bytes(b"png")
        svg.write_bytes(b"svg")
        drawn.append(note)
        # Both figures get the same ribbon scale and width key (#2555)
        layouts.append((kwargs["scale"], kwargs["width_key"]))
        return {}

    monkeypatch.setattr(st, "draw", fake)
    ranked = _inputs(tmp_path)
    out = tmp_path / "out"
    assert (
        st.main(["--enrichment", str(ranked), "--output-dir", str(out), "--code-commit", "c" * 40])
        == 0
    )
    record = json.loads((out / st.PROVENANCE_NAME).read_text(encoding="utf-8"))
    assert record["code_commit"] == "c" * 40
    # No absolute local path; each input resolves from the declared root (#2543)
    assert str(tmp_path) not in (out / st.PROVENANCE_NAME).read_text(encoding="utf-8")
    assert (
        resolve_reference(
            out / st.PROVENANCE_NAME,
            record["inputs"]["enrichment"]["path"],
            path_basis=record["path_basis"],
        )
        == ranked.resolve()
    )
    assert record["traits"][0]["label"] == FACULTATIVE_UNION_LABEL
    increased = record["counts"]["figures"]["six_trait_sankey_increased"]
    assert increased["links"] == 4
    assert increased["memberships"] == 12
    assert len(set(map(repr, layouts))) == 1
    assert record["layout"] == {"ribbon_scale": layouts[0][0], "width_key": layouts[0][1]}
    # The per-node counts the figure no longer prints (#2533)
    nodes = increased["nodes"]
    assert sum(node["links"] for node in nodes["conditions"].values()) == 4
    assert sum(node["memberships"] for node in nodes["display_sites"].values()) == 12
    assert record["counts"]["figures"]["six_trait_sankey_decreased"]["links"] == 0
    assert drawn[0].startswith("Drawn: 4 of 4 links")
    assert set(record["outputs"]) | {st.PROVENANCE_NAME} == {p.name for p in out.iterdir()}
    assert not [p for p in tmp_path.iterdir() if p.name.endswith(".partial")]
    assert st.main(["--enrichment", str(ranked), "--output-dir", str(out)]) == 2
    (out / "notes.txt").write_text("keep", encoding="utf-8")
    assert st.main(["--enrichment", str(ranked), "--output-dir", str(out), "--overwrite"]) == 2


def test_conditions_tied_at_the_cut_are_kept() -> None:
    """A tie at the last place is not broken alphabetically (#2528)."""
    rows = [
        (f"p{c}{i}", f"s{c}{i}", "inc", c, COLUMNS[0])
        for c, n in (("A", 4), ("B", 2), ("C", 2))
        for i in range(n)
    ]
    links = st.link_table(_calls(rows), "inc", max_conditions=2)
    assert sorted(links["condition"]) == ["A", "B", "C"]


def test_draw_renders_the_merged_label_and_no_shade_scale(tmp_path: Path) -> None:
    """A real render: the key names the merged label, and no shade scale is claimed (#2527)."""
    traits = st.six_traits(UNION, NAMES)
    links = st.link_table(
        _calls([("p1", "s1", "inc", "PD", COLUMNS[0]), ("p2", "s2", "inc", "PD", COLUMNS[0])]),
        "inc",
    )
    png, svg = tmp_path / "f.png", tmp_path / "f.svg"
    st.draw(links, traits, "inc", {"q": "0.001", "fold": "1.5"}, "Drawn: 1 of 1 links", png, svg)
    text = svg.read_text(encoding="utf-8")
    assert png.stat().st_size > 0
    assert "facultative (aerobe or anaerobe)" in text
    assert "shade" not in text
    assert "z-equivalent" not in text


def test_draw_fills_the_slide_shape_with_one_line_labels(tmp_path: Path) -> None:
    """The figure has the slide's wide shape, and its node labels are names alone; the
    counts are in the provenance (#2533)."""
    traits = st.six_traits(UNION, NAMES)
    links = st.link_table(
        _calls([("p1", "s1", "inc", "PD", COLUMNS[0]), ("p2", "s2", "inc", "PD", COLUMNS[0])]),
        "inc",
    )
    png, svg = tmp_path / "f.png", tmp_path / "f.svg"
    st.draw(links, traits, "inc", {"q": "0.001", "fold": "1.5"}, "Drawn: 1 of 1 links", png, svg)
    header = png.read_bytes()[16:24]
    width, height = int.from_bytes(header[:4], "big"), int.from_bytes(header[4:], "big")
    assert (width, height) == (4200, 2200)
    text = svg.read_text(encoding="utf-8")
    assert "links=" not in text
    assert "traits=" not in text


def test_stack_scale_fits_rows_and_sites() -> None:
    """Every condition's stack fits its row, and the body-site stacks fit the band with a
    label's room between them (#2533)."""
    links = pd.DataFrame(
        {
            "condition": ["A", "A", "B", "C"],
            "display_site": ["Feces", "Feces", "Feces", "Oral"],
            "width": [0.5, 0.5, 0.2, 0.1],
        }
    )
    scale = st.stack_scale(links, n_conditions=3, n_sites=2)
    row = (st.TOP - st.BOTTOM) / 3
    assert 1.0 * scale <= 0.8 * row + 1e-9
    assert 1.3 * scale + st.LABEL_ROOM <= st.TOP - st.BOTTOM + 1e-9


def test_shared_layout_uses_one_scale_and_the_drawn_range() -> None:
    """The smaller of the two figures' scales serves both, and the width key spans the
    counts drawn (#2555)."""
    one = pd.DataFrame(
        {"condition": ["A", "B"], "display_site": ["Feces", "Oral"], "n_profiles": [2, 12]}
    )
    two = pd.DataFrame({"condition": ["A"], "display_site": ["Feces"], "n_profiles": [16]})
    scale, key = st.shared_layout([one, two, one.iloc[0:0]])
    sized = [t.assign(width=t["n_profiles"].map(st.ribbon_width)) for t in (one, two)]
    assert scale == min(st.stack_scale(sized[0], 2, 2), st.stack_scale(sized[1], 1, 1))
    assert key == [2, 6, 16]
    assert st.shared_layout([one.iloc[0:0]]) == (1.0, [])


def test_long_labels_shrink_to_fit() -> None:
    """A name that would leave the canvas or reach the keys is drawn smaller (#2558)."""
    assert st.fitted_font([(10.0, 200.0), (50.0, 200.0)], (4.0, 1000.0)) == 1.0
    assert st.fitted_font([(-96.0, 200.0)], (4.0, 1000.0)) == pytest.approx(196.0 / 296.0)
    assert st.fitted_font([(900.0, 1100.0)], (4.0, 1000.0)) == pytest.approx(0.5)


def test_draw_shrinks_a_long_condition_name(tmp_path: Path) -> None:
    """A real render with a 120-character condition: its column is drawn smaller, the other
    column is not (#2558)."""
    traits = st.six_traits(UNION, NAMES)
    long_name = "A very long condition name " * 4 + "end"
    links = st.link_table(
        _calls(
            [("p1", "s1", "inc", long_name, COLUMNS[0]), ("p2", "s2", "inc", long_name, COLUMNS[0])]
        ),
        "inc",
    )
    fonts = st.draw(
        links,
        traits,
        "inc",
        {"q": "0.001", "fold": "1.5"},
        "Drawn: 1 of 1 links",
        tmp_path / "f.png",
        tmp_path / "f.svg",
    )
    assert fonts["condition_font"] < st.LABEL_FONT
    assert fonts["site_font"] == st.LABEL_FONT
