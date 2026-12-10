"""The ORA summary infographic and enrichment histograms (manuscript Figs 2B, 4A, 4B) (#2599)."""

from __future__ import annotations

import dataclasses
import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from mtp import guild_sankeys as gs
from mtp import ora_summary_figures as osf
from mtp.provenance_paths import resolve_reference
from mtp.trait_key_policy import FACULTATIVE_TRAIT_ID, FACULTATIVE_UNION_LABEL

CELLOBIOSE = "METPO:2000006|CHEBI:17057"
TRAITS = (FACULTATIVE_TRAIT_ID, CELLOBIOSE, "METPO:1000603")
UNION = ["METPO:1000605", FACULTATIVE_TRAIT_ID, "METPO:1000612"]
# (condition, body site) of each experiment; e0-e2 are hit, e3 is not
EXPERIMENTS = (("PD", "Feces"), ("PD", "Feces"), ("CRC", "Colon"), ("CRC", "Feces"))
# Significant calls: (experiment index, direction, trait)
HITS = (
    (0, "inc", FACULTATIVE_TRAIT_ID),
    (0, "inc", CELLOBIOSE),
    (1, "inc", FACULTATIVE_TRAIT_ID),
    (1, "dec", FACULTATIVE_TRAIT_ID),
    (2, "dec", CELLOBIOSE),
)


def _inputs(tmp_path: Path, *, drop_last_row: bool = False, hits: str | None = None) -> Path:
    rows = []
    for i, _ in enumerate(EXPERIMENTS):
        for direction in ("inc", "dec"):
            for trait in TRAITS:
                significant = (i, direction, trait) in HITS
                rows.append(
                    (
                        f"s{i}",
                        f"e{i}",
                        direction,
                        f"s{i}|e{i}|{direction}",
                        trait,
                        str(significant),
                    )
                )
    table = pd.DataFrame(rows, columns=[*gs.ENRICHMENT_COLUMNS, gs.SIGNIFICANCE_COLUMN])
    exported = len(table)
    if drop_last_row:
        table = table.iloc[:-1]
    root = tmp_path / "in"
    root.mkdir(parents=True)
    ranked = root / "trait_enrichment_trait_study_pairs_ranked.tsv"
    header = (
        "# Tail: upper\n# Stat-Threshold: 0.001\n# Min-Fold: 1.5\n"
        f"# Total-Tests-Performed: {exported}\n# Exported-Rows: {exported}\n"
        f"# Significant-Hits: {hits if hits is not None else len(HITS)}\n"
    )
    ranked.write_text(header + table.to_csv(sep="\t", index=False), encoding="utf-8")
    pd.DataFrame(
        [
            (f"s{i}", f"e{i}", condition, site, "Homo sapiens")
            for i, (condition, site) in enumerate(EXPERIMENTS)
        ],
        columns=list(gs.EXPERIMENT_COLUMNS),
    ).to_csv(root / gs.EXPERIMENTS_NAME, sep="\t", index=False)
    meta = pd.DataFrame(
        [
            (FACULTATIVE_TRAIT_ID, "", "facultatively aerobic", json.dumps(UNION)),
            (CELLOBIOSE, "uses as carbon source", "cellobiose", json.dumps(["CHEBI:17057"])),
            ("METPO:1000603", "", "anaerobic", json.dumps(["METPO:1000603"])),
        ],
        columns=["column_id", "predicate_name", "object_name", "trait_member_ids_json"],
    )
    meta.to_csv(root / gs.COLUMN_METADATA_NAME, sep="\t", index=False)
    return ranked


def _summary(tmp_path: Path) -> osf.Summary:
    ranked = _inputs(tmp_path)
    ora = gs.load_ora(ranked, ranked.with_name(gs.EXPERIMENTS_NAME))
    labels = osf.trait_labels(ranked.with_name(gs.COLUMN_METADATA_NAME), sorted(ora.tested_traits))
    return osf.summarize(ora, gs.read_header(ranked), labels)


def test_labels_use_the_display_label_and_name_carbon_sources(tmp_path: Path) -> None:
    ranked = _inputs(tmp_path)
    labels = osf.trait_labels(ranked.with_name(gs.COLUMN_METADATA_NAME), list(TRAITS))
    assert labels[FACULTATIVE_TRAIT_ID] == FACULTATIVE_UNION_LABEL
    assert labels[CELLOBIOSE] == "cellobiose (carbon source)"
    assert labels["METPO:1000603"] == "anaerobic"
    with pytest.raises(ValueError, match="not in"):
        osf.trait_labels(ranked.with_name(gs.COLUMN_METADATA_NAME), ["METPO:9"])


def test_counts_are_lists_traits_and_calls(tmp_path: Path) -> None:
    summary = _summary(tmp_path)
    c = summary.counts
    assert c["lists"] == 8
    assert c["traits_tested"] == 3
    assert c["tests"] == 24
    assert c["significant_calls"] == 5
    assert (c["calls_inc"], c["calls_dec"]) == (3, 2)
    # s0|inc, s1|inc, s1|dec, s2|dec
    assert c["active_lists"] == 4
    assert (c["active_lists_inc"], c["active_lists_dec"]) == (2, 2)
    assert c["active_traits"] == 2
    frequency = summary.frequency.set_index("trait")
    assert frequency.at[FACULTATIVE_TRAIT_ID, "inc_lists"] == 2
    assert frequency.at[FACULTATIVE_TRAIT_ID, "dec_lists"] == 1
    assert frequency.loc["METPO:1000603", "enriched_lists"] == 0
    assert summary.top_traits["trait"].tolist() == [FACULTATIVE_TRAIT_ID, CELLOBIOSE]


def test_group_means_split_by_direction(tmp_path: Path) -> None:
    lists = _summary(tmp_path).lists
    table, qualifying = osf.group_depth(lists, "condition", 4)
    assert qualifying == 2
    pd_row = table.set_index("condition").loc["PD"]
    # PD: 4 lists, calls 2 + 1 (inc) and 1 (dec)
    assert pd_row["mean_per_list"] == pytest.approx(1.0)
    assert pd_row["inc_part"] + pd_row["dec_part"] == pytest.approx(pd_row["mean_per_list"])
    assert pd_row["active_share"] == pytest.approx(0.75)
    assert osf.group_depth(lists, "condition", 5)[1] == 0


def test_top_keeps_ties_at_the_cut() -> None:
    table = pd.DataFrame({"name": list("abcd"), "n": [5, 3, 3, 1]})
    assert osf.top_with_ties(table, "n", 2)["name"].tolist() == ["a", "b", "c"]
    assert osf.top_with_ties(table, "n", 9)["name"].tolist() == list("abcd")


def test_bins_are_whole_numbers_that_do_not_overlap() -> None:
    bins = osf.Bins.cover(61, 30)
    assert bins.width == 3
    assert bins.labels()[:2] == ["1\N{EN DASH}3", "4\N{EN DASH}6"]
    assert bins.lows[-1] == 61
    # The last label ends at the largest value, not the bin's full width (#2630)
    assert osf.Bins.cover(797, 30).labels()[-1] == "784\N{EN DASH}797"
    assert osf.Bins.cover(64, 30).labels()[-1] == "64"
    # A value equal to the largest falls in the last bin
    assert osf.Bins.cover(797, 30).index(pd.Series([797, 783, 784])).tolist() == [29, 28, 29]
    assert osf.Bins.cover(5, 30).labels() == ["1", "2", "3", "4", "5"]
    assert bins.index(pd.Series([1, 3, 4, 61])).tolist() == [0, 0, 1, 20]
    with pytest.raises(ValueError, match="nothing to bin"):
        osf.Bins.cover(0)


def test_histogram_bins_add_up(tmp_path: Path) -> None:
    summary = _summary(tmp_path)
    f = summary.frequency_bins
    assert int(f["inc_calls"].sum() + f["dec_calls"].sum()) == 5
    assert int(f["traits"].sum()) == 2
    d = summary.depth_bins
    assert int(d["inc_lists"].sum() + d["dec_lists"].sum()) == 4


def test_incomplete_tables_are_refused(tmp_path: Path) -> None:
    short = _inputs(tmp_path / "short", drop_last_row=True)
    ora = gs.load_ora(short, short.with_name(gs.EXPERIMENTS_NAME))
    with pytest.raises(ValueError, match="the header records"):
        osf.check_tests(ora, gs.read_header(short))
    miscounted = _inputs(tmp_path / "hits", hits="6")
    ora = gs.load_ora(miscounted, miscounted.with_name(gs.EXPERIMENTS_NAME))
    with pytest.raises(ValueError, match="significant rows"):
        osf.check_tests(ora, gs.read_header(miscounted))


def test_main_draws_figures_tables_and_provenance(tmp_path: Path) -> None:
    """A real render of all three figures, with the provenance the deck reads."""
    ranked = _inputs(tmp_path)
    out = tmp_path / "out"
    args = ["--enrichment", str(ranked), "--output-dir", str(out), "--code-commit", "c" * 40]
    assert osf.main(args) == 0
    record_path = out / osf.PROVENANCE_NAME
    record = json.loads(record_path.read_text(encoding="utf-8"))
    assert record["code_commit"] == "c" * 40
    # No absolute local path; each input resolves from the declared root (#2543)
    assert str(tmp_path) not in record_path.read_text(encoding="utf-8")
    assert (
        resolve_reference(
            record_path, record["inputs"]["enrichment"]["path"], path_basis=record["path_basis"]
        )
        == ranked.resolve()
    )
    assert record["counts"]["tests"] == 24
    assert record["top_traits"][0]["label"] == FACULTATIVE_UNION_LABEL
    assert record["ora_thresholds"] == {"q": "0.001", "fold": "1.5"}
    names = {p.name for p in out.iterdir()}
    assert set(record["outputs"]) | {osf.PROVENANCE_NAME} == names
    for stem in osf.FIGURES:
        assert (out / f"{stem}.png").stat().st_size > 0
    svg = (out / f"{osf.INFOGRAPHIC}.svg").read_text(encoding="utf-8")
    assert "Top 10 traits" in svg
    assert not [p for p in tmp_path.iterdir() if p.name.endswith(".partial")]
    assert osf.main(["--enrichment", str(ranked), "--output-dir", str(out)]) == 2
    (out / "notes.txt").write_text("keep", encoding="utf-8")
    assert osf.main([*args, "--overwrite"]) == 2


def test_log_axis_shows_a_count_of_one() -> None:
    """A bar of height 1 must rise above the axis floor (#2626)."""
    assert osf.log_axis_bottom(1) < 1
    assert osf.log_axis_bottom(250) < 250
    assert osf.log_axis_bottom(100) < 100


def test_rendered_histogram_draws_a_count_of_one(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """In a real render, the axis starts below 1, so a count-1 bin is not empty (#2626)."""
    import matplotlib.pyplot as plt

    summary = _summary(tmp_path)
    assert summary.depth_bins[["inc_lists", "dec_lists"]].to_numpy().min() == 0
    floors: list[float] = []
    real_close = plt.close

    def keep_floor(fig: Any = None) -> None:
        floors.append(fig.axes[0].get_ylim()[0])
        real_close(fig)

    monkeypatch.setattr(plt, "close", keep_floor)
    osf.draw_list_depth(summary, tmp_path / "d.png", tmp_path / "d.svg")
    assert floors
    assert floors[0] < 1


def test_mediadive_media_and_miscounted_tests_are_refused(tmp_path: Path) -> None:
    ranked = _inputs(tmp_path)
    ora = gs.load_ora(ranked, ranked.with_name(gs.EXPERIMENTS_NAME))
    header = gs.read_header(ranked)
    media = dataclasses.replace(ora, tested_traits=ora.tested_traits | {"mediadive.medium:J14"})
    with pytest.raises(ValueError, match="MediaDive media"):
        osf.check_tests(media, header)
    labels = osf.trait_labels(ranked.with_name(gs.COLUMN_METADATA_NAME), sorted(ora.tested_traits))
    with pytest.raises(ValueError, match="lists x traits"):
        osf.summarize(ora, {**header, "Total-Tests-Performed": "25", "Exported-Rows": "24"}, labels)
