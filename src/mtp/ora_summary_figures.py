"""ORA summary infographic and enrichment histograms: manuscript Figures 2B, 4A and 4B (#2599).

Ported from closed PR #315 (head d500113f), where scripts/generate_enrichment_summary.py drew
the ORA summary infographic and scripts/plot_enrichment_histograms.py drew the trait-frequency
and list-depth histograms the deck showed as slides 35, 80 and 76. The design is Ilyas's: the
top traits by enriched-list count, the mean enrichment depth per BugSigDB condition and per
body site, the trait-frequency histogram binned by each trait's enriched-list count, and the
list-depth histogram binned by each list's enriched traits, both split by signature direction
on a log scale. What changed:

* Input. The complete ranked ORA table (trait_enrichment_trait_study_pairs_ranked.tsv) and,
  beside it, experiments.tsv and taxa_trait_matrix_columns.tsv, read and checked as the
  oxygen-group Sankeys read them (mtp.guild_sankeys.load_ora): the rows must be the export the
  header records, every trait must be tested on every list, and a list with no experiment row,
  a non-human host or a blank condition or body site stops the run. PR #315 read the
  significant rows of trait_enrichment_results.tsv and BugSigDB's full_dump.csv.
* Panels. The infographic draws the three panels the manuscript caption describes: (A) the top
  traits by enriched-list count split by direction, (B) the mean enriched traits per list for
  BugSigDB conditions (diseases and other exposures) with at least 12 lists, each row noting
  its studies, and (C) the mean enrichments per list and the share of active lists for body
  sites with at least 20 lists. PR #315's panel C (calls per 100 reported samples on a body
  outline) and its text panel D are dropped; the caption's panel D, the cross-framing flow,
  comes from another analysis and is not drawn here.
* Labels. Trait names come from the column metadata through display_trait_label, so
  METPO:1000608 is "facultative (aerobe or anaerobe)" where its recorded members say so, and
  carbon-source traits read "<compound> (carbon source)". Written tables keep the trait ID
  beside its figure label.
* Histograms. PR #315 stacked the two directions on a log axis, where the upper segment's
  height is not its count; the directions are drawn side by side instead. Bins are whole
  numbers of equal width with labels that do not overlap ("1-12", "13-24"), not the rounded
  float edges PR #315 printed.
* Ties at a cut (the 10th trait, condition or body site) are all kept, and the figures and the
  provenance say how many were drawn.
* Provenance: code commit, input paths (relative to a declared root) and SHA-256s, thresholds,
  the counts each figure shows, and the output hashes, written last; outputs are drawn in a
  staging folder and moved in when the run ends.

The figures describe profile-level ORA calls (over-representation of KG-Microbe trait
annotations among the taxa a curated signature reports), not organism abundance, physiology
or a paired condition test.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import math
import shutil
import sys
import tempfile
import textwrap
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from mtp.condition_harmonization import condition_strata
from mtp.guild_sankeys import (
    COLUMN_METADATA_NAME,
    EXPERIMENTS_NAME,
    OraInput,
    check_complete,
    load_ora,
    portable_inputs,
    read_header,
    sha256,
    write_provenance,
)
from mtp.paths import DERIVED_DATA_DIR
from mtp.trait_guilds import DIRECTIONS
from mtp.trait_key_policy import display_trait_label, read_recorded_member_ids

DEFAULT_OUTPUT_DIR = DERIVED_DATA_DIR / "ora_summary_figures"
PROVENANCE_NAME = "ora_summary_figures_provenance.json"
# The names PR #315 drew them under, in their own folder
INFOGRAPHIC = "enrichment_infographic"
TRAIT_FREQUENCY = "trait_enrichment_x_histogram"
LIST_DEPTH = "profile_enrichment_y_histogram"
FIGURES = (INFOGRAPHIC, TRAIT_FREQUENCY, LIST_DEPTH)
TABLES = (
    "ora_summary_top_traits",
    "ora_summary_conditions",
    "ora_summary_body_sites",
    "trait_enrichment_frequency",
    "list_enrichment_depth",
    "trait_frequency_bins",
    "list_depth_bins",
)

# The manuscript caption's cuts (Figure 2B)
TOP_TRAITS = 10
TOP_GROUPS = 10
MIN_CONDITION_LISTS = 12
MIN_BODY_SITE_LISTS = 20
# PR #315's histogram resolution
BINS = 30

DIRECTION_WORDS = {"inc": "increased", "dec": "decreased"}
# The red and blue the oxygen-group Sankeys use for the two directions
DIRECTION_COLORS = {"inc": "#d62728", "dec": "#1f77b4"}
CARBON_SOURCE_PREDICATE = "uses as carbon source"
MEDIADIVE_PREFIX = "mediadive.medium:"
LABEL_WIDTH = 34
LE = "\N{LESS-THAN OR EQUAL TO}"
GE = "\N{GREATER-THAN OR EQUAL TO}"
TIMES = "\N{MULTIPLICATION SIGN}"


def trait_labels(column_metadata: Path, traits: Sequence[str]) -> dict[str, str]:
    """Figure label per tested trait: the KG node name, "(carbon source)" for carbon-source
    columns, passed through display_trait_label with the recorded members (#1250, #2300).

    Refuses a tested trait the metadata does not describe.
    """
    meta = pd.read_csv(column_metadata, sep="\t", dtype=str, keep_default_na=False)
    missing = {"column_id", "object_name", "predicate_name"}.difference(meta.columns)
    if missing:
        msg = f"{column_metadata} is missing {sorted(missing)}"
        raise ValueError(msg)
    rows = meta.drop_duplicates("column_id").set_index("column_id")
    unknown = sorted(set(traits).difference(rows.index))
    if unknown:
        msg = f"{len(unknown)} tested traits are not in {column_metadata}: {unknown[:5]}"
        raise ValueError(msg)
    members = read_recorded_member_ids(column_metadata)
    labels = {}
    for trait in traits:
        name = str(rows.at[trait, "object_name"]).replace("_", " ").strip() or trait
        if rows.at[trait, "predicate_name"] == CARBON_SOURCE_PREDICATE:
            name = f"{name} (carbon source)"
        labels[trait] = display_trait_label(trait, name, members.get(trait))
    return labels


def check_tests(ora: OraInput, header: Mapping[str, str]) -> None:
    """Refuse a table that is not every list tested on every trait, tests MediaDive media, or
    whose significant rows differ from the header's count: the figures report the tests as
    lists x traits and the calls as the header's hits."""
    check_complete(ora, header, ())
    lists = ora.counts["profiles"]
    short = {t: n for t, n in sorted(ora.tests_per_trait.items()) if n != lists}
    if short:
        shown = dict(list(short.items())[:5])
        msg = f"{len(short)} traits are not tested on all {lists:,} lists: {shown}"
        raise ValueError(msg)
    media = sorted(t for t in ora.tested_traits if t.startswith(MEDIADIVE_PREFIX))
    if media:
        msg = f"the ORA table tests {len(media)} MediaDive media, e.g. {media[:3]}"
        raise ValueError(msg)
    hits = header.get("Significant-Hits")
    if hits is not None and int(hits) != ora.counts["significant_rows"]:
        found = ora.counts["significant_rows"]
        msg = f"{found:,} significant rows; the header records {int(hits):,}"
        raise ValueError(msg)


def list_depth(ora: OraInput) -> pd.DataFrame:
    """One row per tested list: study, direction, condition, body site and enriched traits."""
    hits = ora.hits.groupby("profile_id")["trait"].nunique()
    lists = ora.profiles.copy()
    lists["enriched_traits"] = lists["profile_id"].map(hits).fillna(0).astype(int)
    return lists.sort_values("profile_id").reset_index(drop=True)


def trait_frequency(ora: OraInput, labels: Mapping[str, str]) -> pd.DataFrame:
    """One row per tested trait: its enriched increased, decreased and total lists."""
    direction = ora.profiles.set_index("profile_id")["inc_dec"]
    hits = ora.hits.drop_duplicates()
    hits = hits.assign(inc_dec=hits["profile_id"].map(direction))
    counts = hits.groupby(["trait", "inc_dec"]).size().unstack(fill_value=0)
    table = pd.DataFrame({"trait": sorted(ora.tested_traits)})
    for d in DIRECTIONS:
        column = counts[d] if d in counts.columns else pd.Series(dtype=int)
        table[f"{d}_lists"] = table["trait"].map(column).fillna(0).astype(int)
    table["enriched_lists"] = table["inc_lists"] + table["dec_lists"]
    table["label"] = table["trait"].map(labels)
    return table.sort_values(["enriched_lists", "trait"], ascending=[False, True]).reset_index(
        drop=True
    )


def top_with_ties(table: pd.DataFrame, column: str, n: int) -> pd.DataFrame:
    """The first n rows of a table already sorted by the column (descending), and every
    later row tied with the n-th."""
    if len(table) <= n:
        return table.copy()
    cut = table[column].iloc[n - 1]
    kept: pd.DataFrame = table.loc[table[column] >= cut].copy()
    return kept


def group_depth(lists: pd.DataFrame, by: str, min_lists: int) -> tuple[pd.DataFrame, int]:
    """Per value of the column with at least min_lists lists: lists, active lists, studies,
    and the mean enriched traits per list, split into the parts from increased and from
    decreased lists (which sum to the mean). Sorted by the mean; the second value is how many
    groups qualify."""
    frame = lists.assign(
        active=lists["enriched_traits"] > 0,
        inc_calls=lists["enriched_traits"].where(lists["inc_dec"] == "inc", 0),
        dec_calls=lists["enriched_traits"].where(lists["inc_dec"] == "dec", 0),
    )
    grouped = frame.groupby(by)
    table = pd.DataFrame(
        {
            "lists": grouped.size(),
            "active_lists": grouped["active"].sum(),
            "studies": grouped["study_id"].nunique(),
            "calls": grouped["enriched_traits"].sum(),
            "inc_calls": grouped["inc_calls"].sum(),
            "dec_calls": grouped["dec_calls"].sum(),
        }
    ).astype(int)
    table = table[table["lists"] >= min_lists].copy()
    table["mean_per_list"] = table["calls"] / table["lists"]
    table["inc_part"] = table["inc_calls"] / table["lists"]
    table["dec_part"] = table["dec_calls"] / table["lists"]
    table["active_share"] = table["active_lists"] / table["lists"]
    table = table.rename_axis(by).reset_index()
    table = table.sort_values(["mean_per_list", by], ascending=[False, True]).reset_index(drop=True)
    return table, len(table)


@dataclass(frozen=True)
class Bins:
    """Whole-number bins of equal width from 1 to the largest value; the last bin's label
    ends at the largest value, not past it (#2630)."""

    width: int
    lows: tuple[int, ...]
    largest: int

    @classmethod
    def cover(cls, largest: int, count: int = BINS) -> Bins:
        if largest < 1:
            msg = "nothing to bin: no value is at least 1"
            raise ValueError(msg)
        width = max(1, math.ceil(largest / count))
        return cls(width, tuple(range(1, largest + 1, width)), largest)

    def index(self, values: pd.Series) -> pd.Series:
        return (values - 1) // self.width

    def labels(self) -> list[str]:
        labels = []
        for low in self.lows:
            high = min(low + self.width - 1, self.largest)
            labels.append(str(low) if high == low else f"{low}\N{EN DASH}{high}")
        return labels


def per_bin(values: pd.Series, bins: int) -> list[int]:
    """A per-bin series as one whole number per bin, 0 where a bin is empty."""
    return [int(v) for v in values.reindex(range(bins), fill_value=0)]


def frequency_bins(frequency: pd.DataFrame) -> tuple[pd.DataFrame, Bins]:
    """Active traits binned by enriched-list count: traits, and the increased and decreased
    list x trait enrichments of the traits in each bin."""
    active = frequency[frequency["enriched_lists"] > 0]
    bins = Bins.cover(int(active["enriched_lists"].max()))
    grouped = active.assign(bin=bins.index(active["enriched_lists"])).groupby("bin")
    table = pd.DataFrame({"low": bins.lows, "label": bins.labels()})
    table["traits"] = per_bin(grouped.size(), len(table))
    for d in DIRECTIONS:
        table[f"{d}_calls"] = per_bin(grouped[f"{d}_lists"].sum(), len(table))
    return table, bins


def depth_bins(lists: pd.DataFrame) -> tuple[pd.DataFrame, Bins]:
    """Active lists binned by enriched traits, by direction."""
    active = lists[lists["enriched_traits"] > 0]
    bins = Bins.cover(int(active["enriched_traits"].max()))
    binned = active.assign(bin=bins.index(active["enriched_traits"]))
    counts = binned.groupby(["bin", "inc_dec"]).size().unstack(fill_value=0)
    table = pd.DataFrame({"low": bins.lows, "label": bins.labels()})
    for d in DIRECTIONS:
        column = counts[d] if d in counts.columns else pd.Series(dtype=int)
        table[f"{d}_lists"] = per_bin(column, len(table))
    return table, bins


@dataclass(frozen=True)
class Summary:
    """Every table the figures draw and the counts they print."""

    thresholds: dict[str, str]
    lists: pd.DataFrame
    frequency: pd.DataFrame
    top_traits: pd.DataFrame
    conditions: pd.DataFrame
    body_sites: pd.DataFrame
    frequency_bins: pd.DataFrame
    depth_bins: pd.DataFrame
    counts: dict[str, Any]


def summarize(ora: OraInput, header: Mapping[str, str], labels: Mapping[str, str]) -> Summary:
    """The figures' tables and counts, after checking the table is complete."""
    check_tests(ora, header)
    lists = list_depth(ora)
    frequency = trait_frequency(ora, labels)
    active_traits = frequency[frequency["enriched_lists"] > 0]
    top_traits = top_with_ties(active_traits, "enriched_lists", TOP_TRAITS)
    conditions_all, conditions_qualifying = group_depth(
        condition_strata(lists), "condition", MIN_CONDITION_LISTS
    )
    sites_all, sites_qualifying = group_depth(lists, "body_site", MIN_BODY_SITE_LISTS)
    conditions = top_with_ties(conditions_all, "mean_per_list", TOP_GROUPS)
    body_sites = top_with_ties(sites_all, "mean_per_list", TOP_GROUPS)
    f_bins, f_spec = frequency_bins(frequency)
    d_bins, d_spec = depth_bins(lists)
    active = lists[lists["enriched_traits"] > 0]
    calls = {d: int(lists.loc[lists["inc_dec"] == d, "enriched_traits"].sum()) for d in DIRECTIONS}
    traits = len(ora.tested_traits)
    counts: dict[str, Any] = {
        "tests": len(lists) * traits,
        "traits_tested": traits,
        "lists": len(lists),
        **{f"lists_{d}": int((lists["inc_dec"] == d).sum()) for d in DIRECTIONS},
        "studies": int(lists["study_id"].nunique()),
        "significant_calls": sum(calls.values()),
        **{f"calls_{d}": n for d, n in calls.items()},
        "active_lists": len(active),
        **{f"active_lists_{d}": int((active["inc_dec"] == d).sum()) for d in DIRECTIONS},
        "active_traits": len(active_traits),
        "max_lists_per_trait": int(frequency["enriched_lists"].max()),
        "max_traits_per_list": int(lists["enriched_traits"].max()),
        "figures": {
            INFOGRAPHIC: {
                "top_traits_drawn": len(top_traits),
                "conditions_qualifying": conditions_qualifying,
                "conditions_drawn": len(conditions),
                # Drawn rows that rest on a single study, which the figure notes per row (#2629)
                "conditions_single_study_drawn": int((conditions["studies"] == 1).sum()),
                "body_sites_qualifying": sites_qualifying,
                "body_sites_drawn": len(body_sites),
            },
            TRAIT_FREQUENCY: {"bins": len(f_bins), "bin_width": f_spec.width},
            LIST_DEPTH: {"bins": len(d_bins), "bin_width": d_spec.width},
        },
    }
    recorded = int(header["Total-Tests-Performed"])
    if counts["tests"] != recorded:
        msg = f"{counts['tests']:,} lists x traits; the header records {recorded:,} tests"
        raise ValueError(msg)
    return Summary(
        thresholds={"q": header["Stat-Threshold"], "fold": header["Min-Fold"]},
        lists=lists,
        frequency=frequency,
        top_traits=top_traits,
        conditions=conditions,
        body_sites=body_sites,
        frequency_bins=f_bins,
        depth_bins=d_bins,
        counts=counts,
    )


def log_axis_bottom(smallest: float) -> float:
    """Where a log axis for bars starts: half the power of ten at or below the smallest
    non-zero count, so a bar of that count, even of 1, has visible height (#2626)."""
    return float(10 ** math.floor(math.log10(smallest))) / 2


def plural(count: int, one: str, many: str) -> str:
    return f"{count:,} {one if count == 1 else many}"


def wrapped(label: str, width: int = LABEL_WIDTH) -> str:
    return "\n".join(textwrap.wrap(label, width)) or label


def threshold_text(summary: Summary) -> str:
    return f"BH q {LE} {summary.thresholds['q']}, fold {GE} {summary.thresholds['fold']}"


def _direction_legend(ax: Any) -> None:
    from matplotlib.patches import Patch

    ax.legend(
        handles=[
            Patch(color=DIRECTION_COLORS[d], label=f"{DIRECTION_WORDS[d]} signatures")
            for d in DIRECTIONS
        ],
        loc="lower right",
        frameon=False,
        fontsize=11,
    )


def _stacked_rows(
    ax: Any,
    labels: Sequence[str],
    parts: Mapping[str, Sequence[float]],
    notes: Sequence[str],
    headroom: float = 1.3,
) -> None:
    """Horizontal bars, first row on top, decreased then increased, each row noted at its end;
    headroom is the x range as a multiple of the longest bar, room for the notes."""
    y = list(range(len(labels)))[::-1]
    left = [0.0] * len(labels)
    for d in ("dec", "inc"):
        ax.barh(y, parts[d], left=left, color=DIRECTION_COLORS[d], height=0.72)
        left = [a + b for a, b in zip(left, parts[d], strict=True)]
    room = max(left) if left else 1.0
    for row, total, note in zip(y, left, notes, strict=True):
        ax.text(total + room * 0.015, row, note, va="center", fontsize=10.5)
    ax.set_yticks(y, [wrapped(label) for label in labels], fontsize=11)
    ax.set_xlim(0, room * headroom)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="x", labelsize=10.5)


def draw_infographic(summary: Summary, png: Path, svg: Path) -> None:
    """Figure 2B: panels A to C, with the totals in the header."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    c = summary.counts
    drawn = c["figures"][INFOGRAPHIC]
    fig = plt.figure(figsize=(25, 10.5))
    grid = fig.add_gridspec(1, 3, wspace=0.5, left=0.1, right=0.98, top=0.8, bottom=0.08)

    ax = fig.add_subplot(grid[0, 0])
    top = summary.top_traits
    _stacked_rows(
        ax,
        list(top["label"]),
        {d: list(top[f"{d}_lists"]) for d in DIRECTIONS},
        [f"{n:,}" for n in top["enriched_lists"]],
    )
    ax.set_xlabel("Enriched lists", fontsize=12)
    tied = "" if len(top) == TOP_TRAITS else f" ({len(top)} with ties)"
    ax.set_title(
        f"A. Top {TOP_TRAITS} traits by enriched-list count{tied}",
        fontsize=14,
        loc="left",
        fontweight="bold",
    )
    _direction_legend(ax)

    panels = (
        (
            summary.conditions,
            "condition",
            "conditions",
            MIN_CONDITION_LISTS,
            "B. Mean enriched traits",
        ),
        (summary.body_sites, "body_site", "body_sites", MIN_BODY_SITE_LISTS, "C. Mean enrichments"),
    )
    for column, (table, by, key, minimum, head) in enumerate(panels, start=1):
        ax = fig.add_subplot(grid[0, column])
        sizes = [
            f"{n:,} lists, {plural(s, 'study', 'studies')}"
            for n, s in zip(table["lists"], table["studies"], strict=True)
        ]
        if by == "body_site":
            sizes = [
                f"{share:.0%} active; {size}"
                for share, size in zip(table["active_share"], sizes, strict=True)
            ]
        parts = {d: list(table[f"{d}_part"]) for d in DIRECTIONS}
        _stacked_rows(ax, list(table[by]), parts, sizes, 1.55 if by == "body_site" else 1.45)
        ax.set_xlabel("Mean enriched traits per list (all lists)", fontsize=12)
        noun = "conditions" if by == "condition" else "body sites"
        active = "; active = lists with an enriched trait" if by == "body_site" else ""
        ax.set_title(
            f"{head} per list, {noun} with {GE} {minimum} lists\n"
            f"(top {drawn[key + '_drawn']} of {drawn[key + '_qualifying']}{active})",
            fontsize=14,
            loc="left",
            fontweight="bold",
        )

    fig.suptitle(
        f"Taxon-level ORA summary: {c['lists']:,} lists {TIMES} {c['traits_tested']} traits = "
        f"{c['tests']:,} tests ({threshold_text(summary)})",
        fontsize=19,
        fontweight="bold",
        x=0.02,
        ha="left",
        y=0.975,
    )
    fig.text(
        0.02,
        0.885,
        f"{c['significant_calls']:,} significant list {TIMES} trait calls "
        f"({c['calls_inc']:,} in increased, {c['calls_dec']:,} in decreased lists); "
        f"{c['active_lists']:,} of {c['lists']:,} lists from {c['studies']:,} studies have "
        f"{GE} 1 enriched trait.\nA list is one direction of one BugSigDB experiment. Calls "
        "record over-representation of KG-Microbe trait annotations among the reported taxa, "
        "not abundance.",
        fontsize=13,
        ha="left",
        va="center",
    )
    fig.savefig(png, dpi=200, bbox_inches="tight")
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)


def _histogram(
    table: pd.DataFrame,
    columns: Mapping[str, str],
    text: tuple[str, str, str, str],
    png: Path,
    svg: Path,
) -> None:
    """Side-by-side direction bars per bin on a log axis; text is title, subtitle, x and y
    labels."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, NullFormatter

    title, subtitle, xlabel, ylabel = text
    fig, ax = plt.subplots(figsize=(14, 7.5))
    x = list(range(len(table)))
    for offset, d in ((-0.2, "inc"), (0.2, "dec")):
        ax.bar(
            [i + offset for i in x],
            table[columns[d]],
            width=0.4,
            color=DIRECTION_COLORS[d],
            label=f"{DIRECTION_WORDS[d]} signatures",
        )
    ax.set_yscale("log")
    # Whole-number tick labels; the axis starts below the smallest count (#2626)
    smallest = min(v for d in DIRECTIONS for v in table[columns[d]] if v > 0)
    ax.set_ylim(bottom=log_axis_bottom(smallest))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _pos: f"{v:,.0f}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks(x, list(table["label"]), rotation=55, ha="right", fontsize=10)
    ax.set_xlim(-0.7, len(table) - 0.3)
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.grid(axis="y", which="major", alpha=0.3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=11)
    ax.set_title(f"{title}\n{subtitle}", fontsize=13, loc="left")
    fig.savefig(png, dpi=200, bbox_inches="tight")
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)


def draw_trait_frequency(summary: Summary, png: Path, svg: Path) -> None:
    """Figure 4A."""
    c = summary.counts
    width = c["figures"][TRAIT_FREQUENCY]["bin_width"]
    text = (
        f"Trait enrichment frequency: {c['active_traits']} of {c['traits_tested']} traits "
        f"enriched in {GE} 1 list",
        f"{c['significant_calls']:,} significant list {TIMES} trait enrichments "
        f"({threshold_text(summary)}; {c['tests']:,} tests), binned by each trait's "
        f"enriched-list count ({width} lists per bin)",
        "Enriched lists per trait",
        f"List {TIMES} trait enrichments in the bin (log scale)",
    )
    _histogram(summary.frequency_bins, {d: f"{d}_calls" for d in DIRECTIONS}, text, png, svg)


def draw_list_depth(summary: Summary, png: Path, svg: Path) -> None:
    """Figure 4B."""
    c = summary.counts
    width = c["figures"][LIST_DEPTH]["bin_width"]
    text = (
        f"Taxon-list enrichment depth: {c['active_lists']:,} of {c['lists']:,} lists with "
        f"{GE} 1 enriched trait",
        f"Active lists ({c['active_lists_inc']:,} increased, {c['active_lists_dec']:,} "
        f"decreased) binned by enriched traits per list ({width} traits per bin; "
        f"{threshold_text(summary)})",
        "Enriched traits per list",
        "Lists (log scale)",
    )
    _histogram(summary.depth_bins, {d: f"{d}_lists" for d in DIRECTIONS}, text, png, svg)


DRAWERS: dict[str, Callable[[Summary, Path, Path], None]] = {
    INFOGRAPHIC: draw_infographic,
    TRAIT_FREQUENCY: draw_trait_frequency,
    LIST_DEPTH: draw_list_depth,
}


def tables(summary: Summary) -> dict[str, pd.DataFrame]:
    """The tables written beside the figures, by file stem."""
    return dict(
        zip(
            TABLES,
            (
                summary.top_traits,
                summary.conditions,
                summary.body_sites,
                summary.frequency,
                summary.lists.drop(columns="experiment_id"),
                summary.frequency_bins,
                summary.depth_bins,
            ),
            strict=True,
        )
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    parser.add_argument(
        "--enrichment",
        type=Path,
        required=True,
        help="Ranked ORA table (trait_enrichment_trait_study_pairs_ranked.tsv)",
    )
    parser.add_argument(
        "--experiments", type=Path, help=f"Default: {EXPERIMENTS_NAME} beside --enrichment"
    )
    parser.add_argument(
        "--column-metadata", type=Path, help=f"Default: {COLUMN_METADATA_NAME} beside --enrichment"
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--overwrite", action="store_true", help="Replace figures already in --output-dir"
    )
    parser.add_argument("--code-commit", default="", help="Supplied by the Justfile recipe")
    return parser


def _own(path: Path) -> bool:
    return path.is_file() and (
        path.name == PROVENANCE_NAME
        or (path.stem in FIGURES and path.suffix in {".png", ".svg"})
        or (path.stem in TABLES and path.suffix == ".tsv")
    )


def provenance_record(
    summary: Summary, code_commit: str, record: Path, inputs: Mapping[str, Path]
) -> dict[str, Any]:
    """Everything but the output hashes, which are added once the files are written."""
    return {
        "code_commit": code_commit,
        "script_sha256": sha256(Path(__file__).resolve()),
        **portable_inputs(record, inputs),
        "ora_thresholds": summary.thresholds,
        "selection": {
            "top_traits": TOP_TRAITS,
            "top_groups": TOP_GROUPS,
            "min_condition_lists": MIN_CONDITION_LISTS,
            "min_body_site_lists": MIN_BODY_SITE_LISTS,
            "bins": BINS,
        },
        "counts": summary.counts,
        "top_traits": [
            {
                "trait": str(row["trait"]),
                "label": str(row["label"]),
                "inc_lists": int(row["inc_lists"]),
                "dec_lists": int(row["dec_lists"]),
                "enriched_lists": int(row["enriched_lists"]),
            }
            for _, row in summary.top_traits.iterrows()
        ],
        "versions": {name: importlib.metadata.version(name) for name in ("matplotlib", "pandas")},
    }


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    enrichment: Path = args.enrichment
    experiments: Path = args.experiments or enrichment.with_name(EXPERIMENTS_NAME)
    column_metadata: Path = args.column_metadata or enrichment.with_name(COLUMN_METADATA_NAME)
    output_dir: Path = args.output_dir
    present = (
        [p for p in output_dir.iterdir() if p.name != ".DS_Store"] if output_dir.exists() else []
    )
    foreign = [p.name for p in present if not _own(p)]
    if foreign or (present and not args.overwrite):
        print(
            f"{output_dir} holds {sorted(p.name for p in present)}; pass --overwrite "
            "(only this module's files may be there)",
            file=sys.stderr,
        )
        return 2

    header = read_header(enrichment)
    ora = load_ora(enrichment, experiments)
    labels = trait_labels(column_metadata, sorted(ora.tested_traits))
    summary = summarize(ora, header, labels)
    provenance = provenance_record(
        summary,
        args.code_commit,
        output_dir / PROVENANCE_NAME,
        {"enrichment": enrichment, "experiments": experiments, "column_metadata": column_metadata},
    )

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{output_dir.name}.", suffix=".partial", dir=output_dir.parent)
    )
    try:
        written = []
        for name, table in tables(summary).items():
            table.to_csv(staging / f"{name}.tsv", sep="\t", index=False)
            written.append(staging / f"{name}.tsv")
        for stem, draw in DRAWERS.items():
            draw(summary, staging / f"{stem}.png", staging / f"{stem}.svg")
            written += [staging / f"{stem}.png", staging / f"{stem}.svg"]
        provenance["outputs"] = {p.name: sha256(p) for p in written}
        write_provenance(staging / PROVENANCE_NAME, provenance)
        output_dir.mkdir(parents=True, exist_ok=True)
        (output_dir / PROVENANCE_NAME).unlink(missing_ok=True)
        names = {p.name for p in staging.iterdir()}
        for path in staging.iterdir():
            if path.name != PROVENANCE_NAME:
                path.replace(output_dir / path.name)
        for path in output_dir.iterdir():
            if _own(path) and path.name not in names:
                path.unlink()
        (staging / PROVENANCE_NAME).replace(output_dir / PROVENANCE_NAME)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    for path in written:
        print(f"Wrote {output_dir / path.name}")
    print(f"Wrote {output_dir / PROVENANCE_NAME}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
