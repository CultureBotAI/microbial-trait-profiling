"""Six-trait ORA Sankeys: condition -> body-site group, one coloured lane per Table 1 trait (#2471).

Ported from closed PR #315's scripts/generate_six_trait_sankey.py (head d500113f), which drew the
September six-trait Sankeys the deck showed. The design is PR #315's (Ilyas): the body-site
display groups, the stacked Bezier ribbons, the trait colours, and the support thresholds
(at least 2 profiles from at least 1 study per link, the 25 conditions with the most
support). What changed:

* Labels. Trait names come from the column metadata through ``display_trait_label``, so
  METPO:1000608 is "facultative (aerobe or anaerobe)", as on the plates and the oxygen-group
  Sankeys, not "facultatively aerobic".
* Input. The complete ranked ORA table, checked as the oxygen-group Sankeys check it; a link
  counts a profile only when its ORA call is significant (``is_significant``). PR #315 read
  the same calls from ``trait_enrichment_results.tsv``.
* Wording. PR #315's text spoke of "positive-z profiles" and a "z <= 0 background"; the
  ribbons are ORA-enriched profiles and the grey margin was only an outline, so both are
  described as what they are. The width legend is drawn at the widths the ribbons use.
* Shade. PR #315 shaded each ribbon by the mean z-equivalent of its ORA p-values,
  sqrt(2 ln 1/p), capped at 3.5, on a 0-2.9 colour bar. Every significant call has p below
  5e-5, so every ribbon saturated and the bars encoded nothing; ribbons are now drawn in their
  trait's colour, with a plain colour key (#2527). The z-equivalent stays in the link tables.
* Ties. PR #315 cut at 25 conditions with an unstable sort; here conditions tied with the
  25th are all kept, and the figure and provenance say how many were drawn (#2528).
* Dropped from PR #315: its command-line options (direction, thresholds, condition cap), its
  fallback to full_dump.csv when experiments.tsv is missing, the background-universe ("M")
  footer line, and the trunk wording of its legend. Rows PR #315 dropped silently (no
  experiment metadata, blank body site) now stop the run, as in the oxygen-group Sankeys.
* Provenance: code commit, input paths and SHA-256s, thresholds, labels, counts and output
  hashes, written last; outputs are drawn in a staging folder and moved in when the run ends.

The figures describe profile-level ORA calls on curated taxon signatures, not organism
abundance or physiology.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import math
import shutil
import sys
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from mtp.condition_harmonization import condition_strata
from mtp.guild_sankeys import (
    COLUMN_METADATA_NAME,
    EXPERIMENTS_NAME,
    OxygenGroup,
    check_complete,
    load_ora,
    portable_inputs,
    read_header,
    read_term_names,
    sha256,
    write_provenance,
)
from mtp.paths import DERIVED_DATA_DIR
from mtp.trait_guilds import column_term_id
from mtp.trait_key_policy import display_trait_label, read_recorded_member_ids

DEFAULT_OUTPUT_DIR = DERIVED_DATA_DIR / "six_trait_sankeys"
PROVENANCE_NAME = "six_trait_sankeys_provenance.json"
OUTPUT_PREFIX = "six_trait_sankey_"
DIRECTION_WORDS = {"inc": "increased", "dec": "decreased"}

# PR #315's six traits and colours, in its order
TRAITS: tuple[tuple[str, str], ...] = (
    ("METPO:1000608", "#1f77b4"),
    ("METPO:2000103|GO:0030245", "#d95f02"),
    ("METPO:1000668", "#2ca02c"),
    ("METPO:1000683", "#e377c2"),
    ("METPO:2000103|pathways:arsenate_reduction", "#e6ab02"),
    ("METPO:1000623", "#9467bd"),
)
MIN_PROFILES = 2
MIN_STUDIES = 1
MAX_CONDITIONS = 25
Z_CAP = 3.5

# PR #315's body-site display groups, matched on the longest key contained in the site
BODY_SITE_MAP = {
    "feces": "Feces",
    "stool": "Feces",
    "saliva": "Oral cavity /\ndental",
    "oral cavity": "Oral cavity /\ndental",
    "tongue": "Oral cavity /\ndental",
    "dental plaque": "Oral cavity /\ndental",
    "supragingival plaque": "Oral cavity /\ndental",
    "subgingival": "Oral cavity /\ndental",
    "oropharynx": "Oral cavity /\ndental",
    "pharynx": "Oral cavity /\ndental",
    "gingival sulcus": "Oral cavity /\ndental",
    "vagina": "Vaginal /\nreproductive",
    "cervix": "Vaginal /\nreproductive",
    "cervicovaginal": "Vaginal /\nreproductive",
    "endometrium": "Vaginal /\nreproductive",
    "semen": "Vaginal /\nreproductive",
    "penis": "Vaginal /\nreproductive",
    "nasal cavity": "Upper airway /\nnasal",
    "nasopharynx": "Upper airway /\nnasal",
    "throat": "Upper airway /\nnasal",
    "nose": "Upper airway /\nnasal",
    "upper respiratory tract": "Upper airway /\nnasal",
    "colon": "Lower GI tract",
    "duodenum": "Lower GI tract",
    "ileum": "Lower GI tract",
    "rectum": "Lower GI tract",
    "intestine": "Lower GI tract",
    "cecum": "Lower GI tract",
    "small intestine": "Lower GI tract",
    "stomach": "Stomach /\nesophagus",
    "mucosa of body of stomach": "Stomach /\nesophagus",
    "gastric mucosa": "Stomach /\nesophagus",
    "esophagus": "Stomach /\nesophagus",
    "eye": "Ocular / eye",
    "conjunctiva": "Ocular / eye",
    "tear film": "Ocular / eye",
    "ocular surface": "Ocular / eye",
    "meconium": "Birth-associated\nsamples",
    "placenta": "Birth-associated\nsamples",
    "amniotic fluid": "Birth-associated\nsamples",
    "breast milk": "Birth-associated\nsamples",
    "cord blood": "Birth-associated\nsamples",
    "lung": "Lower airway /\nlung",
    "bronchus": "Lower airway /\nlung",
    "lower respiratory tract": "Lower airway /\nlung",
    "sputum": "Lower airway /\nlung",
    "skin": "Skin",
    "scalp": "Skin",
    "forehead": "Skin",
    "colonic mucosa": "Intestinal / GI\nmucosa",
    "duodenal mucosa": "Intestinal / GI\nmucosa",
    "intestinal mucosa": "Intestinal / GI\nmucosa",
}


def display_site(raw_site: str) -> str:
    """PR #315's grouping: the group of the longest key the site contains, else the site."""
    lower = raw_site.strip().lower()
    for key in sorted(BODY_SITE_MAP, key=len, reverse=True):
        if key in lower:
            return BODY_SITE_MAP[key]
    return raw_site.strip()


@dataclass(frozen=True)
class Trait:
    column: str
    label: str
    color: str


def six_traits(
    member_ids_by_trait: Mapping[str, Sequence[str] | str], term_names: Mapping[str, str]
) -> tuple[Trait, ...]:
    """The six traits with the labels the tables and plates use."""
    found = []
    for column, color in TRAITS:
        term = column_term_id(column)
        name = term_names.get(term, term)
        # PR #315 showed "arsenate_reduction" as "arsenate reduction"
        label = display_trait_label(term, name, member_ids_by_trait.get(term)).replace("_", " ")
        found.append(Trait(column=column, label=label, color=color))
    return tuple(found)


def z_equivalent(p_values: pd.Series) -> pd.Series:
    """sqrt(2 ln(1/p)), capped: PR #315's z-equivalent of an ORA p-value, kept in the link
    tables as mean_z; it no longer shades the ribbons (#2527)."""
    clamped = p_values.astype(float).clip(lower=1e-15, upper=1.0)
    z = np.sqrt(np.clip(2 * np.log(1.0 / clamped.to_numpy()), 0.0, None))
    return pd.Series(z, index=p_values.index).clip(0.0, Z_CAP)


def significant_calls(
    enrichment: Path, experiments: Path, traits: Sequence[Trait]
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Significant ORA calls for the six traits, with condition, display site and z-equivalent.

    The table is checked as the oxygen-group Sankeys check it: complete upper-tail export,
    every profile joined to a human experiment with a condition and body site, every trait
    tested on every profile.
    """
    header = read_header(enrichment)
    ora = load_ora(enrichment, experiments)
    check_complete(ora, header, [OxygenGroup(t.column, t.label, (t.column,)) for t in traits])
    calls = pd.read_csv(
        enrichment,
        sep="\t",
        comment="#",
        usecols=["profile_id", "trait", "p_value", "is_significant"],
        dtype=str,
        keep_default_na=False,
    )
    calls = calls[
        (calls["is_significant"] == "True") & calls["trait"].isin([t.column for t in traits])
    ]
    calls = calls.merge(ora.profiles, on="profile_id", how="left", validate="many_to_one")
    calls["display_site"] = calls["body_site"].map(display_site)
    calls["z"] = z_equivalent(calls["p_value"])
    counts = {**ora.counts, "six_trait_calls": len(calls)}
    return calls.reset_index(drop=True), counts


def link_table(
    calls: pd.DataFrame, direction: str, max_conditions: int | None = MAX_CONDITIONS
) -> pd.DataFrame:
    """One row per (condition, display site, trait) link with enough support, for the
    max_conditions conditions with the most supported profiles (PR #315's rule), keeping any
    condition tied with the last one kept (#2528)."""
    side = calls[calls["inc_dec"] == direction]
    links = (
        side.groupby(["condition", "display_site", "trait"])
        .agg(
            n_profiles=("profile_id", "nunique"),
            n_studies=("study_id", "nunique"),
            mean_z=("z", "mean"),
        )
        .reset_index()
    )
    links = links[(links["n_profiles"] >= MIN_PROFILES) & (links["n_studies"] >= MIN_STUDIES)]
    totals = links.groupby("condition")["n_profiles"].sum()
    order = sorted(totals.index, key=lambda c: (-int(totals[c]), c))
    if max_conditions is not None and len(order) > max_conditions:
        # Conditions tied with the last one kept are kept too (#2528)
        floor = int(totals[order[max_conditions - 1]])
        order = [c for c in order if int(totals[c]) >= floor]
    links = links[links["condition"].isin(order)].copy()
    rank = {c: i for i, c in enumerate(order)}
    links["_r"] = links["condition"].map(rank)
    return (
        links.sort_values(["_r", "display_site", "trait"]).drop(columns="_r").reset_index(drop=True)
    )


def ribbon_width(n_profiles: float) -> float:
    """PR #315's ribbon width for a link of n profiles, in plot units."""
    return float(np.clip(0.04 + 0.035 * np.sqrt(n_profiles), 0.05, 0.55))


# The figure fills the slide's figure area, the oxygen-group Sankey's 2100 x 1100 shape, with
# one-line labels in larger text; the per-node counts go to the provenance (#2533)
FIGSIZE = (21.0, 11.0)
TITLE_FONT = 21.0
NOTE_FONT = 13.0
HEADER_FONT = 15.0
LABEL_FONT = 15.0
LEGEND_FONT = 14.0
# Plot units (0-100 on each axis) for the condition column, the body-site column, the node
# width, the band the stacks fill and the least room a condition label needs
X_CONDITION, X_SITE, NODE_WIDTH = 31.0, 63.0, 1.0
TOP, BOTTOM = 83.0, 3.0
LABEL_ROOM = 2.2


def node_counts(links: pd.DataFrame) -> dict[str, dict[str, dict[str, int]]]:
    """Each drawn node's links, distinct traits and enriched-profile memberships, which the
    figure no longer prints beside its label (#2533)."""
    return {
        kind: {
            str(name): {
                "links": len(part),
                "traits": int(part["trait"].nunique()),
                "memberships": int(part["n_profiles"].sum()),
            }
            for name, part in links.groupby(column, sort=False)
        }
        for kind, column in (("conditions", "condition"), ("display_sites", "display_site"))
    }


def stack_scale(links: pd.DataFrame, n_conditions: int, n_sites: int) -> float:
    """The factor from ribbon_width's units to plot units: as large as lets every condition's
    stack sit in its row with room between rows, and the body-site stacks fit the band with
    a label's room between them (#2533)."""
    band = TOP - BOTTOM
    row = band / n_conditions
    widest = float(links.groupby("condition")["width"].sum().max())
    total = float(links["width"].sum())
    by_condition = 0.8 * row / widest
    by_site = (band - LABEL_ROOM * max(n_sites - 1, 0)) / total
    return max(min(by_condition, by_site), 0.0)


def shared_layout(tables: Sequence[pd.DataFrame]) -> tuple[float, list[int]]:
    """One ribbon scale for the increased and decreased figures, so a width means the same
    number of profiles on both slides, and the width key's counts from the links drawn: the
    least, the most and their geometric mean (#2555)."""
    drawn = [table for table in tables if not table.empty]
    if not drawn:
        return 1.0, []
    scales = [
        stack_scale(
            table.assign(width=table["n_profiles"].map(ribbon_width)),
            table["condition"].nunique(),
            table["display_site"].nunique(),
        )
        for table in drawn
    ]
    counts = pd.concat([table["n_profiles"] for table in drawn])
    low, high = int(counts.min()), int(counts.max())
    return min(scales), sorted({low, round(math.sqrt(low * high)), high})


def fitted_font(extents: Sequence[tuple[float, float]], room: tuple[float, float]) -> float:
    """The factor that fits every label of a column, given each label's left and right
    edges and the column's room, both in pixels; 1 when all fit (#2558)."""
    left, right = room
    factor = 1.0
    for x0, x1 in extents:
        width = x1 - x0
        if width <= 0:
            continue
        if x0 < left:
            factor = min(factor, (x1 - left) / width)
        if x1 > right:
            factor = min(factor, (right - x0) / width)
    return max(factor, 0.1)


def draw(
    links: pd.DataFrame,
    traits: Sequence[Trait],
    direction: str,
    thresholds: Mapping[str, str],
    drawn_note: str,
    png: Path,
    svg: Path,
    scale: float | None = None,
    width_key: Sequence[int] | None = None,
) -> dict[str, float]:
    """PR #315's figure: conditions left, body-site groups right, stacked trait ribbons, in
    the slide's wide shape with the trait and width keys inside the figure (#2533). The
    ribbon scale and width key are shared by both figures when given (#2555). Returns the
    label sizes used, smaller than LABEL_FONT only when a name would not fit (#2558)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.patches as patches
    import matplotlib.pyplot as plt
    from matplotlib.path import Path as MplPath

    word = DIRECTION_WORDS[direction]
    fig = plt.figure(figsize=FIGSIZE, dpi=100)
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.text(
        1.0,
        98.8,
        f"Six Table 1 traits: ORA enrichment in {word} profiles, by condition and body site",
        fontsize=TITLE_FONT,
        fontweight="bold",
        color="#111111",
        va="top",
    )
    ax.text(
        1.0,
        95.4,
        f"Colour = trait; ribbon width = {word} profiles ORA-enriched for the trait "
        f"(BH q ≤ {thresholds['q']}, fold ≥ {thresholds['fold']}). {drawn_note}\n"
        f"Shown: the {MAX_CONDITIONS} conditions with the most supported profiles, and any "
        f"tied with the last; a link needs ≥ {MIN_PROFILES} enriched profiles from "
        f"≥ {MIN_STUDIES} study.\n"
        "Profile-level ORA: how often a signature's reported taxa carry the annotation "
        "relative to the background, not organism abundance, pathway activity or disease "
        "causation.",
        fontsize=NOTE_FONT,
        color="#333333",
        va="top",
        linespacing=1.35,
    )
    if links.empty:
        ax.text(50, 50, "No condition → body-site link passes support.", ha="center", fontsize=16)
        fig.savefig(png, dpi=200)
        fig.savefig(svg)
        plt.close(fig)
        return {"condition_font": LABEL_FONT, "site_font": LABEL_FONT}

    ax.text(
        X_CONDITION - 1.5, 85.4, "Condition", fontsize=HEADER_FONT, fontweight="bold", ha="right"
    )
    ax.text(X_SITE + 1.5, 85.4, "Body-site group", fontsize=HEADER_FONT, fontweight="bold")
    conditions = list(dict.fromkeys(links["condition"]))
    site_totals = links.groupby("display_site")["n_profiles"].sum()
    sites = sorted(site_totals.index, key=lambda s: (-int(site_totals[s]), s))
    links = links.copy()
    links["width"] = links["n_profiles"].map(ribbon_width)
    if scale is None:
        scale = stack_scale(links, len(conditions), len(sites))
    if width_key is None:
        width_key = shared_layout([links])[1]
    links["width"] = links["width"] * scale
    links["_id"] = range(len(links))
    links["c_idx"] = links["condition"].map({c: i for i, c in enumerate(conditions)})
    links["s_idx"] = links["display_site"].map({s: i for i, s in enumerate(sites)})
    cond_w = links.groupby("condition")["width"].sum()
    site_w = links.groupby("display_site")["width"].sum()
    row = (TOP - BOTTOM) / len(conditions)
    cond_y = {c: TOP - (i + 0.5) * row for i, c in enumerate(conditions)}
    # Body-site stacks are packed from the top with equal gaps, so the large fecal stack
    # does not crowd the others (#2533)
    gap = (TOP - BOTTOM - float(site_w.sum())) / max(len(sites) - 1, 1)
    site_y = {}
    cursor = TOP
    for site in sites:
        site_y[site] = cursor - float(site_w[site]) / 2
        cursor -= float(site_w[site]) + gap

    def stack(
        order: pd.DataFrame, key: str, centre: Mapping[str, float], total: pd.Series
    ) -> dict[int, tuple[float, float]]:
        cursor = {name: centre[name] + float(total[name]) / 2 for name in centre}
        bounds = {}
        for record in order.to_dict("records"):
            upper = cursor[record[key]]
            cursor[record[key]] = upper - float(record["width"])
            bounds[int(record["_id"])] = (upper - float(record["width"]), upper)
        return bounds

    at_cond = stack(
        links.sort_values(["c_idx", "s_idx", "n_profiles"], ascending=[True, True, False]),
        "condition",
        cond_y,
        cond_w,
    )
    at_site = stack(
        links.sort_values(["s_idx", "c_idx", "n_profiles"], ascending=[True, True, False]),
        "display_site",
        site_y,
        site_w,
    )
    colors = {t.column: t.color for t in traits}

    def node(x: float, y: float, height: float) -> None:
        ax.add_patch(
            patches.Rectangle(
                (x - NODE_WIDTH / 2, y - height / 2),
                NODE_WIDTH,
                height,
                facecolor="#e6e6e6",
                edgecolor="#555555",
                linewidth=0.8,
                zorder=10,
            )
        )

    labels: dict[str, list[Any]] = {"right": [], "left": []}
    for names, centre, widths, x, ha in (
        (conditions, cond_y, cond_w, X_CONDITION, "right"),
        (sites, site_y, site_w, X_SITE, "left"),
    ):
        for name in names:
            node(x, centre[name], max(float(widths[name]), 0.4))
            labels[ha].append(
                ax.text(
                    x - 1.5 if ha == "right" else x + 1.5,
                    centre[name],
                    name.replace(chr(10), " "),
                    ha=ha,
                    va="center",
                    fontsize=LABEL_FONT,
                )
            )
    # A name too long for its column is drawn smaller, with the rest of its column, rather
    # than cut at the canvas edge or run into the keys (#2558)
    x_key = 81.0
    canvas_right = ax.transData.transform((x_key - 1.0, 0.0))[0]
    fonts = {}
    for ha, room in (("right", (4.0, canvas_right)), ("left", (4.0, canvas_right))):
        extents = [(box.x0, box.x1) for box in (text.get_window_extent() for text in labels[ha])]
        fonts[ha] = LABEL_FONT * fitted_font(extents, room)
        for text in labels[ha]:
            text.set_fontsize(fonts[ha])

    def ribbon(x0: float, lo0: float, hi0: float, x1: float, lo1: float, hi1: float) -> Any:
        dx = (x1 - x0) * 0.5
        verts = [
            (x0, lo0),
            (x0 + dx, lo0),
            (x1 - dx, lo1),
            (x1, lo1),
            (x1, hi1),
            (x1 - dx, hi1),
            (x0 + dx, hi0),
            (x0, hi0),
            (x0, lo0),
        ]
        codes = [
            MplPath.MOVETO,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.LINETO,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.CLOSEPOLY,
        ]
        return MplPath(verts, codes)

    for record in links.to_dict("records"):
        lo0, hi0 = at_cond[int(record["_id"])]
        lo1, hi1 = at_site[int(record["_id"])]
        ax.add_patch(
            patches.PathPatch(
                ribbon(X_CONDITION + NODE_WIDTH / 2, lo0, hi0, X_SITE - NODE_WIDTH / 2, lo1, hi1),
                facecolor=colors[record["trait"]],
                edgecolor="none",
                alpha=0.85,
                zorder=4,
            )
        )

    # The keys sit inside the figure, right of the body-site labels (#2533). A plain colour
    # key: every significant call saturated PR #315's shade scale (#2527)
    ax.text(x_key, 85.4, "Trait", fontsize=HEADER_FONT, fontweight="bold")
    for i, trait in enumerate(traits):
        y = 81.0 - i * 4.2
        ax.add_patch(
            patches.Rectangle((x_key, y - 1.0), 1.6, 2.0, facecolor=trait.color, alpha=0.85)
        )
        ax.text(x_key + 2.2, y, trait.label, fontsize=LEGEND_FONT, va="center")
    y_width = 81.0 - len(traits) * 4.2 - 3.0
    ax.text(x_key, y_width, "Ribbon width", fontsize=HEADER_FONT, fontweight="bold")
    for i, n in enumerate(width_key):
        y = y_width - 4.5 - i * 4.0
        width = ribbon_width(n) * scale
        ax.add_patch(patches.Rectangle((x_key, y - width / 2), 3.0, width, facecolor="#555555"))
        ax.text(
            x_key + 3.8, y, f"{n} profile{'s' if n != 1 else ''}", va="center", fontsize=LEGEND_FONT
        )
    fig.savefig(png, dpi=200)
    fig.savefig(svg)
    plt.close(fig)
    return {"condition_font": fonts["right"], "site_font": fonts["left"]}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--enrichment", type=Path, required=True)
    parser.add_argument("--experiments", type=Path)
    parser.add_argument("--column-metadata", type=Path)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--code-commit", default="")
    return parser


def _own(path: Path) -> bool:
    return path.is_file() and (
        path.name == PROVENANCE_NAME
        or (path.name.startswith(OUTPUT_PREFIX) and path.suffix in {".png", ".svg", ".tsv"})
    )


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

    thresholds = {
        k: read_header(enrichment)[v] for k, v in (("q", "Stat-Threshold"), ("fold", "Min-Fold"))
    }
    traits = six_traits(read_recorded_member_ids(column_metadata), read_term_names(column_metadata))
    calls, counts = significant_calls(enrichment, experiments, traits)
    calls = condition_strata(calls)
    figures: dict[str, Any] = {}
    tables = {}
    for direction in DIRECTION_WORDS:
        drawn = link_table(calls, direction)
        passing = link_table(calls, direction, max_conditions=None)
        stem = f"{OUTPUT_PREFIX}{DIRECTION_WORDS[direction]}"
        tables[direction] = (stem, drawn)
        figures[stem] = {
            "links_passing": len(passing),
            "conditions_passing": int(passing["condition"].nunique()),
            "links": len(drawn),
            "conditions": int(drawn["condition"].nunique()),
            "display_sites": int(drawn["display_site"].nunique()),
            "memberships": int(drawn["n_profiles"].sum()),
            "fecal_memberships": int(
                drawn.loc[drawn["display_site"] == "Feces", "n_profiles"].sum()
            ),
            # What the figure printed beside each node before #2533
            "nodes": node_counts(drawn),
            "by_trait": {
                t.column: int(drawn.loc[drawn["trait"] == t.column, "n_profiles"].sum())
                for t in traits
            },
        }
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{output_dir.name}.", suffix=".partial", dir=output_dir.parent)
    )
    # One ribbon scale and width key for both figures (#2555)
    scale, width_key = shared_layout([drawn for _stem, drawn in tables.values()])
    try:
        written = []
        for direction, (stem, drawn) in tables.items():
            figure = figures[stem]
            note = (
                f"Drawn: {figure['links']} of {figure['links_passing']} links that pass support "
                f"({figure['conditions']} of {figure['conditions_passing']} conditions)."
            )
            drawn.to_csv(staging / f"{stem}_links.tsv", sep="\t", index=False)
            draw(
                drawn,
                traits,
                direction,
                thresholds,
                note,
                staging / f"{stem}.png",
                staging / f"{stem}.svg",
                scale=scale,
                width_key=width_key,
            )
            written += [
                staging / f"{stem}_links.tsv",
                staging / f"{stem}.png",
                staging / f"{stem}.svg",
            ]
        provenance = {
            "code_commit": args.code_commit,
            "script_sha256": sha256(Path(__file__).resolve()),
            **portable_inputs(
                output_dir / PROVENANCE_NAME,
                {
                    "enrichment": enrichment,
                    "experiments": experiments,
                    "column_metadata": column_metadata,
                },
            ),
            "ora_thresholds": thresholds,
            "support": {
                "min_profiles": MIN_PROFILES,
                "min_studies": MIN_STUDIES,
                "max_conditions": MAX_CONDITIONS,
            },
            "traits": [{"column": t.column, "label": t.label, "color": t.color} for t in traits],
            # Shared by both figures: plot units per ribbon_width unit, and the key (#2555)
            "layout": {"ribbon_scale": scale, "width_key": width_key},
            "counts": {"input": counts, "figures": figures},
            "outputs": {p.name: sha256(p) for p in written},
            "versions": {
                name: importlib.metadata.version(name) for name in ("matplotlib", "numpy", "pandas")
            },
        }
        write_provenance(staging / PROVENANCE_NAME, provenance)
        output_dir.mkdir(parents=True, exist_ok=True)
        (output_dir / PROVENANCE_NAME).unlink(missing_ok=True)
        names = {p.name for p in staging.iterdir()}
        for path in sorted(staging.iterdir(), key=lambda p: p.name == PROVENANCE_NAME):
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
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
