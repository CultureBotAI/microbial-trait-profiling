"""Oxygen-group ORA Sankeys: condition -> body site, one panel per oxygen group (#2464).

Ported from closed PR #315's scripts/generate_guild_sankey.py (head d500113f), which drew
the September guild Sankeys. Three things changed on the way:

* The groups. PR #315 pooled METPO:1000608 with the aerobe terms into one
  "Facultative-Aerobe" guild. Since #2437/#2461 the merged facultative column
  (facultative_union_v1) is its own class with its own label, so the figures draw three
  panels from the definitions the tables and plates use: the aerobe and anaerobe guilds
  of ``mtp.trait_guilds.OXYGEN_GUILDS`` and the METPO:1000608 column on its own, labelled
  by ``display_trait_label`` from the recorded member IDs. ``OXYGEN_GUILDS`` itself is not
  extended: other outputs read it.
* Enrichment. The ranked ORA table exports every test, significant or not, and PR #315
  counted every exported row of a guild term as an enriched profile. Here a profile is
  enriched for a group when at least one of the group's terms has ``is_significant`` True.
* Denominators. The unenriched (gray) band of a single-direction figure counts that
  direction's tested profiles only.
* Support. PR #315's combined figure kept a pair when any guild and direction had at
  least MIN_PROFILES enriched profiles; here the combined figure also needs them from
  MIN_STUDIES studies, the rule its single-guild figures already used (#2479).

What is not drawn is counted in the provenance: each group's enriched profiles in all,
the pairs and conditions that pass the support threshold, and those drawn after the
top-MAX_CONDITIONS cut (#2477). The panels are not disjoint: one profile can be enriched
for more than one group, and the provenance records the overlaps (#2478).

The figures describe profile-level ORA calls on curated taxon signatures: how often the
taxa a signature reports carry a group's annotations relative to the background. They do
not measure organism abundance or physiology.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import itertools
import json
import shutil
import sys
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from mtp.condition_harmonization import condition_strata
from mtp.guild_maps import require_plotly
from mtp.paths import DERIVED_DATA_DIR
from mtp.provenance_paths import PortablePaths, assert_portable_text
from mtp.trait_guilds import DIRECTIONS, HUMAN_HOST_SPECIES, OXYGEN_GUILDS
from mtp.trait_key_policy import (
    FACULTATIVE_RAW_LABEL,
    FACULTATIVE_TRAIT_ID,
    display_trait_label,
    read_recorded_member_ids,
)

DEFAULT_OUTPUT_DIR = DERIVED_DATA_DIR / "guild_sankeys"
EXPERIMENTS_NAME = "experiments.tsv"
COLUMN_METADATA_NAME = "taxa_trait_matrix_columns.tsv"
PROVENANCE_NAME = "guild_sankeys_provenance.json"
COMBINED_STEM = "oxygen_guild_sankey_combined"

# Support a (condition, body site) pair needs before a figure draws it: enriched profiles
# from at least this many profiles and studies (PR #315's MIN_PROFILES and MIN_STUDIES).
MIN_PROFILES = 3
MIN_STUDIES = 2
# Conditions drawn per figure, the largest by tested profiles (PR #315's default).
MAX_CONDITIONS = 20

GROUP_ORDER = ("aerobe", "facultative", "anaerobe")
DIRECTION_WORDS = {"inc": "increased", "dec": "decreased"}

ENRICHMENT_COLUMNS = ("study_id", "experiment_id", "inc_dec", "profile_id", "trait")
SIGNIFICANCE_COLUMN = "is_significant"
EXPERIMENT_COLUMNS = ("study_id", "experiment_id", "condition", "body_site", "host_species")
PAIR = ["condition", "body_site"]

COLOR_INC = "rgba(214, 39, 40, 0.65)"
COLOR_DEC = "rgba(31, 119, 180, 0.65)"
COLOR_NONE = "rgba(180, 180, 180, 0.30)"
DIRECTION_COLORS = {"inc": COLOR_INC, "dec": COLOR_DEC}


@dataclass(frozen=True)
class OxygenGroup:
    """One panel: its key, display label and the trait columns it pools."""

    key: str
    label: str
    terms: tuple[str, ...]


def oxygen_groups(
    member_ids_by_trait: Mapping[str, Sequence[str] | str],
    term_names: Mapping[str, str],
) -> tuple[OxygenGroup, ...]:
    """The three panels, in GROUP_ORDER.

    The aerobe and anaerobe terms are OXYGEN_GUILDS'; the facultative panel is the
    METPO:1000608 column alone, labelled as the tables and plates label it.
    """

    def guild(key: str) -> OxygenGroup:
        terms = OXYGEN_GUILDS[key]
        names = ", ".join(term_names.get(term, term) for term in terms)
        return OxygenGroup(key, f"{key} guild ({names})", terms)

    facultative_label = display_trait_label(
        FACULTATIVE_TRAIT_ID,
        term_names.get(FACULTATIVE_TRAIT_ID, FACULTATIVE_RAW_LABEL),
        member_ids_by_trait.get(FACULTATIVE_TRAIT_ID),
    )
    groups = (
        guild("aerobe"),
        OxygenGroup("facultative", facultative_label, (FACULTATIVE_TRAIT_ID,)),
        guild("anaerobe"),
    )
    seen: dict[str, str] = {}
    for group in groups:
        for term in group.terms:
            if term in seen:
                msg = f"{term} is in both the {seen[term]} and {group.key} panels"
                raise ValueError(msg)
            seen[term] = group.key
    return groups


def read_term_names(column_metadata_path: Path) -> dict[str, str]:
    """object_id -> object_name: the raw KG-Microbe node names the matrix records."""
    with column_metadata_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = {"object_id", "object_name"}.difference(reader.fieldnames or [])
        if missing:
            msg = f"{column_metadata_path} is missing {sorted(missing)}"
            raise ValueError(msg)
        return {row["object_id"]: row["object_name"] for row in reader if row["object_id"]}


@dataclass(frozen=True)
class OraInput:
    """Every tested profile with its condition and body site, and the significant calls."""

    profiles: pd.DataFrame  # profile_id, study_id, experiment_id, inc_dec, condition, body_site
    hits: pd.DataFrame  # profile_id, trait: significant calls only
    tested_traits: frozenset[str]
    counts: dict[str, int]
    #: How many profiles each trait was tested on (#2497)
    tests_per_trait: Mapping[str, int] = field(default_factory=dict)


def load_ora(enrichment_path: Path, experiments_path: Path) -> OraInput:
    """Read the ranked ORA table and the experiments table; see ``ora_from_frames``."""
    table = pd.read_csv(
        enrichment_path,
        sep="\t",
        comment="#",
        usecols=[*ENRICHMENT_COLUMNS, SIGNIFICANCE_COLUMN],
        dtype=str,
        keep_default_na=False,
    )
    experiments = pd.read_csv(experiments_path, sep="\t", dtype=str, keep_default_na=False)
    return ora_from_frames(table, experiments)


def ora_from_frames(table: pd.DataFrame, experiments: pd.DataFrame) -> OraInput:
    """Join each tested profile to its experiment's condition and body site.

    Raises when a profile has no experiment row, a host other than human, a blank
    condition or body site, or an unknown direction, or when a significance flag is
    not True/False: each would otherwise drop or misfile profiles silently.
    """
    missing = set(EXPERIMENT_COLUMNS).difference(experiments.columns)
    if missing:
        msg = f"experiments table is missing {sorted(missing)}"
        raise ValueError(msg)
    flags = set(table[SIGNIFICANCE_COLUMN].unique())
    if not flags <= {"True", "False"}:
        msg = f"{SIGNIFICANCE_COLUMN} holds {sorted(flags - {'True', 'False'})}"
        raise ValueError(msg)
    directions = set(table["inc_dec"].unique())
    if not directions <= set(DIRECTIONS):
        msg = f"unknown profile directions {sorted(directions - set(DIRECTIONS))}"
        raise ValueError(msg)

    profiles = table[["profile_id", "study_id", "experiment_id", "inc_dec"]].drop_duplicates()
    if profiles["profile_id"].duplicated().any():
        msg = "a profile_id carries more than one study, experiment or direction"
        raise ValueError(msg)
    meta = experiments[list(EXPERIMENT_COLUMNS)].drop_duplicates()
    conflicting = meta.duplicated(["study_id", "experiment_id"], keep=False)
    if conflicting.any():
        rows = meta.loc[conflicting]
        keys = sorted(set(zip(rows["study_id"], rows["experiment_id"], strict=True)))
        msg = f"the experiments table gives conflicting rows for {keys[:5]} ({len(keys)} in all)"
        raise ValueError(msg)
    joined = profiles.merge(meta, on=["study_id", "experiment_id"], how="left", indicator=True)
    unmatched = int((joined["_merge"] != "both").sum())
    if unmatched:
        msg = f"{unmatched} profiles have no row in the experiments table"
        raise ValueError(msg)
    non_human = int((joined["host_species"].str.strip() != HUMAN_HOST_SPECIES).sum())
    if non_human:
        msg = f"{non_human} profiles have a host other than {HUMAN_HOST_SPECIES}"
        raise ValueError(msg)
    for column in PAIR:
        joined[column] = joined[column].str.strip()
        blank = int((joined[column] == "").sum())
        if blank:
            msg = f"{blank} profiles have a blank {column}"
            raise ValueError(msg)

    hits = table.loc[table[SIGNIFICANCE_COLUMN] == "True", ["profile_id", "trait"]]
    counts = {
        "rows_read": len(table),
        "significant_rows": len(hits),
        "profiles": len(joined),
        "studies": int(joined["study_id"].nunique()),
        **{f"profiles_{d}": int((joined["inc_dec"] == d).sum()) for d in DIRECTIONS},
    }
    return OraInput(
        profiles=joined[["profile_id", "study_id", "experiment_id", "inc_dec", *PAIR]].reset_index(
            drop=True
        ),
        hits=hits.reset_index(drop=True),
        tested_traits=frozenset(table["trait"].unique()),
        counts=counts,
        tests_per_trait={str(k): int(v) for k, v in table["trait"].value_counts().items()},
    )


def enriched_profiles(ora: OraInput, group: OxygenGroup) -> set[str]:
    """Profiles with a significant call on at least one of the group's terms."""
    untested = set(group.terms) - ora.tested_traits
    if untested:
        msg = f"{group.key}: the ORA table tests none of {sorted(untested)}"
        raise ValueError(msg)
    return set(ora.hits.loc[ora.hits["trait"].isin(group.terms), "profile_id"])


def _support(profiles: pd.DataFrame, prefix: str) -> pd.DataFrame:
    """Profiles and studies per (condition, body site), as <prefix>_profiles/_studies."""
    return (
        profiles.groupby(PAIR)
        .agg(
            **{
                f"{prefix}_profiles": ("profile_id", "nunique"),
                f"{prefix}_studies": ("study_id", "nunique"),
            }
        )
        .reset_index()
    )


def _qualifies(table: pd.DataFrame, prefix: str) -> pd.Series:
    return (table[f"{prefix}_profiles"] >= MIN_PROFILES) & (
        table[f"{prefix}_studies"] >= MIN_STUDIES
    )


def _top_conditions(table: pd.DataFrame, max_conditions: int | None) -> pd.DataFrame:
    """Keep the max_conditions conditions with the most tested profiles (all of them when
    None), ordered by tested profiles."""
    totals = table.groupby("condition")["tested_profiles"].sum()
    order = sorted(totals.index, key=lambda c: (-int(totals[c]), c))[:max_conditions]
    rank = {c: i for i, c in enumerate(order)}
    kept = table[table["condition"].isin(rank)].copy()
    kept["_rank"] = kept["condition"].map(rank)
    return kept.sort_values(["_rank", "body_site"]).drop(columns="_rank").reset_index(drop=True)


def panel_table(
    ora: OraInput, group: OxygenGroup, direction: str, max_conditions: int | None = MAX_CONDITIONS
) -> pd.DataFrame:
    """One group in one direction: per (condition, body site), tested profiles of that
    direction, enriched profiles and studies, and the unenriched remainder.

    A pair is drawn when its enriched profiles reach MIN_PROFILES from MIN_STUDIES studies.
    """
    profiles = condition_strata(ora.profiles)
    side = profiles[profiles["inc_dec"] == direction]
    enriched = side[side["profile_id"].isin(enriched_profiles(ora, group))]
    table = _support(side, "tested").merge(_support(enriched, "enriched"), on=PAIR, how="left")
    for column in ("enriched_profiles", "enriched_studies"):
        table[column] = table[column].fillna(0).astype(int)
    table = table[_qualifies(table, "enriched")].copy()
    table["unenriched_profiles"] = table["tested_profiles"] - table["enriched_profiles"]
    table.insert(0, "direction", direction)
    table.insert(0, "group", group.key)
    return _top_conditions(table, max_conditions)


def combined_table(
    ora: OraInput, groups: Sequence[OxygenGroup], max_conditions: int | None = MAX_CONDITIONS
) -> pd.DataFrame:
    """Every group on one shared set of (condition, body site) pairs.

    A pair is shared when any group reaches the support threshold in either direction.
    Per group and pair: tested profiles (both directions), enriched increased and
    decreased profiles, and the profiles enriched in neither.
    """
    profiles = condition_strata(ora.profiles)
    tested = _support(profiles, "tested")
    rows: list[pd.DataFrame] = []
    shared: set[tuple[str, str]] = set()
    for group in groups:
        enriched = profiles[profiles["profile_id"].isin(enriched_profiles(ora, group))]
        table = tested.copy()
        for direction in DIRECTIONS:
            side = _support(enriched[enriched["inc_dec"] == direction], f"enriched_{direction}")
            table = table.merge(side, on=PAIR, how="left")
            for stat in ("profiles", "studies"):
                column = f"enriched_{direction}_{stat}"
                table[column] = table[column].fillna(0).astype(int)
            hit = table[_qualifies(table, f"enriched_{direction}")]
            shared.update(zip(hit["condition"], hit["body_site"], strict=True))
        table["unenriched_profiles"] = (
            table["tested_profiles"]
            - table["enriched_inc_profiles"]
            - table["enriched_dec_profiles"]
        )
        table.insert(0, "group", group.key)
        rows.append(table)
    if not rows:
        msg = "no groups to combine"
        raise ValueError(msg)
    stacked = pd.concat(rows, ignore_index=True)
    keys = pd.Series(list(zip(stacked["condition"], stacked["body_site"], strict=True)))
    stacked = stacked.loc[keys.isin(shared).to_numpy()]
    pairs = _top_conditions(
        stacked[stacked["group"] == groups[0].key][[*PAIR, "tested_profiles"]], max_conditions
    )
    order = {
        key: i for i, key in enumerate(zip(pairs["condition"], pairs["body_site"], strict=True))
    }
    keys = pd.Series(list(zip(stacked["condition"], stacked["body_site"], strict=True)))
    stacked = stacked.loc[keys.isin(set(order)).to_numpy()].copy()
    group_rank = {g.key: i for i, g in enumerate(groups)}
    stacked["_g"] = stacked["group"].map(group_rank)
    stacked["_p"] = [
        order[key] for key in zip(stacked["condition"], stacked["body_site"], strict=True)
    ]
    return stacked.sort_values(["_g", "_p"]).drop(columns=["_g", "_p"]).reset_index(drop=True)


@dataclass(frozen=True)
class SankeyLinks:
    """Node labels and links for one Sankey trace: conditions on the left, sites right."""

    labels: list[str]
    x: list[float]
    source: list[int]
    target: list[int]
    value: list[int]
    color: list[str]


def _nodes(table: pd.DataFrame) -> tuple[list[str], list[str], dict[str, int]]:
    conditions = list(dict.fromkeys(table["condition"]))
    sites_total = table.groupby("body_site")["tested_profiles"].sum()
    sites = sorted(sites_total.index, key=lambda s: (-int(sites_total[s]), s))
    index = {f"c:{c}": i for i, c in enumerate(conditions)}
    index.update({f"s:{s}": len(conditions) + i for i, s in enumerate(sites)})
    return conditions, sites, index


def sankey_links(table: pd.DataFrame, bands: Sequence[tuple[str, str]]) -> SankeyLinks:
    """Links per pair, one per (column, colour) band with a positive count.

    Node labels give each node's tested profiles (n) over the pairs drawn.
    """
    conditions, sites, index = _nodes(table)
    labels = []
    for kind, names in (("condition", conditions), ("body_site", sites)):
        for name in names:
            part = table[table[kind] == name]
            labels.append(f"{name}<br>n={int(part['tested_profiles'].sum())}")
    links = SankeyLinks(labels, [0.01] * len(conditions) + [0.99] * len(sites), [], [], [], [])
    for record in table.to_dict("records"):
        for column, color in bands:
            value = int(record[column])
            if value > 0:
                links.source.append(index[f"c:{record['condition']}"])
                links.target.append(index[f"s:{record['body_site']}"])
                links.value.append(value)
                links.color.append(color)
    return links


def panel_bands(direction: str) -> list[tuple[str, str]]:
    return [("enriched_profiles", DIRECTION_COLORS[direction]), ("unenriched_profiles", COLOR_NONE)]


COMBINED_BANDS = [
    ("enriched_inc_profiles", COLOR_INC),
    ("enriched_dec_profiles", COLOR_DEC),
    ("unenriched_profiles", COLOR_NONE),
]

COMBINED_TITLE = "Oxygen-group ORA enrichment across conditions and body sites"
INTERPRETATION = (
    "Profile-level ORA (BH q ≤ {q}, fold ≥ {fold}): how often a signature's reported taxa "
    "carry the annotation relative to the background, not organism abundance."
)


def _trace(
    go: Any,
    links: SankeyLinks,
    domain: tuple[float, float],
    y: Sequence[float] | None = None,
    pad: int = 14,
) -> Any:
    """One Sankey trace. Given node centres ``y`` (0 = top), the nodes stay where the
    layout puts them (``fixed``) and carry no label; otherwise plotly places them."""
    node: dict[str, Any] = {
        "pad": pad,
        "thickness": 16,
        "line": {"color": "black", "width": 0.5},
        "label": links.labels if y is None else [""] * len(links.labels),
        "color": "lightgray",
        "x": links.x,
    }
    if y is not None:
        node["y"] = list(y)
        # The labels are drawn beside the panels; hover still names each node (#2513)
        node["customdata"] = [label.replace("<br>", " ") for label in links.labels]
        node["hovertemplate"] = "%{customdata}<extra></extra>"
    return go.Sankey(
        domain={"x": list(domain), "y": [0.0, 1.0]},
        arrangement="snap" if y is None else "fixed",
        node=node,
        link={
            "source": links.source,
            "target": links.target,
            "value": links.value,
            "color": links.color,
        },
    )


NO_PAIR_NOTE = "No condition → body-site pair passes support."


def _empty(go: Any) -> Any:
    """A figure with no Sankey trace and a note saying why: kaleido cannot export a Sankey
    with no links (#2485)."""
    figure = go.Figure()
    figure.add_annotation(
        text=NO_PAIR_NOTE,
        x=0.5,
        y=0.5,
        xref="paper",
        yref="paper",
        showarrow=False,
        font={"size": 18},
    )
    figure.update_xaxes(visible=False)
    figure.update_yaxes(visible=False)
    figure.update_layout(plot_bgcolor="white")
    return figure


def panel_figure(
    table: pd.DataFrame,
    group: OxygenGroup,
    direction: str,
    thresholds: Mapping[str, str],
    drawn_note: str = "",
) -> Any:
    """One group, one direction: enriched (coloured) and unenriched (gray) profiles."""
    require_plotly()
    import plotly.graph_objects as go

    word = DIRECTION_WORDS[direction]
    if table.empty:
        figure = _empty(go)
    else:
        links = sankey_links(table, panel_bands(direction))
        figure = go.Figure(data=[_trace(go, links, (0.0, 1.0))])
    subtitle = (
        f"<span style='font-size:11px'>{word.capitalize()} signatures. Coloured: profiles "
        f"enriched for the group; gray: tested, not enriched.<br>Pairs with ≥ {MIN_PROFILES} "
        f"enriched profiles from ≥ {MIN_STUDIES} studies; at most {MAX_CONDITIONS} "
        "conditions, the most tested. Node n: tested profiles in the pairs drawn."
        f"<br>{drawn_note}<br>{INTERPRETATION.format(**thresholds)}</span>"
    )
    figure.update_layout(
        title_text=f"<b>{group.label}: ORA enrichment in {word} profiles</b><br>{subtitle}",
        font_size=12,
        width=1200,
        height=1300,
        margin={"t": 215, "b": 40, "l": 40, "r": 40},
    )
    return figure


def render_panel(
    table: pd.DataFrame,
    group: OxygenGroup,
    direction: str,
    thresholds: Mapping[str, str],
    path: Path,
    drawn_note: str = "",
) -> None:
    panel_figure(table, group, direction, thresholds, drawn_note).write_image(str(path), scale=2)


# The combined figure's canvas: three panels between the condition labels (left) and the
# body-site labels (right), sized so its text reads at slide scale (#2483).
COMBINED_WIDTH = 2100
COMBINED_HEIGHT = 1100
COMBINED_MARGIN = {"t": 240, "b": 25, "l": 10, "r": 10}
COMBINED_PAD = 10
COMBINED_LABEL_FONT = 20
CONDITION_LABELS_RIGHT = 0.27
SITE_LABELS_LEFT = 0.87
PANEL_GAP = 0.03
# Characters a panel-title line holds at its font size (#2509)
PANEL_TITLE_LINE = 26


@dataclass(frozen=True)
class SharedLayout:
    """Node order and centres (fractions of the plot height, 0 = top) shared by every
    panel, with the label each node gets once (#2505)."""

    conditions: list[str]
    sites: list[str]
    condition_y: list[float]
    site_y: list[float]
    condition_labels: list[str]
    site_labels: list[str]


def shared_layout(part: pd.DataFrame, plot_height: float, pad: float) -> SharedLayout:
    """Stack the conditions top to bottom in table order and the body sites by tested
    profiles, as plotly sizes nodes: one scale for both columns, set by the column with the
    least room per profile. Every panel draws the same pairs with the same tested profiles,
    so one group's rows give the layout of all (#2505)."""
    conditions, sites, _ = _nodes(part)
    totals = {
        kind: part.groupby(column)["tested_profiles"].sum()
        for kind, column in (("c", "condition"), ("s", "body_site"))
    }
    total = float(totals["c"].sum())
    scale = min((plot_height - (len(names) - 1) * pad) / total for names in (conditions, sites))
    if scale <= 0:
        # plotly would shrink the padding here, which this layout does not model (#2514)
        msg = f"{len(conditions)} rows do not fit {plot_height:.0f} px with {pad:.0f} px padding"
        raise ValueError(msg)

    def centres(names: list[str], values: pd.Series) -> list[float]:
        heights = [float(values[name]) * scale for name in names]
        spare = plot_height - sum(heights)
        gap = spare / (len(names) - 1) if len(names) > 1 else 0.0
        found, top = [], 0.0 if len(names) > 1 else spare / 2
        for height in heights:
            found.append((top + height / 2) / plot_height)
            top += height + gap
        return found

    def labels(names: list[str], values: pd.Series) -> list[str]:
        return [f"{name} (n={int(values[name])})" for name in names]

    return SharedLayout(
        conditions=conditions,
        sites=sites,
        condition_y=centres(conditions, totals["c"]),
        site_y=centres(sites, totals["s"]),
        condition_labels=labels(conditions, totals["c"]),
        site_labels=labels(sites, totals["s"]),
    )


def label_font(centres: Sequence[float], plot_height: float, largest: int) -> int:
    """The largest label size, up to ``largest``, at which labels centred on adjacent nodes
    do not overlap: a line of text needs about 1.2 times its font size (#2508)."""
    gaps = [(b - a) * plot_height for a, b in itertools.pairwise(centres)]
    # The small epsilon keeps exact ratios from rounding down through float error
    return min(largest, int(min(gaps) / 1.2 + 1e-9)) if gaps else largest


def panel_title(label: str) -> str:
    """A panel title on two lines, its member names under the group name, so three fit
    side by side (#2483)."""
    head, sep, tail = label.partition(" (")
    if not sep:
        return label
    # A long member list wraps after its first comma (#2509)
    if len(tail) > PANEL_TITLE_LINE:
        tail = tail.replace(", ", ",<br>", 1)
    return f"{head}<br>({tail}"


def panel_domains(count: int) -> list[tuple[float, float]]:
    """The panels' horizontal extents, between the two label columns."""
    if count < 1:
        msg = "the combined figure needs at least one panel (#2514)"
        raise ValueError(msg)
    width = (SITE_LABELS_LEFT - CONDITION_LABELS_RIGHT - (count - 1) * PANEL_GAP) / count
    return [
        (
            CONDITION_LABELS_RIGHT + i * (width + PANEL_GAP),
            CONDITION_LABELS_RIGHT + i * (width + PANEL_GAP) + width,
        )
        for i in range(count)
    ]


def combined_figure(
    table: pd.DataFrame,
    groups: Sequence[OxygenGroup],
    thresholds: Mapping[str, str],
    drawn_note: str = "",
) -> Any:
    """The three groups side by side on the same pairs: red increased, blue decreased,
    gray enriched in neither direction. Every panel puts the conditions and body sites in
    the same rows; conditions are labelled once left of the first panel and body sites
    once right of the last (#2483, #2505)."""
    require_plotly()
    import plotly.graph_objects as go

    plot_height = COMBINED_HEIGHT - COMBINED_MARGIN["t"] - COMBINED_MARGIN["b"]
    traces, notes = [], []
    first = table[table["group"] == groups[0].key] if len(groups) else table
    layout = shared_layout(first, plot_height, COMBINED_PAD) if not first.empty else None
    for group, (lo, hi) in zip(groups, panel_domains(len(groups)), strict=True):
        part = table[table["group"] == group.key]
        if layout is not None and not part.empty:
            # The positions are the first group's; each panel numbers its nodes from its
            # own rows, so they must be the same rows in the same order (#2510)
            pairs = part[[*PAIR, "tested_profiles"]].to_numpy().tolist()
            if pairs != first[[*PAIR, "tested_profiles"]].to_numpy().tolist():
                msg = f"the {group.key} panel's rows differ from the {groups[0].key} panel's"
                raise ValueError(msg)
            links = sankey_links(part, COMBINED_BANDS)
            traces.append(
                _trace(go, links, (lo, hi), layout.condition_y + layout.site_y, COMBINED_PAD)
            )
        notes.append(
            {
                "text": f"<b>{panel_title(group.label)}</b>",
                "x": (lo + hi) / 2,
                "y": 1.01,
                "xref": "paper",
                "yref": "paper",
                "yanchor": "bottom",
                "showarrow": False,
                "font": {"size": 18},
            }
        )
    if layout is not None:
        sizes = [
            label_font(ys, plot_height, COMBINED_LABEL_FONT)
            for ys in (layout.condition_y, layout.site_y)
        ]
        for (labels, ys, x, anchor), size in zip(
            (
                (
                    layout.condition_labels,
                    layout.condition_y,
                    CONDITION_LABELS_RIGHT - 0.004,
                    "right",
                ),
                (layout.site_labels, layout.site_y, SITE_LABELS_LEFT + 0.004, "left"),
            ),
            sizes,
            strict=True,
        ):
            notes += [
                {
                    "text": label,
                    "x": x,
                    "y": 1 - y,
                    "xref": "paper",
                    "yref": "paper",
                    "xanchor": anchor,
                    "yanchor": "middle",
                    "showarrow": False,
                    "font": {"size": size},
                }
                for label, y in zip(labels, ys, strict=True)
            ]
    subtitle = (
        "<span style='font-size:16px'>Red: profiles enriched in increased signatures; blue: "
        "in decreased signatures; gray: tested, enriched in neither.<br>The same condition → "
        f"body-site pairs, in the same rows, in every panel (≥ {MIN_PROFILES} enriched "
        f"profiles from ≥ {MIN_STUDIES} studies in any panel and direction). n: tested "
        f"profiles.<br>{drawn_note}<br>{INTERPRETATION.format(**thresholds)}</span>"
    )
    figure = go.Figure(data=traces) if traces else _empty(go)
    figure.update_layout(
        # A fixed top margin, not automargin: the node centres are computed from the plot
        # height, which must be known before plotly lays out (#2483)
        title={
            "text": f"<b>{COMBINED_TITLE}</b><br>{subtitle}",
            "font": {"size": 22},
            "y": 0.975,
            "yref": "container",
            "yanchor": "top",
        },
        annotations=[*figure.layout.annotations, *notes],
        font_size=COMBINED_LABEL_FONT,
        width=COMBINED_WIDTH,
        height=COMBINED_HEIGHT,
        margin=COMBINED_MARGIN,
    )
    return figure


def render_combined(
    table: pd.DataFrame,
    groups: Sequence[OxygenGroup],
    thresholds: Mapping[str, str],
    path: Path,
    drawn_note: str = "",
) -> None:
    combined_figure(table, groups, thresholds, drawn_note).write_image(str(path), scale=2)


def read_thresholds(enrichment_path: Path) -> dict[str, str]:
    """The q and fold thresholds of a checked ORA table header; see read_header."""
    found = read_header(enrichment_path)
    return {"q": found["Stat-Threshold"], "fold": found["Min-Fold"]}


def check_complete(ora: OraInput, header: Mapping[str, str], groups: Sequence[OxygenGroup]) -> None:
    """Refuse a table whose body is not the export its header describes: the rows read must
    be Exported-Rows, and every group term must be tested on every profile, which a
    truncated copy that kept its header fails (#2497)."""
    expected = int(header["Exported-Rows"])
    if ora.counts["rows_read"] != expected:
        msg = f"read {ora.counts['rows_read']:,} rows; the header records {expected:,}"
        raise ValueError(msg)
    profiles = ora.counts["profiles"]
    short = {
        term: ora.tests_per_trait.get(term, 0)
        for group in groups
        for term in group.terms
        if ora.tests_per_trait.get(term, 0) != profiles
    }
    if short:
        msg = f"group terms not tested on all {profiles:,} profiles: {short}"
        raise ValueError(msg)


def read_header(enrichment_path: Path) -> dict[str, str]:
    """The q and fold thresholds the ORA table's header records, after checking that it is
    the complete upper-tail (enrichment) export: every tested profile is the denominator,
    so a depletion table, or an export that leaves out tests, must not pass (#2490). The
    rows actually read are compared with Exported-Rows in check_complete (#2497)."""
    found: dict[str, str] = {}
    with enrichment_path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            key, _, value = line.lstrip("#").partition(":")
            found[key.strip()] = value.strip()
    needed = ("Tail", "Stat-Threshold", "Min-Fold", "Total-Tests-Performed", "Exported-Rows")
    missing = [key for key in needed if key not in found]
    if missing:
        msg = f"{enrichment_path} records no {', '.join(missing)} in its header"
        raise ValueError(msg)
    if found["Tail"] != "upper":
        msg = f"{enrichment_path} is a {found['Tail']}-tail table, not the enrichment table"
        raise ValueError(msg)
    if found["Exported-Rows"] != found["Total-Tests-Performed"]:
        msg = (
            f"{enrichment_path} exports {found['Exported-Rows']} of "
            f"{found['Total-Tests-Performed']} tests; the figures need every test"
        )
        raise ValueError(msg)
    return found


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def portable_inputs(record: Path, inputs: Mapping[str, Path]) -> dict[str, Any]:
    """The provenance's input paths, relative to a root declared beside them, and their
    SHA-256s: a record never holds an absolute local path (#1664, #2543)."""
    portable = PortablePaths.create(record, inputs.values())
    return {
        "path_basis": portable.declaration,
        "inputs": {
            name: {"path": portable.encode(path), "sha256": sha256(path)}
            for name, path in inputs.items()
        },
    }


def write_provenance(path: Path, provenance: Mapping[str, Any]) -> None:
    """Write a provenance record after checking it holds no local path or prefix (#2543)."""
    text = json.dumps(provenance, indent=1) + "\n"
    assert_portable_text(text)
    path.write_text(text, encoding="utf-8")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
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


OUTPUT_PREFIX = "oxygen_guild_sankey_"


def _own_output(path: Path) -> bool:
    """A file this module writes: a figure, its table, or the provenance."""
    return path.name == PROVENANCE_NAME or (
        path.name.startswith(OUTPUT_PREFIX) and path.suffix in {".png", ".tsv"}
    )


# Left alone in the output folder: Finder writes it (#2494)
IGNORED_NAMES = frozenset({".DS_Store"})


def output_dir_problem(output_dir: Path, *, overwrite: bool) -> str | None:
    """Why the folder cannot take this run's outputs, or None.

    Without --overwrite the folder must be empty. With it, only files this module writes
    may be there (a directory never is) (#2480, #2494).
    """
    if not output_dir.exists():
        return None
    present = [path for path in sorted(output_dir.iterdir()) if path.name not in IGNORED_NAMES]
    if present and not overwrite:
        return f"{output_dir} is not empty; pass --overwrite to replace this module's outputs"
    foreign = [path.name for path in present if not (path.is_file() and _own_output(path))]
    if foreign:
        return f"{output_dir} holds files this module does not write: {foreign}"
    return None


def replace_outputs(staging: Path, output_dir: Path) -> None:
    """Move a finished run from its staging folder into the output folder.

    The earlier provenance goes first and the new one arrives last, so the folder never
    holds a provenance that describes other figures. Each new figure and table then
    replaces its namesake in one rename, and only afterwards are earlier outputs this run
    did not write removed: a failure partway leaves files, never an empty folder, and no
    provenance, so the deck stops (#2480, #2485, #2501).
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / PROVENANCE_NAME).unlink(missing_ok=True)
    new = sorted(staging.iterdir(), key=lambda p: p.name == PROVENANCE_NAME)
    names = {path.name for path in new}
    for path in new[:-1]:
        path.replace(output_dir / path.name)
    for path in output_dir.iterdir():
        if path.is_file() and _own_output(path) and path.name not in names:
            path.unlink()
    new[-1].replace(output_dir / new[-1].name)


def overlaps(sets: Mapping[str, set[str]]) -> dict[str, int]:
    """Profiles enriched for each pair of groups, and for all of them (#2478)."""
    keys = list(sets)
    found = {f"{a}+{b}": len(sets[a] & sets[b]) for i, a in enumerate(keys) for b in keys[i + 1 :]}
    found["all"] = len(set.intersection(*sets.values())) if sets else 0
    return found


def _drawn(table: pd.DataFrame, passing: pd.DataFrame) -> dict[str, int]:
    return {
        "pairs_passing": len(passing),
        "conditions_passing": int(passing["condition"].nunique()),
        "pairs": len(table),
        "conditions": int(table["condition"].nunique()),
        "body_sites": int(table["body_site"].nunique()),
        "tested_profiles": int(table["tested_profiles"].sum()),
    }


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    enrichment: Path = args.enrichment
    experiments: Path = args.experiments or enrichment.with_name(EXPERIMENTS_NAME)
    column_metadata: Path = args.column_metadata or enrichment.with_name(COLUMN_METADATA_NAME)
    output_dir: Path = args.output_dir
    problem = output_dir_problem(output_dir, overwrite=args.overwrite)
    if problem:
        print(problem, file=sys.stderr)
        return 2

    # Every input is read and every table built before anything is written (#2480)
    header = read_header(enrichment)
    thresholds = {"q": header["Stat-Threshold"], "fold": header["Min-Fold"]}
    groups = oxygen_groups(
        read_recorded_member_ids(column_metadata), read_term_names(column_metadata)
    )
    ora = load_ora(enrichment, experiments)
    check_complete(ora, header, groups)
    enriched = {group.key: enriched_profiles(ora, group) for group in groups}
    by_direction = {
        d: set(ora.profiles.loc[ora.profiles["inc_dec"] == d, "profile_id"]) for d in DIRECTIONS
    }
    counts: dict[str, Any] = {
        "input": ora.counts,
        "enriched_profiles": {
            key: {d: len(found & by_direction[d]) for d in DIRECTIONS}
            for key, found in enriched.items()
        },
        "overlap": overlaps(enriched),
        "figures": {},
    }
    panels = []
    for group in groups:
        for direction in DIRECTIONS:
            stem = f"{OUTPUT_PREFIX}{group.key}_{direction}"
            table = panel_table(ora, group, direction)
            passing = panel_table(ora, group, direction, max_conditions=None)
            counts["figures"][stem] = {
                **_drawn(table, passing),
                "enriched_profiles": int(table["enriched_profiles"].sum()),
            }
            panels.append((stem, group, direction, table))
    combined = combined_table(ora, groups)
    combined_passing = combined_table(ora, groups, max_conditions=None)
    first = groups[0].key
    counts["figures"][COMBINED_STEM] = {
        **_drawn(
            combined[combined["group"] == first],
            combined_passing[combined_passing["group"] == first],
        ),
        "groups": {
            group.key: {
                column: int(combined.loc[combined["group"] == group.key, column].sum())
                for column in ("enriched_inc_profiles", "enriched_dec_profiles")
            }
            for group in groups
        },
    }

    provenance_base: dict[str, Any] = {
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
        "groups": [asdict(group) for group in groups],
        "counts": counts,
        "versions": {
            name: importlib.metadata.version(name) for name in ("pandas", "plotly", "kaleido")
        },
    }
    # Everything is drawn in a fresh staging folder beside the output folder (the same
    # volume, so moving a file in is a rename) and moved in only when the run has finished;
    # the folder goes whether or not the run does (#2485, #2496, #2500, #2501)
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{output_dir.name}.", suffix=".partial", dir=output_dir.parent)
    )
    try:
        return _draw(
            staging, output_dir, panels, combined, groups, thresholds, counts, provenance_base
        )
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def _draw(
    staging: Path,
    output_dir: Path,
    panels: Sequence[tuple[str, OxygenGroup, str, pd.DataFrame]],
    combined: pd.DataFrame,
    groups: Sequence[OxygenGroup],
    thresholds: Mapping[str, str],
    counts: dict[str, Any],
    provenance_base: dict[str, Any],
) -> int:
    """Draw every figure into staging, write the provenance, and move the run in."""
    outputs: list[Path] = []
    for stem, group, direction, table in panels:
        figure = counts["figures"][stem]
        total = counts["enriched_profiles"][group.key][direction]
        note = (
            f"Drawn: {figure['enriched_profiles']:,} of {total:,} enriched "
            f"{DIRECTION_WORDS[direction]} profiles, in {figure['pairs']} of "
            f"{figure['pairs_passing']} pairs ({figure['conditions']} of "
            f"{figure['conditions_passing']} conditions) that pass support. A profile can be "
            "enriched for more than one group."
        )
        table.to_csv(staging / f"{stem}.tsv", sep="\t", index=False)
        render_panel(table, group, direction, thresholds, staging / f"{stem}.png", note)
        outputs += [staging / f"{stem}.tsv", staging / f"{stem}.png"]
    figure = counts["figures"][COMBINED_STEM]
    note = (
        f"Drawn: {figure['pairs']} of {figure['pairs_passing']} pairs ({figure['conditions']} "
        f"of {figure['conditions_passing']} conditions) that pass support. Panels overlap: a "
        "profile can be enriched for more than one group."
    )
    combined.to_csv(staging / f"{COMBINED_STEM}.tsv", sep="\t", index=False)
    render_combined(combined, groups, thresholds, staging / f"{COMBINED_STEM}.png", note)
    outputs += [staging / f"{COMBINED_STEM}.tsv", staging / f"{COMBINED_STEM}.png"]

    provenance = {**provenance_base, "outputs": {path.name: sha256(path) for path in outputs}}
    write_provenance(staging / PROVENANCE_NAME, provenance)
    replace_outputs(staging, output_dir)
    for path in outputs:
        print(f"Wrote {output_dir / path.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
