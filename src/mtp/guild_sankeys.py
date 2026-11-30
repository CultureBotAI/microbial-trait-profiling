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
  direction's tested profiles only, and every reduction is counted in the provenance.

The figures describe profile-level ORA calls on curated taxon signatures: how often the
taxa a signature reports carry a group's annotations relative to the background. They do
not measure organism abundance or physiology.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import sys
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from mtp.guild_maps import require_plotly
from mtp.paths import DERIVED_DATA_DIR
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

    profiles: pd.DataFrame  # profile_id, study_id, inc_dec, condition, body_site
    hits: pd.DataFrame  # profile_id, trait: significant calls only
    tested_traits: frozenset[str]
    counts: dict[str, int]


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
    meta = experiments[list(EXPERIMENT_COLUMNS)].drop_duplicates(["study_id", "experiment_id"])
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
        profiles=joined[["profile_id", "study_id", "inc_dec", *PAIR]].reset_index(drop=True),
        hits=hits.reset_index(drop=True),
        tested_traits=frozenset(table["trait"].unique()),
        counts=counts,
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


def _top_conditions(table: pd.DataFrame, max_conditions: int) -> pd.DataFrame:
    """Keep the max_conditions conditions with the most tested profiles, sorted."""
    totals = table.groupby("condition")["tested_profiles"].sum()
    order = sorted(totals.index, key=lambda c: (-int(totals[c]), c))[:max_conditions]
    rank = {c: i for i, c in enumerate(order)}
    kept = table[table["condition"].isin(rank)].copy()
    kept["_rank"] = kept["condition"].map(rank)
    return kept.sort_values(["_rank", "body_site"]).drop(columns="_rank").reset_index(drop=True)


def panel_table(
    ora: OraInput, group: OxygenGroup, direction: str, max_conditions: int = MAX_CONDITIONS
) -> pd.DataFrame:
    """One group in one direction: per (condition, body site), tested profiles of that
    direction, enriched profiles and studies, and the unenriched remainder.

    A pair is drawn when its enriched profiles reach MIN_PROFILES from MIN_STUDIES studies.
    """
    side = ora.profiles[ora.profiles["inc_dec"] == direction]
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
    ora: OraInput, groups: Sequence[OxygenGroup], max_conditions: int = MAX_CONDITIONS
) -> pd.DataFrame:
    """Every group on one shared set of (condition, body site) pairs.

    A pair is shared when any group reaches the support threshold in either direction.
    Per group and pair: tested profiles (both directions), enriched increased and
    decreased profiles, and the profiles enriched in neither.
    """
    tested = _support(ora.profiles, "tested")
    rows: list[pd.DataFrame] = []
    shared: set[tuple[str, str]] = set()
    for group in groups:
        enriched = ora.profiles[ora.profiles["profile_id"].isin(enriched_profiles(ora, group))]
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
    keys = list(zip(stacked["condition"], stacked["body_site"], strict=True))
    stacked = stacked[[key in shared for key in keys]]
    pairs = _top_conditions(
        stacked[stacked["group"] == groups[0].key][[*PAIR, "tested_profiles"]], max_conditions
    )
    order = {
        key: i for i, key in enumerate(zip(pairs["condition"], pairs["body_site"], strict=True))
    }
    stacked = stacked[
        [key in order for key in zip(stacked["condition"], stacked["body_site"], strict=True)]
    ].copy()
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

    Node labels give each node's tested profiles (n) and studies (s) over the pairs drawn.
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


def _trace(go: Any, links: SankeyLinks, domain: tuple[float, float]) -> Any:
    return go.Sankey(
        domain={"x": list(domain), "y": [0.0, 1.0]},
        arrangement="snap",
        node={
            "pad": 14,
            "thickness": 16,
            "line": {"color": "black", "width": 0.5},
            "label": links.labels,
            "color": "lightgray",
            "x": links.x,
        },
        link={
            "source": links.source,
            "target": links.target,
            "value": links.value,
            "color": links.color,
        },
    )


def render_panel(
    table: pd.DataFrame,
    group: OxygenGroup,
    direction: str,
    thresholds: Mapping[str, str],
    path: Path,
) -> None:
    """One group, one direction: enriched (coloured) and unenriched (gray) profiles."""
    require_plotly()
    import plotly.graph_objects as go

    word = DIRECTION_WORDS[direction]
    figure = go.Figure(data=[_trace(go, sankey_links(table, panel_bands(direction)), (0.0, 1.0))])
    subtitle = (
        f"<span style='font-size:11px'>{word.capitalize()} signatures. Coloured: profiles "
        f"enriched for the group; gray: tested, not enriched. Pairs with ≥ {MIN_PROFILES} "
        f"enriched profiles from ≥ {MIN_STUDIES} studies; top {MAX_CONDITIONS} conditions. "
        "Node n: tested profiles in the pairs drawn."
        f"<br>{INTERPRETATION.format(**thresholds)}</span>"
    )
    figure.update_layout(
        title_text=f"<b>{group.label}: ORA enrichment in {word} profiles</b><br>{subtitle}",
        font_size=12,
        width=1200,
        height=1300,
        margin={"t": 140, "b": 40, "l": 40, "r": 40},
    )
    figure.write_image(str(path), scale=2)


def render_combined(
    table: pd.DataFrame, groups: Sequence[OxygenGroup], thresholds: Mapping[str, str], path: Path
) -> None:
    """The three groups side by side on the same pairs: red increased, blue decreased,
    gray enriched in neither direction."""
    require_plotly()
    import plotly.graph_objects as go

    width = 1.0 / len(groups)
    gap = 0.04
    traces, notes = [], []
    for i, group in enumerate(groups):
        lo, hi = i * width + gap / 2, (i + 1) * width - gap / 2
        part = table[table["group"] == group.key]
        traces.append(_trace(go, sankey_links(part, COMBINED_BANDS), (lo, hi)))
        notes.append(
            {
                "text": f"<b>{group.label}</b>",
                "x": (lo + hi) / 2,
                "y": 1.02,
                "xref": "paper",
                "yref": "paper",
                "showarrow": False,
                "font": {"size": 13},
            }
        )
    subtitle = (
        "<span style='font-size:11px'>Red: profiles enriched in increased signatures; blue: in "
        "decreased signatures; gray: tested, enriched in neither. The same condition → "
        f"body-site pairs in every panel (≥ {MIN_PROFILES} enriched profiles from ≥ "
        f"{MIN_STUDIES} studies in any panel and direction). Node n: tested profiles.<br>"
        f"{INTERPRETATION.format(**thresholds)}</span>"
    )
    figure = go.Figure(data=traces)
    figure.update_layout(
        title_text=f"<b>{COMBINED_TITLE}</b><br>{subtitle}",
        annotations=notes,
        font_size=11,
        width=2400,
        height=1400,
        margin={"t": 170, "b": 40, "l": 30, "r": 30},
    )
    figure.write_image(str(path), scale=2)


def read_thresholds(enrichment_path: Path) -> dict[str, str]:
    """The q and fold thresholds the ORA table's header records."""
    found: dict[str, str] = {}
    with enrichment_path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            key, _, value = line.lstrip("#").partition(":")
            found[key.strip()] = value.strip()
    try:
        return {"q": found["Stat-Threshold"], "fold": found["Min-Fold"]}
    except KeyError as exc:
        msg = f"{enrichment_path} records no {exc.args[0]} in its header"
        raise ValueError(msg) from exc


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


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


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    enrichment: Path = args.enrichment
    experiments: Path = args.experiments or enrichment.with_name(EXPERIMENTS_NAME)
    column_metadata: Path = args.column_metadata or enrichment.with_name(COLUMN_METADATA_NAME)
    output_dir: Path = args.output_dir
    if output_dir.exists() and any(output_dir.iterdir()) and not args.overwrite:
        print(f"{output_dir} is not empty; pass --overwrite to replace it", file=sys.stderr)
        return 2

    thresholds = read_thresholds(enrichment)
    groups = oxygen_groups(
        read_recorded_member_ids(column_metadata), read_term_names(column_metadata)
    )
    ora = load_ora(enrichment, experiments)
    output_dir.mkdir(parents=True, exist_ok=True)

    outputs: list[Path] = []
    counts: dict[str, Any] = {"input": ora.counts, "figures": {}}
    for group in groups:
        counts["enriched_profiles_" + group.key] = len(enriched_profiles(ora, group))
        for direction in DIRECTIONS:
            stem = f"oxygen_guild_sankey_{group.key}_{direction}"
            table = panel_table(ora, group, direction)
            table.to_csv(output_dir / f"{stem}.tsv", sep="\t", index=False)
            render_panel(table, group, direction, thresholds, output_dir / f"{stem}.png")
            outputs += [output_dir / f"{stem}.tsv", output_dir / f"{stem}.png"]
            counts["figures"][stem] = _figure_counts(table, "enriched_profiles")
    combined = combined_table(ora, groups)
    combined.to_csv(output_dir / f"{COMBINED_STEM}.tsv", sep="\t", index=False)
    render_combined(combined, groups, thresholds, output_dir / f"{COMBINED_STEM}.png")
    outputs += [output_dir / f"{COMBINED_STEM}.tsv", output_dir / f"{COMBINED_STEM}.png"]
    counts["figures"][COMBINED_STEM] = {
        group.key: _figure_counts(
            combined[combined["group"] == group.key],
            "enriched_inc_profiles",
            "enriched_dec_profiles",
        )
        for group in groups
    }

    provenance = {
        "code_commit": args.code_commit,
        "script_sha256": sha256(Path(__file__).resolve()),
        "inputs": {
            name: {"path": str(path.resolve()), "sha256": sha256(path)}
            for name, path in (
                ("enrichment", enrichment),
                ("experiments", experiments),
                ("column_metadata", column_metadata),
            )
        },
        "ora_thresholds": thresholds,
        "support": {
            "min_profiles": MIN_PROFILES,
            "min_studies": MIN_STUDIES,
            "max_conditions": MAX_CONDITIONS,
        },
        "groups": [asdict(group) for group in groups],
        "counts": counts,
        "outputs": {path.name: sha256(path) for path in outputs},
        "versions": {
            name: importlib.metadata.version(name) for name in ("pandas", "plotly", "kaleido")
        },
    }
    (output_dir / PROVENANCE_NAME).write_text(
        json.dumps(provenance, indent=1) + "\n", encoding="utf-8"
    )
    for path in outputs:
        print(f"Wrote {path}")
    return 0


def _figure_counts(table: pd.DataFrame, *enriched: str) -> dict[str, int]:
    return {
        "pairs": len(table),
        "conditions": int(table["condition"].nunique()),
        "body_sites": int(table["body_site"].nunique()),
        "tested_profiles": int(table["tested_profiles"].sum()),
        **{column: int(table[column].sum()) for column in enriched},
    }


if __name__ == "__main__":
    raise SystemExit(main())
