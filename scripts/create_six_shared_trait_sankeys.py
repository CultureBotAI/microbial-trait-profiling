"""Create combined increased/decreased Sankey maps for six shared traits."""

from __future__ import annotations

import argparse
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from textwrap import wrap

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_hex, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

from create_condition_body_site_guild_maps import (
    FACULTATIVE_CONFIG,
    MIN_STUDIES,
    SLATE_500,
    SLATE_700,
    SLATE_900,
    V3_BACKGROUND_EDGE_Y_OFFSET,
    V3_GROUPED_MODE,
    V3_MIN_FOCUS_ENRICHED_PROFILES,
    add_v3_display_rollups,
    clean_text,
    draw_curve,
    draw_node_v3,
    join_unique,
    nan_mean,
    node_positions,
    scaled_line_width_from_range,
    select_v3_display_edges,
    summarize_v3_condition_body_site_edges_for_mode,
    weighted_v3_node_stats,
    wrap_label,
)
from create_six_shared_trait_cytoscape_heatmaps import (
    CONTRAST_MODES,
    GRAPH_MANIFEST_FILENAME,
    prepare_contrast_cells,
    prepare_pattern_cells,
    read_trait_order,
    trait_list_edges_filename,
    trait_list_stool_edges_filename,
    write_six_shared_trait_cytoscape_heatmaps,
    write_trait_list_direction_contrasts,
)
from create_six_shared_trait_graphs import HTML_FILENAME, write_six_shared_trait_graphs
from create_six_shared_trait_static_graphs import write_six_shared_trait_static_graphs
from mtp.composition_denominators import (
    load_retained_profiles,
    trait_fractions,
    validate_cached_totals,
)
from mtp.condition_harmonization import (
    GROUP_HIV_RULE,
    GROUPS_HIV_VS_CONTROL_ONLY,
    HIV_STRATUM_NOTE,
    condition_strata,
    group_strata,
)
from mtp.profile_metadata import with_profile_id_column
from mtp.stool_group_contrasts import exact_stool_profiles
from mtp.trait_key_policy import FACULTATIVE_RAW_LABEL, FACULTATIVE_UNION_LABEL
from mtp.trait_lists import (
    DeclaredTraitList,
    file_sha256,
    load_trait_list,
    output_dir_argument,
    trait_labels,
)
from mtp.workflow.output_roots import add_temporary_output_option, require_durable_output


def resolve_facultative_display_label(policy: str = "phenotype") -> str:
    """Resolve the declared display policy; historical raw mode must be explicit."""
    if policy in {"phenotype", "facultative_union_v1"}:
        return FACULTATIVE_UNION_LABEL
    if policy in {"off", "raw_object_v1"}:
        return FACULTATIVE_RAW_LABEL
    raise ValueError(f"Unknown facultative label policy: {policy}")


def normalize_facultative_labels(frame: pd.DataFrame, policy: str = "phenotype") -> pd.DataFrame:
    """Accept either recorded label without changing trait IDs, values or guild membership."""
    label = resolve_facultative_display_label(policy)
    result = frame.copy()
    for column in ("trait", "trait_label", "object_name"):
        if column in result:
            result[column] = result[column].replace(
                {
                    FACULTATIVE_RAW_LABEL: label,
                    FACULTATIVE_UNION_LABEL: label,
                }
            )
    return result


REPO_ROOT = Path(__file__).resolve().parents[1]
VIS_DIR = REPO_ROOT / "trait-visualization"
INVESTIGATION_DIR = VIS_DIR / "trait-profile-investigation"
OUTPUT_DIR = INVESTIGATION_DIR / "six-shared-traits"

PROFILE_MATRIX_PATH = REPO_ROOT / "data/derived/study_trait_profiles_wide.tsv"
TRAIT_COLUMNS_PATH = REPO_ROOT / "data/derived/taxa_trait_matrix_columns.tsv"
PROFILE_METADATA_PATH = VIS_DIR / "study_trait_profile_study_metadata.tsv"
TRAIT_STATS_PATH = INVESTIGATION_DIR / "trait_profile_paired_contrast_trait_stats.tsv"

PROFILE_METADATA_COLUMNS = ["study_id", "experiment_id", "inc_dec"]
GROUP_SENSITIVITY_FILENAME = "six_shared_trait_grouped_hiv_sensitivity.tsv"
DIRECTION_LABELS = {"inc": "increased", "dec": "decreased"}
COMPARATOR_DIRECTIONS = {"inc": "dec", "dec": "inc"}

EDGE_BACKGROUND = "#cbd5e1"
NODE_EDGE = "#475569"
NODE_FILL = "white"
LIGHTNESS_FRACTION = 0.18
SHARED_PATTERN_MIN_TRAITS = 3
SHARED_PATTERN_HIGH_SUPPORT_MIN_PROFILES = 30
SHARED_PATTERN_MAX_PAIRS = 12
PARALLEL_EDGE_SPACING = 0.004
MAX_PARALLEL_EDGE_OFFSET = 0.010
BODY_SITE_BUNDLE_X = 0.585
BODY_SITE_BUNDLE_EDGE_SPACING = 0.007
MAX_BODY_SITE_BUNDLE_EDGE_OFFSET = 0.018
HIGH_SUPPORT_LEFT_X = 0.27
HIGH_SUPPORT_RIGHT_X = 0.70
BIDIRECTIONAL_ANALYSIS = "six_shared_traits_combined_shared_high_support"
BIDIRECTIONAL_STEM = f"{BIDIRECTIONAL_ANALYSIS}_profile_sankey"
BIDIRECTIONAL_README_HEADING = "## Increased and Decreased High-Support Overlay"


def wrapped_plot_text(value: str, width: int = 150) -> str:
    """Wrap long figure annotations so they do not widen the saved canvas."""
    return "\n".join(wrap(value, width=width))


@dataclass(frozen=True)
class SharedTrait:
    """One q-significant trait included in the combined Sankey pair."""

    trait_id: str
    label: str
    slug: str
    base_color: str


SHARED_TRAITS = (
    SharedTrait(
        trait_id="METPO:1000608",
        label=resolve_facultative_display_label(),
        slug="facultatively_aerobic",
        base_color="#0072b2",
    ),
    SharedTrait(
        trait_id="METPO:2000103|GO:0030245",
        label="cellulose catabolic process",
        slug="cellulose_catabolic_process",
        base_color="#d55e00",
    ),
    SharedTrait(
        trait_id="METPO:1000668",
        label="coccus shaped",
        slug="coccus_shaped",
        base_color="#009e73",
    ),
    SharedTrait(
        trait_id="METPO:1000683",
        label="sphere shaped",
        slug="sphere_shaped",
        base_color="#cc79a7",
    ),
    SharedTrait(
        trait_id="METPO:2000103|pathways:arsenate_reduction",
        label="arsenate reduction",
        slug="arsenate_reduction",
        base_color="#e69f00",
    ),
    SharedTrait(
        trait_id="METPO:1000623",
        label="moderately halophilic",
        slug="moderately_halophilic",
        base_color="#6a3d9a",
    ),
)

TRAIT_SORT_COLUMNS = ["focus_enriched_profile_count", "rank_score", "trait_rank"]


def read_tsv(path: Path, *, policy: str = "phenotype", **kwargs: object) -> pd.DataFrame:
    """Read a TSV file with local default options."""
    return normalize_facultative_labels(pd.read_csv(path, sep="\t", **kwargs), policy)


def reset_output_dir() -> None:
    """Clear the dedicated generated-output folder before regeneration."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    resolved_output = OUTPUT_DIR.resolve()
    resolved_parent = INVESTIGATION_DIR.resolve()
    if resolved_output.name != "six-shared-traits" or resolved_parent not in (
        resolved_output,
        *resolved_output.parents,
    ):
        msg = f"Refusing to clean unexpected output path: {resolved_output}"
        raise RuntimeError(msg)

    for path in OUTPUT_DIR.iterdir():
        if path.is_file() or path.is_symlink():
            if path.name == "six-shared-traits-interpretations.md":
                continue
            path.unlink()
        elif path.is_dir():
            if path.name in ("archive", "oral"):
                continue
            msg = f"Refusing to remove nested directory in output path: {path}"
            raise RuntimeError(msg)


def load_profile_metadata(
    path: Path | None = None, *, preserve_exact_body_site: bool = False
) -> pd.DataFrame:
    """Load the human-host profile metadata used by the current Sankey maps."""
    metadata = read_tsv(PROFILE_METADATA_PATH if path is None else path, index_col=0)
    metadata = with_profile_id_column(metadata)
    for column in ["study_id", "experiment_id", "inc_dec", "condition", "body_site_group"]:
        metadata[column] = metadata[column].map(clean_text)
    if "body_site" in metadata:
        if not preserve_exact_body_site:
            metadata["body_site"] = metadata["body_site"].map(clean_text)
    elif preserve_exact_body_site:
        raise ValueError("Exact stool selection requires the raw body_site metadata column")
    else:
        metadata["body_site"] = "unknown"
    metadata["total_trait_signal"] = pd.to_numeric(
        metadata["total_trait_signal"],
        errors="coerce",
    ).fillna(0.0)
    return metadata[metadata["inc_dec"].isin(DIRECTION_LABELS)].copy()


def load_raw_trait_counts(
    traits: tuple[SharedTrait, ...],
    metadata: pd.DataFrame,
    path: Path | None = None,
) -> pd.DataFrame:
    """Load every retained trait so the six displayed traits never define the total."""
    trait_ids = [trait.trait_id for trait in traits]
    values = load_retained_profiles(PROFILE_MATRIX_PATH if path is None else path, metadata)
    if not set(trait_ids).issubset(values.columns):
        raise ValueError("Shared trait columns missing from the full raw matrix")
    return values


def build_zscore_matrix(
    raw_trait_counts: pd.DataFrame,
    metadata: pd.DataFrame,
    traits: tuple[SharedTrait, ...] = SHARED_TRAITS,
) -> pd.DataFrame:
    """Create z-scores from log-scaled trait fractions using all-trait row totals.

    Each trait is standardized on its own column, so its z-scores do not depend on
    which other traits are selected (#1054).
    """
    validate_cached_totals(raw_trait_counts, metadata)
    trait_ids = [trait.trait_id for trait in traits]
    composition = trait_fractions(raw_trait_counts.loc[metadata.index]).loc[:, trait_ids]
    scaled = (composition * 1000).apply(lambda column: column.map(math.log1p))
    zscores = (scaled - scaled.mean(axis=0)) / scaled.std(axis=0, ddof=0).replace(0, float("nan"))
    return zscores.fillna(0.0)


def load_q_significance() -> pd.DataFrame:
    """Load pooled paired-contrast q statistics for the six traits."""
    stats = read_tsv(TRAIT_STATS_PATH)
    if "correction_family_size" not in stats.columns:
        stats = stats.assign(correction_family_size=float("nan"))
    if "retained_trait_count" not in stats.columns:
        stats = stats.assign(retained_trait_count=float("nan"))
    stats = stats[stats["trait"].isin([trait.trait_id for trait in SHARED_TRAITS])].copy()
    numeric_columns = [
        "q_value",
        "p_value",
        "mean_increased_minus_decreased",
        "positive_pair_fraction",
        "negative_pair_fraction",
        "pair_count",
        "profile_count",
        "n_profiles_where_annotated",
        "correction_family_size",
        "retained_trait_count",
    ]
    for column in numeric_columns:
        stats[column] = pd.to_numeric(stats[column], errors="coerce")
    for row in stats.itertuples(index=False):
        _extract_retained_trait_count(
            row.retained_trait_count,
            row.correction_family_size,
            trait_id=str(row.trait),
        )
    return stats.set_index("trait", drop=False)


def score_profiles(
    metadata: pd.DataFrame,
    zscores: pd.DataFrame,
    trait: SharedTrait,
) -> pd.DataFrame:
    """Attach one trait's z-score fields using the guild-map column names."""
    scored = metadata.copy()
    scored["trait_id"] = trait.trait_id
    scored["trait_label"] = trait.label
    scored["trait_z"] = zscores[trait.trait_id]
    scored["guild_z_mean"] = scored["trait_z"]
    scored["guild_positive_trait_count"] = (scored["trait_z"] > 0.0).astype(int)
    scored["has_guild_enriched_trait"] = scored["guild_positive_trait_count"] > 0
    return scored


def single_trait_map_config(trait: SharedTrait, focus_direction: str):
    """Return a MapConfig compatible with the existing grouped Sankey utilities."""
    focus_label = DIRECTION_LABELS[focus_direction]
    comparator_direction = COMPARATOR_DIRECTIONS[focus_direction]
    comparator_label = DIRECTION_LABELS[comparator_direction]
    title = f"{trait.label}: condition-to-body-site Sankey for {focus_label} profiles"
    return replace(
        FACULTATIVE_CONFIG,
        title=title,
        focus_label=focus_label,
        comparator_label=comparator_label,
        focus_direction=focus_direction,
        comparator_direction=comparator_direction,
    )


def output_stem(trait: SharedTrait, focus_direction: str) -> str:
    """Return the base filename for one individual trait/direction map."""
    return f"{trait.slug}_{DIRECTION_LABELS[focus_direction]}_profile_sankey"


def add_trait_fields(
    frame: pd.DataFrame,
    trait: SharedTrait,
    analysis_key: str,
    trait_rank: int,
) -> pd.DataFrame:
    """Attach trait metadata to one edge or rollup table."""
    output = frame.copy()
    output["analysis"] = analysis_key
    output.insert(1, "trait_id", trait.trait_id)
    output.insert(2, "trait_label", trait.label)
    output.insert(3, "trait_slug", trait.slug)
    output.insert(4, "trait_color", trait.base_color)
    output.insert(5, "trait_rank", trait_rank)
    return output


def add_displayed_flag_by_trait(
    edges: pd.DataFrame,
    display_edges: pd.DataFrame,
) -> pd.DataFrame:
    """Return an edge table with a trait-aware displayed flag."""
    display_keys = set(
        zip(
            display_edges["trait_id"],
            display_edges["condition"],
            display_edges["body_site_group"],
            strict=True,
        )
    )
    output = edges.copy()
    output["displayed_in_map"] = [
        (trait_id, condition, body_site) in display_keys
        for trait_id, condition, body_site in zip(
            output["trait_id"],
            output["condition"],
            output["body_site_group"],
            strict=True,
        )
    ]
    return output


def summarize_rollups_from_source(
    source: pd.DataFrame,
    config,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Summarize condition/body-site rollups from a prepared display source table."""
    condition_rollups = (
        source.groupby(
            ["raw_condition", "condition", "condition_rollup_rule"],
            dropna=False,
            sort=False,
        )
        .agg(
            profile_count=("profile_id", "count"),
            study_count=("study_id", "nunique"),
            focus_profile_count=(
                "inc_dec",
                lambda values: int((values == config.focus_direction).sum()),
            ),
            selected_guild_enriched_profile_count=(
                "has_guild_enriched_trait",
                lambda values: int(values.sum()),
            ),
        )
        .reset_index()
        .sort_values(
            ["profile_count", "study_count", "raw_condition"],
            ascending=[False, False, True],
        )
    )
    body_site_rollups = (
        source.groupby(
            [
                "raw_body_site",
                "raw_body_site_group",
                "body_site_group",
                "body_site_rollup_rule",
            ],
            dropna=False,
            sort=False,
        )
        .agg(
            profile_count=("profile_id", "count"),
            study_count=("study_id", "nunique"),
            focus_profile_count=(
                "inc_dec",
                lambda values: int((values == config.focus_direction).sum()),
            ),
            selected_guild_enriched_profile_count=(
                "has_guild_enriched_trait",
                lambda values: int(values.sum()),
            ),
        )
        .reset_index()
        .sort_values(
            ["profile_count", "study_count", "raw_body_site"],
            ascending=[False, False, True],
        )
    )
    return condition_rollups, body_site_rollups


def summarize_edges_from_source(source: pd.DataFrame, config) -> pd.DataFrame:
    """Build condition/body-site edges from a prepared display source table."""
    records: list[dict[str, object]] = []
    for (condition, body_site_group), group in source.groupby(
        ["condition", "body_site_group"],
        sort=False,
        dropna=False,
    ):
        focus = group[group["inc_dec"] == config.focus_direction]
        comparator = group[group["inc_dec"] == config.comparator_direction]
        focus_enriched = focus[focus["has_guild_enriched_trait"]]
        background_no_enriched = group[~group["has_guild_enriched_trait"]]
        focus_no_enriched = focus[~focus["has_guild_enriched_trait"]]
        comparator_enriched = comparator[comparator["has_guild_enriched_trait"]]

        focus_mean = nan_mean(focus["guild_z_mean"])
        focus_enriched_mean = nan_mean(focus_enriched["guild_z_mean"])
        comparator_mean = nan_mean(comparator["guild_z_mean"])
        signal_focus_mean = focus_enriched_mean if pd.notna(focus_enriched_mean) else focus_mean
        contrast = (
            signal_focus_mean - comparator_mean
            if pd.notna(signal_focus_mean) and pd.notna(comparator_mean)
            else signal_focus_mean
        )
        records.append(
            {
                "analysis": config.key,
                "condition": clean_text(condition),
                "body_site_group": clean_text(body_site_group),
                "raw_conditions": join_unique(group["raw_condition"]),
                "raw_body_sites": join_unique(group["raw_body_site"]),
                "raw_body_site_groups": join_unique(group["raw_body_site_group"]),
                "profile_count": len(group),
                "study_count": group["study_id"].nunique(),
                "study_ids": join_unique(group["study_id"]),
                "focus_direction": config.focus_label,
                "comparator_direction": config.comparator_label,
                "focus_profile_count": len(focus),
                "focus_study_count": focus["study_id"].nunique(),
                "focus_study_ids": join_unique(focus["study_id"]),
                "focus_enriched_profile_count": len(focus_enriched),
                "focus_enriched_study_count": focus_enriched["study_id"].nunique(),
                "focus_enriched_study_ids": join_unique(focus_enriched["study_id"]),
                "focus_no_enriched_trait_profile_count": len(focus_no_enriched),
                "comparator_profile_count": len(comparator),
                "comparator_study_count": comparator["study_id"].nunique(),
                "comparator_study_ids": join_unique(comparator["study_id"]),
                "comparator_enriched_profile_count": len(comparator_enriched),
                "background_no_enriched_profile_count": len(background_no_enriched),
                "background_no_enriched_study_count": background_no_enriched["study_id"].nunique(),
                "background_no_enriched_study_ids": join_unique(background_no_enriched["study_id"]),
                "increased_profile_count": int((group["inc_dec"] == "inc").sum()),
                "decreased_profile_count": int((group["inc_dec"] == "dec").sum()),
                "selected_guild_enriched_profile_count": int(
                    group["has_guild_enriched_trait"].sum()
                ),
                "mean_guild_z": nan_mean(group["guild_z_mean"]),
                "focus_mean_guild_z": focus_mean,
                "focus_enriched_mean_guild_z": focus_enriched_mean,
                "comparator_mean_guild_z": comparator_mean,
                "focus_enriched_minus_comparator_guild_z": contrast,
            }
        )

    if not records:
        return pd.DataFrame()

    edges = pd.DataFrame.from_records(records)
    edges = edges[edges["focus_enriched_profile_count"] > 0].copy()
    if edges.empty:
        return edges
    edges["rank_signal"] = edges["focus_enriched_minus_comparator_guild_z"].fillna(
        edges["focus_enriched_mean_guild_z"]
    )
    edges["rank_score"] = (
        edges["focus_enriched_profile_count"]
        * np.log1p(edges["focus_enriched_study_count"].clip(lower=1))
        * (1.0 + np.maximum(edges["rank_signal"], 0.0))
    )
    edges["displayed_in_map"] = False
    return edges.sort_values(
        [
            "focus_enriched_profile_count",
            "rank_score",
            "rank_signal",
            "study_count",
        ],
        ascending=[False, False, False, False],
    )


def individual_condition_grouped_body_source(
    scored: pd.DataFrame,
    config,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Keep raw conditions while preserving the grouped v3 body-site rollups."""
    source, _, _ = add_v3_display_rollups(
        scored,
        config,
        display_mode=V3_GROUPED_MODE,
    )
    source = source.copy()
    source["condition"] = source["raw_condition"].map(clean_text)
    source["condition_rollup_rule"] = (
        "kept raw individual condition label; body sites use grouped v3 rollups"
    )
    source = source[source["condition"] != "unknown"].copy()
    condition_rollups, body_site_rollups = summarize_rollups_from_source(source, config)
    return source, condition_rollups, body_site_rollups


def build_trait_direction_tables(
    metadata: pd.DataFrame,
    zscores: pd.DataFrame,
    traits: tuple[SharedTrait, ...] = SHARED_TRAITS,
    *,
    hiv_vs_control_only: bool = GROUPS_HIV_VS_CONTROL_ONLY,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build all trait-direction edge, display, and rollup tables for condition groups."""
    metadata = group_strata(metadata, hiv_vs_control_only=hiv_vs_control_only)
    zscores = zscores.loc[metadata.index]
    all_edges: list[pd.DataFrame] = []
    all_display_edges: list[pd.DataFrame] = []
    all_condition_rollups: list[pd.DataFrame] = []
    all_body_site_rollups: list[pd.DataFrame] = []

    for trait_rank, trait in enumerate(traits):
        scored = score_profiles(metadata, zscores, trait)
        for focus_direction in ["inc", "dec"]:
            focus_label = DIRECTION_LABELS[focus_direction]
            analysis_key = f"{trait.slug}_{focus_label}"
            config = single_trait_map_config(trait, focus_direction)

            _source, condition_rollups, body_site_rollups = add_v3_display_rollups(
                scored,
                config,
                display_mode=V3_GROUPED_MODE,
            )
            edges = summarize_v3_condition_body_site_edges_for_mode(
                scored,
                config,
                display_mode=V3_GROUPED_MODE,
            )
            edges = add_trait_fields(edges, trait, analysis_key, trait_rank)
            display_edges = select_v3_display_edges(edges)
            edge_output = add_displayed_flag_by_trait(edges, display_edges)

            condition_rollups.insert(0, "analysis", analysis_key)
            condition_rollups.insert(1, "trait_id", trait.trait_id)
            condition_rollups.insert(2, "trait_label", trait.label)
            condition_rollups.insert(3, "trait_slug", trait.slug)
            condition_rollups.insert(4, "trait_color", trait.base_color)
            condition_rollups.insert(5, "focus_direction", focus_label)
            body_site_rollups.insert(0, "analysis", analysis_key)
            body_site_rollups.insert(1, "trait_id", trait.trait_id)
            body_site_rollups.insert(2, "trait_label", trait.label)
            body_site_rollups.insert(3, "trait_slug", trait.slug)
            body_site_rollups.insert(4, "trait_color", trait.base_color)
            body_site_rollups.insert(5, "focus_direction", focus_label)

            all_edges.append(edge_output)
            all_display_edges.append(display_edges)
            all_condition_rollups.append(condition_rollups)
            all_body_site_rollups.append(body_site_rollups)

    return (
        pd.concat(all_edges, ignore_index=True),
        pd.concat(all_display_edges, ignore_index=True),
        pd.concat(all_condition_rollups, ignore_index=True),
        pd.concat(all_body_site_rollups, ignore_index=True),
    )


def build_individual_condition_direction_tables(
    metadata: pd.DataFrame,
    zscores: pd.DataFrame,
    traits: tuple[SharedTrait, ...] = SHARED_TRAITS,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build six-trait tables with individual conditions and grouped body sites."""
    metadata = condition_strata(metadata)
    zscores = zscores.loc[metadata.index]
    all_edges: list[pd.DataFrame] = []
    all_display_edges: list[pd.DataFrame] = []
    all_condition_rollups: list[pd.DataFrame] = []
    all_body_site_rollups: list[pd.DataFrame] = []

    for trait_rank, trait in enumerate(traits):
        scored = score_profiles(metadata, zscores, trait)
        for focus_direction in ["inc", "dec"]:
            focus_label = DIRECTION_LABELS[focus_direction]
            analysis_key = f"{trait.slug}_{focus_label}_individual_conditions"
            config = single_trait_map_config(trait, focus_direction)

            source, condition_rollups, body_site_rollups = individual_condition_grouped_body_source(
                scored, config
            )
            edges = summarize_edges_from_source(source, config)
            edges = add_trait_fields(edges, trait, analysis_key, trait_rank)
            display_edges = select_v3_display_edges(edges)
            edge_output = add_displayed_flag_by_trait(edges, display_edges)

            condition_rollups.insert(0, "analysis", analysis_key)
            condition_rollups.insert(1, "trait_id", trait.trait_id)
            condition_rollups.insert(2, "trait_label", trait.label)
            condition_rollups.insert(3, "trait_slug", trait.slug)
            condition_rollups.insert(4, "trait_color", trait.base_color)
            condition_rollups.insert(5, "focus_direction", focus_label)
            body_site_rollups.insert(0, "analysis", analysis_key)
            body_site_rollups.insert(1, "trait_id", trait.trait_id)
            body_site_rollups.insert(2, "trait_label", trait.label)
            body_site_rollups.insert(3, "trait_slug", trait.slug)
            body_site_rollups.insert(4, "trait_color", trait.base_color)
            body_site_rollups.insert(5, "focus_direction", focus_label)

            all_edges.append(edge_output)
            all_display_edges.append(display_edges)
            all_condition_rollups.append(condition_rollups)
            all_body_site_rollups.append(body_site_rollups)

    return (
        pd.concat(all_edges, ignore_index=True),
        pd.concat(all_display_edges, ignore_index=True),
        pd.concat(all_condition_rollups, ignore_index=True),
        pd.concat(all_body_site_rollups, ignore_index=True),
    )


def lighten_color(color: str, fraction: float = LIGHTNESS_FRACTION) -> str:
    """Return a light tint that still belongs to the same hue family."""
    rgb = to_rgb(color)
    mixed = tuple(1.0 - ((1.0 - channel) * fraction) for channel in rgb)
    return to_hex(mixed)


def value_for_color(edge: pd.Series) -> float:
    """Return the nonnegative signal value used for edge color intensity."""
    contrast = edge.get("focus_enriched_minus_comparator_guild_z")
    mean = edge.get("focus_enriched_mean_guild_z")
    value = contrast if pd.notna(contrast) else mean
    if pd.isna(value):
        return 0.0
    return max(0.0, float(value))


def parallel_offset_sequence(
    count: int,
    *,
    spacing: float = PARALLEL_EDGE_SPACING,
    max_offset: float = MAX_PARALLEL_EDGE_OFFSET,
) -> list[float]:
    """Return top-to-bottom offsets for parallel links, ordered thick to thin."""
    if count <= 1:
        return [0.0]
    center = (count - 1) / 2
    return [
        min(
            max_offset,
            max(-max_offset, (center - position) * spacing),
        )
        for position in range(count)
    ]


def add_parallel_offsets(
    display_edges: pd.DataFrame, *, separate_directions: bool = False
) -> pd.DataFrame:
    """Attach per-pair offsets ordered by edge width from largest to smallest."""
    output = display_edges.copy()
    output["parallel_rank"] = 1
    output["parallel_offset"] = 0.0
    for _key, group in output.groupby(["condition", "body_site_group"], sort=False):
        ordered_indices = group.sort_values(
            TRAIT_SORT_COLUMNS,
            ascending=[False, False, True],
        ).index.tolist()
        offsets = parallel_offset_sequence(len(ordered_indices))
        if separate_directions:
            ordered_indices = (
                group.assign(
                    direction_rank=group["focus_direction"].map({"increased": 0, "decreased": 1})
                )
                .sort_values(["trait_rank", "direction_rank"])
                .index.tolist()
            )
            offsets = (
                np.linspace(0.070, -0.070, len(ordered_indices)).tolist()
                if len(ordered_indices) > 1
                else [0.0]
            )
        for rank, (index, offset) in enumerate(
            zip(ordered_indices, offsets, strict=True),
            start=1,
        ):
            output.loc[index, "parallel_rank"] = rank
            output.loc[index, "parallel_offset"] = offset
    return output


def weighted_color_value(group: pd.DataFrame) -> float:
    """Return count-weighted color intensity for a combined bundle."""
    values = group["color_value"].astype(float)
    weights = group["focus_enriched_profile_count"].astype(float)
    if float(weights.sum()) <= 0:
        return float(values.mean()) if not values.empty else 0.0
    return float(np.average(values, weights=weights))


def body_site_trait_bundles(display_edges: pd.DataFrame) -> pd.DataFrame:
    """Aggregate displayed links into one body-site-side bundle per trait color."""
    records: list[dict[str, object]] = []
    for (body_site_group, trait_id), group in display_edges.groupby(
        ["body_site_group", "trait_id"],
        sort=False,
    ):
        records.append(
            {
                "body_site_group": body_site_group,
                "trait_id": trait_id,
                "trait_label": group["trait_label"].iloc[0],
                "trait_color": group["trait_color"].iloc[0],
                "trait_rank": int(group["trait_rank"].iloc[0]),
                "focus_enriched_profile_count": int(group["focus_enriched_profile_count"].sum()),
                "background_no_enriched_profile_count": int(
                    group["background_no_enriched_profile_count"].sum()
                ),
                "rank_score": float(group["rank_score"].max()),
                "color_value": weighted_color_value(group),
            }
        )
    bundles = pd.DataFrame.from_records(records)
    if bundles.empty:
        return bundles
    bundles["body_site_bundle_rank"] = 1
    bundles["body_site_bundle_offset"] = 0.0
    for _body_site, group in bundles.groupby("body_site_group", sort=False):
        ordered_indices = group.sort_values(
            TRAIT_SORT_COLUMNS,
            ascending=[False, False, True],
        ).index.tolist()
        offsets = parallel_offset_sequence(
            len(ordered_indices),
            spacing=BODY_SITE_BUNDLE_EDGE_SPACING,
            max_offset=MAX_BODY_SITE_BUNDLE_EDGE_OFFSET,
        )
        for rank, (index, offset) in enumerate(
            zip(ordered_indices, offsets, strict=True),
            start=1,
        ):
            bundles.loc[index, "body_site_bundle_rank"] = rank
            bundles.loc[index, "body_site_bundle_offset"] = offset
    return bundles


def offset_node_y(y: float, offset: float = 0.0) -> float:
    """Offset parallel trait edges while keeping them inside the plot area."""
    return min(0.925, max(0.035, y + offset))


def count_joined_unique(values: pd.Series) -> int:
    """Count unique semicolon-delimited IDs from already summarized edge rows."""
    unique_values: set[str] = set()
    for value in values.dropna():
        for token in str(value).split(";"):
            token = token.strip()
            if token:
                unique_values.add(token)
    return len(unique_values)


def combined_node_stats(
    display_edges: pd.DataFrame, node_column: str, *, count_profiles: bool = False
) -> pd.DataFrame:
    """Summarize combined Sankey node support over displayed trait-specific edges."""
    records: list[dict[str, object]] = []
    for label, group in display_edges.groupby(node_column, sort=False):
        records.append(
            {
                node_column: label,
                "display_trait_edge_count": len(group),
                "display_trait_count": group["trait_id"].nunique(),
                "focus_enriched_profile_count": int(group["focus_enriched_profile_count"].sum()),
                "focus_enriched_study_count": count_joined_unique(
                    group["focus_enriched_study_ids"]
                ),
            }
        )
    result = pd.DataFrame.from_records(records).set_index(node_column)
    if count_profiles:
        keys = ["condition", "body_site_group", "focus_direction"]
        if (display_edges.groupby(keys)["focus_profile_count"].nunique() != 1).any():
            raise ValueError("Trait rows disagree on the profile total for a displayed pair.")
        # Each profile belongs to one condition/site/direction cell. Collapse the
        # repeated trait rows before summing cells; include non-positive-z profiles.
        cells = display_edges.drop_duplicates(keys)
        result["profile_count"] = cells.groupby(node_column)["focus_profile_count"].sum()
    return result


def high_support_node_scale(
    all_display_edges: pd.DataFrame, *, already_selected: bool = False
) -> float:
    """One area scale for the separate and combined selected-direction views."""
    selected = (
        all_display_edges
        if already_selected
        else pd.concat(
            [
                select_shared_high_support_display_edges(group)[0]
                for _, group in all_display_edges.groupby("focus_direction")
            ],
            ignore_index=True,
        )
    )
    return max(
        float(combined_node_stats(selected, column, count_profiles=True)["profile_count"].max())
        for column in ("condition", "body_site_group")
    )


def profile_node_radius(count: float, scale: float) -> float:
    """Fixed-shape oval area is proportional to profiles, with no minimum-area offset."""
    return 0.034 * math.sqrt(count / scale)


def spaced_bundle_offsets(
    edges: pd.DataFrame,
    widths: pd.Series,
    ax: plt.Axes,
    condition_y: dict[str, float],
    body_site_y: dict[str, float],
) -> pd.DataFrame:
    """Pack strokes with a physical gap normal to each pair's midpoint tangent."""
    result = edges.copy()
    result["bundle_dx"] = 0.0
    result["bundle_dy"] = 0.0
    x_points = ax.get_position().width * ax.figure.get_figwidth() * 72
    y_points = ax.get_position().height * ax.figure.get_figheight() * 72
    for (condition, site), group in result.groupby(["condition", "body_site_group"]):
        indices = group.sort_values("parallel_rank").index.tolist()
        strokes = [float(widths.loc[index]) for index in indices]
        total = sum(strokes) + 3.5 * (len(strokes) - 1)
        position = total / 2
        tangent_x = 0.81 * (HIGH_SUPPORT_RIGHT_X - HIGH_SUPPORT_LEFT_X) * x_points
        tangent_y = 1.5 * (body_site_y[site] - condition_y[condition]) * y_points
        length = math.hypot(tangent_x, tangent_y)
        for index, stroke in zip(indices, strokes, strict=True):
            center = position - stroke / 2
            # Equal offsets at both Bezier control points contribute 3/4 at t=1/2.
            result.loc[index, "bundle_dx"] = -tangent_y / length * center / (0.75 * x_points)
            result.loc[index, "bundle_dy"] = tangent_x / length * center / (0.75 * y_points)
            position -= stroke + 3.5
    return result


def decreased_dash_style(linewidth: float) -> tuple[float, tuple[float, ...]]:
    """Seven-point strokes and nine-point gaps regardless of line width."""
    return (0.0, (7.0 / linewidth, 9.0 / linewidth))


def draw_combined_node(
    ax: plt.Axes,
    *,
    x: float,
    y: float,
    label: str,
    stats_row: pd.Series,
    align: str,
    radius: float = 0.012,
) -> None:
    """Draw one combined Sankey node with trait-edge membership support."""
    ax.add_patch(
        Circle(
            (x, y),
            radius,
            facecolor=NODE_FILL,
            edgecolor=NODE_EDGE,
            linewidth=1.0,
            zorder=5,
        )
    )
    text_x = x - radius - 0.013 if align == "right" else x + radius + 0.013
    profile_count = stats_row.get("profile_count", stats_row.focus_enriched_profile_count)
    label_lines = [
        wrap_label(label),
        (
            f"links={int(stats_row.display_trait_edge_count)}, "
            f"traits={int(stats_row.display_trait_count)}, "
            f"n={int(profile_count):,}"
        ),
    ]
    ax.text(
        text_x,
        y,
        "\n".join(label_lines),
        ha=align,
        va="center",
        fontsize=7.6,
        color=SLATE_900,
        linespacing=1.08,
    )


def trait_color_scales(
    display_edges: pd.DataFrame,
    *,
    shared_vmax: float | None = None,
) -> dict[str, tuple[LinearSegmentedColormap, Normalize]]:
    """Build one light-to-dark monochrome scale per trait."""
    scales: dict[str, tuple[LinearSegmentedColormap, Normalize]] = {}
    shared_vmax = max(0.4, float(shared_vmax)) if shared_vmax is not None else None
    for trait in SHARED_TRAITS:
        trait_edges = display_edges[display_edges["trait_id"] == trait.trait_id]
        values = trait_edges.apply(value_for_color, axis=1) if not trait_edges.empty else []
        vmax = shared_vmax or max(0.4, float(max(values) if len(values) else 0.0))
        cmap = LinearSegmentedColormap.from_list(
            f"{trait.slug}_combined_scale",
            [lighten_color(trait.base_color), trait.base_color],
        )
        scales[trait.trait_id] = (cmap, Normalize(vmin=0.0, vmax=vmax))
    return scales


def shared_color_vmax(display_edges: pd.DataFrame) -> float:
    """Return one color-scale maximum for the supplied displayed edges."""
    if display_edges.empty:
        return 0.4
    values = display_edges.apply(value_for_color, axis=1)
    return max(0.4, float(values.max() if len(values) else 0.0))


def add_color_scale_legend(
    fig: plt.Figure,
    scales: dict[str, tuple[LinearSegmentedColormap, Normalize]],
    *,
    shared_range: bool = False,
) -> None:
    """Add six compact per-trait color scales to the right side of the figure."""
    fig.text(
        0.835,
        0.865,
        "Trait color scales",
        ha="left",
        va="bottom",
        fontsize=10,
        fontweight="bold",
        color=SLATE_700,
    )
    description = (
        "Shared numeric range for all traits.\nShade = mean positive z-score."
        if shared_range
        else "Shade = mean positive\nfocus-profile z-score."
    )
    fig.text(
        0.835,
        0.845,
        description,
        ha="left",
        va="top",
        fontsize=7.4,
        color=SLATE_500,
        linespacing=1.10,
    )
    for index, trait in enumerate(SHARED_TRAITS):
        y = 0.790 - index * 0.066
        fig.text(
            0.835,
            y + 0.022,
            trait.label,
            ha="left",
            va="bottom",
            fontsize=7.8,
            color=SLATE_700,
        )
        cax = fig.add_axes([0.835, y, 0.125, 0.010])
        cmap, norm = scales[trait.trait_id]
        cbar = fig.colorbar(
            plt.cm.ScalarMappable(norm=norm, cmap=cmap),
            cax=cax,
            orientation="horizontal",
        )
        vmax = norm.vmax
        cbar.set_ticks([0.0, vmax])
        cbar.set_ticklabels(["0", f"{vmax:.1f}"])
        cbar.ax.tick_params(labelsize=6.5, length=2, pad=1)
        cbar.outline.set_linewidth(0.3)


def plot_single_trait_sankey(
    display_edges: pd.DataFrame,
    trait: SharedTrait,
    focus_direction: str,
    output_path: Path,
) -> None:
    """Render one grouped condition-to-body-site Sankey with a single trait scale."""
    if display_edges.empty:
        msg = f"No display edges available for {trait.label} {focus_direction}."
        raise ValueError(msg)

    focus_label = DIRECTION_LABELS[focus_direction]
    comparator_label = DIRECTION_LABELS[COMPARATOR_DIRECTIONS[focus_direction]]
    display_edges = display_edges.copy()
    display_edges["color_value"] = display_edges.apply(value_for_color, axis=1)

    condition_order = (
        display_edges.groupby("condition", sort=False)
        .agg(
            focus_enriched_profile_count=("focus_enriched_profile_count", "sum"),
            rank_score=("rank_score", "max"),
        )
        .sort_values(
            ["focus_enriched_profile_count", "rank_score"],
            ascending=[False, False],
        )
        .index.tolist()
    )
    body_site_order = (
        display_edges.groupby("body_site_group", sort=False)
        .agg(
            focus_enriched_profile_count=("focus_enriched_profile_count", "sum"),
            background_no_enriched_profile_count=(
                "background_no_enriched_profile_count",
                "sum",
            ),
        )
        .sort_values(
            ["focus_enriched_profile_count", "background_no_enriched_profile_count"],
            ascending=[False, False],
        )
        .index.tolist()
    )

    condition_y = node_positions(condition_order, top=0.90, bottom=0.06)
    body_site_y = node_positions(body_site_order, top=0.90, bottom=0.06)
    condition_stats = weighted_v3_node_stats(display_edges, "condition")
    body_site_stats = weighted_v3_node_stats(display_edges, "body_site_group")

    height = max(9.0, 1.5 + 0.66 * max(len(condition_order), len(body_site_order)))
    fig, ax = plt.subplots(figsize=(15.0, height))
    fig.subplots_adjust(left=0.05, right=0.90, top=0.90, bottom=0.08)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    values = display_edges["color_value"]
    vmax = max(0.4, float(values.max()))
    cmap = LinearSegmentedColormap.from_list(
        f"{trait.slug}_{focus_direction}_monochrome",
        [lighten_color(trait.base_color), trait.base_color],
    )
    norm = Normalize(vmin=0.0, vmax=vmax)

    all_counts = pd.concat(
        [
            display_edges["focus_enriched_profile_count"],
            display_edges["background_no_enriched_profile_count"],
        ],
        ignore_index=True,
    )
    positive_counts = all_counts[all_counts > 0]
    min_count = float(positive_counts.min())
    max_count = float(positive_counts.max())
    enriched_widths = scaled_line_width_from_range(
        display_edges["focus_enriched_profile_count"],
        min_count=min_count,
        max_count=max_count,
        min_width=1.1,
        max_width=9.5,
    )
    background_widths = scaled_line_width_from_range(
        display_edges["background_no_enriched_profile_count"],
        min_count=min_count,
        max_count=max_count,
        min_width=1.6,
        max_width=12.0,
    )

    left_x = 0.34
    right_x = 0.68
    for edge, linewidth in zip(display_edges.itertuples(), background_widths, strict=True):
        if linewidth <= 0:
            continue
        draw_curve(
            ax,
            start=(left_x, condition_y[edge.condition] + V3_BACKGROUND_EDGE_Y_OFFSET),
            end=(right_x, body_site_y[edge.body_site_group] + V3_BACKGROUND_EDGE_Y_OFFSET),
            color=EDGE_BACKGROUND,
            linewidth=float(linewidth),
            alpha=0.42,
            zorder=1.0,
        )

    for edge, linewidth in zip(display_edges.itertuples(), enriched_widths, strict=True):
        signal = max(0.0, float(edge.color_value))
        draw_curve(
            ax,
            start=(left_x, condition_y[edge.condition]),
            end=(right_x, body_site_y[edge.body_site_group]),
            color=cmap(norm(signal)),
            linewidth=float(linewidth),
            alpha=0.78,
            zorder=1.5,
        )

    for condition in condition_order:
        draw_node_v3(
            ax,
            x=left_x,
            y=condition_y[condition],
            label=condition,
            stats_row=condition_stats.loc[condition],
            align="right",
        )
    for body_site in body_site_order:
        draw_node_v3(
            ax,
            x=right_x,
            y=body_site_y[body_site],
            label=body_site,
            stats_row=body_site_stats.loc[body_site],
            align="left",
        )

    fig.text(
        0.05,
        0.965,
        f"{trait.label}: {focus_label} profile Sankey",
        ha="left",
        va="top",
        fontsize=17,
        fontweight="bold",
        color=SLATE_900,
    )
    fig.text(
        0.05,
        0.925,
        wrapped_plot_text(
            f"Colored edges = {focus_label} profiles with {trait.label} z-score "
            "> 0. Parallel grey edges = same condition/body-site group profiles "
            f"with {trait.label} z-score <= 0. Color = mean positive "
            f"focus-profile z-score; TSV includes {focus_label} - "
            f"{comparator_label} contrast. Node key: n = positive-z profiles, "
            "s = unique studies for n, bg = z <= 0 background profiles."
        ),
        ha="left",
        va="top",
        fontsize=10,
        color=SLATE_700,
    )
    ax.text(
        0.21,
        0.965,
        "Condition display groups",
        ha="center",
        va="center",
        fontsize=12,
        color=SLATE_700,
    )
    ax.text(
        0.79,
        0.965,
        "Body-site display groups",
        ha="center",
        va="center",
        fontsize=12,
        color=SLATE_700,
    )

    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, fraction=0.030, pad=0.02, shrink=0.55)
    cbar.set_label(f"Mean positive {focus_label} z-score", fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    representative_counts = sorted(
        {
            int(display_edges["focus_enriched_profile_count"].min()),
            int(display_edges["focus_enriched_profile_count"].median()),
            int(display_edges["focus_enriched_profile_count"].max()),
        }
    )
    width_lookup = scaled_line_width_from_range(
        pd.Series(representative_counts, index=representative_counts),
        min_count=min_count,
        max_count=max_count,
        min_width=1.1,
        max_width=9.5,
    )
    legend_lines = [
        Line2D(
            [0],
            [0],
            color=trait.base_color,
            linewidth=float(width_lookup.loc[count]),
            alpha=0.78,
            solid_capstyle="round",
            label=f"n={count} profiles",
        )
        for count in representative_counts
    ]
    legend_lines.append(
        Line2D(
            [0],
            [0],
            color=EDGE_BACKGROUND,
            linewidth=6.5,
            alpha=0.42,
            solid_capstyle="round",
            label="bg profiles: z <= 0",
        )
    )
    legend = ax.legend(
        handles=legend_lines,
        title=f"Edge width: {focus_label} positive-z profiles (n)",
        loc="lower center",
        bbox_to_anchor=(0.50, -0.02),
        ncol=min(len(legend_lines), 4),
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )
    ax.add_artist(legend)

    fig.text(
        0.05,
        0.035,
        (
            "Grouped display assigns every condition and body site to v3 rollup labels. "
            f"Displayed colored edges require at least {V3_MIN_FOCUS_ENRICHED_PROFILES} "
            f"{focus_label} positive-z profiles and {MIN_STUDIES} studies where possible."
        ),
        ha="left",
        va="bottom",
        fontsize=8.2,
        color=SLATE_500,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def draw_lane_node(
    ax: plt.Axes,
    *,
    x: float,
    y: float,
    label: str,
    stats_row: pd.Series,
    align: str,
) -> None:
    """Draw a compact node for a trait-lane panel."""
    ax.add_patch(
        Circle(
            (x, y),
            0.010,
            facecolor=NODE_FILL,
            edgecolor=NODE_EDGE,
            linewidth=0.9,
            zorder=5,
        )
    )
    text_x = x - 0.020 if align == "right" else x + 0.020
    text_lines = [
        wrap_label(label, width=28),
        (
            f"n={int(stats_row.focus_enriched_profile_count)}, "
            f"s={int(stats_row.focus_enriched_study_count)}, "
            f"bg={int(stats_row.background_no_enriched_profile_count)}"
        ),
    ]
    ax.text(
        text_x,
        y,
        "\n".join(text_lines),
        ha=align,
        va="center",
        fontsize=6.3,
        color=SLATE_900,
        linespacing=1.03,
    )


def plot_trait_lane_direction_sankey(
    display_edges: pd.DataFrame,
    focus_direction: str,
    output_path: Path,
) -> None:
    """Render one six-lane Sankey figure that preserves all displayed trait links."""
    if display_edges.empty:
        msg = f"No display edges available for {DIRECTION_LABELS[focus_direction]} lanes."
        raise ValueError(msg)

    focus_label = DIRECTION_LABELS[focus_direction]
    display_edges = display_edges.copy()
    display_edges["color_value"] = display_edges.apply(value_for_color, axis=1)

    condition_order = (
        display_edges.groupby("condition", sort=False)
        .agg(
            display_trait_count=("trait_id", "nunique"),
            focus_enriched_profile_count=("focus_enriched_profile_count", "sum"),
            rank_score=("rank_score", "max"),
        )
        .sort_values(
            ["display_trait_count", "focus_enriched_profile_count", "rank_score"],
            ascending=[False, False, False],
        )
        .index.tolist()
    )
    body_site_order = (
        display_edges.groupby("body_site_group", sort=False)
        .agg(
            display_trait_count=("trait_id", "nunique"),
            focus_enriched_profile_count=("focus_enriched_profile_count", "sum"),
            background_no_enriched_profile_count=(
                "background_no_enriched_profile_count",
                "sum",
            ),
        )
        .sort_values(
            [
                "display_trait_count",
                "focus_enriched_profile_count",
                "background_no_enriched_profile_count",
            ],
            ascending=[False, False, False],
        )
        .index.tolist()
    )

    counts = pd.concat(
        [
            display_edges["focus_enriched_profile_count"],
            display_edges["background_no_enriched_profile_count"],
        ],
        ignore_index=True,
    )
    positive_counts = counts[counts > 0]
    min_count = float(positive_counts.min())
    max_count = float(positive_counts.max())
    scales = trait_color_scales(display_edges)

    fig, axes = plt.subplots(
        nrows=len(SHARED_TRAITS),
        ncols=1,
        figsize=(17.5, 32.0),
    )
    fig.subplots_adjust(left=0.06, right=0.80, top=0.925, bottom=0.060, hspace=0.44)
    fig.patch.set_facecolor("white")

    fig.text(
        0.04,
        0.985,
        f"Six shared traits: {focus_label} profile Sankey, trait-lane version",
        ha="left",
        va="top",
        fontsize=18,
        fontweight="bold",
        color=SLATE_900,
    )
    fig.text(
        0.04,
        0.965,
        wrapped_plot_text(
            "Each horizontal lane is one trait. This preserves the same displayed "
            "trait-specific links as the full overlay while separating crossings "
            "by trait. Node key: n = positive-z profiles, s = unique studies "
            "for n, bg = z <= 0 background profiles."
        ),
        ha="left",
        va="top",
        fontsize=9.6,
        color=SLATE_700,
    )

    left_x = 0.35
    right_x = 0.66
    for ax, trait in zip(axes, SHARED_TRAITS, strict=True):
        trait_edges = display_edges[display_edges["trait_id"] == trait.trait_id].copy()
        trait_edges = trait_edges.sort_values(
            ["focus_enriched_profile_count", "rank_score"],
            ascending=[False, False],
        )
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
        ax.set_facecolor("white")

        ax.text(
            0.02,
            0.965,
            trait.label,
            ha="left",
            va="top",
            fontsize=10.8,
            fontweight="bold",
            color=trait.base_color,
        )
        ax.text(
            0.02,
            0.885,
            f"{len(trait_edges)} displayed links",
            ha="left",
            va="top",
            fontsize=7.3,
            color=SLATE_500,
        )
        ax.text(
            0.21,
            0.955,
            "Conditions",
            ha="center",
            va="center",
            fontsize=8.6,
            color=SLATE_700,
        )
        ax.text(
            0.79,
            0.955,
            "Body sites",
            ha="center",
            va="center",
            fontsize=8.6,
            color=SLATE_700,
        )

        if trait_edges.empty:
            continue

        lane_conditions = [
            condition for condition in condition_order if condition in set(trait_edges["condition"])
        ]
        lane_body_sites = [
            body_site
            for body_site in body_site_order
            if body_site in set(trait_edges["body_site_group"])
        ]
        condition_y = node_positions(lane_conditions, top=0.86, bottom=0.06)
        body_site_y = node_positions(lane_body_sites, top=0.86, bottom=0.06)
        condition_stats = weighted_v3_node_stats(trait_edges, "condition")
        body_site_stats = weighted_v3_node_stats(trait_edges, "body_site_group")
        enriched_widths = scaled_line_width_from_range(
            trait_edges["focus_enriched_profile_count"],
            min_count=min_count,
            max_count=max_count,
            min_width=0.65,
            max_width=5.5,
        )
        background_widths = scaled_line_width_from_range(
            trait_edges["background_no_enriched_profile_count"],
            min_count=min_count,
            max_count=max_count,
            min_width=0.8,
            max_width=6.5,
        )
        cmap, norm = scales[trait.trait_id]

        for edge, linewidth in zip(trait_edges.itertuples(), background_widths, strict=True):
            if linewidth <= 0:
                continue
            draw_curve(
                ax,
                start=(
                    left_x,
                    condition_y[edge.condition] + V3_BACKGROUND_EDGE_Y_OFFSET,
                ),
                end=(
                    right_x,
                    body_site_y[edge.body_site_group] + V3_BACKGROUND_EDGE_Y_OFFSET,
                ),
                color=EDGE_BACKGROUND,
                linewidth=float(linewidth),
                alpha=0.34,
                zorder=1.0,
            )

        for edge, linewidth in zip(trait_edges.itertuples(), enriched_widths, strict=True):
            signal = max(0.0, float(edge.color_value))
            draw_curve(
                ax,
                start=(left_x, condition_y[edge.condition]),
                end=(right_x, body_site_y[edge.body_site_group]),
                color=cmap(norm(signal)),
                linewidth=float(linewidth),
                alpha=0.78,
                zorder=1.8,
            )

        for condition in lane_conditions:
            draw_lane_node(
                ax,
                x=left_x,
                y=condition_y[condition],
                label=condition,
                stats_row=condition_stats.loc[condition],
                align="right",
            )
        for body_site in lane_body_sites:
            draw_lane_node(
                ax,
                x=right_x,
                y=body_site_y[body_site],
                label=body_site,
                stats_row=body_site_stats.loc[body_site],
                align="left",
            )

        position = ax.get_position()
        cax = fig.add_axes([0.835, position.y0 + position.height * 0.41, 0.115, 0.007])
        cbar = fig.colorbar(
            plt.cm.ScalarMappable(norm=norm, cmap=cmap),
            cax=cax,
            orientation="horizontal",
        )
        cbar.set_ticks([0.0, norm.vmax])
        cbar.set_ticklabels(["0", f"{norm.vmax:.1f}"])
        cbar.ax.tick_params(labelsize=6.2, length=2, pad=1)
        cbar.outline.set_linewidth(0.3)
        fig.text(
            0.835,
            position.y0 + position.height * 0.50,
            "mean positive z",
            ha="left",
            va="bottom",
            fontsize=6.5,
            color=SLATE_500,
        )

    representative_counts = sorted(
        {
            int(display_edges["focus_enriched_profile_count"].min()),
            int(display_edges["focus_enriched_profile_count"].median()),
            int(display_edges["focus_enriched_profile_count"].max()),
        }
    )
    width_lookup = scaled_line_width_from_range(
        pd.Series(representative_counts, index=representative_counts),
        min_count=min_count,
        max_count=max_count,
        min_width=0.65,
        max_width=5.5,
    )
    legend_lines = [
        Line2D(
            [0],
            [0],
            color=SLATE_700,
            linewidth=float(width_lookup.loc[count]),
            alpha=0.78,
            solid_capstyle="round",
            label=f"n={count} profiles",
        )
        for count in representative_counts
    ]
    legend_lines.append(
        Line2D(
            [0],
            [0],
            color=EDGE_BACKGROUND,
            linewidth=5.8,
            alpha=0.34,
            solid_capstyle="round",
            label="bg profiles: z <= 0",
        )
    )
    fig.legend(
        handles=legend_lines,
        title=f"Edge width: {focus_label} positive-z profiles per trait link (n)",
        loc="lower center",
        bbox_to_anchor=(0.49, 0.020),
        ncol=min(len(legend_lines), 4),
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def select_shared_high_support_display_edges(
    display_edges: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Select a smaller overlay focused on shared/high-support condition-body pairs."""
    pair_stats = (
        display_edges.groupby(["condition", "body_site_group"], sort=False)
        .agg(
            shared_pattern_trait_count=("trait_id", "nunique"),
            shared_pattern_link_count=("trait_id", "count"),
            shared_pattern_focus_profile_count=("focus_enriched_profile_count", "sum"),
            shared_pattern_max_focus_profile_count=(
                "focus_enriched_profile_count",
                "max",
            ),
            shared_pattern_max_rank_score=("rank_score", "max"),
        )
        .reset_index()
    )
    candidates = pair_stats[
        (pair_stats["shared_pattern_trait_count"] >= SHARED_PATTERN_MIN_TRAITS)
        | (
            pair_stats["shared_pattern_max_focus_profile_count"]
            >= SHARED_PATTERN_HIGH_SUPPORT_MIN_PROFILES
        )
    ].copy()
    candidates = candidates.sort_values(
        [
            "shared_pattern_trait_count",
            "shared_pattern_focus_profile_count",
            "shared_pattern_max_focus_profile_count",
            "shared_pattern_max_rank_score",
        ],
        ascending=[False, False, False, False],
    ).head(SHARED_PATTERN_MAX_PAIRS)
    candidates.insert(0, "shared_pattern_rank", range(1, len(candidates) + 1))

    keys = ["condition", "body_site_group"]
    filtered_edges = display_edges.merge(candidates, on=keys, how="inner")
    filtered_edges = filtered_edges.sort_values(
        ["shared_pattern_rank", "trait_rank"],
        ascending=[True, True],
    )
    return filtered_edges, candidates


def plot_combined_direction_sankey(
    display_edges: pd.DataFrame,
    focus_direction: str,
    output_path: Path,
    *,
    title_prefix: str = "Six shared traits",
    subtitle_extra: str = "",
    footer_extra: str = "",
    condition_axis_label: str = "Condition display groups",
    body_site_axis_label: str = "Body-site display groups",
    display_filter_note: str | None = None,
    color_scale_vmax: float | None = None,
    subplot_top: float = 0.89,
    bundle_by_trait_at_body_site: bool = False,
    profile_node_scale: float | None = None,
) -> None:
    """Render one combined condition-to-body-site Sankey for all six traits."""
    both_directions = focus_direction == "both"
    high_support_layout = profile_node_scale is not None
    if both_directions and bundle_by_trait_at_body_site:
        raise ValueError("The bidirectional overlay requires separate direction links.")
    if display_edges.empty:
        msg = f"No display edges available for {focus_direction}."
        raise ValueError(msg)

    focus_label = "increased + decreased" if both_directions else DIRECTION_LABELS[focus_direction]
    comparator_label = (
        "" if both_directions else DIRECTION_LABELS[COMPARATOR_DIRECTIONS[focus_direction]]
    )
    display_edges = display_edges.copy()
    display_edges["color_value"] = (
        display_edges["focus_enriched_mean_guild_z"].fillna(0.0).clip(lower=0.0)
        if both_directions
        else display_edges.apply(value_for_color, axis=1)
    )
    display_edges = add_parallel_offsets(display_edges, separate_directions=both_directions)
    bundles = pd.DataFrame()
    if bundle_by_trait_at_body_site:
        bundles = body_site_trait_bundles(display_edges)
        display_edges = display_edges.merge(
            bundles[
                [
                    "body_site_group",
                    "trait_id",
                    "body_site_bundle_rank",
                    "body_site_bundle_offset",
                ]
            ],
            on=["body_site_group", "trait_id"],
            how="left",
        )

    condition_order_frame = (
        display_edges.groupby("condition", sort=False)
        .agg(
            focus_enriched_profile_count=("focus_enriched_profile_count", "sum"),
            display_trait_count=("trait_id", "nunique"),
            display_trait_edge_count=("trait_id", "count"),
            rank_score=("rank_score", "max"),
        )
        .sort_values(
            [
                "display_trait_count",
                "focus_enriched_profile_count",
                "display_trait_edge_count",
                "rank_score",
            ],
            ascending=[False, False, False, False],
        )
    )
    body_site_order_frame = (
        display_edges.groupby("body_site_group", sort=False)
        .agg(
            focus_enriched_profile_count=("focus_enriched_profile_count", "sum"),
            display_trait_count=("trait_id", "nunique"),
            display_trait_edge_count=("trait_id", "count"),
            background_no_enriched_profile_count=(
                "background_no_enriched_profile_count",
                "sum",
            ),
        )
        .sort_values(
            [
                "display_trait_count",
                "focus_enriched_profile_count",
                "display_trait_edge_count",
                "background_no_enriched_profile_count",
            ],
            ascending=[False, False, False, False],
        )
    )
    condition_order = condition_order_frame.index.tolist()
    body_site_order = body_site_order_frame.index.tolist()

    condition_y = node_positions(condition_order, top=0.89, bottom=0.06)
    body_site_y = node_positions(body_site_order, top=0.89, bottom=0.06)
    condition_stats = combined_node_stats(
        display_edges, "condition", count_profiles=high_support_layout
    )
    body_site_stats = combined_node_stats(
        display_edges, "body_site_group", count_profiles=high_support_layout
    )

    height = max(11.0, 2.2 + 0.54 * max(len(condition_order), len(body_site_order)))
    if both_directions:
        height = max(13.0, height)
    if high_support_layout:
        height = max(14.5, height)
    fig, ax = plt.subplots(figsize=(17.5, height))
    fig.subplots_adjust(left=0.04, right=0.80, top=subplot_top, bottom=0.105)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    source_counts = pd.concat(
        [
            display_edges["focus_enriched_profile_count"],
            display_edges["background_no_enriched_profile_count"],
        ],
        ignore_index=True,
    )
    source_positive_counts = source_counts[source_counts > 0]
    if both_directions:
        source_positive_counts = display_edges["focus_enriched_profile_count"]
    source_min_count = float(source_positive_counts.min())
    source_max_count = float(source_positive_counts.max())
    source_max_enriched_width = 4.6 if bundle_by_trait_at_body_site else 5.7
    source_max_background_width = 5.1 if bundle_by_trait_at_body_site else 6.6
    enriched_widths = scaled_line_width_from_range(
        display_edges["focus_enriched_profile_count"],
        min_count=source_min_count,
        max_count=source_max_count,
        min_width=0.75,
        max_width=source_max_enriched_width,
    )
    background_widths = scaled_line_width_from_range(
        display_edges["background_no_enriched_profile_count"],
        min_count=source_min_count,
        max_count=source_max_count,
        min_width=0.9,
        max_width=source_max_background_width,
    )
    if both_directions:
        background_widths[:] = 0.0
    bundle_enriched_widths = pd.Series(dtype=float)
    bundle_background_widths = pd.Series(dtype=float)
    if bundle_by_trait_at_body_site:
        bundle_counts = pd.concat(
            [
                bundles["focus_enriched_profile_count"],
                bundles["background_no_enriched_profile_count"],
            ],
            ignore_index=True,
        )
        bundle_positive_counts = bundle_counts[bundle_counts > 0]
        bundle_min_count = float(bundle_positive_counts.min())
        bundle_max_count = float(bundle_positive_counts.max())
        bundle_enriched_widths = scaled_line_width_from_range(
            bundles["focus_enriched_profile_count"],
            min_count=bundle_min_count,
            max_count=bundle_max_count,
            min_width=1.6,
            max_width=10.0,
        )
        bundle_background_widths = scaled_line_width_from_range(
            bundles["background_no_enriched_profile_count"],
            min_count=bundle_min_count,
            max_count=bundle_max_count,
            min_width=2.0,
            max_width=11.0,
        )
    scales = trait_color_scales(display_edges, shared_vmax=color_scale_vmax)

    left_x = HIGH_SUPPORT_LEFT_X if high_support_layout else 0.33
    right_x = HIGH_SUPPORT_RIGHT_X if high_support_layout else 0.64
    source_end_x = BODY_SITE_BUNDLE_X if bundle_by_trait_at_body_site else right_x
    ordered = display_edges.sort_values(
        [
            "condition",
            "body_site_group",
            "parallel_rank",
            "focus_enriched_profile_count",
            "rank_score",
            "trait_rank",
        ],
        ascending=[True, True, True, False, False, True],
    )
    enriched_widths = enriched_widths.loc[ordered.index]
    background_widths = background_widths.loc[ordered.index]
    if high_support_layout:
        # Include background stroke thickness when packing single-direction views.
        packing_widths = pd.concat([enriched_widths, background_widths], axis=1).max(axis=1)
        ordered = spaced_bundle_offsets(ordered, packing_widths, ax, condition_y, body_site_y)

    for edge, linewidth in zip(ordered.itertuples(), background_widths, strict=True):
        if linewidth <= 0:
            continue
        y0 = offset_node_y(condition_y[edge.condition], edge.parallel_offset)
        body_offset = (
            edge.body_site_bundle_offset if bundle_by_trait_at_body_site else edge.parallel_offset
        )
        y1 = offset_node_y(body_site_y[edge.body_site_group], body_offset)
        draw_curve(
            ax,
            start=(left_x, condition_y[edge.condition] if high_support_layout else y0),
            end=(source_end_x, body_site_y[edge.body_site_group] if high_support_layout else y1),
            color=EDGE_BACKGROUND,
            linewidth=float(linewidth),
            alpha=0.12 if bundle_by_trait_at_body_site else 0.18,
            zorder=1.0,
            control_x_offset=edge.bundle_dx if high_support_layout else 0.0,
            control_y_offset=edge.bundle_dy if high_support_layout else 0.0,
        )

    if bundle_by_trait_at_body_site:
        ordered_bundles = bundles.sort_values(
            [
                "body_site_group",
                "body_site_bundle_rank",
                "focus_enriched_profile_count",
                "rank_score",
                "trait_rank",
            ],
            ascending=[True, True, False, False, True],
        )
        bundle_background_widths = bundle_background_widths.loc[ordered_bundles.index]
        for bundle, linewidth in zip(
            ordered_bundles.itertuples(),
            bundle_background_widths,
            strict=True,
        ):
            if linewidth <= 0:
                continue
            y = offset_node_y(
                body_site_y[bundle.body_site_group],
                bundle.body_site_bundle_offset,
            )
            draw_curve(
                ax,
                start=(BODY_SITE_BUNDLE_X, y),
                end=(right_x, y),
                color=EDGE_BACKGROUND,
                linewidth=float(linewidth),
                alpha=0.18,
                zorder=1.1,
            )

    for edge, linewidth in zip(ordered.itertuples(), enriched_widths, strict=True):
        signal = max(0.0, float(edge.color_value))
        cmap, norm = scales[edge.trait_id]
        y0 = offset_node_y(condition_y[edge.condition], edge.parallel_offset)
        body_offset = (
            edge.body_site_bundle_offset if bundle_by_trait_at_body_site else edge.parallel_offset
        )
        y1 = offset_node_y(body_site_y[edge.body_site_group], body_offset)
        if both_directions or high_support_layout:
            y0 = condition_y[edge.condition]
            y1 = body_site_y[edge.body_site_group]
        draw_curve(
            ax,
            start=(left_x, y0),
            end=(source_end_x, y1),
            color=cmap(norm(signal)),
            linewidth=float(linewidth),
            alpha=0.92 if both_directions else (0.46 if bundle_by_trait_at_body_site else 0.72),
            zorder=2.0 + ((len(SHARED_TRAITS) - int(edge.parallel_rank)) * 0.03),
            linestyle=decreased_dash_style(float(linewidth))
            if both_directions and edge.focus_direction == "decreased"
            else "-",
            capstyle="butt" if both_directions else "round",
            control_y_offset=edge.bundle_dy
            if high_support_layout
            else (edge.parallel_offset if both_directions else 0.0),
            control_x_offset=edge.bundle_dx if high_support_layout else 0.0,
        )

    if bundle_by_trait_at_body_site:
        bundle_enriched_widths = bundle_enriched_widths.loc[ordered_bundles.index]
        for bundle, linewidth in zip(
            ordered_bundles.itertuples(),
            bundle_enriched_widths,
            strict=True,
        ):
            signal = max(0.0, float(bundle.color_value))
            cmap, norm = scales[bundle.trait_id]
            y = offset_node_y(
                body_site_y[bundle.body_site_group],
                bundle.body_site_bundle_offset,
            )
            draw_curve(
                ax,
                start=(BODY_SITE_BUNDLE_X, y),
                end=(right_x, y),
                color=cmap(norm(signal)),
                linewidth=float(linewidth),
                alpha=0.88,
                zorder=3.0 + ((len(SHARED_TRAITS) - int(bundle.body_site_bundle_rank)) * 0.04),
            )

    for condition in condition_order:
        draw_combined_node(
            ax,
            x=left_x,
            y=condition_y[condition],
            label=condition,
            stats_row=condition_stats.loc[condition],
            align="right",
            radius=profile_node_radius(
                condition_stats.loc[condition, "profile_count"], profile_node_scale
            )
            if high_support_layout
            else 0.012,
        )
    for body_site in body_site_order:
        draw_combined_node(
            ax,
            x=right_x,
            y=body_site_y[body_site],
            label=body_site,
            stats_row=body_site_stats.loc[body_site],
            align="left",
            radius=profile_node_radius(
                body_site_stats.loc[body_site, "profile_count"], profile_node_scale
            )
            if high_support_layout
            else 0.012,
        )

    fig.text(
        0.04,
        0.965,
        f"{title_prefix}: {focus_label} profile Sankey",
        ha="left",
        va="top",
        fontsize=17,
        fontweight="bold",
        color=SLATE_900,
    )
    fig.text(
        0.04,
        0.925,
        wrapped_plot_text(
            "Solid = increased profiles; dashed = decreased profiles. "
            "Color identifies the trait; width = positive-z profile count; "
            "shade = mean positive z-score. "
            "Each direction retains its own top-12 pair selection. "
            "Oval area and n count profiles once per selected condition/site/direction."
            if both_directions and high_support_layout
            else "Solid = increased; dashed = decreased. Node n sums profile-trait memberships."
            if both_directions
            else (
                f"Colored curves are {focus_label} profiles with trait z-score > 0; "
                "parallel trait colors distinguish the six q <= 0.001 traits. "
                "Width = positive-z profile count; shade = mean positive z-score "
                "on a shared numeric scale for all six traits. Within each parallel "
                "condition/body-site stack, curves are ordered thick-to-thin. "
                "Light grey underlays show z <= 0 background for the same "
                f"condition/body-site/trait; TSVs retain the {focus_label} - "
                f"{comparator_label} contrast. Node key: links = plotted "
                "trait-specific links, traits = distinct traits. "
                + (
                    "Oval area and n = profiles counted once across traits, including z <= 0."
                    if high_support_layout
                    else "Node n = positive-z memberships summed over displayed trait links."
                )
                + (
                    " Body-site trunks sum same-color links."
                    if bundle_by_trait_at_body_site
                    else ""
                )
                + (f" {subtitle_extra}" if subtitle_extra else "")
            )
        ),
        ha="left",
        va="top",
        fontsize=9.6,
        color=SLATE_700,
    )
    ax.text(
        0.18,
        0.965,
        condition_axis_label,
        ha="center",
        va="center",
        fontsize=11.5,
        color=SLATE_700,
    )
    ax.text(
        0.77,
        0.965,
        body_site_axis_label,
        ha="center",
        va="center",
        fontsize=11.5,
        color=SLATE_700,
    )

    representative_counts = sorted(
        {
            int(display_edges["focus_enriched_profile_count"].min()),
            int(display_edges["focus_enriched_profile_count"].median()),
            int(display_edges["focus_enriched_profile_count"].max()),
        }
    )
    width_lookup = scaled_line_width_from_range(
        pd.Series(representative_counts, index=representative_counts),
        min_count=source_min_count,
        max_count=source_max_count,
        min_width=0.75,
        max_width=source_max_enriched_width,
    )
    legend_lines = [
        Line2D(
            [0],
            [0],
            color=SLATE_700,
            linewidth=float(width_lookup.loc[count]),
            alpha=0.72,
            solid_capstyle="round",
            label=f"n={count} profiles",
        )
        for count in representative_counts
    ]
    if bundle_by_trait_at_body_site:
        legend_lines.append(
            Line2D(
                [0],
                [0],
                color=SLATE_700,
                linewidth=8.0,
                alpha=0.88,
                solid_capstyle="round",
                label="body-site trunk: summed n",
            )
        )
    background_legend = Line2D(
        [0],
        [0],
        color=EDGE_BACKGROUND,
        linewidth=5.8,
        alpha=0.28,
        solid_capstyle="round",
        label="bg profiles: z <= 0",
    )
    if not both_directions:
        legend_lines.append(background_legend)
    else:
        fig.legend(
            handles=[
                Line2D([0], [0], color=SLATE_700, linewidth=2.5, label="Increased (solid)"),
                Line2D(
                    [0],
                    [0],
                    color=SLATE_700,
                    linewidth=2.5,
                    linestyle=decreased_dash_style(2.5),
                    dash_capstyle="butt",
                    label="Decreased (dashed)",
                ),
            ],
            title="Profile direction",
            loc="upper left",
            bbox_to_anchor=(0.83, 0.39),
            frameon=False,
            fontsize=9,
            title_fontsize=10,
            handlelength=3.5,
        )
    legend = ax.legend(
        handles=legend_lines,
        title=(
            f"Edge width: {focus_label} positive-z profiles per trait link (n)"
            if not bundle_by_trait_at_body_site
            else "Edge width: source n; body-site trunks sum n per trait"
        ),
        loc="lower center",
        bbox_to_anchor=(0.49, -0.035),
        ncol=min(len(legend_lines), 4),
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )
    ax.add_artist(legend)
    add_color_scale_legend(fig, scales, shared_range=color_scale_vmax is not None)

    if display_filter_note is None:
        display_filter_note = (
            "Display filtering uses the existing grouped v3 Sankey rules: at "
            f"least {V3_MIN_FOCUS_ENRICHED_PROFILES} positive-z focus profiles "
            f"and {MIN_STUDIES} studies where possible."
        )
    fig.text(
        0.04,
        0.035,
        wrapped_plot_text(
            (
                "Oval area and n = profiles in displayed pairs, including z <= 0, counted once "
                "across traits; a shared area scale is used for all three high-support views. "
                if high_support_layout
                else "Every line is trait-specific. Node counts are profile-trait memberships "
                "across displayed links, not deduplicated profile totals. "
            )
            + f"{display_filter_note}"
            + (
                " Body-site trunks sum all displayed condition links by trait "
                "color; each body site can show up to six trunks."
                if bundle_by_trait_at_body_site
                else ""
            )
            + (f" {footer_extra}" if footer_extra else "")
        ),
        ha="left",
        va="bottom",
        fontsize=8.1,
        color=SLATE_500,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _extract_bh_family_size(raw_size: object) -> int | None:
    """Return a positive whole-number BH family size when recorded, else None.

    A blank, zero, negative or fractional size is treated as not recorded rather than
    rounded into a plausible count (#1743).
    """
    if isinstance(raw_size, pd.Series) or raw_size is None or pd.isna(raw_size):
        return None
    try:
        numeric = float(str(raw_size))
    except (TypeError, ValueError):
        return None
    if not math.isfinite(numeric) or numeric <= 0 or not numeric.is_integer():
        return None
    return int(numeric)


SELECTION_RULE_NOTE = (
    "select_stratum_traits support, positive-variance, and MediaDive-exclusion filter"
)


def _clean_trait_id(raw_trait_id: object) -> str | None:
    """Return a non-empty trait identifier when present and not NaN, else None (#1875)."""
    if isinstance(raw_trait_id, pd.Series) or raw_trait_id is None or pd.isna(raw_trait_id):
        return None
    text = str(raw_trait_id).strip()
    if not text or text.lower() == "nan":
        return None
    return text


def _trait_stats_table_label() -> str:
    """Return the repo-relative path or filename of the trait stats table (#1876, #1908)."""
    try:
        return TRAIT_STATS_PATH.resolve().relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return TRAIT_STATS_PATH.name


def _extract_retained_trait_count(
    raw_retained: object,
    size: object = None,
    *,
    trait_id: str | None = None,
) -> int | None:
    """Return a positive integer retained count; refuse when below BH family size (#1812)."""
    retained = _extract_bh_family_size(raw_retained)
    family_size = _extract_bh_family_size(size)
    if retained is not None and family_size is not None and retained < family_size:
        cleaned_trait_id = _clean_trait_id(trait_id)
        for_trait = f" for trait {cleaned_trait_id}" if cleaned_trait_id else ""
        msg = (
            f"retained_trait_count ({retained}) cannot be less than "
            f"correction_family_size ({family_size}){for_trait} "
            f"in {_trait_stats_table_label()} (regenerate the trait statistics)"
        )
        raise ValueError(msg)
    return retained


def _format_paired_q_value_family(
    raw_size: object,
    raw_retained: object = None,
    *,
    trait_id: str | None = None,
) -> str:
    """Format the pooled pair-level BH family label or report when unrecorded (#1742)."""
    size = _extract_bh_family_size(raw_size)
    retained = _extract_retained_trait_count(raw_retained, size, trait_id=trait_id)
    if size is None:
        return "family size not recorded"
    retained_clause = (
        f"of {retained} retained" if retained is not None else "retained count not recorded"
    )
    return (
        f"pooled pair-level BH over {size} support/variance-selected traits "
        f"({retained_clause}; {SELECTION_RULE_NOTE})"
    )


def build_trait_summary(
    metadata: pd.DataFrame,
    raw_trait_counts: pd.DataFrame,
    zscores: pd.DataFrame,
    q_stats: pd.DataFrame,
) -> pd.DataFrame:
    """Build a compact audit table for the six selected traits."""
    records: list[dict[str, object]] = []
    family_sizes = (
        pd.to_numeric(q_stats["correction_family_size"], errors="coerce")
        if "correction_family_size" in q_stats.columns
        else pd.Series(dtype=float)
    )
    retained_counts = (
        pd.to_numeric(q_stats["retained_trait_count"], errors="coerce")
        if "retained_trait_count" in q_stats.columns
        else pd.Series(dtype=float)
    )
    for trait in SHARED_TRAITS:
        counts = raw_trait_counts[trait.trait_id]
        z = zscores[trait.trait_id]
        q_row = q_stats.loc[trait.trait_id]
        family_size = _extract_bh_family_size(family_sizes.get(trait.trait_id, float("nan")))
        retained_count = _extract_bh_family_size(retained_counts.get(trait.trait_id, float("nan")))
        record = {
            "trait_id": trait.trait_id,
            "trait_label": trait.label,
            "slug": trait.slug,
            "base_color": trait.base_color,
            "paired_q_value": q_row["q_value"],
            "paired_mean_increased_minus_decreased": q_row["mean_increased_minus_decreased"],
            "paired_direction": q_row["direction"],
            "profile_count": len(metadata),
            "increased_profile_count": int((metadata["inc_dec"] == "inc").sum()),
            "decreased_profile_count": int((metadata["inc_dec"] == "dec").sum()),
            "annotated_profile_count": int((counts > 0).sum()),
            "increased_annotated_profile_count": int(
                ((metadata["inc_dec"] == "inc") & (counts > 0)).sum()
            ),
            "decreased_annotated_profile_count": int(
                ((metadata["inc_dec"] == "dec") & (counts > 0)).sum()
            ),
            "positive_z_profile_count": int((z > 0).sum()),
            "increased_positive_z_profile_count": int(
                ((metadata["inc_dec"] == "inc") & (z > 0)).sum()
            ),
            "decreased_positive_z_profile_count": int(
                ((metadata["inc_dec"] == "dec") & (z > 0)).sum()
            ),
            "bh_family_size": pd.NA if family_size is None else family_size,
            "bh_unfiltered_trait_count": pd.NA if retained_count is None else retained_count,
            "paired_q_value_family": _format_paired_q_value_family(
                family_size, retained_count, trait_id=trait.trait_id
            ),
        }
        records.append(record)
    summary = pd.DataFrame.from_records(records)
    summary["bh_family_size"] = pd.Series(
        summary["bh_family_size"], index=summary.index, dtype="Int64"
    )
    summary["bh_unfiltered_trait_count"] = pd.Series(
        summary["bh_unfiltered_trait_count"], index=summary.index, dtype="Int64"
    )
    return summary


def selection_display_metadata(
    selection: pd.DataFrame,
    *,
    default_bh_family_size: int | None = None,
    default_bh_unfiltered_trait_count: int | None = None,
) -> pd.DataFrame:
    """Label raw p, count finite tests in displayed rows, and preserve the BH family."""
    output = selection.copy()
    finite = np.isfinite(pd.to_numeric(output["paired_p_value"], errors="coerce")).fillna(False)
    output["paired_p_value_type"] = np.where(finite, "nominal", "not_tested")
    output["displayed_nominal_test_count"] = int(finite.sum())
    if "bh_family_size" not in output.columns:
        parsed_default = _extract_bh_family_size(default_bh_family_size)
        output["bh_family_size"] = pd.Series(
            [pd.NA if parsed_default is None else parsed_default] * len(output),
            index=output.index,
            dtype="Int64",
        )
    else:
        parsed_sizes = [_extract_bh_family_size(val) for val in output["bh_family_size"].tolist()]
        output["bh_family_size"] = pd.Series(
            [pd.NA if size is None else size for size in parsed_sizes],
            index=output.index,
            dtype="Int64",
        )
    if "bh_unfiltered_trait_count" not in output.columns:
        parsed_default_retained = _extract_bh_family_size(default_bh_unfiltered_trait_count)
        output["bh_unfiltered_trait_count"] = pd.Series(
            [pd.NA if parsed_default_retained is None else parsed_default_retained] * len(output),
            index=output.index,
            dtype="Int64",
        )
    else:
        parsed_retained = [
            _extract_bh_family_size(val) for val in output["bh_unfiltered_trait_count"].tolist()
        ]
        output["bh_unfiltered_trait_count"] = pd.Series(
            [pd.NA if val is None else val for val in parsed_retained],
            index=output.index,
            dtype="Int64",
        )
    trait_ids = (
        output["trait_id"].tolist() if "trait_id" in output.columns else [None] * len(output)
    )
    output["paired_q_value_family"] = [
        _format_paired_q_value_family(size, retained, trait_id=_clean_trait_id(trait_id))
        for size, retained, trait_id in zip(
            output["bh_family_size"].tolist(),
            output["bh_unfiltered_trait_count"].tolist(),
            trait_ids,
            strict=True,
        )
    ]
    return output


def build_trait_selection(q_stats: pd.DataFrame) -> pd.DataFrame:
    """Write a minimal trait-selection audit table."""
    records: list[dict[str, object]] = []
    family_sizes = (
        pd.to_numeric(q_stats["correction_family_size"], errors="coerce")
        if "correction_family_size" in q_stats.columns
        else pd.Series(dtype=float)
    )
    retained_counts = (
        pd.to_numeric(q_stats["retained_trait_count"], errors="coerce")
        if "retained_trait_count" in q_stats.columns
        else pd.Series(dtype=float)
    )
    for trait in SHARED_TRAITS:
        row = q_stats.loc[trait.trait_id]
        family_size = _extract_bh_family_size(family_sizes.get(trait.trait_id, float("nan")))
        retained_count = _extract_bh_family_size(retained_counts.get(trait.trait_id, float("nan")))
        records.append(
            {
                "trait_id": trait.trait_id,
                "trait_name": trait.label,
                "slug": trait.slug,
                "base_color": trait.base_color,
                "paired_q_value": row["q_value"],
                "paired_p_value": row["p_value"],
                "paired_mean_increased_minus_decreased": row["mean_increased_minus_decreased"],
                "paired_direction": row["direction"],
                "bh_family_size": pd.NA if family_size is None else family_size,
                "bh_unfiltered_trait_count": pd.NA if retained_count is None else retained_count,
            }
        )
    selection = selection_display_metadata(pd.DataFrame.from_records(records))
    ordered_columns = [
        "trait_id",
        "trait_name",
        "slug",
        "base_color",
        "paired_q_value",
        "paired_p_value",
        "paired_mean_increased_minus_decreased",
        "paired_direction",
        "paired_p_value_type",
        "displayed_nominal_test_count",
        "bh_family_size",
        "bh_unfiltered_trait_count",
        "paired_q_value_family",
    ]
    return selection[ordered_columns]


def write_direction_outputs(
    all_edges: pd.DataFrame,
    all_display_edges: pd.DataFrame,
    condition_rollups: pd.DataFrame,
    body_site_rollups: pd.DataFrame,
) -> pd.DataFrame:
    """Write the two combined Sankeys and their direction-specific TSVs."""
    output_records: list[dict[str, object]] = []
    color_vmax = shared_color_vmax(all_display_edges)
    for focus_direction, focus_label in DIRECTION_LABELS.items():
        analysis_key = f"six_shared_traits_{focus_label}"
        stem = f"{analysis_key}_profile_sankey"
        edges = all_edges[all_edges["focus_direction"] == focus_label].copy()
        display_edges = all_display_edges[
            all_display_edges["focus_direction"] == focus_label
        ].copy()
        condition_subset = condition_rollups[
            condition_rollups["focus_direction"] == focus_label
        ].copy()
        body_site_subset = body_site_rollups[
            body_site_rollups["focus_direction"] == focus_label
        ].copy()

        edges_path = OUTPUT_DIR / f"{stem}_edges.tsv"
        display_edges_path = OUTPUT_DIR / f"{stem}_display_edges.tsv"
        condition_rollups_path = OUTPUT_DIR / f"{stem}_condition_rollups.tsv"
        body_site_rollups_path = OUTPUT_DIR / f"{stem}_body_site_rollups.tsv"
        png_path = OUTPUT_DIR / f"{stem}.png"

        edges.to_csv(edges_path, sep="\t", index=False)
        display_edges.to_csv(display_edges_path, sep="\t", index=False)
        condition_subset.to_csv(condition_rollups_path, sep="\t", index=False)
        body_site_subset.to_csv(body_site_rollups_path, sep="\t", index=False)
        plot_combined_direction_sankey(
            display_edges,
            focus_direction,
            png_path,
            color_scale_vmax=color_vmax,
            subplot_top=0.855,
            bundle_by_trait_at_body_site=True,
        )

        output_records.append(
            {
                "analysis": analysis_key,
                "figure_type": "combined_direction",
                "trait_id": "all",
                "trait_label": "all six shared traits",
                "trait_slug": "all",
                "focus_direction": focus_label,
                "trait_count": display_edges["trait_id"].nunique(),
                "edge_count": len(edges),
                "display_edge_count": len(display_edges),
                "png_path": png_path.relative_to(REPO_ROOT).as_posix(),
                "edges_path": edges_path.relative_to(REPO_ROOT).as_posix(),
                "display_edges_path": display_edges_path.relative_to(REPO_ROOT).as_posix(),
                "condition_rollups_path": condition_rollups_path.relative_to(REPO_ROOT).as_posix(),
                "body_site_rollups_path": body_site_rollups_path.relative_to(REPO_ROOT).as_posix(),
            }
        )
    return pd.DataFrame.from_records(output_records)


def write_trait_lane_outputs(
    all_edges: pd.DataFrame,
    all_display_edges: pd.DataFrame,
) -> pd.DataFrame:
    """Write two combined six-lane Sankey figures."""
    output_records: list[dict[str, object]] = []
    for focus_direction, focus_label in DIRECTION_LABELS.items():
        analysis_key = f"six_shared_traits_{focus_label}_trait_lanes"
        stem = f"{analysis_key}_profile_sankey"
        edges = all_edges[all_edges["focus_direction"] == focus_label].copy()
        display_edges = all_display_edges[
            all_display_edges["focus_direction"] == focus_label
        ].copy()

        display_edges_path = OUTPUT_DIR / f"{stem}_display_edges.tsv"
        png_path = OUTPUT_DIR / f"{stem}.png"

        display_edges.to_csv(display_edges_path, sep="\t", index=False)
        plot_trait_lane_direction_sankey(display_edges, focus_direction, png_path)

        output_records.append(
            {
                "analysis": analysis_key,
                "figure_type": "combined_trait_lanes",
                "trait_id": "all",
                "trait_label": "all six shared traits",
                "trait_slug": "all",
                "focus_direction": focus_label,
                "trait_count": display_edges["trait_id"].nunique(),
                "edge_count": len(edges),
                "display_edge_count": len(display_edges),
                "png_path": png_path.relative_to(REPO_ROOT).as_posix(),
                "edges_path": (
                    OUTPUT_DIR / f"six_shared_traits_{focus_label}_profile_sankey_edges.tsv"
                )
                .relative_to(REPO_ROOT)
                .as_posix(),
                "display_edges_path": display_edges_path.relative_to(REPO_ROOT).as_posix(),
                "condition_rollups_path": (
                    OUTPUT_DIR
                    / f"six_shared_traits_{focus_label}_profile_sankey_condition_rollups.tsv"
                )
                .relative_to(REPO_ROOT)
                .as_posix(),
                "body_site_rollups_path": (
                    OUTPUT_DIR
                    / f"six_shared_traits_{focus_label}_profile_sankey_body_site_rollups.tsv"
                )
                .relative_to(REPO_ROOT)
                .as_posix(),
            }
        )
    return pd.DataFrame.from_records(output_records)


def write_shared_high_support_outputs(
    all_edges: pd.DataFrame,
    all_display_edges: pd.DataFrame,
) -> pd.DataFrame:
    """Write two reduced overlays focused on shared/high-support links."""
    output_records: list[dict[str, object]] = []
    color_vmax = shared_color_vmax(all_display_edges)
    for focus_direction, focus_label in DIRECTION_LABELS.items():
        analysis_key = f"six_shared_traits_{focus_label}_shared_high_support"
        stem = f"{analysis_key}_profile_sankey"
        direction_edges = all_edges[all_edges["focus_direction"] == focus_label].copy()
        direction_display_edges = all_display_edges[
            all_display_edges["focus_direction"] == focus_label
        ].copy()
        display_edges, pair_selection = select_shared_high_support_display_edges(
            direction_display_edges
        )

        selected_keys = pair_selection[
            [
                "condition",
                "body_site_group",
                "shared_pattern_rank",
                "shared_pattern_trait_count",
                "shared_pattern_focus_profile_count",
                "shared_pattern_max_focus_profile_count",
            ]
        ]
        edges = direction_edges.merge(
            selected_keys,
            on=["condition", "body_site_group"],
            how="inner",
        )
        display_keys = set(
            zip(
                display_edges["trait_id"],
                display_edges["condition"],
                display_edges["body_site_group"],
                strict=True,
            )
        )
        edges["displayed_in_shared_high_support_map"] = [
            (trait_id, condition, body_site) in display_keys
            for trait_id, condition, body_site in zip(
                edges["trait_id"],
                edges["condition"],
                edges["body_site_group"],
                strict=True,
            )
        ]

        edges_path = OUTPUT_DIR / f"{stem}_edges.tsv"
        display_edges_path = OUTPUT_DIR / f"{stem}_display_edges.tsv"
        pair_selection_path = OUTPUT_DIR / f"{stem}_selected_pairs.tsv"
        png_path = OUTPUT_DIR / f"{stem}.png"

        edges.to_csv(edges_path, sep="\t", index=False)
        display_edges.to_csv(display_edges_path, sep="\t", index=False)
        pair_selection.to_csv(pair_selection_path, sep="\t", index=False)
        plot_combined_direction_sankey(
            display_edges,
            focus_direction,
            png_path,
            title_prefix="Six shared traits shared/high-support",
            subtitle_extra=(
                f"Reduced overlay: top {len(pair_selection)} condition/body-site "
                "pairs ranked by trait recurrence and profile support."
            ),
            footer_extra=(
                f"Pair selection starts from links shared by at least "
                f"{SHARED_PATTERN_MIN_TRAITS} traits or with at least "
                f"{SHARED_PATTERN_HIGH_SUPPORT_MIN_PROFILES} positive-z profiles, "
                f"then keeps the top {SHARED_PATTERN_MAX_PAIRS} pairs."
            ),
            color_scale_vmax=color_vmax,
            profile_node_scale=high_support_node_scale(all_display_edges),
        )

        output_records.append(
            {
                "analysis": analysis_key,
                "figure_type": "combined_shared_high_support",
                "trait_id": "all",
                "trait_label": "all six shared traits",
                "trait_slug": "all",
                "focus_direction": focus_label,
                "trait_count": display_edges["trait_id"].nunique(),
                "edge_count": len(edges),
                "display_edge_count": len(display_edges),
                "selected_pair_count": len(pair_selection),
                "png_path": png_path.relative_to(REPO_ROOT).as_posix(),
                "edges_path": edges_path.relative_to(REPO_ROOT).as_posix(),
                "display_edges_path": display_edges_path.relative_to(REPO_ROOT).as_posix(),
                "selected_pairs_path": pair_selection_path.relative_to(REPO_ROOT).as_posix(),
                "condition_rollups_path": "",
                "body_site_rollups_path": "",
            }
        )
    return pd.DataFrame.from_records(output_records)


def write_bidirectional_high_support_outputs(
    all_edges: pd.DataFrame,
    all_display_edges: pd.DataFrame,
) -> pd.DataFrame:
    """Overlay the existing per-direction selections without merging their counts."""
    selected_frames = []
    pair_frames = []
    for direction in DIRECTION_LABELS.values():
        selected, pairs = select_shared_high_support_display_edges(
            all_display_edges[all_display_edges["focus_direction"] == direction]
        )
        selected_frames.append(selected)
        pair_frames.append(pairs.assign(focus_direction=direction))
    display_edges = pd.concat(selected_frames, ignore_index=True)
    pair_selection = pd.concat(pair_frames, ignore_index=True)
    direction_keys = ["condition", "body_site_group", "focus_direction"]
    edge_keys = [*direction_keys, "trait_id"]
    edges = all_edges.merge(pair_selection, on=direction_keys, how="inner", validate="many_to_one")
    edges = edges.merge(
        display_edges[edge_keys].assign(displayed_in_shared_high_support_map=True),
        on=edge_keys,
        how="left",
        validate="one_to_one",
    )
    edges["displayed_in_shared_high_support_map"] = edges[
        "displayed_in_shared_high_support_map"
    ].eq(True)
    for frame in [edges, display_edges]:
        frame["line_style"] = frame["focus_direction"].map(
            {"increased": "solid", "decreased": "dashed"}
        )

    png_path = OUTPUT_DIR / f"{BIDIRECTIONAL_STEM}.png"
    edges_path = OUTPUT_DIR / f"{BIDIRECTIONAL_STEM}_edges.tsv"
    display_path = OUTPUT_DIR / f"{BIDIRECTIONAL_STEM}_display_edges.tsv"
    pairs_path = OUTPUT_DIR / f"{BIDIRECTIONAL_STEM}_selected_pairs.tsv"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    edges.to_csv(edges_path, sep="\t", index=False)
    display_edges.to_csv(display_path, sep="\t", index=False)
    pair_selection.to_csv(pairs_path, sep="\t", index=False)
    plot_combined_direction_sankey(
        display_edges,
        "both",
        png_path,
        title_prefix="Six shared traits, high support",
        profile_node_scale=high_support_node_scale(all_display_edges),
        subplot_top=0.89,
        color_scale_vmax=max(0.4, float(all_display_edges["focus_enriched_mean_guild_z"].max())),
        footer_extra=(
            f"Top {SHARED_PATTERN_MAX_PAIRS} pairs per direction, among pairs shared by "
            f"at least {SHARED_PATTERN_MIN_TRAITS} traits or with at least "
            f"{SHARED_PATTERN_HIGH_SUPPORT_MIN_PROFILES} positive-z profiles in one trait. "
            "Background counts remain in the TSVs; grey underlays are omitted."
        ),
    )
    return pd.DataFrame.from_records(
        [
            {
                "analysis": BIDIRECTIONAL_ANALYSIS,
                "figure_type": "bidirectional_shared_high_support",
                "trait_id": "all",
                "trait_label": "all six shared traits",
                "trait_slug": "all",
                "focus_direction": "both",
                "trait_count": display_edges["trait_id"].nunique(),
                "edge_count": len(edges),
                "display_edge_count": len(display_edges),
                "selected_pair_count": len(pair_selection[direction_keys[:2]].drop_duplicates()),
                "png_path": png_path.relative_to(REPO_ROOT).as_posix(),
                "edges_path": edges_path.relative_to(REPO_ROOT).as_posix(),
                "display_edges_path": display_path.relative_to(REPO_ROOT).as_posix(),
                "selected_pairs_path": pairs_path.relative_to(REPO_ROOT).as_posix(),
                "condition_rollups_path": "",
                "body_site_rollups_path": "",
            }
        ]
    )


def write_bidirectional_readme_note() -> None:
    """Update only this variant's note, preserving the other generated analyses."""
    path = OUTPUT_DIR / "README.md"
    text = path.read_text(encoding="utf-8") if path.exists() else "# Six Shared Traits Sankeys\n"
    section = (
        f"{BIDIRECTIONAL_README_HEADING}\n\n"
        f"![Combined high-support Sankey]({BIDIRECTIONAL_STEM}.png)\n\n"
        "Solid colored curves show increased profiles and dashed colored curves show "
        "decreased profiles. Both run from condition to body site; the line style "
        "describes the profile direction, not a negative trait z-score. A colored "
        "curve represents positive-z support for one trait in one direction. "
        "Hue identifies the trait, width encodes its positive-z profile count, and "
        "shade encodes its mean positive z-score on a shared numeric scale.\n\n"
        f"The top {SHARED_PATTERN_MAX_PAIRS} pairs are selected independently for each "
        "direction using the same rules as the separate high-support plots. Their "
        "union is displayed without combining increased and decreased counts. "
        "A missing direction means that link was not selected for display, not "
        "necessarily that its support is zero. Oval area and node n count all profiles "
        "in selected condition/site/direction cells once across traits, including z <= 0. "
        "The three high-support views share one area scale. Curves within each pair "
        "are spaced by stroke width, and decreased curves have seven-point strokes "
        "separated by nine-point gaps. Grey background underlays are omitted for readability; "
        "background counts remain in the tables.\n\n"
        f"- Displayed links and direction: `{BIDIRECTIONAL_STEM}_display_edges.tsv`\n"
        f"- All edges for selected direction/pair keys: `{BIDIRECTIONAL_STEM}_edges.tsv`\n"
        f"- Pair ranks within each direction: `{BIDIRECTIONAL_STEM}_selected_pairs.tsv`\n\n"
        "Regenerate this overlay from the existing grouped Sankey edge tables with "
        "`just six-shared-trait-combined-sankey`. Redraw all three saved high-support "
        "selections with `just six-shared-trait-high-support-sankeys`; that recipe "
        "also exports `_nodes.tsv` tables recording profile totals and oval radii. "
        "Analytical edge and pair-selection tables are preserved.\n"
    )
    before, found, after = text.partition(BIDIRECTIONAL_README_HEADING)
    if found:
        _, next_heading, remaining = after.partition("\n## ")
        text = before.rstrip() + "\n\n" + section
        if next_heading:
            text += "\n## " + remaining
    else:
        text = text.rstrip() + "\n\n" + section
    path.write_text(text, encoding="utf-8")


def regenerate_bidirectional_high_support() -> None:
    """Regenerate this overlay from saved tables without resetting the output folder."""
    frames = {}
    for table in ["edges", "display_edges"]:
        frames[table] = pd.concat(
            [
                read_tsv(OUTPUT_DIR / f"six_shared_traits_{direction}_profile_sankey_{table}.tsv")
                for direction in DIRECTION_LABELS.values()
            ],
            ignore_index=True,
        )
    new_manifest = write_bidirectional_high_support_outputs(
        frames["edges"], frames["display_edges"]
    )
    manifest_path = OUTPUT_DIR / "six_shared_trait_sankey_manifest.tsv"
    manifest = read_tsv(manifest_path)
    manifest = manifest[manifest["analysis"] != BIDIRECTIONAL_ANALYSIS]
    pd.concat([manifest, new_manifest], ignore_index=True).to_csv(
        manifest_path, sep="\t", index=False
    )
    write_bidirectional_readme_note()
    print(f"Wrote {OUTPUT_DIR / (BIDIRECTIONAL_STEM + '.png')}")
    print(new_manifest[["display_edge_count", "selected_pair_count"]].to_string(index=False))


def regenerate_high_support_layouts() -> None:
    """Redraw the three saved selections without changing analytical edge tables."""
    frames = {
        direction: read_tsv(
            OUTPUT_DIR
            / f"six_shared_traits_{label}_shared_high_support_profile_sankey_display_edges.tsv"
        )
        for direction, label in DIRECTION_LABELS.items()
    }
    frames["both"] = read_tsv(OUTPUT_DIR / f"{BIDIRECTIONAL_STEM}_display_edges.tsv")
    scale = high_support_node_scale(frames["both"], already_selected=True)
    # Preserve the established global color range rather than refitting to the
    # smaller displayed high-support subset.
    color_reference = pd.concat(
        [
            read_tsv(OUTPUT_DIR / f"six_shared_traits_{label}_profile_sankey_display_edges.tsv")
            for label in DIRECTION_LABELS.values()
        ],
        ignore_index=True,
    )
    vmax = shared_color_vmax(color_reference)
    for direction, edges in frames.items():
        stem = (
            BIDIRECTIONAL_STEM
            if direction == "both"
            else (
                f"six_shared_traits_{DIRECTION_LABELS[direction]}_shared_high_support_profile_sankey"
            )
        )
        plot_combined_direction_sankey(
            edges,
            direction,
            OUTPUT_DIR / f"{stem}.png",
            title_prefix="Six shared traits, high support",
            color_scale_vmax=(
                max(0.4, float(color_reference["focus_enriched_mean_guild_z"].max()))
                if direction == "both"
                else vmax
            ),
            profile_node_scale=scale,
            footer_extra="Each direction retains its top-12 condition/site pair selection.",
        )
        nodes = pd.concat(
            [
                combined_node_stats(edges, column, count_profiles=True)
                .rename_axis("label")
                .reset_index()
                .assign(node_type=column)
                for column in ("condition", "body_site_group")
            ],
            ignore_index=True,
        )
        nodes["area_scale_max_profiles"] = scale
        nodes["radius_axis_units"] = nodes["profile_count"].map(
            lambda n: profile_node_radius(n, scale)
        )
        nodes.to_csv(OUTPUT_DIR / f"{stem}_nodes.tsv", sep="\t", index=False)
        print(f"Wrote {OUTPUT_DIR / (stem + '.png')}")
    write_bidirectional_readme_note()


def write_individual_condition_outputs(
    all_edges: pd.DataFrame,
    all_display_edges: pd.DataFrame,
    condition_rollups: pd.DataFrame,
    body_site_rollups: pd.DataFrame,
) -> pd.DataFrame:
    """Write two combined Sankeys with individual conditions and grouped body sites."""
    output_records: list[dict[str, object]] = []
    color_vmax = shared_color_vmax(all_display_edges)
    for focus_direction, focus_label in DIRECTION_LABELS.items():
        analysis_key = f"six_shared_traits_{focus_label}_individual_conditions"
        stem = f"{analysis_key}_profile_sankey"
        edges = all_edges[all_edges["focus_direction"] == focus_label].copy()
        display_edges = all_display_edges[
            all_display_edges["focus_direction"] == focus_label
        ].copy()
        condition_subset = condition_rollups[
            condition_rollups["focus_direction"] == focus_label
        ].copy()
        body_site_subset = body_site_rollups[
            body_site_rollups["focus_direction"] == focus_label
        ].copy()

        edges_path = OUTPUT_DIR / f"{stem}_edges.tsv"
        display_edges_path = OUTPUT_DIR / f"{stem}_display_edges.tsv"
        condition_rollups_path = OUTPUT_DIR / f"{stem}_condition_rollups.tsv"
        body_site_rollups_path = OUTPUT_DIR / f"{stem}_body_site_rollups.tsv"
        png_path = OUTPUT_DIR / f"{stem}.png"

        edges.to_csv(edges_path, sep="\t", index=False)
        display_edges.to_csv(display_edges_path, sep="\t", index=False)
        condition_subset.to_csv(condition_rollups_path, sep="\t", index=False)
        body_site_subset.to_csv(body_site_rollups_path, sep="\t", index=False)
        plot_combined_direction_sankey(
            display_edges,
            focus_direction,
            png_path,
            title_prefix="Six shared traits, individual conditions",
            subtitle_extra=(
                "Conditions use raw individual labels; body sites keep grouped v3 labels."
            ),
            footer_extra=(
                "Hybrid display mode keeps individual condition labels on the "
                "left and grouped v3 body-site labels on the right. Same-trait "
                "profiles from one condition into the same body-site group are "
                "summed into one colored link."
            ),
            condition_axis_label="Individual conditions",
            body_site_axis_label="Body-site display groups",
            display_filter_note=(
                "Display filtering uses the existing v3 thresholds after "
                "aggregating by raw condition, grouped body-site label, and trait: "
                f"at least {V3_MIN_FOCUS_ENRICHED_PROFILES} positive-z focus "
                f"profiles and {MIN_STUDIES} studies where possible."
            ),
            color_scale_vmax=color_vmax,
            subplot_top=0.855,
            bundle_by_trait_at_body_site=True,
        )

        output_records.append(
            {
                "analysis": analysis_key,
                "figure_type": "combined_individual_conditions",
                "trait_id": "all",
                "trait_label": "all six shared traits",
                "trait_slug": "all",
                "focus_direction": focus_label,
                "trait_count": display_edges["trait_id"].nunique(),
                "edge_count": len(edges),
                "display_edge_count": len(display_edges),
                "png_path": png_path.relative_to(REPO_ROOT).as_posix(),
                "edges_path": edges_path.relative_to(REPO_ROOT).as_posix(),
                "display_edges_path": display_edges_path.relative_to(REPO_ROOT).as_posix(),
                "condition_rollups_path": condition_rollups_path.relative_to(REPO_ROOT).as_posix(),
                "body_site_rollups_path": body_site_rollups_path.relative_to(REPO_ROOT).as_posix(),
            }
        )
    return pd.DataFrame.from_records(output_records)


def write_individual_outputs(
    all_edges: pd.DataFrame,
    all_display_edges: pd.DataFrame,
    condition_rollups: pd.DataFrame,
    body_site_rollups: pd.DataFrame,
    trait_selection: pd.DataFrame,
) -> pd.DataFrame:
    """Write the twelve individual trait-direction Sankeys and TSVs."""
    output_records: list[dict[str, object]] = []
    for trait in SHARED_TRAITS:
        selection_display_metadata(
            trait_selection[trait_selection["trait_id"] == trait.trait_id]
        ).to_csv(OUTPUT_DIR / f"{trait.slug}_trait_selection.tsv", sep="\t", index=False)

        for focus_direction, focus_label in DIRECTION_LABELS.items():
            analysis_key = f"{trait.slug}_{focus_label}"
            stem = output_stem(trait, focus_direction)
            edges = all_edges[all_edges["analysis"] == analysis_key].copy()
            display_edges = all_display_edges[all_display_edges["analysis"] == analysis_key].copy()
            condition_subset = condition_rollups[
                condition_rollups["analysis"] == analysis_key
            ].copy()
            body_site_subset = body_site_rollups[
                body_site_rollups["analysis"] == analysis_key
            ].copy()

            edges_path = OUTPUT_DIR / f"{stem}_edges.tsv"
            display_edges_path = OUTPUT_DIR / f"{stem}_display_edges.tsv"
            condition_rollups_path = OUTPUT_DIR / f"{stem}_condition_rollups.tsv"
            body_site_rollups_path = OUTPUT_DIR / f"{stem}_body_site_rollups.tsv"
            png_path = OUTPUT_DIR / f"{stem}.png"

            edges.to_csv(edges_path, sep="\t", index=False)
            display_edges.to_csv(display_edges_path, sep="\t", index=False)
            condition_subset.to_csv(condition_rollups_path, sep="\t", index=False)
            body_site_subset.to_csv(body_site_rollups_path, sep="\t", index=False)
            plot_single_trait_sankey(display_edges, trait, focus_direction, png_path)

            output_records.append(
                {
                    "analysis": analysis_key,
                    "figure_type": "single_trait_direction",
                    "trait_id": trait.trait_id,
                    "trait_label": trait.label,
                    "trait_slug": trait.slug,
                    "focus_direction": focus_label,
                    "trait_count": 1,
                    "edge_count": len(edges),
                    "display_edge_count": len(display_edges),
                    "png_path": png_path.relative_to(REPO_ROOT).as_posix(),
                    "edges_path": edges_path.relative_to(REPO_ROOT).as_posix(),
                    "display_edges_path": display_edges_path.relative_to(REPO_ROOT).as_posix(),
                    "condition_rollups_path": condition_rollups_path.relative_to(
                        REPO_ROOT
                    ).as_posix(),
                    "body_site_rollups_path": body_site_rollups_path.relative_to(
                        REPO_ROOT
                    ).as_posix(),
                }
            )
    return pd.DataFrame.from_records(output_records)


def group_hiv_sensitivity(
    metadata: pd.DataFrame,
    zscores: pd.DataFrame,
    trait_order: pd.DataFrame,
    views: pd.DataFrame,
) -> pd.DataFrame:
    """Grouped-condition results with every HIV contrast and with HIV-vs-control ones only.

    One row per cell that passes BH under either choice, in the two-sided screen and in each
    one-sided view (#2605).
    """
    key = ["view_key", "condition", "body_site_group", "trait_id", "trait_label"]
    mode = next(mode for mode in CONTRAST_MODES if mode.key == "grouped")
    view_keys = (mode.increased_view_key, mode.decreased_view_key)
    choices = []
    for name, hiv_vs_control_only in (("all_contrasts", False), ("hiv_vs_control", True)):
        edges, display_edges, _, _ = build_trait_direction_tables(
            metadata, zscores, hiv_vs_control_only=hiv_vs_control_only
        )
        sides = [edges[edges["focus_direction"] == side] for side in ("increased", "decreased")]
        tables = [prepare_contrast_cells(sides[0], sides[1], mode, trait_order)]
        for _, view in views[views["view_key"].isin(view_keys)].iterrows():
            shown = display_edges[display_edges["focus_direction"] == view["focus_direction"]]
            tables.append(prepare_pattern_cells(shown, view, trait_order))
        cells = pd.concat(tables, ignore_index=True).set_index(key)
        columns = cells[["fisher_p_value", "fisher_q_value", "selected_after_bh"]]
        choices.append(columns.add_suffix(f"_{name}"))
    both = choices[0].join(choices[1], how="outer")
    selected = both.filter(like="selected_after_bh").eq(True).any(axis=1)
    cells = both[selected].reset_index()
    # Count experiments with at least one profile excluded from the direct comparison.
    config = single_trait_map_config(SHARED_TRAITS[0], "inc")
    scored = score_profiles(metadata, zscores, SHARED_TRAITS[0])
    profiles, _, _ = add_v3_display_rollups(scored, config, display_mode=V3_GROUPED_MODE)
    other = profiles[~profiles.index.isin(condition_strata(metadata).index)]
    counts = other.groupby(["condition", "body_site_group"])["experiment_id"].nunique()
    site = pd.MultiIndex.from_frame(cells[["condition", "body_site_group"]])
    cells["other_hiv_experiments"] = counts.reindex(site).fillna(0).astype(int).to_numpy()
    return cells


def write_readme(summary: pd.DataFrame, output_manifest: pd.DataFrame) -> None:
    """Write a concise methods note and file index for the generated outputs."""
    lines = [
        "# Six Shared Traits Sankeys",
        "",
        "These outputs render the six pooled paired-contrast traits with "
        "`q_value <= 0.001` as two combined condition-to-body-site Sankey maps "
        "plus readability variants and twelve individual trait-direction Sankey "
        "maps.",
        "",
        "## Inputs",
        "",
        f"- Profile counts: `{PROFILE_MATRIX_PATH.relative_to(REPO_ROOT).as_posix()}`",
        f"- Human profile metadata: `{PROFILE_METADATA_PATH.relative_to(REPO_ROOT).as_posix()}`",
        f"- Paired trait statistics: `{TRAIT_STATS_PATH.relative_to(REPO_ROOT).as_posix()}`",
        "",
        "## Scoring",
        "",
        "For each trait, raw KG-Microbe trait counts were divided by the profile's "
        "total trait signal, scaled per 1,000 counts, log1p-transformed, and "
        "standardized to z-scores across the human-host profile universe used by "
        "the existing study trait profile maps. Each trait is then treated as a "
        "one-trait guild.",
        "",
        "## Combined Readability Variants",
        "",
        "- `combined_direction`: all-edge overlay for one profile direction, "
        "with same-color links bundled into one summed trunk per body site.",
        "- `combined_trait_lanes`: option 1; one figure per direction with six stacked "
        "trait lanes, preserving all displayed trait-specific links while separating "
        "line crossings by trait.",
        "- `combined_shared_high_support`: option 2; one reduced overlay per direction, "
        f"limited to the top {SHARED_PATTERN_MAX_PAIRS} condition/body-site pairs "
        f"selected from pairs shared by at least {SHARED_PATTERN_MIN_TRAITS} traits "
        f"or with at least {SHARED_PATTERN_HIGH_SUPPORT_MIN_PROFILES} positive-z "
        "focus profiles.",
        "- `combined_individual_conditions`: one figure per direction with raw "
        "individual condition labels on the left and grouped v3 body-site labels "
        "on the right. Same-trait records from one condition into one body-site "
        "group are summed into a single colored link, then bundled into one "
        "body-site trunk per trait color.",
        "- `single_trait_direction`: individual one-trait, one-direction Sankeys.",
        "",
        f"Individual conditions: {HIV_STRATUM_NOTE} "
        f"Grouped conditions {GROUP_HIV_RULE}, and the infectious-disease coccus and "
        "cellulose findings depend on that rule: "
        f"`{GROUP_SENSITIVITY_FILENAME}` gives the grouped results both ways.",
        "",
        "The combined maps retain the individual trait-direction edge records. "
        "Every colored curve in the combined maps is a trait-specific "
        "condition/body-site link. The individual maps show one trait and one "
        "profile direction per figure. Curve width is the focus-direction "
        "positive-z profile count for that trait and shade is the mean positive "
        "focus-profile z-score. The overlay maps use the same numeric color "
        "range for all six trait-specific monochrome scales. Light grey underlays "
        "show the z <= 0 background for the same condition/body-site/trait link. "
        "Parallel curves sharing a condition/body-site pair are ordered by edge "
        "width from thickest to thinnest. In `combined_direction` and "
        "`combined_individual_conditions`, links approaching each body-site node "
        "merge into at most six colored trunks, one per trait color scale.",
        "",
        "Image node keys spell out the compact labels used in the PNGs: `n=` is "
        "positive-z focus-profile support, `s=` is the unique study count for "
        "`n`, `bg=` is z <= 0 background-profile support, `links=` is plotted "
        "trait-specific link count, and `traits=` is the number of distinct "
        "traits represented at a combined-map node.",
        "",
        "Node counts are profile-trait memberships across displayed links, not "
        "deduplicated profile totals. Use the edge TSVs for exact trait-specific "
        "counts, study IDs, raw rolled-up labels, and increased-minus-decreased "
        "contrasts.",
        "",
        "## Traits",
        "",
        "| trait | ID | color | q-value | paired direction | profile count | positive-z profiles |",
        "| --- | --- | --- | ---: | --- | ---: | ---: |",
    ]
    for row in summary.itertuples(index=False):
        lines.append(
            f"| {row.trait_label} | `{row.trait_id}` | `{row.base_color}` | "
            f"{row.paired_q_value:.3g} | {row.paired_direction} | "
            f"{row.profile_count} | {row.positive_z_profile_count} |"
        )

    lines.extend(
        [
            "",
            "## Outputs",
            "",
            "| analysis | type | PNG | displayed trait links | selected pairs | all edge rows |",
            "| --- | --- | --- | ---: | ---: | ---: |",
        ]
    )
    for row in output_manifest.itertuples(index=False):
        selected_pairs = getattr(row, "selected_pair_count", pd.NA)
        selected_pairs_text = "" if pd.isna(selected_pairs) else str(int(float(selected_pairs)))
        lines.append(
            f"| {row.analysis} | {row.figure_type} | `{row.png_path}` | "
            f"{row.display_edge_count} | {selected_pairs_text} | {row.edge_count} |"
        )
    lines.append("")
    (OUTPUT_DIR / "README.md").write_text("\n".join(lines), encoding="utf-8")


def declared_shared_traits(
    trait_list: DeclaredTraitList,
    columns_path: Path,
) -> tuple[SharedTrait, ...]:
    """Name declared traits from the trait columns table; no per-trait colours (#1054)."""
    labels = trait_labels(read_tsv(columns_path), trait_list.trait_ids)
    return tuple(
        SharedTrait(
            trait_id=trait_id,
            label=labels[trait_id],
            slug=re.sub(r"[^a-z0-9]+", "_", labels[trait_id].lower()).strip("_"),
            base_color=NODE_EDGE,
        )
        for trait_id in trait_list.trait_ids
    )


def write_trait_list_contrasts(
    trait_list: DeclaredTraitList,
    output_dir: Path,
    *,
    profiles_path: Path = PROFILE_MATRIX_PATH,
    metadata_path: Path = PROFILE_METADATA_PATH,
    columns_path: Path = TRAIT_COLUMNS_PATH,
    code_commit: str = "",
    stool_group_count: int = 6,
) -> pd.DataFrame:
    """Write signed direction contrasts for a declared trait list (#1054).

    Z-scores, condition/body-site rollups and edge tables come from the functions the
    six-trait maps use, and each cell from the heatmap module's contrast code. Only
    the edge tables, the contrast table and provenance are written; no figures.
    """
    # The six-trait run clears its directory and refuses nested ones (#1083).
    if output_dir.resolve().is_relative_to(OUTPUT_DIR.resolve()):
        raise ValueError("Trait-list contrasts need a directory outside the six-trait one")
    if (
        isinstance(stool_group_count, bool)
        or not isinstance(stool_group_count, int)
        or stool_group_count < 1
    ):
        raise ValueError("stool_group_count must be a positive integer")
    output_dir.mkdir(parents=True, exist_ok=True)
    traits = declared_shared_traits(trait_list, columns_path)
    metadata = load_profile_metadata(metadata_path, preserve_exact_body_site=True)
    raw_counts = load_raw_trait_counts(traits, metadata, profiles_path)
    zscores = build_zscore_matrix(raw_counts, metadata, traits)
    edges_by_mode = {
        "grouped": build_trait_direction_tables(metadata, zscores, traits)[0],
        "individual_conditions": build_individual_condition_direction_tables(
            metadata, zscores, traits
        )[0],
    }
    for mode in CONTRAST_MODES:
        edges = edges_by_mode[mode.key]
        for focus_label, view_key in (
            ("increased", mode.increased_view_key),
            ("decreased", mode.decreased_view_key),
        ):
            edges[edges["focus_direction"] == focus_label].to_csv(
                output_dir / trait_list_edges_filename(view_key), sep="\t", index=False
            )
    # Keep the corpus-wide z reference; only the grouping population becomes stool.
    stool_metadata = exact_stool_profiles(metadata)
    stool_edges = (
        build_trait_direction_tables(stool_metadata, zscores.loc[stool_metadata.index], traits)[0]
        if not stool_metadata.empty
        else edges_by_mode["grouped"].iloc[:0].copy()
    )
    if stool_edges.empty:
        stool_edges = edges_by_mode["grouped"].iloc[:0].copy()
    for direction in ("increased", "decreased"):
        stool_edges.loc[stool_edges["focus_direction"] == direction].to_csv(
            output_dir / trait_list_stool_edges_filename(direction), sep="\t", index=False
        )
    trait_order = pd.DataFrame(
        {
            "trait_id": [trait.trait_id for trait in traits],
            "trait_label": [trait.label for trait in traits],
            "slug": [trait.slug for trait in traits],
            "base_color": [trait.base_color for trait in traits],
            "trait_rank": range(len(traits)),
        }
    )
    inputs = {
        "profiles_file": profiles_path.name,
        "profiles_sha256": file_sha256(profiles_path),
        "profile_metadata_file": metadata_path.name,
        "profile_metadata_sha256": file_sha256(metadata_path),
        "trait_columns_file": columns_path.name,
        "trait_columns_sha256": file_sha256(columns_path),
        "profile_count": len(metadata),
        "stool_definition": {"field": "body_site", "operator": "exact_equals", "value": "Feces"},
        "stool_profile_count": len(stool_metadata),
        "stool_study_count": int(stool_metadata["study_id"].nunique()),
        "stool_standardization_population": (
            "all consumed metadata profiles; exact stool filter after standardization"
        ),
        "input_annotation_state": (
            "pre-union"
            if {"METPO:1000605", "METPO:1000612"}.intersection(raw_counts.columns)
            else "undetermined"
        ),
        "facultative_feature_columns": [
            trait
            for trait in ("METPO:1000605", "METPO:1000608", "METPO:1000612")
            if trait in raw_counts.columns
        ],
        "trait_z": (
            "log1p(1000 x fraction of all retained non-MediaDive trait counts), "
            "standardized per trait over every profile (ddof=0); positive z is above "
            "the corpus average"
        ),
        "code_commit": code_commit,
    }
    return write_trait_list_direction_contrasts(
        output_dir, trait_order, trait_list, inputs, stool_group_count=stool_group_count
    )


def main() -> None:
    metadata = load_profile_metadata()
    raw_trait_counts = load_raw_trait_counts(SHARED_TRAITS, metadata)
    zscores = build_zscore_matrix(raw_trait_counts, metadata)
    q_stats = load_q_significance()

    summary = build_trait_summary(metadata, raw_trait_counts, zscores, q_stats)
    trait_selection = build_trait_selection(q_stats)
    reset_output_dir()
    summary.to_csv(OUTPUT_DIR / "six_shared_trait_summary.tsv", sep="\t", index=False)
    trait_selection.to_csv(
        OUTPUT_DIR / "six_shared_trait_selection.tsv",
        sep="\t",
        index=False,
    )

    all_edges, display_edges, condition_rollups, body_site_rollups = build_trait_direction_tables(
        metadata, zscores
    )
    (
        individual_condition_edges,
        individual_condition_display_edges,
        individual_condition_rollups,
        individual_condition_body_site_rollups,
    ) = build_individual_condition_direction_tables(metadata, zscores)
    combined_manifest = write_direction_outputs(
        all_edges,
        display_edges,
        condition_rollups,
        body_site_rollups,
    )
    trait_lane_manifest = write_trait_lane_outputs(all_edges, display_edges)
    shared_high_support_manifest = write_shared_high_support_outputs(all_edges, display_edges)
    bidirectional_manifest = write_bidirectional_high_support_outputs(all_edges, display_edges)
    individual_condition_manifest = write_individual_condition_outputs(
        individual_condition_edges,
        individual_condition_display_edges,
        individual_condition_rollups,
        individual_condition_body_site_rollups,
    )
    individual_manifest = write_individual_outputs(
        all_edges,
        display_edges,
        condition_rollups,
        body_site_rollups,
        trait_selection,
    )
    output_manifest = pd.concat(
        [
            combined_manifest,
            trait_lane_manifest,
            shared_high_support_manifest,
            bidirectional_manifest,
            individual_condition_manifest,
            individual_manifest,
        ],
        ignore_index=True,
    )
    output_manifest.to_csv(
        OUTPUT_DIR / "six_shared_trait_sankey_manifest.tsv",
        sep="\t",
        index=False,
    )
    write_readme(summary, output_manifest)
    write_bidirectional_readme_note()
    graph_manifest = write_six_shared_trait_graphs(OUTPUT_DIR, REPO_ROOT)
    static_graph_manifest = write_six_shared_trait_static_graphs(OUTPUT_DIR)
    cytoscape_heatmap_manifest = write_six_shared_trait_cytoscape_heatmaps(
        OUTPUT_DIR,
        REPO_ROOT,
    )
    group_hiv_sensitivity(
        metadata,
        zscores,
        read_trait_order(OUTPUT_DIR),
        read_tsv(OUTPUT_DIR / GRAPH_MANIFEST_FILENAME),
    ).to_csv(OUTPUT_DIR / GROUP_SENSITIVITY_FILENAME, sep="\t", index=False, float_format="%.6g")

    print(f"Wrote output directory: {OUTPUT_DIR}")
    print(f"Wrote PNGs: {len(output_manifest)}")
    print(f"Wrote manifest: {OUTPUT_DIR / 'six_shared_trait_sankey_manifest.tsv'}")
    print(f"Wrote graph explorer: {OUTPUT_DIR / HTML_FILENAME}")
    print(f"Wrote graph views: {len(graph_manifest)}")
    print(f"Wrote static graph PNGs: {len(static_graph_manifest)}")
    print(f"Wrote Cytoscape heatmaps: {len(cytoscape_heatmap_manifest)}")


def cli(argv: Sequence[str] | None = None) -> None:
    """Parse the command line and run the six-trait maps or one of their partial modes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--high-support-layouts-only",
        action="store_true",
        help="Redraw all three saved high-support views; preserve selections and edge tables.",
    )
    parser.add_argument(
        "--combined-high-support-only",
        action="store_true",
        help="Combine directions from saved grouped tables without regenerating other figures.",
    )
    parser.add_argument(
        "--trait-list",
        type=Path,
        help=(
            "Trait-identifier file (one per line); write only the signed direction "
            "contrast tables for those traits to --output-dir (#1054)"
        ),
    )
    # The six-trait figures read fixed repository paths; these inputs bind a trait-list run.
    parser.add_argument(
        "--output-dir", type=output_dir_argument, help="Output directory for --trait-list"
    )
    parser.add_argument("--profiles", type=Path, help=f"With --trait-list ({PROFILE_MATRIX_PATH})")
    parser.add_argument(
        "--profile-metadata", type=Path, help=f"With --trait-list ({PROFILE_METADATA_PATH})"
    )
    parser.add_argument("--columns", type=Path, help=f"With --trait-list ({TRAIT_COLUMNS_PATH})")
    parser.add_argument("--code-commit", help="With --trait-list: code commit for provenance")
    parser.add_argument(
        "--stool-group-count",
        type=int,
        help=(
            "With --trait-list: number of supported stool condition groups, "
            "ranked by studies then name (default 6)"
        ),
    )
    add_temporary_output_option(parser)
    args = parser.parse_args(argv)
    trait_list_options = (
        "output_dir",
        "profiles",
        "profile_metadata",
        "columns",
        "code_commit",
        "stool_group_count",
    )
    if args.trait_list is None and (
        args.allow_temporary_output
        or any(getattr(args, name) is not None for name in trait_list_options)
    ):
        parser.error(
            "--output-dir, --profiles, --profile-metadata, --columns, --code-commit, "
            "--stool-group-count and "
            "--allow-temporary-output apply only with --trait-list"
        )
    if args.trait_list is not None:
        if args.stool_group_count is not None and args.stool_group_count < 1:
            parser.error("--stool-group-count must be positive")
        if args.output_dir is None:
            parser.error("--trait-list requires --output-dir")
        # A trait-list run's contrast tables are cited, so they must outlive a restart (#1087)
        require_durable_output(parser, args.output_dir, allowed=args.allow_temporary_output)
        contrasts = write_trait_list_contrasts(
            load_trait_list(args.trait_list),
            args.output_dir,
            profiles_path=args.profiles or PROFILE_MATRIX_PATH,
            metadata_path=args.profile_metadata or PROFILE_METADATA_PATH,
            columns_path=args.columns or TRAIT_COLUMNS_PATH,
            code_commit="" if args.code_commit is None else args.code_commit,
            stool_group_count=6 if args.stool_group_count is None else args.stool_group_count,
        )
        print(f"Wrote {len(contrasts)} trait-list contrast cells to {args.output_dir}")
    elif args.high_support_layouts_only:
        regenerate_high_support_layouts()
    elif args.combined_high_support_only:
        regenerate_bidirectional_high_support()
    else:
        main()


if __name__ == "__main__":
    cli()
