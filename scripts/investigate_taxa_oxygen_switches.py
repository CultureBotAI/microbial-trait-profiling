"""Investigate disease-state taxon direction switches by oxygen tolerance."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from textwrap import shorten
from typing import cast

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from create_condition_body_site_guild_maps import (
    FACULTATIVE_CONFIG,
    v3_body_site_display_label,
    v3_fully_grouped_condition_display_label,
)
from mtp.condition_harmonization import HIV_STRATUM_NOTE, condition_strata, condition_taxon_profiles
from mtp.profile_metadata import with_profile_id_column
from mtp.trait_lists import trait_labels

REPO_ROOT = Path(__file__).resolve().parents[1]
PROFILE_METADATA_PATH = REPO_ROOT / "trait-visualization/study_trait_profile_study_metadata.tsv"
TAXA_PATH = REPO_ROOT / "data/derived/bugsigdb_taxa.tsv"
TAXA_TRAIT_MATRIX_PATH = REPO_ROOT / "data/derived/taxa_trait_matrix.tsv"
TRAIT_COLUMNS_PATH = REPO_ROOT / "data/derived/taxa_trait_matrix_columns.tsv"
OUTPUT_DIR = REPO_ROOT / "trait-visualization/trait-profile-investigation/taxa-oxygen-switches"

# Taxon oxygen-switch classification is its own construct, not the shared
# OXYGEN_GUILDS["aerobe"] oxygen guild (#1237, #1346): its aerobic side includes
# microaerophilic (METPO:1000604) and obligately aerobic (METPO:1000606) assertions
# alongside aerobic (METPO:1000602) by design.
OXYGEN_SWITCH_AEROBIC_TERMS = {
    "METPO:1000602": "aerobic",
    "METPO:1000604": "microaerophilic",
    "METPO:1000606": "obligately aerobic",
}
OXYGEN_SWITCH_ANAEROBIC_TERMS = {
    "METPO:1000603": "anaerobic",
    "METPO:1000607": "obligately anaerobic",
    "METPO:1000611": "strictly anaerobic",
}
# METPO:1000608 is a class of its own, on neither side (#2437). Under the default
# trait-key policy facultative_union_v1 the column also holds METPO:1000605 and
# METPO:1000612 (facultative anaerobes), so counting it as aerobic would put
# facultative anaerobes on the aerobic side. The values here are the raw KG-Microbe
# names; reports use the labels the trait columns table resolves (`oxygen_term_labels`).
OXYGEN_SWITCH_FACULTATIVE_TERMS = {
    "METPO:1000608": "facultatively aerobic",
}
AEROBIC_TRAITS = OXYGEN_SWITCH_AEROBIC_TERMS
ANAEROBIC_TRAITS = OXYGEN_SWITCH_ANAEROBIC_TERMS
OXYGEN_SWITCH_TERM_SIDES = (
    ("aerobic", OXYGEN_SWITCH_AEROBIC_TERMS),
    ("anaerobic", OXYGEN_SWITCH_ANAEROBIC_TERMS),
    ("facultative", OXYGEN_SWITCH_FACULTATIVE_TERMS),
)
TRAIT_SIGNAL_COLUMNS = [f"{side}_trait_signal" for side, _terms in OXYGEN_SWITCH_TERM_SIDES]
TRAIT_NAME_COLUMNS = [f"{side}_traits" for side, _terms in OXYGEN_SWITCH_TERM_SIDES]
SINGLE_SIDE_CLASSES = {f"{side}_only" for side, _terms in OXYGEN_SWITCH_TERM_SIDES}
OXYGEN_SWITCH_CONSTRUCT_NOTE = (
    "Note: this taxon oxygen-switch classification (`OXYGEN_SWITCH_AEROBIC_TERMS`) "
    "is its own construct and is not the shared oxygen guild (`OXYGEN_GUILDS`); "
    "its aerobic side includes microaerophilic (`METPO:1000604`) and obligately aerobic "
    "(`METPO:1000606`) assertions by design. The facultative column (`METPO:1000608`) is "
    "its own class, `facultative_only`, on neither side: under the `facultative_union_v1` "
    "trait-key policy it also holds facultative anaerobes (`METPO:1000605`, "
    "`METPO:1000612`) (#2437). The facultative annotation counts only for a taxon with no "
    "aerobic or anaerobic annotation; a taxon with both aerobic and anaerobic annotations "
    "is `mixed_oxygen_annotation` (#2462). The condition switch scores compare "
    "`aerobic_only` with `anaerobic_only` taxa only."
)

DISPLAY_RANKS = {"genus", "species"}
MIN_TAXON_CONDITION_PROFILES = 2
MIN_SWITCH_SIDE_PROFILES = 3
MIN_SWITCH_SIDE_STUDIES = 2
MIN_SWITCH_SIDE_CONDITIONS = 1
MIN_CONDITION_CLASS_OCCURRENCES = 12
MIN_CONDITION_STUDIES = 2
TOP_ROWS = 15
HIV_CONDITION = "HIV infection"

NON_DISEASE_EXACT_LABELS = {
    *FACULTATIVE_CONFIG.excluded_condition_labels,
    "Age",
    "Age at assessment",
    "Age at menarche",
    "Aging",
    "Antimicrobial agent",
    "Azithromycin",
    "Biological sex",
    "Body fat distribution",
    "Body mass index",
    "Body weight",
    "Breast cancer stage",
    "Breastfeeding duration",
    "Carotid artery intima media thickness",
    "CD4-positive T-lymphocyte count",
    "Cesarean section",
    "Clinical treatment",
    "Delivery method",
    "Diet",
    "Ethnic group",
    "Exercise",
    "Exposure",
    "Glucose",
    "Health study participation",
    "Health trait",
    "High altitude adaptation",
    "M1 distant metastasis stage",
    "Microbiome",
    "Physical activity",
    "Population",
    "Pregnancy",
    "Socioeconomic status",
    "Species design",
    "Time",
    "Timepoint",
    "Treatment",
    "Tumor grading",
    "Tumor size",
    "Tumor stage",
}
NON_DISEASE_DISPLAY_GROUPS = {
    "Healthy / reference",
    "Antibiotic / antimicrobial exposure",
    "Medication / clinical treatment",
    "Diet / nutrition / supplements",
    "Smoking / alcohol / drug use",
    "Environmental / chemical exposure",
    "Age / development / sex",
    "Population / social covariates",
    "Activity / lifestyle score",
    "Immune biomarker",
    "Metabolite biomarker",
    "Brain morphology measurement",
    "Extraction / library protocol",
    "Sample collection / handling",
    "Sampling site / time protocol",
    "Host species / model design",
    "Experimental phenotype labels",
    "Body composition / growth",
    "Disease activity / severity",
    "Microbiome phenotype",
}
NON_DISEASE_TERMS = (
    "measurement",
    "response to ",
    "smoking behavior",
    "smoking behaviour",
    "smoking status",
    "waist circumference",
    "body fat distribution",
    "library preparation",
    "growth condition",
    "distant metastasis",
    "cancer stage",
    "tumor grading",
    "tumor size",
    "lymphocyte count",
    "intima media thickness",
)


def clean_text(value: object) -> str:
    """Normalize empty display values."""
    text = str(value or "").strip()
    if not text or text.lower() == "nan" or text.upper() == "NA":
        return "unknown"
    return text


def join_unique(values: pd.Series) -> str:
    """Join unique values in first-seen order."""
    seen: list[str] = []
    for value in values:
        raw = clean_text(value)
        if raw == "unknown":
            continue
        for part in raw.split(";"):
            text = clean_text(part)
            if text != "unknown" and text not in seen:
                seen.append(text)
    return "; ".join(seen)


def is_disease_state_condition(value: object) -> bool:
    """Return whether a BugSigDB condition label is disease-like enough for this report."""
    label = clean_text(value)
    lower = label.lower()
    if label == "unknown" or label == "Healthy":
        return False
    if label in NON_DISEASE_EXACT_LABELS:
        return False
    if any(term in lower for term in NON_DISEASE_TERMS):
        return False
    display_group, _ = v3_fully_grouped_condition_display_label(label)
    return display_group not in NON_DISEASE_DISPLAY_GROUPS


def profile_id_from_taxa_row(study_id: object, experiment_id: object, direction: object) -> str:
    """Build the profile ID used by the profile metadata table."""
    direction_text = clean_text(direction)
    inc_dec = "inc" if direction_text == "increased" else "dec"
    return f"{study_id}|{experiment_id}|{inc_dec}"


def load_profile_metadata() -> pd.DataFrame:
    """Load human-host profile metadata from the existing trait visualization artifacts."""
    metadata = pd.read_csv(PROFILE_METADATA_PATH, sep="\t", index_col=0)
    metadata = with_profile_id_column(metadata)
    for column in [
        "study_id",
        "experiment_id",
        "inc_dec",
        "direction_label",
        "condition",
        "body_site",
        "body_site_group",
        "host_species",
        "title",
    ]:
        metadata[column] = metadata[column].map(clean_text)
    metadata = metadata[
        (metadata["host_species"] == "Homo sapiens")
        & metadata["inc_dec"].isin({"inc", "dec"})
        & metadata["condition"].map(is_disease_state_condition)
    ].copy()

    condition_pairs = metadata["condition"].map(v3_fully_grouped_condition_display_label)
    metadata["condition_display"] = [label for label, _rule in condition_pairs]
    metadata["condition_rollup_rule"] = [rule for _label, rule in condition_pairs]

    body_pairs = [
        v3_body_site_display_label(row.body_site, row.body_site_group, FACULTATIVE_CONFIG)
        for row in metadata[["body_site", "body_site_group"]].itertuples(index=False)
    ]
    metadata["body_site_display"] = [label for label, _rule in body_pairs]
    metadata["body_site_rollup_rule"] = [rule for _label, rule in body_pairs]
    return metadata


def classify_oxygen(row: pd.Series) -> str:
    """Classify a taxon by direct oxygen-tolerance trait annotations.

    Aerobic and anaerobic annotations decide the class: one of them gives ``aerobic_only``
    or ``anaerobic_only``, both give ``mixed_oxygen_annotation``. The merged facultative
    column (METPO:1000608, on neither side) decides only for a taxon with neither, which
    is ``facultative_only`` (owner decision, #2437, #2462).
    """
    aerobic = int(row["aerobic_trait_signal"]) > 0
    anaerobic = int(row["anaerobic_trait_signal"]) > 0
    if aerobic and anaerobic:
        return "mixed_oxygen_annotation"
    if aerobic:
        return "aerobic_only"
    if anaerobic:
        return "anaerobic_only"
    if int(row["facultative_trait_signal"]) > 0:
        return "facultative_only"
    return "unannotated"


def oxygen_term_labels(columns_path: Path | None = None) -> dict[str, str]:
    """Display labels of the oxygen terms, resolved from the trait columns table.

    The merged METPO:1000608 column reads "facultative (aerobe or anaerobe)" when its
    recorded members include facultative anaerobes (`display_trait_label`, #2437).
    """
    columns = pd.read_csv(columns_path or TRAIT_COLUMNS_PATH, sep="\t", dtype=str)
    trait_ids = [trait_id for _side, terms in OXYGEN_SWITCH_TERM_SIDES for trait_id in terms]
    return trait_labels(columns, trait_ids)


def trait_names_for_row(row: pd.Series, traits: dict[str, str]) -> str:
    """List oxygen traits present for one taxon."""
    names = [name for trait_id, name in traits.items() if int(row[trait_id]) > 0]
    return "; ".join(names)


def load_oxygen_annotations(labels: dict[str, str]) -> pd.DataFrame:
    """Load taxon oxygen-tolerance annotations from the taxa trait matrix.

    ``labels`` names each oxygen term in the ``*_traits`` columns (`oxygen_term_labels`).
    """
    trait_ids = [trait_id for _side, terms in OXYGEN_SWITCH_TERM_SIDES for trait_id in terms]
    annotations = pd.read_csv(
        TAXA_TRAIT_MATRIX_PATH,
        sep="\t",
        usecols=["taxon_id", "taxon_name", "taxonomic_rank", *trait_ids],
    )
    for trait_id in trait_ids:
        annotations[trait_id] = (
            pd.to_numeric(
                annotations[trait_id],
                errors="coerce",
            )
            .fillna(0)
            .astype(int)
        )
    for side, terms in OXYGEN_SWITCH_TERM_SIDES:
        annotations[f"{side}_trait_signal"] = annotations[list(terms)].sum(axis=1)
    annotations["oxygen_class"] = annotations.apply(classify_oxygen, axis=1)
    for side, terms in OXYGEN_SWITCH_TERM_SIDES:
        side_labels = {trait_id: labels[trait_id] for trait_id in terms}
        annotations[f"{side}_traits"] = annotations.apply(
            lambda row, side_labels=side_labels: trait_names_for_row(row, side_labels),
            axis=1,
        )
    return annotations[
        [
            "taxon_id",
            "taxon_name",
            "taxonomic_rank",
            "oxygen_class",
            *TRAIT_SIGNAL_COLUMNS,
            *TRAIT_NAME_COLUMNS,
        ]
    ]


def load_taxa_occurrences(
    metadata: pd.DataFrame, annotations: pd.DataFrame, *, by_signature: bool = False
) -> pd.DataFrame:
    """Join oxygen classes to taxon occurrences, retaining source signatures when requested."""
    taxa = pd.read_csv(
        TAXA_PATH,
        sep="\t",
        usecols=[
            "study_id",
            "experiment_id",
            "signature_id",
            "direction",
            "taxon_id",
            "taxon_name",
            "taxonomic_rank",
        ],
    )
    taxa["profile_id"] = [
        profile_id_from_taxa_row(study_id, experiment_id, direction)
        for study_id, experiment_id, direction in taxa[
            ["study_id", "experiment_id", "direction"]
        ].itertuples(index=False, name=None)
    ]
    taxa = taxa[taxa["taxonomic_rank"].isin(DISPLAY_RANKS)].copy()
    if not by_signature:
        taxa = taxa.drop_duplicates(["profile_id", "taxon_id"])

    metadata_columns = [
        "profile_id",
        "study_id",
        "experiment_id",
        "inc_dec",
        "direction_label",
        "condition",
        "condition_display",
        "condition_rollup_rule",
        "body_site",
        "body_site_group",
        "body_site_display",
        "title",
        "publication_year",
        "host_species",
    ]
    occurrences = taxa.merge(
        metadata[metadata_columns],
        on="profile_id",
        how="inner",
        suffixes=("_taxa", ""),
    )
    occurrences = occurrences.merge(
        annotations.drop(columns=["taxon_name", "taxonomic_rank"]),
        on="taxon_id",
        how="left",
    )
    occurrences["oxygen_class"] = occurrences["oxygen_class"].fillna("unannotated")
    for column in TRAIT_NAME_COLUMNS:
        occurrences[column] = occurrences[column].fillna("")
    for column in TRAIT_SIGNAL_COLUMNS:
        occurrences[column] = (
            pd.to_numeric(
                occurrences[column],
                errors="coerce",
            )
            .fillna(0)
            .astype(int)
        )
    return occurrences


def condition_occurrences(
    occurrences: pd.DataFrame, *, all_contrasts: bool = False
) -> pd.DataFrame:
    """The occurrences that condition-keyed summaries group, under harmonized names (#2605).

    Select signatures before counting each taxon once per profile. A taxon may occur in
    both an eligible and an ineligible signature for the same profile.
    """
    if {"profile_id", "taxon_id"}.issubset(occurrences.columns):
        strata = condition_taxon_profiles(occurrences, all_contrasts=all_contrasts)
    else:
        strata = condition_strata(occurrences, all_contrasts=all_contrasts)
    pairs = strata["condition"].map(v3_fully_grouped_condition_display_label)
    strata["condition_display"] = [label for label, _rule in pairs]
    strata["condition_rollup_rule"] = [rule for _label, rule in pairs]
    return strata


def hiv_contrast_sensitivity(occurrences: pd.DataFrame) -> pd.DataFrame:
    """HIV switch scores from HIV-vs-control contrasts and from all HIV contrasts (#2605)."""
    tables = []
    for name, all_contrasts in (("hiv_vs_control", False), ("all", True)):
        rows = condition_occurrences(occurrences, all_contrasts=all_contrasts)
        summary = summarize_condition_oxygen(rows[rows["condition"] == HIV_CONDITION])
        scores = build_condition_switch_scores(summary, show_support=True)
        scores.insert(0, "hiv_contrasts", name)
        tables.append(scores)
    combined = pd.concat(tables, ignore_index=True)
    # A qualifying all-contrast site can have no strict observations in either class.
    sites = ["condition_display", "condition", "body_site_display"]
    scored = combined.loc[combined["meets_score_threshold"], sites].drop_duplicates()
    scopes = pd.DataFrame({"hiv_contrasts": ["hiv_vs_control", "all"]})
    comparison = scopes.merge(scored, how="cross").merge(
        combined, on=["hiv_contrasts", *sites], how="left", validate="one_to_one"
    )
    counts = [name for name in comparison if name.endswith("_count")]
    comparison[counts] = comparison[counts].fillna(0)
    comparison["meets_score_threshold"] = comparison["meets_score_threshold"].eq(True)
    return comparison.loc[:, combined.columns]


def direction_counts(group: pd.DataFrame, direction: str) -> int:
    """Count unique taxon-profile occurrences in one direction."""
    return int(group.loc[group["direction"] == direction, ["profile_id", "taxon_id"]].shape[0])


def direction_study_count(group: pd.DataFrame, direction: str) -> int:
    """Count studies in one direction."""
    return int(group.loc[group["direction"] == direction, "study_id"].nunique())


def summarize_condition_oxygen(occurrences: pd.DataFrame) -> pd.DataFrame:
    """Summarize oxygen-class direction balances by disease condition and body site.

    Rows cover the single-side classes (aerobic, anaerobic, facultative); the switch
    scores then read only the aerobic and anaerobic rows.
    """
    annotated = occurrences[occurrences["oxygen_class"].isin(SINGLE_SIDE_CLASSES)].copy()
    grouped = (
        annotated.groupby(
            [
                "condition_display",
                "condition",
                "body_site_display",
                "oxygen_class",
            ],
            dropna=False,
            sort=False,
        )
        .agg(
            taxon_profile_count=("profile_id", "count"),
            study_count=("study_id", "nunique"),
            taxon_count=("taxon_id", "nunique"),
            increased_taxon_profile_count=(
                "direction",
                lambda values: int((values == "increased").sum()),
            ),
            decreased_taxon_profile_count=(
                "direction",
                lambda values: int((values == "decreased").sum()),
            ),
            increased_study_count=(
                "direction",
                lambda values: int(
                    annotated.loc[values.index][
                        annotated.loc[values.index, "direction"] == "increased"
                    ]["study_id"].nunique()
                ),
            ),
            decreased_study_count=(
                "direction",
                lambda values: int(
                    annotated.loc[values.index][
                        annotated.loc[values.index, "direction"] == "decreased"
                    ]["study_id"].nunique()
                ),
            ),
            raw_body_sites=("body_site", join_unique),
        )
        .reset_index()
    )
    grouped["direction_balance"] = (
        grouped["increased_taxon_profile_count"] - grouped["decreased_taxon_profile_count"]
    ) / grouped["taxon_profile_count"].replace(0, np.nan)
    return grouped.sort_values(
        ["condition_display", "condition", "body_site_display", "oxygen_class"],
    )


def build_condition_switch_scores(
    condition_oxygen: pd.DataFrame, *, show_support: bool = False
) -> pd.DataFrame:
    """Build condition/body-site scores for reciprocal aerobic/anaerobic direction shifts."""
    support = condition_oxygen[
        condition_oxygen["oxygen_class"].isin({"aerobic_only", "anaerobic_only"})
    ]
    pivot = support.pivot_table(
        index=["condition_display", "condition", "body_site_display"],
        columns="oxygen_class",
        values=[
            "taxon_profile_count",
            "study_count",
            "taxon_count",
            "increased_taxon_profile_count",
            "decreased_taxon_profile_count",
            "direction_balance",
        ],
        aggfunc="first",
    )
    pivot.columns = [
        f"{oxygen_class}_{metric}"
        for metric, oxygen_class in cast(Iterable[tuple[str, str]], pivot.columns)
    ]
    output = pivot.reset_index()
    for oxygen_class in ["aerobic_only", "anaerobic_only"]:
        for metric in [
            "taxon_profile_count",
            "study_count",
            "taxon_count",
            "increased_taxon_profile_count",
            "decreased_taxon_profile_count",
            "direction_balance",
        ]:
            column = f"{oxygen_class}_{metric}"
            if column not in output:
                output[column] = np.nan
    eligible = pd.Series(True, index=output.index)
    for oxygen_class in ("aerobic_only", "anaerobic_only"):
        eligible &= (
            output[f"{oxygen_class}_taxon_profile_count"] >= MIN_CONDITION_CLASS_OCCURRENCES
        ) & (output[f"{oxygen_class}_study_count"] >= MIN_CONDITION_STUDIES)
    if not show_support:
        output = output.loc[eligible].copy()
    output["aerobe_up_anaerobe_down_score"] = (
        output["aerobic_only_direction_balance"] - output["anaerobic_only_direction_balance"]
    )
    output["anaerobe_up_aerobe_down_score"] = -output["aerobe_up_anaerobe_down_score"]
    output["support_score"] = np.log1p(
        output["aerobic_only_taxon_profile_count"] + output["anaerobic_only_taxon_profile_count"]
    ) * np.log1p(output["aerobic_only_study_count"] + output["anaerobic_only_study_count"])
    output["rank_score"] = output["aerobe_up_anaerobe_down_score"].abs() * output["support_score"]
    if show_support:
        output["meets_score_threshold"] = eligible
        scores = [
            "aerobe_up_anaerobe_down_score",
            "anaerobe_up_aerobe_down_score",
            "support_score",
            "rank_score",
        ]
        output.loc[~eligible, scores] = np.nan
    return output.sort_values(
        ["rank_score", "support_score", "condition_display", "condition"],
        ascending=[False, False, True, True],
    )


def summarize_taxon_condition_direction(occurrences: pd.DataFrame) -> pd.DataFrame:
    """Summarize per-taxon direction support in each disease condition."""
    rows: list[dict[str, object]] = []
    for (
        condition_display,
        condition,
        taxon_id,
        taxon_name,
        taxonomic_rank,
        oxygen_class,
    ), group in occurrences.groupby(
        [
            "condition_display",
            "condition",
            "taxon_id",
            "taxon_name",
            "taxonomic_rank",
            "oxygen_class",
        ],
        dropna=False,
        sort=False,
    ):
        increased = group[group["direction"] == "increased"]
        decreased = group[group["direction"] == "decreased"]
        profile_count = len(group)
        if profile_count < MIN_TAXON_CONDITION_PROFILES:
            continue
        increased_count = len(increased)
        decreased_count = len(decreased)
        if increased_count > decreased_count:
            dominant_direction = "increased"
        elif decreased_count > increased_count:
            dominant_direction = "decreased"
        else:
            dominant_direction = "tie"
        rows.append(
            {
                "condition_display": condition_display,
                "condition": condition,
                "taxon_id": taxon_id,
                "taxon_name": taxon_name,
                "taxonomic_rank": taxonomic_rank,
                "oxygen_class": oxygen_class,
                "profile_count": profile_count,
                "study_count": group["study_id"].nunique(),
                "increased_profile_count": increased_count,
                "decreased_profile_count": decreased_count,
                "increased_study_count": increased["study_id"].nunique(),
                "decreased_study_count": decreased["study_id"].nunique(),
                "dominant_direction": dominant_direction,
                "direction_balance": (increased_count - decreased_count) / profile_count,
                "body_site_displays": join_unique(group["body_site_display"]),
                "raw_body_sites": join_unique(group["body_site"]),
                "example_titles": join_unique(group["title"].head(3)),
                **{column: join_unique(group[column]) for column in TRAIT_NAME_COLUMNS},
            }
        )
    summary = pd.DataFrame(rows)
    if summary.empty:
        return summary
    return summary.sort_values(
        ["profile_count", "study_count", "taxon_name", "condition"],
        ascending=[False, False, True, True],
    ).reset_index(drop=True)


def top_condition_text(
    rows: pd.DataFrame,
    direction: str,
    count_column: str,
    study_column: str | None = None,
    max_items: int = 4,
) -> str:
    """Describe top condition evidence for one switch side."""
    if study_column is None:
        study_column = (
            "increased_study_count" if direction == "increased" else "decreased_study_count"
        )
    subset = rows[rows["dominant_direction"] == direction].copy()
    subset = subset[
        (subset[count_column] >= MIN_SWITCH_SIDE_PROFILES)
        & (subset[study_column] >= MIN_SWITCH_SIDE_STUDIES)
    ]
    subset = subset.sort_values(
        [count_column, study_column, "condition"],
        ascending=[False, False, True],
    )
    labels = [
        (
            f"{row['condition']} ({int(row[count_column])} profiles, "
            f"{int(row[study_column])} studies)"
        )
        for _, row in subset.head(max_items).iterrows()
    ]
    return "; ".join(labels)


def summarize_taxon_switches(taxon_condition: pd.DataFrame) -> pd.DataFrame:
    """Find taxa whose dominant direction flips across disease conditions."""
    if taxon_condition.empty:
        return taxon_condition
    annotated = taxon_condition[
        taxon_condition["oxygen_class"].isin({*SINGLE_SIDE_CLASSES, "mixed_oxygen_annotation"})
    ].copy()
    strong = annotated[
        (
            (annotated["dominant_direction"] == "increased")
            & (annotated["increased_profile_count"] >= MIN_SWITCH_SIDE_PROFILES)
            & (annotated["increased_study_count"] >= MIN_SWITCH_SIDE_STUDIES)
        )
        | (
            (annotated["dominant_direction"] == "decreased")
            & (annotated["decreased_profile_count"] >= MIN_SWITCH_SIDE_PROFILES)
            & (annotated["decreased_study_count"] >= MIN_SWITCH_SIDE_STUDIES)
        )
    ].copy()

    records: list[dict[str, object]] = []
    for (
        taxon_id,
        taxon_name,
        taxonomic_rank,
        oxygen_class,
    ), group in strong.groupby(
        ["taxon_id", "taxon_name", "taxonomic_rank", "oxygen_class"],
        dropna=False,
        sort=False,
    ):
        increased_rows = group[group["dominant_direction"] == "increased"]
        decreased_rows = group[group["dominant_direction"] == "decreased"]
        if (
            len(increased_rows) < MIN_SWITCH_SIDE_CONDITIONS
            or len(decreased_rows) < MIN_SWITCH_SIDE_CONDITIONS
        ):
            continue
        total_profiles = int(group["profile_count"].sum())
        increased_profiles = int(increased_rows["increased_profile_count"].sum())
        decreased_profiles = int(decreased_rows["decreased_profile_count"].sum())
        switch_score = min(increased_profiles, decreased_profiles) * np.log1p(
            len(increased_rows) + len(decreased_rows)
        )
        records.append(
            {
                "taxon_id": taxon_id,
                "taxon_name": taxon_name,
                "taxonomic_rank": taxonomic_rank,
                "oxygen_class": oxygen_class,
                "switch_score": switch_score,
                "total_supported_profiles": total_profiles,
                "increased_dominant_condition_count": len(increased_rows),
                "decreased_dominant_condition_count": len(decreased_rows),
                "increased_side_profiles": increased_profiles,
                "decreased_side_profiles": decreased_profiles,
                "all_supported_condition_count": group["condition"].nunique(),
                "top_increased_conditions": top_condition_text(
                    group,
                    "increased",
                    "increased_profile_count",
                    "increased_study_count",
                ),
                "top_decreased_conditions": top_condition_text(
                    group,
                    "decreased",
                    "decreased_profile_count",
                    "decreased_study_count",
                ),
                **{column: join_unique(group[column]) for column in TRAIT_NAME_COLUMNS},
                "body_site_displays": join_unique(group["body_site_displays"]),
            }
        )
    summary = pd.DataFrame(records)
    if summary.empty:
        return summary
    return summary.sort_values(
        [
            "switch_score",
            "total_supported_profiles",
            "increased_dominant_condition_count",
            "decreased_dominant_condition_count",
            "taxon_name",
        ],
        ascending=[False, False, False, False, True],
    ).reset_index(drop=True)


def summarize_within_condition_conflicts(taxon_condition: pd.DataFrame) -> pd.DataFrame:
    """Find condition/taxon rows with support in both increased and decreased profiles."""
    conflicts = taxon_condition[
        (taxon_condition["increased_profile_count"] >= MIN_SWITCH_SIDE_PROFILES)
        & (taxon_condition["decreased_profile_count"] >= MIN_SWITCH_SIDE_PROFILES)
    ].copy()
    if conflicts.empty:
        return conflicts
    conflicts["conflict_support"] = np.minimum(
        conflicts["increased_profile_count"],
        conflicts["decreased_profile_count"],
    )
    return conflicts.sort_values(
        ["conflict_support", "profile_count", "study_count", "taxon_name"],
        ascending=[False, False, False, True],
    ).reset_index(drop=True)


def summarize_global_oxygen(occurrences: pd.DataFrame) -> pd.DataFrame:
    """Summarize global direction support by oxygen class."""
    summary = (
        occurrences.groupby("oxygen_class", dropna=False, sort=False)
        .agg(
            taxon_profile_count=("profile_id", "count"),
            study_count=("study_id", "nunique"),
            taxon_count=("taxon_id", "nunique"),
            increased_taxon_profile_count=(
                "direction",
                lambda values: int((values == "increased").sum()),
            ),
            decreased_taxon_profile_count=(
                "direction",
                lambda values: int((values == "decreased").sum()),
            ),
        )
        .reset_index()
    )
    summary["direction_balance"] = (
        summary["increased_taxon_profile_count"] - summary["decreased_taxon_profile_count"]
    ) / summary["taxon_profile_count"].replace(0, np.nan)
    return summary.sort_values("taxon_profile_count", ascending=False)


def write_top_switch_plot(condition_scores: pd.DataFrame) -> None:
    """Write a compact plot of the strongest condition-level oxygen switches."""
    if condition_scores.empty:
        return
    positive = condition_scores.nlargest(TOP_ROWS, "aerobe_up_anaerobe_down_score")
    negative = condition_scores.nsmallest(TOP_ROWS, "aerobe_up_anaerobe_down_score")
    plot_data = pd.concat([positive, negative], ignore_index=True).drop_duplicates(
        ["condition", "body_site_display"]
    )
    plot_data = plot_data.sort_values("aerobe_up_anaerobe_down_score")
    labels = [
        shorten(f"{row.condition} | {row.body_site_display}", width=58, placeholder="...")
        for row in plot_data.itertuples(index=False)
    ]
    colors = np.where(plot_data["aerobe_up_anaerobe_down_score"] >= 0, "#dc2626", "#2563eb")

    fig_height = max(6, 0.32 * len(plot_data) + 1.8)
    fig, ax = plt.subplots(figsize=(11, fig_height))
    ax.barh(labels, plot_data["aerobe_up_anaerobe_down_score"], color=colors)
    ax.axvline(0, color="#334155", linewidth=0.9)
    ax.set_xlabel("Aerobic-only direction balance minus anaerobic-only direction balance")
    ax.set_ylabel("")
    ax.set_title(
        "Disease-State Oxygen Direction Switches",
        loc="left",
        pad=36,
        fontsize=13,
        fontweight="bold",
    )
    ax.text(
        0,
        1.008,
        "Positive: aerobic-only taxa skew increased while anaerobic-only taxa skew decreased.\n"
        "Negative: reciprocal pattern.",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=9,
        color="#475569",
    )
    ax.grid(axis="x", color="#e2e8f0", linewidth=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(
        OUTPUT_DIR / "condition_oxygen_switch_scores.png",
        dpi=180,
        bbox_inches="tight",
    )
    plt.close(fig)


def markdown_table(frame: pd.DataFrame, columns: list[str], max_rows: int = 10) -> list[str]:
    """Render a small markdown table."""
    if frame.empty:
        return ["No rows passed the report filters."]
    subset = frame.loc[:, columns].head(max_rows).copy()
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |",
    ]
    for row in subset.itertuples(index=False):
        values = [clean_text(value) for value in row]
        lines.append("| " + " | ".join(values) + " |")
    return lines


def write_report(
    metadata: pd.DataFrame,
    occurrences: pd.DataFrame,
    global_oxygen: pd.DataFrame,
    condition_scores: pd.DataFrame,
    switch_summary: pd.DataFrame,
    conflicts: pd.DataFrame,
    *,
    labels: dict[str, str],
    hiv_sensitivity: pd.DataFrame,
) -> None:
    """Write the investigation README; ``labels`` names the oxygen terms (`oxygen_term_labels`)."""
    top_aerobe_up = condition_scores.nlargest(TOP_ROWS, "aerobe_up_anaerobe_down_score").copy()
    top_anaerobe_up = condition_scores.nsmallest(TOP_ROWS, "aerobe_up_anaerobe_down_score").copy()
    for frame in [top_aerobe_up, top_anaerobe_up]:
        if not frame.empty:
            frame["aerobe_up_anaerobe_down_score"] = frame["aerobe_up_anaerobe_down_score"].map(
                lambda value: f"{value:.3f}"
            )
            frame["aerobic_only_direction_balance"] = frame["aerobic_only_direction_balance"].map(
                lambda value: f"{value:.3f}"
            )
            frame["anaerobic_only_direction_balance"] = frame[
                "anaerobic_only_direction_balance"
            ].map(lambda value: f"{value:.3f}")

    switch_display = switch_summary.copy()
    if not switch_display.empty:
        switch_display["switch_score"] = switch_display["switch_score"].map(
            lambda value: f"{value:.2f}"
        )

    lines = [
        "# Taxa Oxygen Switch Investigation",
        "",
        "## Scope",
        "",
        (
            f"- Human-host disease-like profile universe: {len(metadata):,} profiles, "
            f"{metadata['study_id'].nunique():,} studies."
        ),
        (f"- Genus/species taxon-profile occurrences after metadata join: {len(occurrences):,}."),
        (
            "- Oxygen classes are based on direct KG-Microbe trait columns: "
            + "; ".join(
                f"{side} = {', '.join(labels[trait_id] for trait_id in terms)}"
                for side, terms in OXYGEN_SWITCH_TERM_SIDES
            )
            + "."
        ),
        f"- {OXYGEN_SWITCH_CONSTRUCT_NOTE}",
        (
            "- Disease-like filtering excludes Healthy/reference rows, broad cohort/design "
            "labels, measurements, exposures, diet/intervention response labels, and other "
            "non-disease metadata labels."
        ),
        f"- {HIV_STRATUM_NOTE} HIV profiles outside the direct comparison contribute to the "
        "global balance and the all-contrast HIV sensitivity analysis.",
        "",
        "## Global Direction Balance by Oxygen Class",
        "",
        *markdown_table(
            global_oxygen.assign(
                direction_balance=global_oxygen["direction_balance"].map(
                    lambda value: f"{value:.3f}"
                )
            ),
            [
                "oxygen_class",
                "taxon_profile_count",
                "taxon_count",
                "study_count",
                "increased_taxon_profile_count",
                "decreased_taxon_profile_count",
                "direction_balance",
            ],
            max_rows=10,
        ),
        "",
        "## Strongest Condition-Level Oxygen Switches",
        "",
        (
            "Positive scores mean aerobic-only taxa skew increased while anaerobic-only taxa "
            "skew decreased."
        ),
        "",
        *markdown_table(
            top_aerobe_up,
            [
                "condition",
                "body_site_display",
                "aerobe_up_anaerobe_down_score",
                "aerobic_only_direction_balance",
                "anaerobic_only_direction_balance",
                "aerobic_only_taxon_profile_count",
                "anaerobic_only_taxon_profile_count",
            ],
            max_rows=8,
        ),
        "",
        (
            "Negative scores mean the reciprocal pattern: anaerobic-only taxa skew increased "
            "while aerobic-only taxa skew decreased."
        ),
        "",
        *markdown_table(
            top_anaerobe_up,
            [
                "condition",
                "body_site_display",
                "aerobe_up_anaerobe_down_score",
                "aerobic_only_direction_balance",
                "anaerobic_only_direction_balance",
                "aerobic_only_taxon_profile_count",
                "anaerobic_only_taxon_profile_count",
            ],
            max_rows=8,
        ),
        "",
        "## HIV Infection: HIV-vs-Control and All Contrasts",
        "",
        (
            f"Each oxygen class needs at least {MIN_CONDITION_CLASS_OCCURRENCES} taxon-profile "
            f"occurrences across at least {MIN_CONDITION_STUDIES} studies for a score."
        ),
        "",
        *markdown_table(
            hiv_sensitivity.assign(
                aerobe_up_anaerobe_down_score=hiv_sensitivity["aerobe_up_anaerobe_down_score"].map(
                    lambda value: f"{value:.3f}" if pd.notna(value) else "Below threshold"
                )
            ),
            [
                "hiv_contrasts",
                "body_site_display",
                "aerobe_up_anaerobe_down_score",
                "aerobic_only_taxon_profile_count",
                "anaerobic_only_taxon_profile_count",
            ],
        ),
        "",
        "## Top Cross-Disease Taxon Switches",
        "",
        (
            "These taxa have at least one disease condition where they are predominantly "
            "reported increased and at least one where they are predominantly reported decreased."
        ),
        "",
        *markdown_table(
            switch_display,
            [
                "taxon_name",
                "taxonomic_rank",
                "oxygen_class",
                "switch_score",
                "increased_dominant_condition_count",
                "decreased_dominant_condition_count",
                "top_increased_conditions",
                "top_decreased_conditions",
            ],
            max_rows=10,
        ),
        "",
        "## Within-Condition Direction Conflicts",
        "",
        (
            f"{len(conflicts):,} condition/taxon rows have at least "
            f"{MIN_SWITCH_SIDE_PROFILES} increased and {MIN_SWITCH_SIDE_PROFILES} decreased "
            "profile occurrences. These are not necessarily contradictions; many combine "
            "different experiments, cohorts, or body sites under the same condition label."
        ),
        "",
        "## Files",
        "",
        "- `global_oxygen_direction_summary.tsv`",
        "- `condition_oxygen_direction_summary.tsv`",
        "- `condition_oxygen_switch_scores.tsv`",
        "- `hiv_contrast_sensitivity.tsv`",
        "- `taxon_condition_direction_summary.tsv`",
        "- `taxa_cross_disease_switch_summary.tsv`",
        "- `taxa_within_condition_direction_conflicts.tsv`",
        "- `condition_oxygen_switch_scores.png`",
        "",
    ]
    (OUTPUT_DIR / "README.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    """Run the investigation."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    metadata = load_profile_metadata()
    labels = oxygen_term_labels()
    annotations = load_oxygen_annotations(labels)
    signature_rows = load_taxa_occurrences(metadata, annotations, by_signature=True)
    occurrences = signature_rows.drop_duplicates(["profile_id", "taxon_id"])

    global_oxygen = summarize_global_oxygen(occurrences)
    by_condition = condition_occurrences(signature_rows)
    condition_oxygen = summarize_condition_oxygen(by_condition)
    condition_scores = build_condition_switch_scores(condition_oxygen)
    hiv_sensitivity = hiv_contrast_sensitivity(signature_rows)
    taxon_condition = summarize_taxon_condition_direction(by_condition)
    switch_summary = summarize_taxon_switches(taxon_condition)
    conflicts = summarize_within_condition_conflicts(taxon_condition)

    global_oxygen.to_csv(OUTPUT_DIR / "global_oxygen_direction_summary.tsv", sep="\t", index=False)
    condition_oxygen.to_csv(
        OUTPUT_DIR / "condition_oxygen_direction_summary.tsv",
        sep="\t",
        index=False,
    )
    condition_scores.to_csv(
        OUTPUT_DIR / "condition_oxygen_switch_scores.tsv",
        sep="\t",
        index=False,
    )
    hiv_sensitivity.to_csv(OUTPUT_DIR / "hiv_contrast_sensitivity.tsv", sep="\t", index=False)
    taxon_condition.to_csv(
        OUTPUT_DIR / "taxon_condition_direction_summary.tsv",
        sep="\t",
        index=False,
    )
    switch_summary.to_csv(
        OUTPUT_DIR / "taxa_cross_disease_switch_summary.tsv",
        sep="\t",
        index=False,
    )
    conflicts.to_csv(
        OUTPUT_DIR / "taxa_within_condition_direction_conflicts.tsv",
        sep="\t",
        index=False,
    )
    write_top_switch_plot(condition_scores)
    write_report(
        metadata,
        occurrences,
        global_oxygen,
        condition_scores,
        switch_summary,
        conflicts,
        labels=labels,
        hiv_sensitivity=hiv_sensitivity,
    )

    print(f"Wrote investigation: {OUTPUT_DIR}")
    print(f"Profiles: {len(metadata):,}")
    print(f"Taxon-profile occurrences: {len(occurrences):,}")
    print(f"Condition oxygen switch rows: {len(condition_scores):,}")
    print(f"Cross-disease taxon switches: {len(switch_summary):,}")
    print(f"Within-condition conflicts: {len(conflicts):,}")


if __name__ == "__main__":
    main()
