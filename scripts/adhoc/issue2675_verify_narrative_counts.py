"""Check the numeric claims in the regenerated MTP figure narratives for #2675 (2026-12-05).

Run from the release checkout. Inputs are the generated condition and six-trait
TSVs and oral provenance JSON. Prints counts, effect sizes and adjusted p-values.
"""

import json
from pathlib import Path

import pandas as pd

from mtp.condition_harmonization import condition_strata

VIS = Path("trait-visualization")
INV = VIS / "trait-profile-investigation"
SIX = INV / "six-shared-traits"
PD = INV / "PD-cellulose"


def table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def show(label: str, rows: pd.DataFrame) -> None:
    print(label)
    print(rows.to_string(index=False))


def condition_modules_and_profiles() -> None:
    modules = table(VIS / "condition_trait_module_group_metadata.tsv")
    raw = table(VIS / "study_trait_profile_study_metadata.tsv")
    metadata = condition_strata(raw)
    selected = metadata.merge(modules[["condition", "body_site"]], on=["condition", "body_site"])
    per_study = selected[["study_id", "condition", "body_site"]].drop_duplicates()
    print(
        "modules, profiles, papers, summed module papers, papers in >1 module",
        len(modules),
        len(selected),
        selected.study_id.nunique(),
        len(per_study),
        (per_study.groupby("study_id").size() > 1).sum(),
    )
    profile_bars = table(INV / "profile-condition-bars/condition_profile_trait_summary.tsv")
    depth = "total_direction_mean_positive_selected_trait_count"
    show(
        "top 10 positive trait depths (10 profiles, 2 studies)",
        profile_bars.query("profile_count >= 10 and study_count >= 2").nlargest(10, depth)[
            ["condition", depth]
        ],
    )
    histogram = table(INV / "anaerobe-depletion-v2/condition_enriched_profile_counts.tsv")
    for direction, group in histogram.groupby("inc_dec"):
        enriched = group.loc[group.enriched_profile_count > 0]
        print(
            "histogram direction, enriched, positive conditions, zeros",
            direction,
            enriched.enriched_profile_count.sum(),
            enriched.condition.nunique(),
            group.zero_enriched_profile_count.sum(),
        )
    taxa = table(INV / "aerobe-enrichment-v2/candidate_taxa_condition_direction.tsv")
    show(
        "increased aerobe target occurrences",
        taxa.groupby("condition").increased_profile_count.sum().nlargest(15).reset_index(),
    )
    print(
        "HIV target occurrences (increased)",
        taxa.loc[taxa.condition == "HIV infection", "increased_profile_count"].sum(),
    )
    grid = table(INV / "profile_enrichment_guild_direction_grid.tsv")
    print("guild grid rows, conditions", len(grid), grid.condition.nunique())
    paired = raw.groupby(["study_id", "experiment_id"])
    positive_pairs = raw.loc[
        (paired.inc_dec.transform("nunique") == 2)
        & (paired.total_trait_signal.transform("min") > 0)
    ]
    maps = condition_strata(positive_pairs, unit="paired")
    for axis, top in (("condition", 60), ("body_site", 20), ("body_site", 8)):
        counts = maps.groupby(axis).size().sort_values(ascending=False, kind="stable")
        tail = counts.iloc[top:]
        print(
            "paired map axis, cut, labels, pooled rows and percent",
            axis,
            top,
            len(counts),
            tail.sum(),
            round(tail.sum() / counts.sum() * 100, 1),
        )
        if axis == "condition":
            for name in ("Periodontitis", "Gingivitis"):
                print(name, "rank", counts.index.get_loc(name) + 1, "profiles", counts[name])


def six_trait_counts() -> None:
    manifest = table(SIX / "six_shared_trait_cytoscape_heatmap_manifest.tsv")
    cols = [
        "view_key",
        "row_count",
        "displayed_cell_count",
        "nominal_p_value_cell_count",
        "bh_selected_cell_count",
        "tested_cell_count",
        "finite_test_count",
        "condition_label_count",
        "anatomy_group_count",
        "clustered_row_count",
        "insufficient_overlap_row_count",
    ]
    show(
        "signed contrasts", manifest.loc[manifest.heatmap_type == "signed_direction_contrast", cols]
    )
    contrasts = table(SIX / "six_shared_trait_condition_body_site_direction_contrasts.tsv")
    show(
        "BH-selected signed cells",
        contrasts.loc[
            contrasts.selected_after_bh,
            [
                "view_key",
                "condition",
                "body_site_group",
                "trait_label",
                "increased_minus_decreased_positive_fraction",
                "fisher_p_value",
                "fisher_q_value",
            ],
        ],
    )
    sensitivity = table(SIX / "six_shared_trait_grouped_hiv_sensitivity.tsv")
    signed = sensitivity.loc[sensitivity.view_key == "grouped_direction_contrast"]
    print(
        "all/strict selected in sensitivity",
        signed[["selected_after_bh_all_contrasts", "selected_after_bh_hiv_vs_control"]]
        .sum()
        .to_dict(),
    )
    show(
        "border changes",
        signed.loc[
            signed.selected_after_bh_all_contrasts != signed.selected_after_bh_hiv_vs_control,
            [
                "condition",
                "body_site_group",
                "trait_label",
                "fisher_q_value_all_contrasts",
                "fisher_q_value_hiv_vs_control",
            ],
        ],
    )
    for direction in ("increased", "decreased"):
        for suffix in ("", "_individual_conditions"):
            edges = table(
                SIX / f"six_shared_traits_{direction}{suffix}_profile_sankey_display_edges.tsv"
            )
            support = "focus_enriched_profile_count"
            print("display memberships", direction, suffix or "grouped", edges[support].sum())
            if not suffix:
                show("body sites", edges.groupby("body_site_group")[support].sum().reset_index())
                show(
                    "fecal traits",
                    edges.loc[edges.body_site_group == "Feces"]
                    .groupby("trait_label")[support]
                    .sum()
                    .reset_index(),
                )
    oral = SIX / "oral"
    provenance = json.loads((oral / "oral_six_trait_provenance.json").read_text())
    print("oral", {k: v for k, v in provenance.items() if isinstance(v, int)})
    cells = table(oral / "oral_six_trait_cells.tsv")
    show(
        "oral nominal",
        cells.loc[
            cells.nominal_p_value_selected,
            [
                "condition",
                "trait_label",
                "increased_minus_decreased_positive_fraction",
                "fisher_p_value",
                "fisher_q_value",
            ],
        ],
    )


def fecal_screen() -> None:
    traits = table(PD / "pd_condition_taxon_trait_network_condition_trait_tests.tsv")
    eligible = traits.loc[traits.passes_min_paired_studies]
    print(
        "eligible conditions, trait tests, finite, BH-positive",
        eligible.condition.nunique(),
        len(eligible),
        eligible.p_value.notna().sum(),
        eligible.selected_after_bh.sum(),
    )
    show(
        "PD or exploratory trait tests",
        eligible.loc[
            (eligible.q_value <= 0.2) | (eligible.condition == "Parkinson's disease"),
            [
                "condition",
                "trait",
                "paired_study_count",
                "mean_contrast",
                "direction",
                "p_value",
                "q_value",
            ],
        ],
    )
    taxa = table(PD / "pd_condition_taxon_trait_network_condition_taxon_tests.tsv")
    eligible = taxa.loc[taxa.passes_min_taxon_studies]
    print(
        "eligible taxa, finite, BH-positive",
        len(eligible),
        eligible.p_value.notna().sum(),
        eligible.selected_after_bh.sum(),
    )
    show(
        "exploratory taxa",
        eligible.loc[
            eligible.q_value <= 0.2,
            [
                "condition",
                "taxon_name",
                "paired_study_count",
                "directional_difference_fraction",
                "p_value",
                "q_value",
            ],
        ],
    )


if __name__ == "__main__":
    condition_modules_and_profiles()
    six_trait_counts()
    fecal_screen()
