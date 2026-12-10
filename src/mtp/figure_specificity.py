"""Which trait-profile-investigation figures are guild-specific, and what each one shows.

`scripts/annotate_trait_profile_investigation_figures.py` checks every figure against this map,
and the slide deck words each appendix slide by it (#2565): a guild-specific figure is drawn
from a guild's trait-enrichment score, the others count fixed target taxa or taxon directions.
"""

from __future__ import annotations

import re
from pathlib import Path

AEROBE_V2_BODY_SITE = (
    "Guild-specific: yes - color encodes aerobe v2 trait enrichment by body-site group."
)
GUT_V2_BODY_SITE = (
    "Guild-specific: yes - color encodes anaerobe v2 trait enrichment by body-site group."
)
NON_GUILD_DIRECTION_COUNT_V2 = (
    "Guild-specific: no - fixed target-taxon direction-count view; "
    "not recomputed from the v2 trait-enrichment score."
)
NON_GUILD_OCCURRENCE_COUNT_V2 = (
    "Guild-specific: no - fixed target-taxon occurrence-count view; "
    "not recomputed from the v2 trait-enrichment score."
)
NON_GUILD_TAXA_HEATMAP = (
    "Guild-specific: no - taxon direction-count heatmap; selected traits are annotation context."
)
AEROBE_V2_GUILD_SHIFT = (
    "Guild-specific: yes - shows selected v2 traits enriched in increased vs decreased profiles."
)
GUT_V2_GUILD_SHIFT = (
    "Guild-specific: yes - shows selected v2 traits enriched in decreased vs increased profiles."
)

FIGURE_LABELS = {
    Path("aerobe-enrichment-v2/anatomical_sites_diagram.png"): AEROBE_V2_BODY_SITE,
    Path("aerobe-enrichment-v2/autism_autoimmune_taxa_signed_heatmap.png"): (
        NON_GUILD_TAXA_HEATMAP
    ),
    Path("aerobe-enrichment-v2/candidate_taxa_increased_profile_tendency.png"): (
        NON_GUILD_DIRECTION_COUNT_V2
    ),
    Path(
        "aerobe-enrichment-v2/condition_increased_guild_signal.png"
    ): "Guild-specific: yes - uses aerobe v2 trait enrichment by condition.",
    Path("aerobe-enrichment-v2/condition_body_site_guild_map.png"): (
        "Guild-specific: yes - maps aerobe v2 trait enrichment in increased profiles."
    ),
    Path("aerobe-enrichment-v2/condition_body_site_guild_map_v2.png"): (
        "Guild-specific: yes - maps aerobe v2 trait enrichment in increased profiles."
    ),
    Path("aerobe-enrichment-v2/condition_body_site_guild_map_v3_individual.png"): (
        "Guild-specific: yes - maps aerobe v2 trait enrichment with raw condition "
        "and body-site labels plus non-enriched background profiles."
    ),
    Path("aerobe-enrichment-v2/condition_body_site_guild_map_v3_grouped.png"): (
        "Guild-specific: yes - maps aerobe v2 trait enrichment with non-enriched "
        "background profiles using condition and body-site display groups."
    ),
    Path("aerobe-enrichment-v2/condition_target_taxa_stacked_bar.png"): (
        NON_GUILD_OCCURRENCE_COUNT_V2
    ),
    Path("aerobe-enrichment-v2/guild_trait_direction_shift.png"): (AEROBE_V2_GUILD_SHIFT),
    Path("aerobe-enrichment-v2/target_taxa_condition_breakdown_bar.png"): (
        NON_GUILD_OCCURRENCE_COUNT_V2
    ),
    Path("anaerobe-depletion-v2/anatomical_sites_diagram.png"): GUT_V2_BODY_SITE,
    Path("anaerobe-depletion-v2/anatomical_sites_enriched_profile_diagram.png"): (
        "Guild-specific: yes - counts anatomical-site increased/decreased profiles "
        "with at least one enriched anaerobe v2 trait."
    ),
    Path("anaerobe-depletion-v2/anatomical_sites_increased_profile_diagram.png"): (
        "Guild-specific: yes - companion increased-profile anaerobe v2 trait enrichment "
        "by body site."
    ),
    Path("anaerobe-depletion-v2/candidate_taxa_depletion_bias.png"): (NON_GUILD_DIRECTION_COUNT_V2),
    Path(
        "anaerobe-depletion-v2/condition_decreased_guild_signal.png"
    ): "Guild-specific: yes - uses anaerobe v2 trait enrichment by condition.",
    Path("anaerobe-depletion-v2/condition_body_site_guild_map.png"): (
        "Guild-specific: yes - maps anaerobe v2 trait enrichment in decreased profiles."
    ),
    Path("anaerobe-depletion-v2/condition_body_site_guild_map_v2.png"): (
        "Guild-specific: yes - maps anaerobe v2 trait enrichment in decreased profiles."
    ),
    Path("anaerobe-depletion-v2/condition_body_site_guild_map_v3_individual.png"): (
        "Guild-specific: yes - maps anaerobe v2 trait enrichment with raw condition "
        "and body-site labels plus non-enriched background profiles."
    ),
    Path("anaerobe-depletion-v2/condition_body_site_guild_map_v3_grouped.png"): (
        "Guild-specific: yes - maps anaerobe v2 trait enrichment with non-enriched "
        "background profiles using condition and body-site display groups."
    ),
    Path("anaerobe-depletion-v2/condition_enriched_profile_histogram.png"): (
        "Guild-specific: yes - counts condition-level increased/decreased profiles "
        "with at least one enriched anaerobe v2 trait."
    ),
    Path("anaerobe-depletion-v2/trait_enriched_profile_histogram.png"): (
        "Guild-specific: yes - counts trait-level increased/decreased profiles "
        "within the anaerobe v2 enriched-profile universe."
    ),
    Path("anaerobe-depletion-v2/condition_target_taxa_stacked_bar.png"): (
        NON_GUILD_OCCURRENCE_COUNT_V2
    ),
    Path("anaerobe-depletion-v2/guild_trait_direction_shift.png"): GUT_V2_GUILD_SHIFT,
    Path("anaerobe-depletion-v2/target_taxa_condition_breakdown_bar.png"): (
        NON_GUILD_OCCURRENCE_COUNT_V2
    ),
    Path("anaerobe_v2_guild_definition_table.png"): (
        "Guild-specific: yes - defines anaerobe v2 trait-enrichment roles."
    ),
    Path("parkinsons-disease/parkinsons_anaerobe_depletion_taxa_support.png"): (
        "Guild-specific: no - fixed Parkinson's disease anaerobe-depletion target-taxon support."
    ),
    Path("parkinsons-disease/parkinsons_feces_paired_trait_contrast.png"): (
        "Guild-specific: yes - compares paired aerobe and anaerobe v2 scores in Parkinson's "
        "disease feces profiles."
    ),
    Path("parkinsons-disease/parkinsons_feces_profile_trait_score_contrast.png"): (
        "Guild-specific: yes - compares aerobe and anaerobe v2 scores in Parkinson's "
        "disease feces profiles."
    ),
    Path("parkinsons-disease/parkinsons_target_taxa_direction_bar.png"): (
        "Guild-specific: no - fixed Parkinson's disease target-taxon direction counts."
    ),
    Path("profile-condition-bars/condition_depleted_profile_signal_diagram.png"): (
        "Guild-specific: yes - combines depleted-profile trait-signal bias with "
        "directional profile coverage."
    ),
    Path("profile-condition-bars/condition_depleted_signal_vs_coverage_scatter.png"): (
        "Guild-specific: yes - compares depleted-profile trait-signal bias with "
        "depleted-profile coverage."
    ),
    Path("profile-condition-bars/condition_depleted_trait_signal_heatmap.png"): (
        "Guild-specific: yes - summarizes selected trait signals across depleted-profile "
        "conditions."
    ),
    Path("profile-condition-bars/condition_increased_profile_signal_diagram.png"): (
        "Guild-specific: yes - combines increased-profile trait-signal bias with "
        "directional profile coverage."
    ),
    Path("profile-condition-bars/condition_increased_signal_vs_coverage_scatter.png"): (
        "Guild-specific: yes - compares increased-profile trait-signal bias with "
        "increased-profile coverage."
    ),
    Path("profile-condition-bars/condition_increased_trait_signal_heatmap.png"): (
        "Guild-specific: yes - summarizes selected trait signals across increased-profile "
        "conditions."
    ),
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_decreased_profile_condition_body_site_map.png"
    ): "Guild-specific: no - maps all BugSigDB decreased profiles by condition and body site.",
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_decreased_profile_condition_body_site_map_v2.png"
    ): "Guild-specific: no - maps all BugSigDB decreased profiles by condition and body site.",
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_decreased_profile_condition_body_site_map_v3_individual.png"
    ): (
        "Guild-specific: no - v3 all-BugSigDB decreased-profile condition/body-site "
        "map with raw labels."
    ),
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_decreased_profile_condition_body_site_map_v3_grouped.png"
    ): (
        "Guild-specific: no - v3 all-BugSigDB decreased-profile condition/body-site "
        "map with display groups."
    ),
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_increased_profile_condition_body_site_map.png"
    ): "Guild-specific: no - maps all BugSigDB increased profiles by condition and body site.",
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_increased_profile_condition_body_site_map_v2.png"
    ): "Guild-specific: no - maps all BugSigDB increased profiles by condition and body site.",
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_increased_profile_condition_body_site_map_v3_individual.png"
    ): (
        "Guild-specific: no - v3 all-BugSigDB increased-profile condition/body-site "
        "map with raw labels."
    ),
    Path(
        "all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_increased_profile_condition_body_site_map_v3_grouped.png"
    ): (
        "Guild-specific: no - v3 all-BugSigDB increased-profile condition/body-site "
        "map with display groups."
    ),
    Path("enrichment-infographic-followup/traits_vs_organisms_heatmap.png"): (
        "Guild-specific: yes - links selected enriched traits to supporting organisms."
    ),
    Path("enrichment-infographic-followup/my_top3_traits_vs_organisms_heatmap.png"): (
        "Guild-specific: yes - links selected enriched traits to supporting organisms."
    ),
    Path(
        "enrichment-infographic-followup/my_top3_conditions_relevant_traits_traits_vs_organisms_heatmap.png"
    ): "Guild-specific: yes - links selected enriched traits to supporting organisms.",
    Path(
        "enrichment-infographic-followup/my-top3-enriched-traits/traits_vs_organisms_heatmap.png"
    ): ("Guild-specific: yes - links selected enriched traits to supporting organisms."),
}

LABEL_PATTERN = re.compile(r"Guild-specific: (yes|no) - (.+)", re.DOTALL)


def guild_specificity(relative_path: Path) -> tuple[bool, str]:
    """Whether a figure (relative to trait-profile-investigation/) is guild-specific, and what
    it shows; a figure the map lacks raises KeyError."""
    label = FIGURE_LABELS[relative_path]
    match = LABEL_PATTERN.fullmatch(label)
    if match is None:
        raise ValueError(f"{relative_path}: unreadable guild-specificity label {label!r}")
    return match.group(1) == "yes", match.group(2)


__all__ = [
    "AEROBE_V2_BODY_SITE",
    "AEROBE_V2_GUILD_SHIFT",
    "FIGURE_LABELS",
    "GUT_V2_BODY_SITE",
    "GUT_V2_GUILD_SHIFT",
    "LABEL_PATTERN",
    "NON_GUILD_DIRECTION_COUNT_V2",
    "NON_GUILD_OCCURRENCE_COUNT_V2",
    "NON_GUILD_TAXA_HEATMAP",
    "guild_specificity",
]
