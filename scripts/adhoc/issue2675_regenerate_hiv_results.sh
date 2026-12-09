#!/usr/bin/env bash
# Reproduce MTP #2675 from the staged release inputs in the current checkout.
# Writes result tables and figures under trait-visualization and data/derived.
# 2026-12-05. Run the oxygen step first, inspect its TSV, then use the named stages.
set -euo pipefail

root=$(git rev-parse --show-toplevel)
cd "$root"
export MPLBACKEND=Agg
run() {
    printf 'Running %s\n' "$*"
    "$@"
}

case "${1:-help}" in
    oxygen)
        run just taxa-oxygen-switches
        ;;
    heatmaps)
        # These are the two condition maps in the broader trait-heatmaps recipe.
        run uv run python scripts/create_condition_taxon_heatmap.py
        run uv run python scripts/create_condition_trait_module_heatmap.py
        ;;
    investigation)
        run just trait-profile-investigation
        run just oral-six-trait-heatmap
        ;;
    pd)
        run just pd-cellulose-analysis
        run just pd-significant-ecological-network
        run just pd-ecological-reporter-combined
        run just pd-trait-taxa
        run just pd-trait-taxa-heatmap
        ;;
    ora)
        enrichment=data/derived/trait_enrichment_trait_study_pairs_ranked.tsv
        run just ora-summary-figures "$enrichment" --overwrite
        run just guild-sankeys "$enrichment" --overwrite
        run just six-trait-sankeys "$enrichment" --overwrite
        ;;
    maps)
        run just guild-maps
        run just table1-trait-maps
        run just table1-map-slides
        run just deck-figures
        ;;
    evidence)
        run just integrated-evidence
        ;;
    *)
        printf '%s\n' 'Stages in dependency order: oxygen, heatmaps, investigation, pd, ora, maps, evidence.'
        exit 2
        ;;
esac
