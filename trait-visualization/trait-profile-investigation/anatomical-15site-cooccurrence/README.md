# 15-Site Anatomical Oxygen-Axis Figure, Top-2 Trait Co-Occurrence Heatmap, and Table S-4

- **Generator:** `python -m mtp.anatomical_15site_cooccurrence` (`src/mtp/anatomical_15site_cooccurrence.py`)
- **Population:** `disease_vs_healthy_tier1_2_subject_controls` (`548` studies, `935` paired comparisons, `1,870` profiles, `211` diseases; BugSigDBExports v1.3.1, oriented disease vs. healthy control via `mtp.contrast_orientation`).
- **Anatomical alignment:** 1-to-1 with all 15 head-to-toe anatomical regions from the intro corpus distribution (`100%` of the 548-study corpus accounted for).

## Files in This Folder

- `anatomy_15site_main_figure.{png,pdf}` — Streamlined main-text figure showing the 15-region homunculus, region names with pair/study counts, and oxygen-axis circle symbols (`○` Facultative ↑ / Anaerobe ↓, `●` Anaerobe ↑ / Facultative ↓, `◐` Mixed / Neutral).
- `anatomy_15site_trait_cooccurrence_heatmap.{png,pdf}` — Cross-anatomy co-occurrence heatmap (`25 × 25`, Jaccard-clustered) of Top-2 `↑` increased (red) and `↓` decreased (blue) directional traits across the 15 anatomical regions.
- `anatomy_15site_trait_cooccurrence_matrix.tsv` — Symmetric integer co-occurrence matrix (`C = M^T M`) underlying the heatmap.
- `Table_S_anatomy_15site_three_arm.tsv` — Split-off Supplementary Table S-4 reporting each retained regional trait individually with its Arm A (`mean Δz`), Arm C (`study %↑` with non-tied denominator `n_up / n_scored`), and Arm B (`ORA inc/dec` and `★` 3-arm concordance flag).
- `anatomy_15site_cluster_enrichment.{png,pdf}` — Three-panel diagonal cluster-enrichment figure (`python -m mtp.anatomical_cluster_enrichment`, `#2673`): UPGMA dendrogram + curated `k = 8` (`C1`–`C8`) diagonal cluster brackets alongside study-level anatomical habitat and clinical condition/category enrichment dot-plots.
- `cluster_validation_metrics.tsv`, `cluster_definitions.tsv`, `cluster_condition_enrichment.tsv`, `cluster_disease_category_enrichment.tsv`, `cluster_anatomy_enrichment.tsv` — Machine-readable cluster-cut validation diagnostics (`k = 2..12` plus the selected curated `k = 8` partition), diagonal cluster memberships, and BH-controlled study-level enrichment tables.

## Methods & Interpretation Limits

Full Methods text, figure captions, and the formatted Supplementary Table S-4 live in [`methods/anatomical_15site_cooccurrence_and_supp.md`](../../../methods/anatomical_15site_cooccurrence_and_supp.md) and [`methods/anatomical_cluster_enrichment.md`](../../../methods/anatomical_cluster_enrichment.md). All outputs adhere to [`methods/biological_interpretation.md`](../../../methods/biological_interpretation.md): values quantify alignment between reported BugSigDB signatures and organism-level KG-Microbe/METPO trait annotations rather than in vivo physiological activity or metabolite flux.

## Reproducing the cluster analysis

The published run used BugSigDBExports v1.3.1, the phenotype profile build with the facultative union, and the 5,829-taxon ORA background. The full ORA profile table and its matching taxa-by-trait matrix are separate inputs from the paired composition profiles.

The archived `full-phenotype/arms/ilyas/inputs/` bundle supplies `full_dump.csv`, `experiments.tsv`, `study_trait_profiles_ora_wide.tsv`, and `taxa_trait_matrix.tsv`. The ORA table and matrix are the same pair validated for the parent 15-site analysis in [PR #2672](https://github.com/CultureBotAI/microbial-trait-profiling/pull/2672). From the repository root, verify the eight source files against [the input checksums](cluster_input_checksums.sha256), then run the analysis:

```sh
shasum -a 256 -c trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/cluster_input_checksums.sha256
just anatomical-cluster-enrichment
```

The default run evaluates the curated `C1`–`C8` (`k = 8`) diagonal partition. To evaluate the flat empirical silhouette cut (`--partition empirical`) or a different realized cut (`--n-clusters 4`), pass those flags to `just anatomical-cluster-enrichment`; they write to `empirical-k-7/` or `sensitivity-k-4/` under the output directory and record the selection method in the validation table without overwriting the canonical outputs. See the [cluster methods](../../../methods/anatomical_cluster_enrichment.md) for study eligibility, endpoints and interpretation.
