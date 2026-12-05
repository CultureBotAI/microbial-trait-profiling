# 15-Site Anatomical Oxygen-Axis Figure, Top-2 Trait Co-Occurrence Heatmap, and Table S-4

- **Generator:** `python -m mtp.anatomical_15site_cooccurrence` (`src/mtp/anatomical_15site_cooccurrence.py`)
- **Population:** `disease_vs_healthy_tier1_2_subject_controls` (`548` studies, `935` paired comparisons, `1,870` profiles, `211` diseases; BugSigDBExports v1.3.1, oriented disease vs. healthy control via `mtp.contrast_orientation`).
- **Anatomical alignment:** 1-to-1 with all 15 head-to-toe anatomical regions from the intro corpus distribution (`100%` of the 548-study corpus accounted for).

## Files in This Folder

- `anatomy_15site_main_figure.{png,pdf}` — Streamlined main-text figure showing the 15-region homunculus, region names with pair/study counts, and oxygen-axis circle symbols (`○` Facultative ↑ / Anaerobe ↓, `●` Anaerobe ↑ / Facultative ↓, `◐` Mixed / Neutral).
- `anatomy_15site_trait_cooccurrence_heatmap.{png,pdf}` — Cross-anatomy co-occurrence heatmap (`25 × 25`, Jaccard-clustered) of Top-2 `↑` increased (red) and `↓` decreased (blue) directional traits across the 15 anatomical regions.
- `anatomy_15site_trait_cooccurrence_matrix.tsv` — Symmetric integer co-occurrence matrix (`C = M^T M`) underlying the heatmap.
- `Table_S_anatomy_15site_three_arm.tsv` — Split-off Supplementary Table S-4 reporting each retained regional trait individually with its Arm A (`mean Δz`), Arm C (`study %↑` with non-tied denominator `n_up / n_scored`), and Arm B (`ORA inc/dec` and `★` 3-arm concordance flag).
- `anatomy_15site_cluster_enrichment.{png,pdf}` — Three-panel diagonal cluster-enrichment figure (`python -m mtp.anatomical_cluster_enrichment`, `#2673`): UPGMA dendrogram + empirically selected `k = 7` diagonal cluster brackets alongside study-level anatomical habitat and clinical condition/category enrichment dot-plots.
- `cluster_validation_metrics.tsv`, `cluster_definitions.tsv`, `cluster_condition_enrichment.tsv`, `cluster_disease_category_enrichment.tsv`, `cluster_anatomy_enrichment.tsv` — Machine-readable cluster-cut validation diagnostics (`k = 2..12`), diagonal cluster memberships, and BH-controlled study-level enrichment tables.

## Methods & Interpretation Limits

Full Methods text, figure captions, and the formatted Supplementary Table S-4 live in [`methods/anatomical_15site_cooccurrence_and_supp.md`](../../../methods/anatomical_15site_cooccurrence_and_supp.md) and [`methods/anatomical_cluster_enrichment.md`](../../../methods/anatomical_cluster_enrichment.md). All outputs adhere to [`methods/biological_interpretation.md`](../../../methods/biological_interpretation.md): values quantify alignment between reported BugSigDB signatures and organism-level KG-Microbe/METPO trait annotations rather than in vivo physiological activity or metabolite flux.
