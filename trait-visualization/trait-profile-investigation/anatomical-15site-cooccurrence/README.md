# Anatomical oxygen axis, directional trait co-occurrence and Table S-4

The primary analysis covers 15 anatomical regions in the archived BugSigDBExports v1.3.1 Tier 1+2 cohort. It includes 548 studies, 935 paired comparisons, 1,870 profiles and 211 condition labels. One comparison (`bsdb:40013792-1`) used colon tumor and normal tissue from the same patients. Excluding that comparison leaves 547 studies, 934 pairs, 1,868 profiles and 210 condition labels. The exclusion analysis recomputes standardized scores, over-representation tests and regional selections before clustering. [Cohort definitions and specimen-site evidence](../../../methods/anatomical_15site_cooccurrence_and_supp.md)

## Output directories

Figure 1 in the December 6 manuscript shows the eight best-sampled sites and colors them by the anaerobe score for decreased lists. The map in this directory covers 15 regions, uses color and labels for six body systems, and uses symbols for the oxygen-axis result. The earlier analysis with the original site assignments selected seven empirical clusters. Its primary tables, eight-group sensitivity and input checksum manifest are archived together. [Pre-correction results and checksums](https://github.com/CultureBotAI/microbial-trait-profiling/tree/fa7836ede3b3c329323d34ec297851296b8eb7ea/trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence)

| Cohort | Cluster partition | Results |
| --- | --- | --- |
| 548 studies, primary | Empirical nine | [Current directory](./) |
| 548 studies | Fixed historical eight | [curated-k-8/](curated-k-8/) |
| 547 studies, within-patient pair excluded | Empirical nine | [without-within-patient/](without-within-patient/) |
| 547 studies, within-patient pair excluded | Fixed historical eight | [without-within-patient/curated-k-8/](without-within-patient/curated-k-8/) |

The primary partition maximizes mean Jaccard silhouette among horizontal cuts with no singletons and no cluster containing opposite directions of the same trait. With corrected anatomical assignments, the selected cut has nine clusters (mean silhouette 0.3021). The fixed eight retain the earlier curated membership and use the corrected matrix to calculate their statistics. Cluster identifiers refer to their own partition. Each cohort and partition has separate Benjamini–Hochberg (BH) adjustments for anatomy, individual conditions and clinical categories. [Cluster methods and results](../../../methods/anatomical_cluster_enrichment.md)

Each of the four directories contains a cluster figure (`anatomy_15site_cluster_enrichment.pdf` and `.png`), the eligible and evaluated cuts in `cluster_validation_metrics.tsv`, the selected groups in `cluster_definitions.tsv`, and all evaluated comparisons in `cluster_anatomy_enrichment.tsv`, `cluster_condition_enrichment.tsv` and `cluster_disease_category_enrichment.tsv`.

The primary directory and [547-study directory](without-within-patient/) also contain the following regional outputs.

| File | Contents |
| --- | --- |
| [Oxygen-axis figure](anatomy_15site_main_figure.pdf) | Body system, oxygen symbol and sampling counts for each of the 15 regions. Circle size represents profile counts on a compressed scale. Also provided as PNG. |
| [Trait co-occurrence heatmap](anatomy_15site_trait_cooccurrence_heatmap.pdf) | Numbers of regions selecting each pair of directional traits among their two highest-ranked increases and two highest-ranked decreases. Also provided as PNG. |
| [Co-occurrence matrix](anatomy_15site_trait_cooccurrence_matrix.tsv) | The 25 × 25 matrix behind the heatmap. A diagonal entry counts regions selecting one directional trait. |
| [Supplementary Table S-4](Table_S_anatomy_15site_three_arm.tsv) | Regional mean Δz (Arm A), up votes and non-tied study counts (Arm C), and counts of significantly enriched increased and decreased profiles (Arm B). A three-arm star requires a strict majority of Arm C votes and Arm B support in the Arm A direction. |

The figures describe trait annotations of taxa reported in BugSigDB signatures. [Biological interpretation](../../../methods/biological_interpretation.md)

## Reproduction

The archived `full-phenotype/arms/ilyas/inputs/` bundle supplies `full_dump.csv`, `experiments.tsv`, `study_trait_profiles_ora_wide.tsv` and `taxa_trait_matrix.tsv`. The ORA profiles and matching 5,829-taxon background matrix are distinct from the paired composition profiles. The checksum manifest lists the paths for all eight input files relative to the repository root. [Input checksums](cluster_input_checksums.sha256) · [Archived ORA inputs](https://github.com/CultureBotAI/microbial-trait-profiling/pull/2672)

From the repository root, verify the inputs, then regenerate the two regional analyses and four cluster partitions.

```sh
shasum -a 256 -c trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/cluster_input_checksums.sha256

just anatomical-15site-cooccurrence
just anatomical-cluster-enrichment
just anatomical-cluster-enrichment --partition curated

just anatomical-15site-cooccurrence --exclude-within-patient
just anatomical-cluster-enrichment --exclude-within-patient
just anatomical-cluster-enrichment --exclude-within-patient --partition curated

uv run python scripts/adhoc/render_2636_supplement_table.py --check
```

An explicit `--partition empirical` uses the same directory as the default for its cohort. To inspect a specific admissible horizontal cut, for example, `just anatomical-cluster-enrichment --n-clusters 4` writes to `sensitivity-k-4/`.
