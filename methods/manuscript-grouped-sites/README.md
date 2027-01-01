# Grouped body sites in manuscript Figures 2A and S4 (formerly S3)

The corrected classifier retains all 141 displayed links in Figure 2A. Figure S4 in the final manuscript has four BH-selected cells among 468 tested cells. The original panel had four among 476. The historical replay filenames and receipt keys use its earlier label, S3. All three replays use the same archived phenotype input files from the 548-study primary cohort, containing 935 paired comparisons and 1,870 directional lists. [Manuscript replay #2860](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2860) · [Site correction #2847](https://github.com/CultureBotAI/microbial-trait-profiling/pull/2847)

| Grouped-view result | Original figure | Main before site correction | Corrected |
|---|---:|---:|---:|
| Figure 2A displayed trait links | 141 | 141 | 141 |
| Figure 2A selected condition/site pairs counted by direction | 24 | 24 | 24 |
| S4 cells with finite two-sided Fisher p | 476 | 476 | 468 |
| S4 cells passing support and BH q ≤ 0.05 | 4 | 4 | 4 |
| S4 colored cells | 173 | 173 | 174 |
| S4 displayed rows | 44 | 44 | 45 |
| S4 rows in the clustering | 33 | 33 | 33 |

The original and pre-correction main producers reproduce identical tables. The site correction removes 11 condition/site/trait cells and introduces three. Among the 465 cells with matching keys, 15 signed differences, four raw p-values, and 20 adjusted q-values change. All four BH-selected cells retain their identity. The adjusted values include changes from the smaller family. Coloring requires the producer's support and absolute-effect thresholds. A border denotes BH selection. [All original and corrected cell counts, effects, p- and q-values](comparison/figS3_cell_comparison.tsv)

| Group in feces | Trait | Increased minus decreased positive fraction | Adjusted q |
|---|---|---:|---:|
| Cancer / neoplasia | Cellulose catabolic process | −0.405 | 0.03339 |
| GI / digestive disease | Arsenate reduction | +0.339 | 0.01661 |
| Infectious disease | Cellulose catabolic process | −0.447 | 0.00658 |
| Neurologic / cognitive disease | Cellulose catabolic process | −0.291 | 0.00658 |

**Manuscript disposition.** The manuscript retained the Figure 2A panel. The selected pair ranks and displayed edge records, including counts used for node sizes and line widths and the scores used for color, reproduce at the archived precision in all three runs. The manuscript session replaced the grouped contrast artwork using the corrected cells and row order. Its final Figure S4 caption reports four of 468. The former denominator appeared only in that caption, so the Results required no denominator edit. [Figure 2A edges](corrected/fig2a_display_edges.tsv) · [S4 cells](corrected/figS3_cells.tsv) · [S4 row order](corrected/figS3_leaves.tsv)

## Reproduction

Use clean checkouts of the three producers and the four files from the archived P-358485d tier12-phenotype Jed arm. The SHA-256 values of the study trait matrix, column dictionary, profile metadata and paired metadata appear in the receipt. The replay also matches each increased and decreased profile ID to its paired experiment. The matrix supplies the full retained-trait denominator. The six original reference traits and the producer's default grouped-condition policy are preserved. The larger all-profile figures distributed with the repository use a different population. [Corrected run receipt](corrected/receipt.json)

| Checkout | Revision |
|---|---|
| Original manuscript producer | `4a3c6d0c9a00e38d14fd4c04130a8a225f3b7a7e` |
| Main before site correction | `5e35719d46428ec90a2521f961c593fa9a7a1bc8` |
| Corrected grouped classifier | `deab0d02a0b213a7440277daae5a8ab515795d47` |

Run each command from the checkout containing this report. Set `cohort` to the archived `P-358485d/runs/tier12-phenotype/arms/jed` directory. The replay reads `profile_heatmap/paired_metadata.tsv`, `profile_heatmap/profile_metadata.tsv`, `inputs/study_trait_profiles_wide.tsv`, and `inputs/taxa_trait_matrix_columns.tsv`. A staged directory containing the same four files together also works. Both layouts must match the same four input hashes. Each output directory must be fresh. The comparison also takes the original manuscript figures directory containing the archived `fig2a_sankey_548_20261204` and `figS3_548_20261204` folders.

```sh
just manuscript-grouped-sites "$original_checkout" "$cohort" "$output/original"
just manuscript-grouped-sites "$main_checkout" "$cohort" "$output/main"
just manuscript-grouped-sites "$corrected_checkout" "$cohort" "$output/corrected"
just compare-manuscript-grouped-sites "$output/original" "$output/main" "$output/corrected" "$manuscript_figures" "$output/comparison"
```

The comparison checks the original replay against the archived Figure 2A displayed edges and pair ranks and every grouped contrast inferential field and clustering leaf in the replay. The archive mixes grouped and individual views, so the comparison selects the grouped view used in the manuscript. Numeric comparisons allow for the archive's 12-significant-digit serialization. For each scenario the comparator verifies the required plot-input columns and checks every reported panel count against the four replay tables. It checks the Boolean support, display, selection and clustering flags written by the pinned producers. Every BH-selected cell must be displayed. It requires exactly one leaf for each condition/site row with a colored cell, so the reported cell count corresponds to the rows drawn. The comparison records the scenario output hashes and the four original source table hashes. [Comparison receipt](comparison/comparison.json)

The corrected tables in this folder can be checked without the archived inputs. The checker rebuilds the Fisher tests from the cell counts, applies BH over the whole grouped family, and prints the support, coloring and selection counts and the stool shares of the displayed lists and links.

```sh
uv run python scripts/adhoc/check_manuscript_grouped_panels_2860.py \
    methods/manuscript-grouped-sites/corrected/fig2a_display_edges.tsv \
    methods/manuscript-grouped-sites/corrected/figS3_cells.tsv
```
