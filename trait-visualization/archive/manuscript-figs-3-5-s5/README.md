# Archived Manuscript Master Artwork for Figures 3, 5, and S5 (`#1046`)

This archive directory preserves the exact original vector masters (`.pdf` with Type 42 fonts and `.svg` with editable text), full-resolution 300-DPI `.png` masters (prior to Google Docs' 2,048-pixel import downscaling), and backing TSV tables for manuscript **Figures 3, 5, and S5** on the curated 548-study Tier 1+2 human case–control corpus.

## Master Artwork Inventory

| Manuscript figure | File | Dimensions / format | SHA-256 |
| :--- | :--- | :--- | :--- |
| **Figure 3** | `fig3_slide40_trait_shift_landscape.pdf` | Vector PDF (`pdf.fonttype = 42`) | `339a32f58c698dd14485bb9094f4d9c368a5568ef5aaeaac8d82b0d8428744ad` |
| **Figure 3** | `fig3_slide40_trait_shift_landscape.svg` | Editable vector SVG (`svg.fonttype = "none"`) | `411512c401240a58177aad8963c91bd9e66b0c4056cc515cf9d39e6b02c78dff` |
| **Figure 3** | `fig3_slide40_trait_shift_landscape.png` | `2155 × 1499 px` (300 DPI) | `ee53e8e5caca381b4a363f8b75a008efd689f8cf0b6882049545bfc343b1dd76` |
| **Figure 5** | `fig5_slides43_44_stool_multiscale_heatmaps.pdf` | Vector PDF (`pdf.fonttype = 42`) | `31d4b6fcd5c7dfdd56a3e0a866e2b955bc07352b1b81f9d5a0f7962a7087dccd` |
| **Figure 5** | `fig5_slides43_44_stool_multiscale_heatmaps.svg` | Editable vector SVG (`svg.fonttype = "none"`) | `c3f455bd253858a0ad11d30e84809ce56981160678446db6975e2b85003e6869` |
| **Figure 5** | `fig5_slides43_44_stool_multiscale_heatmaps.png` | `3363 × 2302 px` (300 DPI) | `82b4dd5cbdb4485965a2033c7d5ac83f1a8a6c0312ac91b92891acc3b57ae760` |
| **Figure S5** | `figS5_slide36_unlabeled_taxa_study_recurrence.pdf` | Vector PDF (`pdf.fonttype = 42`) | `20779ca6180abeb9826510d019d06aad2b2a1953ce1d52632eb5f8affa6baaaf` |
| **Figure S5** | `figS5_slide36_unlabeled_taxa_study_recurrence.svg` | Editable vector SVG (`svg.fonttype = "none"`) | `3bf5939f799db1490b3ee704988b50c1a309ef4efa8b0e21a38e49786f01338a` |
| **Figure S5** | `figS5_slide36_unlabeled_taxa_study_recurrence.png` | `2763 × 1658 px` (300 DPI) | `b40891187c6a9a163ac71e94bec58f9f9aab81b95eb51bd2c68b1df96e5c5e8b` |

## Backing Tables & Producer Scripts

- **Figures 3 and 5 (`scripts/adhoc/issue1046_generate_manuscript_ncasm_figures.py`):**
  - **Figure 3:** Plots equal-weight `study_mean_delta_z` versus non-tied study-vote percentage (`sdz_pct_up`) across the 314 active traits (`>= 50` non-tied studies) of the 342 `facultative_union_v1` biological traits in `slide40_342_union_traits_summary.tsv`, highlighting the nine `methods/trait_lists/headline_ten_phenotype.txt` traits.
  - **Figure 5:** Computes `stool_7diseases_9traits_548.tsv` (Panel A: seven exact-stool `condition` strata with `>= 17` comparisons) and `stool_6groups_9traits_548.tsv` (Panel B: six largest `v3_fully_grouped_condition_display_label` categories by unique stool study count) on `experiments.body_site == "Feces"` (`study_mean_delta_z` and nominal two-sided study-level Wilcoxon signed-rank `p <= 0.05` across 63 and 54 cells).
- **Figure S5 (`scripts/adhoc/issue1046_generate_slide36_figure.py`):**
  - Plots all 3,221 unique reported BugSigDB taxa (deterministic jitter seed `20261116`, zero thinning) from the 548-study `phenotype` coverage table (`taxa_kgmicrobe_coverage_details.tsv` and `top_zero_trait_bugsigdb_taxa.tsv`), writing `slide36_3221_taxa_study_recurrence.tsv` and `slide36_rank_singleton_summary.tsv`. Note that the archived Nov 16, 2026 render predates `facultative_union_v1` so its subtitle prints `344 biological traits`, while binary `has_traits` (`2,363` annotated vs. `858` unannotated) and `study_count` are identical under `M = 342`.

## Reproduction Commands

```bash
uv run python scripts/adhoc/issue1046_generate_manuscript_ncasm_figures.py \
  --core-run "$CORE_RUN" \
  --landscape-summary trait-visualization/archive/manuscript-figs-3-5-s5/slide40_342_union_traits_summary.tsv \
  --output-dir .tmp/repro-figs-3-5

uv run python scripts/adhoc/issue1046_generate_slide36_figure.py \
  --coverage-dir trait-visualization/trait-profile-investigation/taxa-coverage-tier1-2-subject-controls \
  --output-dir .tmp/repro-fig-s5
```
