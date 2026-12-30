# Manuscript Figures 1, 8A, 8B, and S7 (548-Study Human Case–Control Corpus)

Self-contained publication figure scripts (`PNG`, `PDF`, `SVG`) and SHA-256–verified backing
tables (`TSV`) for **Figures 1, 8A, 8B, and S7** on the curated 548-study human case–control
corpus (935 paired comparisons, 1,870 directional taxon lists, 342 `facultative_union_v1`
non-MediaDive KG-Microbe/METPO traits).

All values summarize curated KG-Microbe/METPO trait annotations among reported BugSigDB
differential-abundance taxon signatures rather than direct *in vivo* organism abundance or
physiological activity.

## Print Sizing & Typography

Every figure is drawn at **7.0 in width** without in-artwork suptitles or bottom footnotes so
that when placed at **6.5 in page width** in print (`scale = 6.5 / 7.0`):

- Every text element renders at **≥ 6.0 pt** (minimum drawn text ≥ 6.5 pt).
- Every line and border renders at **≥ 0.50 pt** (minimum drawn stroke ≥ 0.56 pt).
- Both scripts verify placed-width font sizes, stroke weights, bounding-box containment, and
  zero text collisions automatically before saving.

## Included Scripts, Backing Tables, and Figures

1. **Main Figure 1 — Head-to-Toe 15-Site Anatomical Trait-Annotation Sankey:**
   - **Script:** `draw_fig1_anatomy_15site_sankey.py`
   - **Inputs (`tables/`):**
     - `anatomy_15site_three_arm_summary.tsv`
     - `anatomy_15site_all_traits_detail.tsv`
   - **Outputs (`figures/`):**
     - `fig_anatomy_15site_fig1_sankey.{png,pdf,svg}` (`7.0 × 8.15 in`): 15 head-to-toe anatomical
       regions with profile-scaled bubbles, single-green non-red/non-blue organ-system palette,
       `O₂` shift circles matching Table S-5 (`○` open = 3, `●` filled = 4, `◐` Mixed / Neutral = 8),
       59 condition-weighted Sankey ribbons, thickness-ordered traits (`Cellulose breakdown`,
       `Xylan breakdown`, `Lignin breakdown†`, `Arsenate reduction†`, `Thiosulfate oxidation†`,
       `Coccus shaped‡`, `Sphere shaped‡`), and 15-cell connected-site mini-heatmaps.

2. **Main Figures 8A & 8B and Supplementary Figure S7 — Paired-Shift & ORA Landscapes:**
   - **Script:** `draw_fig8_and_figS7_landscapes.py`
   - **Input (`tables/`):**
     - `fig6_trait_shift_vs_ora_342_traits.tsv`
   - **Outputs (`figures/`):**
     - `fig6_paired_trait_shift_landscape.{png,pdf,svg}` (**Figure 8A**, `7.0 × 4.30 in`):
       equal-weight study-mean paired shift (`Δz`) vs. percentage of non-tied studies shifting
       up across 314 active traits (`r = 0.78`; 9 BY and 27 BH calls at `q ≤ 0.05`).
     - `fig8b_paired_shift_vs_ora_direction.{png,pdf,svg}` (**Figure 8B**, `7.0 × 3.75 in`):
       equal-weight study-mean paired shift (`Δz`) vs. percentage of ORA-enriched lists in
       increased signatures across 294 traits with ≥10 enriched lists (`r = 0.49`; 209 of 294
       and 8 of 9 BY calls agree in sign), using the same fixed-panel + other-labeled-traits
       highlight set as 8A and S7.
     - `figS_fig6_ora_and_cross_method_comparison.{png,pdf,svg}` (**Figure S7**, `7.0 × 4.65 in`,
       single-panel): equal-weight study-mean binary ORA call difference (`ΔORA`) vs. percentage
       of non-tied studies favoring increased signatures across 294 traits (`r = 0.72`; 0 BY and
       2 BH calls at `q ≤ 0.05`).

## Regeneration Commands

From the repository root:

```bash
uv run python trait-visualization/trait-profile-investigation/manuscript-draft-figures-548/draw_fig1_anatomy_15site_sankey.py
uv run python trait-visualization/trait-profile-investigation/manuscript-draft-figures-548/draw_fig8_and_figS7_landscapes.py
```
