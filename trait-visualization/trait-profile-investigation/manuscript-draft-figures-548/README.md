# Manuscript Draft Figures (548-Study Tier 1+2 Human Case-Control Corpus)

Publication figures (`PNG`, `PDF`, `SVG`) and backing summary tables (`TSV`) generated on the
548-study human case-control corpus (935 paired comparisons, 1,870 taxon lists, 342
`facultative_union_v1` non-MediaDive KG-Microbe/METPO traits).

All values summarize KG-Microbe trait annotations among reported BugSigDB differential-abundance
taxon signatures rather than direct *in vivo* organism abundance or physiological activity.

## Included Figures

- **15-Site Anatomical Synthesis & Split Guidelines Figures:**
  - `figures/fig_anatomy_15site_fig1_sankey.{png,pdf,svg}`: Anatomical locator (circle area scaled by trait-profile count) connected via Sankey ribbons (ribbon thickness scaled by condition count) to top directional traits.
  - `figures/fig_anatomy_15site_fig2_statistics.{png,pdf,svg}`: Companion 15-site statistical summary (oxygen-axis classification, Arm A paired study-mean Delta-z, Arm C sign consistency %, and Arm B global upper-tail ORA profile counts).
  - `figures/fig_anatomy_15site_main_guidelines.{png,pdf,svg}`, `figures/fig1_anatomical_sites_548.{png,pdf,svg}`, and `figures/anatomy_15site_three_arm_synthesis.{png,pdf,svg}`.
- **Figure 5 & Parallel — Diverging-Bar Taxon-Level ORA and Paired Trait-Shift Summaries:**
  - `figures/fig5_ora_summary.{png,pdf,svg}`: Taxon-level ORA summary across 639,540 tests (`BH q <= 0.001`, `fold >= 1.5`; 37,324 calls across 945 of 1,870 active lists) rendered with symmetric diverging blue/red bars around `0` (`<- decreased | increased ->`).
  - `figures/fig5_parallel_trait_shift_summary.{png,pdf,svg}`: Paired-shift counterpart (`|Delta-z| >= 1`; 71,140 marked shifts across 925 of 935 active comparisons) rendered with symmetric diverging blue/red bars around `0` (`<- negative | positive ->`).
- **Figure 6 Parallel — Side-by-Side Trait Shift vs. Taxon-Level ORA Landscape:**
  - `figures/fig6_side_by_side_trait_shift_vs_ora.{png,pdf,svg}`: Side-by-side directional screen comparing continuous study-mean paired shifts (`Delta-z`, 314 active traits, `r = 0.78`, 9 BY discoveries) against study-level binary ORA call differences (`Delta-ORA`, 294 active traits, `r = 0.72`, 0 BY discoveries).
  - `figures/fig6_three_panel_trait_shift_ora_comparison.{png,pdf,svg}`: Three-panel variant adding the direct cross-method bridge (`r = 0.49`, 209 of 294 concordant).
- **Updated Figure 10 — Cross-Disease Fecal Specificity & Taxonomic Provenance:**
  - `figures/fig10_updated_cross_disease_and_provenance.{png,pdf,svg}`: Incorporates (A) CI-active fecal diseases ranked by four-trait summary, (B) all 34 qualifying fecal diseases (`>= 3` paired studies, distinguishing 12 CI-active from 22 wider-CI cohorts), and (C) recurring Parkinson's disease genera compared side-by-side against all 319 non-PD stool studies.
