# Manuscript Draft Figures (548-Study Tier 1+2 Human Case-Control Corpus)

Publication figures (`PNG`, `PDF`, `SVG`) and backing summary tables (`TSV`) generated on the
548-study human case-control corpus (935 paired comparisons, 1,870 taxon lists, 342
`facultative_union_v1` non-MediaDive KG-Microbe/METPO traits).

All values summarize KG-Microbe trait annotations among reported BugSigDB differential-abundance
taxon signatures rather than direct *in vivo* organism abundance or physiological activity.

## Included Figures

- **15-Site Anatomical Synthesis & Split Guidelines Figures:**
  - `figures/fig_anatomy_15site_fig1_sankey.{png,pdf,svg}`: True head-to-toe anatomical locator (numbered 1-15 with single-green, non-red/non-blue organ-system colors and circle area scaled by trait-profile count), `O2` circle symbols (`open`, `filled`, and `half-filled` = `Mixed / Neutral` matching `Table S-5`), condition-weighted Sankey ribbons, highest-to-lowest thickness-ordered candidate traits, and 15-cell connected-site mini-heatmaps.
  - `figures/fig_anatomy_15site_fig2_statistics.{png,pdf,svg}`: Companion 15-site statistical summary synced to the same head-to-toe order, organ-system palette, `O2` circle symbols, and `Mixed / Neutral` label (Row 2 oxygen quadrant, Arm A paired study-mean Delta-z, Arm C sign consistency %, and Arm B global upper-tail ORA profile counts).
  - `figures/fig_anatomy_15site_main_guidelines.{png,pdf,svg}`, `figures/fig1_anatomical_sites_548.{png,pdf,svg}`, and `figures/anatomy_15site_three_arm_synthesis.{png,pdf,svg}`.
- **Figure 5 & Parallel — Diverging-Bar Taxon-Level ORA and Paired Trait-Shift Summaries:**
  - `figures/fig5_ora_summary.{png,pdf,svg}`: Taxon-level ORA summary across 639,540 tests (`BH q <= 0.001`, `fold >= 1.5`; 37,324 calls across 945 of 1,870 active lists) rendered with symmetric diverging blue/red bars around `0` (`<- decreased | increased ->`).
  - `figures/fig5_parallel_trait_shift_summary.{png,pdf,svg}`: Paired-shift counterpart (`|Delta-z| >= 1`; 71,140 marked shifts across 925 of 935 active comparisons) rendered with symmetric diverging blue/red bars around `0` (`<- negative | positive ->`).
- **Figure 8 (Formerly Figure 6) & Supplementary Figure S9 — Paired Trait-Shift Landscape and ORA Cross-Method Comparison:**
  - `figures/fig6_paired_trait_shift_landscape.{png,pdf,svg}`: Standalone main manuscript **Figure 8** (*Results -> Agreement among the three analyses*) directional screen of continuous equal-weight study-mean paired shifts (`Delta-z`, 314 active traits shifting in `>= 50` studies, `r = 0.78`, 9 BY discoveries, 27 BH discoveries) vs. non-tied studies shifting toward increased signatures (%).
  - `figures/figS_fig6_ora_and_cross_method_comparison.{png,pdf,svg}`: Two-panel **Supplementary Figure S9** companion showing (A) the taxon-level ORA directional landscape (`Delta-ORA` vs. non-tied studies favoring increased signatures %, 294 active traits with `>= 10` enriched lists, `r = 0.72`, 0 BY discoveries, 2 BH discoveries) and (B) the direct cross-method bridge (`Delta-z` vs. ORA-enriched lists in increased signatures %, `r = 0.49`, 209 of 294 concordant).
  - `manuscript_fig8_and_figS9_integration.md`: Complete manuscript placement guide, updated *Results* narrative, **Figure 8** and **Figure S9** captions, **Table S-10** entries, and *Data and Code Availability* provenance.
- **Updated Figure 10 — Cross-Disease Fecal Specificity & Taxonomic Provenance:**
  - `figures/fig10_updated_cross_disease_and_provenance.{png,pdf,svg}`: Incorporates (A) CI-active fecal diseases ranked by four-trait summary, (B) all 34 qualifying fecal diseases (`>= 3` paired studies, distinguishing 12 CI-active from 22 wider-CI cohorts), and (C) recurring Parkinson's disease genera compared side-by-side against all 319 non-PD stool studies.
