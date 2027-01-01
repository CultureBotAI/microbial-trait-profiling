# Manuscript evidence for the 548-study analysis

> **Dated record.** These files were checked against drafts of December 2026. Figure and table numbers
> changed afterwards (#3033).

The primary phenotype analysis includes 548 studies, 935 paired comparisons, 1,870 directional taxon lists and 342 retained traits. It includes the within-patient colorectal comparison. Removing that comparison leaves 547 studies and 934 pairs. Table S-4 has three-arm agreement in 34 of its 60 regional trait selections in each cohort. The primary anatomical analysis uses the corrected site assignments and nine empirical clusters. The original eight groups are a fixed-membership sensitivity. [Release record](../reviews/2026-11-27-final-rerun-record.md) · [Anatomical methods](../../methods/anatomical_cluster_enrichment.md)

| File | What it establishes |
| --- | --- |
| [claims.tsv](claims.tsv) | 232 source-derived quantities. Each row names the unit, population, source, file digest, producer, field and selection. Historical figure locations use the crosswalk below. |
| [draft-comparison.tsv](draft-comparison.tsv) | 28 values extracted independently from the December 11 post-renumber draft. The paragraph offset and short anchor locate the printed value. Of those values, 22 matched their evidence. The six cellulose entries describe an earlier version of the paragraph. |
| [grouped-panel-replay.txt](grouped-panel-replay.txt) | December 12 check of displayed Figure 2A support and every Figure S3 test, adjusted value, display decision and selection on the corrected 548-study inputs. |
| [tables.tsv](tables.tsv) | Six December 11 tables. The Table 1 audit checks membership, labels, numeric cells and the caption's ORA thresholds against the release receipt. It checks all nine displayed fields in the 60 Table S-4 rows. Tables 2 and S-1 through S-3 have normalized cell fingerprints. For S-1 this inventories the 541-study denominator and calibration rates without independently validating those quantities. |
| [figures.tsv](figures.tsv) | The embedded image for each of 16 numbered figures in the December 11 DOCX, its SHA-256, available candidate artwork and supporting files. The [historical source map](figure-sources.tsv) recreates the original inventory. Apply the [source corrections for 8A and 8B](figure-source-errata.tsv) when identifying their producer, cohort and artwork. |
| [october-comparison.tsv](october-comparison.tsv) | 188 talk claims with separate columns for the historical F rebuild and the current release. Each current comparison records its source and filter. |

## December 13 corrections and figure sources (revision 740)

The manuscript now has 16 numbered figure items, 17 images including the second page of S1, and eight tables. The December 11 figure and table inventories and December 12 replay below retain their original numbering and file identities. Use this crosswalk for the current supplement.

| December 11 item | Revision 740 item | Content |
| --- | --- | --- |
| Figure S1 | Figure S1 | Paired shifts and a second-page key for all 60 columns. The archived 548-study `P-358485d/runs/tier12-phenotype/arms/jed/profile_heatmap` inputs reproduce all 19,200 cell colors and 700 annotation positions. [Heatmap producer](https://github.com/CultureBotAI/microbial-trait-profiling/blob/358485dd62b804254babe4a9b6d27f0b371205df/scripts/create_study_trait_profile_heatmap.py) |
| Figure S4 | Figure S2 | Comparison-weighted versions of the scatter and stool panels |
| Figure S2 | Figure S3 | 44 condition–site groups by 40 traits |
| Figure S3 | Figure S4 | Corrected grouped-site contrasts. The December 12 replay filenames still use S3. |
| Figures 8A and 8B | Tables S-5 and S-6 | Guild definition logic and anaerobe guild traits |
| Added in supplement | Figures S6 and S7 | 15-site oxygen panel and primary nine-cluster enrichment. [Primary anatomical analysis outputs](https://github.com/CultureBotAI/microbial-trait-profiling/tree/5e35719d46428ec90a2521f961c593fa9a7a1bc8/trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence) |

The archive for Figures 3, 5 and S5 contains the original PDF, SVG and PNG masters and five backing tables. The audit checked all 117 effects and nominal significance marks in Figure 5 and the annotation and recurrence of all 3,221 taxa in S5. The 200-dpi Figure 1 redraw has the same SHA-256 as the historical embedded image. The Figure 6 and 7 print redraws use the archived 548-study tables, including 148 condition–taxon tests and 204 condition–trait tests. At the producer commit, same-named public output tables cover another cohort. [Original masters](https://github.com/CultureBotAI/microbial-trait-profiling/blob/f86fed645b3db2fe03b4030d22807f2cd5252e59/trait-visualization/archive/manuscript-figs-3-5-s5/README.md) · [Figure 6 producer](https://github.com/CultureBotAI/microbial-trait-profiling/blob/2fab634a9efd56ba8c1c1ea0b1b80e964a0a4639/scripts/create_pd_significant_condition_taxon_trait_network.py) · [Figure 7 producer](https://github.com/CultureBotAI/microbial-trait-profiling/blob/2fab634a9efd56ba8c1c1ea0b1b80e964a0a4639/scripts/create_pd_ecological_reporter_combined.py)

**Historical Figure 8A.** The candidate matches the module-guild diagram in two revisions (SHA-256 prefix `54fcfc1ea761`). Both show guild logic for 80 modules and 60 traits. The December 2 analysis used 555 human studies and 2,524 profiles. The December 5 analysis used 552 studies and 2,496 profiles. The public PNG matches the candidate source image byte for byte. The DOCX-embedded image has a separate SHA-256 prefix of `4aef22ed9386`. Assigning the placed image to one cohort would require a separate placement record. The [source erratum](figure-source-errata.tsv) pins the producer and image in each revision. [December 2 methods](https://github.com/CultureBotAI/microbial-trait-profiling/blob/4a3c6d0c9a00e38d14fd4c04130a8a225f3b7a7e/trait-visualization/figure_methods.md#L208-L215) · [December 2 module counts](https://github.com/CultureBotAI/microbial-trait-profiling/blob/4a3c6d0c9a00e38d14fd4c04130a8a225f3b7a7e/trait-visualization/condition_trait_module_group_metadata.tsv) · [December 5 methods](https://github.com/CultureBotAI/microbial-trait-profiling/blob/185aaa4b9932911bc371d81ba08e1fca9fa2db0d/trait-visualization/figure_methods.md#L208-L215) · [December 5 module counts](https://github.com/CultureBotAI/microbial-trait-profiling/blob/185aaa4b9932911bc371d81ba08e1fca9fa2db0d/trait-visualization/condition_trait_module_group_metadata.tsv)

**Historical Figure 8B.** The candidate matches the December 2 anaerobe guild definition diagram byte for byte (SHA-256 prefix `8903bca30087`). It defines two annotation categories and displays their KG taxon counts. [8B artwork](https://github.com/CultureBotAI/microbial-trait-profiling/blob/4a3c6d0c9a00e38d14fd4c04130a8a225f3b7a7e/trait-visualization/trait-profile-investigation/anaerobe_v2_guild_definition_table.png) · [8B producer](https://github.com/CultureBotAI/microbial-trait-profiling/blob/4a3c6d0c9a00e38d14fd4c04130a8a225f3b7a7e/scripts/create_profile_enrichment_guild_assignment_diagram.py)

**Analysis populations.** Analysis A retains zero-total profiles as zero fractions and includes 935 pairs in 548 studies. Analysis C requires a nonzero total on both sides and includes 920 pairs in 541 studies. The 5,829 reference taxa, including 2,153 without annotations, are from all hosts. The manuscript cohort contains 3,221 reported taxa, including 858 without annotations.

**Figure 3 votes.** Its x coordinate is the across-study mean paired Δz and its y coordinate is the percentage of non-tied study means above zero. The release data reproduce the archived plotted coordinates for every eligible trait. The 314 traits with ≥50 non-tied studies give Pearson r = 0.783924. The historical comparison-weighted supplement uses its own raw-fraction study vote. [Archived trait coordinates](https://github.com/CultureBotAI/microbial-trait-profiling/blob/f86fed645b3db2fe03b4030d22807f2cd5252e59/trait-visualization/archive/manuscript-figs-3-5-s5/slide40_342_union_traits_summary.tsv)

**Mixed-site sensitivity.** The historical vaginal or cervical label filter includes the mixed `Vaginal fluid,Feces,Endocervix` specimen from `bsdb:30778155-1`. Across all 36 studies the anaerobic and facultative mean paired shifts are −0.11 and −0.05 (nominal signed-rank p = 0.60 and 0.26). Excluding specimens with a fecal component leaves 35 studies and shifts of −0.07 and −0.09 (p = 0.75 and 0.15). Use this latter estimate for a strictly nonfecal claim. Both are equal-study summaries of annotations in reported taxa. [Sensitivity issue](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2880)

## December 12 analysis

The grouped-site replay used 548 studies, 935 comparisons and 1,870 directional lists. The Figure 2A selection kept the same 141 links. Stool accounted for 988 of the 1,204 lists in the displayed strata and 2,586 of the 3,197 positive-z list–trait links. A list can contribute to more than one trait. The corrected S3 had 468 testable cells, down from 476 in the December 11 snapshot. Of these, 201 met the support thresholds, 174 were coloured and four had black borders. The selected cells were the same four stool contrasts. The cellulose contrasts in cancer, infectious disease and neurologic disease had BH q-values of 0.03339, 0.00658 and 0.00658, respectively. The arsenate contrast in digestive disease had q = 0.01661. The [complete S3 count and contrast table](https://github.com/CultureBotAI/microbial-trait-profiling/blob/f020c16007feb32573b7f11853acc189efce109e/methods/manuscript-grouped-sites/corrected/figS3_cells.tsv) and [Figure 2A display edges](https://github.com/CultureBotAI/microbial-trait-profiling/blob/f020c16007feb32573b7f11853acc189efce109e/methods/manuscript-grouped-sites/corrected/fig2a_display_edges.tsv) reproduce from the inputs named in the [corrected replay receipt](https://github.com/CultureBotAI/microbial-trait-profiling/blob/f020c16007feb32573b7f11853acc189efce109e/methods/manuscript-grouped-sites/corrected/receipt.json). [Manuscript replay discussion](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2860)

The updated Figure 7 paragraph uses a whole-family withdrawal on the trait-fraction scale. Removing Lachnospiraceae and Oscillospiraceae together reduced the stool mean contrast by 89.2%. After removal, 525 of 589 originally eligible pairs across 324 of 351 studies remained eligible. Restricting the baseline to the same pairs gave 89.1% attenuation. Of the 324 residual study contrasts, 102 were positive, 152 negative and 70 tied (two-sided nominal sign-test p = 0.002048). Removing each family separately gave 48.2% and 36.1% attenuation. The largest individual attenuation among the 12 genera tested was 17.8%. The deposit includes the [15 withdrawal scenarios with matched means and counts](https://github.com/CultureBotAI/microbial-trait-profiling/blob/732861e6a5d13da7b246c039effec363fbee34a6/docs/manuscript-evidence/figure7-whole-family.tsv) and the [method, producer and replay command](https://github.com/CultureBotAI/microbial-trait-profiling/blob/732861e6a5d13da7b246c039effec363fbee34a6/methods/figure7_stool_cellulose.md). [Figure 7 reconciliation](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2850)

To reproduce the grouped-panel check, set `PANELS` to the `methods/manuscript-grouped-sites/corrected` directory from the replay. The checker reconstructs the two-sided Fisher tests from cell counts and applies BH over the entire grouped family before checking the support and display rules.

```sh
uv run python scripts/adhoc/check_manuscript_grouped_panels_2860.py \
    "$PANELS/fig2a_display_edges.tsv" "$PANELS/figS3_cells.tsv" \
    | diff docs/manuscript-evidence/grouped-panel-replay.txt -
```

## December 11 draft snapshot

For the 351 stool studies with defined fraction contrasts, the signed shares of the cellulose-annotation contrast attributable to Lachnospiraceae and Oscillospiraceae are 41.4% and 51.5%, respectively (92.9% combined). The largest genus share is 21.7%. The quantities differ from the corresponding values or upper bound in the saved text. On the standardized scale, removing only the two families' cellulose contributions and keeping the 342-trait totals fixed attenuates the mean contrast by 81.3% across 355 stool studies. The residual Wilcoxon p is 0.00112, nominal. The saved draft's earlier whole-family estimates (86.2% attenuation and p = 0.25) were superseded by the exploratory withdrawal reported above. [Correction tracker](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2850)

## December 11 figure and release records

All eight site counts and mean scores printed in Figure 1 reproduce from the primary inputs. For example, stool has 1,190 profiles with a decreased-list mean of +0.33, and saliva has 136 with a mean of −0.28. An alternative image from the larger analysis lists 3,493 stool profiles and 370 saliva profiles. The embedded artwork is the reference for the retained panel while its master is being traced. [Figure 1 artwork check](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2856)

The core and ORA producer is `358485dd`. The paired-statistics producer is `559ab0b8`. The figure map names downstream figure producers where known. The December 11 combined DOCX used here has SHA-256 `0671ae21ffdb53f36451e921133eb8b549bb836913592debba223d5e5f4a11e6`. The later post-renumber text snapshot has SHA-256 `8f21f2718f9c78dc6ad385b5ab822fdf8ada5c05dcd5daba50132d83079eec68`.

“Identical bytes” and “identical pixels after resize” record exact tests. Where bytes or pixels differ, the inventory reports the measured mean absolute RGB difference on a 0–255 scale. A small difference alone cannot identify artwork or its cohort. An empty source-image field means that only the embedded image has been identified. Some evidence files support the statistical values or identify a drawing recipe while the print master remains unverified. For Figure 5, panel A uses the disease summary. Panel B uses paired deltas joined to site and condition metadata. Multiple files and hashes appear in the same order, separated by a vertical bar with spaces. The pre-union Figure S5 has its own 344-trait scope. Its coverage cross-check uses the current, separately identified output.

Figure S2 represents 282 distinct studies across 44 selected groups and 40 traits. Its eligible population was 548 studies. The private manuscript deposit keeps the placed image and the corrected submission artwork separately. The 600-dpi submission PNG has SHA-256 `7eb4f61f45c2337f6043188b5f86edb61534c0e1c59c9d0b1bc493e91cdb7b2c`, and the vector PDF has SHA-256 `0a17d8c59646964cf4307353a78ed47a95181d605ce8bb785a3fbe94d1733196`. The deposited matrix, membership and replay preserve the selected groups. [Cohort replay](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2848) · [Submission labels](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2849)

## October talk

The [claim and figure reconciliation](reconciliation.md) separates the
slide 39 display from the two historical analysis populations and the current
trait family. It also lists the ten requested figures and print checks.

The qualified F rebuild reproduced 168 of the 188 historical claims, found two differences and could not reproduce 18. Against the December release, 72 results match the talk at its displayed precision and 22 differ. Another 22 change the quantity being estimated and two change the feature family. Of the 70 entries without a current comparison, 65 use another population or analysis unit, one has an unspecified population and four describe other presentation results. The pooled withdrawal replay supplied comparisons for 12 previously unassessed entries. Nine matched and three differed (P3-25, P3-26 and X-10). P3-24 reproduced 91.0% attenuation of the joint-family contrast and 90.5% on matched support. Five additional rows recover the two calibration outcomes and the six-trait density adjustment. The adjusted coccus and sphere contrasts changed by −95.3% and −87.9%. The panel IDs and qualitative outcomes agree across releases, with a changed facultative trait definition. The slide 40 comparison using study-mean Δz votes gives r = 0.774378 across 314 current traits. Merging three facultative-oxygen labels into one affected the trait count, the multiple-testing family and some rankings. The individual causes of several changed study votes remain unverified. [Historical F record](../reviews/2026-10-25-rebuild-of-F-record.md) · [Trait-key policy](../../methods/trait_key_policy.md)

## Reproduce

Use the repository's locked environment (`just sync`). Set `RELEASE_PARENT` to the directory containing `mtp-runs/`, `mtp-data/` and `mtp-paper-rerun/`. Set `MANUSCRIPT` to the private manuscript directory with the preserved figure and data bundles, `BUNDLE` to the archive directory containing the C2 selection-scan folder, and `SNAPSHOT` to the post-renumber Google Docs JSON. Set `WITHDRAWAL_OUTPUT` to the full 548-study whole-family replay output directory, including its 684-row `lineage_fraction_effects.tsv`. The Figure 3 check reads the immutable artwork commit from local Git history. Fetch that object if needed with `git fetch origin f86fed645b3db2fe03b4030d22807f2cd5252e59`. [Withdrawal replay method](https://github.com/CultureBotAI/microbial-trait-profiling/blob/732861e6a5d13da7b246c039effec363fbee34a6/methods/figure7_stool_cellulose.md)

Set `HISTORICAL_DOCX` to a file with the exact December 11 SHA-256 above. Both inventory producers verify it before processing. On December 13 the original container was unavailable. The later export at the former mutable filename has a different digest. A recovered re-export of revision 720 (SHA-256 `43c67ca2b141bd882892bf49b9c23d8ff35657b8bfed3d7784fa419e50b76e89`) reproduces all 16 numbered figure-to-image byte associations and all six normalized table matrices. Its ZIP uses different Word media filenames. To check these content identities on a fresh export, run `uv run python scripts/adhoc/verify_reexported_inventory_2882.py "$REEXPORTED_DOCX"`. For the table audit below, pass `--equivalent-export "$REEXPORTED_DOCX"` in place of `"$docx"` to verify those same identities before testing the Table 1 caption, cells and membership and the Table S-4 rows.

```sh
audit=docs/manuscript-evidence
scripts=scripts/adhoc
runs="$RELEASE_PARENT/mtp-runs"
docx="$HISTORICAL_DOCX"
traits="$MANUSCRIPT/data_tables/m5_final_run_20261204/tier12-phenotype/trait_summary.tsv"
ora="$runs/P-358485d/runs/tier12-phenotype/arms/ilyas/trait_enrichment_results.tsv"
region=trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence
uv run python "$scripts/issue1047_manuscript_claims.py" --archive "$runs" \
    --manuscript "$MANUSCRIPT" --bundle "$BUNDLE" | diff "$audit/claims.tsv" -
uv run python "$scripts/issue1047_compare_manuscript_text.py" "$SNAPSHOT" "$audit/claims.tsv" \
    | diff "$audit/draft-comparison.tsv" -
uv run python "$scripts/issue1047_check_manuscript_tables.py" "$docx" "$traits" "$ora" \
    "$region/Table_S_anatomy_15site_three_arm.tsv" | diff "$audit/tables.tsv" -
uv run python "$scripts/inventory_manuscript_figures_1046.py" "$docx" "$audit/figure-sources.tsv" \
    "$MANUSCRIPT" --archive "$runs" | diff "$audit/figures.tsv" -
uv run python "$scripts/issue1047_october_comparison.py" --release-parent "$RELEASE_PARENT" \
    --manuscript "$MANUSCRIPT" --bundle "$BUNDLE" \
    --withdrawal-effects "$WITHDRAWAL_OUTPUT/lineage_fraction_effects.tsv" | diff "$audit/october-comparison.tsv" -
```

Paths beginning with `P-358485d/` resolve under the runs directory, and `mtp-runs/` under its parent. Strip the logical prefixes `manuscript/` and `bundle/` when resolving a ledger path against the corresponding private archive. In the figure map, bare paths resolve against the manuscript directory, `repo/` against this checkout and `archive/` against the runs directory. The SHA-256 fingerprints in the table inventory cover UTF-8 JSON consisting of ordered rows of trimmed cell text, with compact separators.
