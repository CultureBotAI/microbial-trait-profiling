# Manuscript evidence for the 548-study analysis

The primary phenotype analysis includes 548 studies, 935 paired comparisons, 1,870 directional taxon lists and 342 retained traits. It includes the within-patient colorectal comparison. Removing that comparison leaves 547 studies and 934 pairs. Table S-4 has three-arm agreement in 34 of its 60 regional trait selections in each cohort. The primary anatomical analysis uses the corrected site assignments and nine empirical clusters. The original eight groups are a fixed-membership sensitivity. [Release record](../reviews/2026-11-27-final-rerun-record.md) · [Anatomical methods](../../methods/anatomical_cluster_enrichment.md)

| File | What it establishes |
| --- | --- |
| [claims.tsv](claims.tsv) | 224 source-derived numbers. Each row names the unit, population, source, file digest, producer, field and selection. The location points to the manuscript section to check. |
| [draft-comparison.tsv](draft-comparison.tsv) | 28 values extracted independently from the December 11 post-renumber draft. The paragraph offset and short anchor locate the printed value. Of those values, 22 match their evidence. Six entries from the cellulose paragraph need attention. |
| [tables.tsv](tables.tsv) | Six exported tables. Table 1 was checked against the selected trait sets, labels and numeric values for all 22 trait rows. All nine displayed fields for each of the 60 Table S-4 rows match the primary source. The four qualitative tables have cell-text fingerprints. |
| [figures.tsv](figures.tsv) | The embedded image for each of 16 numbered figures in the combined DOCX, its SHA-256, available candidate artwork and supporting files. The [source map](figure-sources.tsv) names the references used to generate the inventory. |
| [october-comparison.tsv](october-comparison.tsv) | 188 talk claims with separate columns for the historical F rebuild and the current release. Each current comparison records its source and filter. |

## Manuscript correction

For the 351 stool studies with defined fraction contrasts, the signed shares of the cellulose-annotation contrast attributable to Lachnospiraceae and Oscillospiraceae are 41.4% and 51.5%, respectively (92.9% combined). The largest genus share is 21.7%. The quantities differ from the corresponding values or upper bound in the saved text. On the standardized scale, removing only the two families' cellulose contributions and keeping the 342-trait totals fixed attenuates the mean contrast by 81.3% across 355 stool studies. The residual Wilcoxon p is 0.00112, nominal. The draft's whole-family withdrawal needs a definition and a replayable source before its 86.2% attenuation or p = 0.25 can be verified. [Correction tracker](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2850)

## Figure and release records

All eight site counts and mean scores printed in Figure 1 reproduce from the primary inputs. For example, stool has 1,190 profiles with a decreased-list mean of +0.33, and saliva has 136 with a mean of −0.28. An alternative image from the larger analysis lists 3,493 stool profiles and 370 saliva profiles. The embedded artwork is the reference for the retained panel while its master is being traced. [Figure 1 artwork check](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2856)

The core and ORA producer is `358485dd`. The paired-statistics producer is `559ab0b8`. The figure map names downstream figure producers where known. The December 11 combined DOCX used here has SHA-256 `0671ae21ffdb53f36451e921133eb8b549bb836913592debba223d5e5f4a11e6`. The later post-renumber text snapshot has SHA-256 `8f21f2718f9c78dc6ad385b5ab822fdf8ada5c05dcd5daba50132d83079eec68`.

“Identical bytes” and “identical pixels after resize” record exact tests. Where bytes or pixels differ, the inventory reports the measured mean absolute RGB difference on a 0–255 scale. A small difference alone cannot identify artwork or its cohort. An empty source-image field means that only the embedded image has been identified. Some evidence files support the statistical values or identify a drawing recipe while the print master remains unverified. For Figure 5, panel A uses the disease summary. Panel B uses paired deltas joined to site and condition metadata. Multiple files and hashes appear in the same order, separated by a vertical bar with spaces. The pre-union Figure S5 has its own 344-trait scope. Its coverage cross-check uses the current, separately identified output.

Figure S2 represents 282 distinct studies across 44 selected groups and 40 traits. Its eligible population was 548 studies. The private manuscript deposit keeps the placed image and the corrected submission artwork separately. The 600-dpi submission PNG has SHA-256 `7eb4f61f45c2337f6043188b5f86edb61534c0e1c59c9d0b1bc493e91cdb7b2c`, and the vector PDF has SHA-256 `0a17d8c59646964cf4307353a78ed47a95181d605ce8bb785a3fbe94d1733196`. The deposited matrix, membership and replay preserve the selected groups. [Cohort replay](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2848) · [Submission labels](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2849)

## October talk

The qualified F rebuild reproduced 168 of the 188 historical claims, found two differences and could not reproduce 18. Against the December release, 62 results match the talk at its displayed precision and 17 differ. Another 20 change the quantity being estimated and two change the feature family. Of the 87 entries without a current comparison, 65 use another population or analysis unit, one has an unspecified population and 21 describe other presentation results. Merging three facultative-oxygen labels into one affected the trait count, the multiple-testing family and some rankings. The individual causes of several changed study votes remain unverified. [Historical F record](../reviews/2026-10-25-rebuild-of-F-record.md) · [Trait-key policy](../../methods/trait_key_policy.md)

## Reproduce

Use the repository's locked environment (`just sync`). Set `RELEASE_PARENT` to the directory containing `mtp-runs/`, `mtp-data/` and `mtp-paper-rerun/`. Set `MANUSCRIPT` to the private manuscript directory with the preserved figure and data bundles, `BUNDLE` to the archive directory containing the C2 selection-scan folder, and `SNAPSHOT` to the post-renumber Google Docs JSON. The DOCX is the combined export described above. These inputs are held in the manuscript workspace and the release archive.

```sh
audit=docs/manuscript-evidence
scripts=scripts/adhoc
runs="$RELEASE_PARENT/mtp-runs"
docx="$MANUSCRIPT/exports/takeover_20261211/mtp_full.docx"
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
    --manuscript "$MANUSCRIPT" --bundle "$BUNDLE" | diff "$audit/october-comparison.tsv" -
```

Paths beginning with `P-358485d/` resolve under the runs directory, and `mtp-runs/` under its parent. Strip the logical prefixes `manuscript/` and `bundle/` when resolving a ledger path against the corresponding private archive. In the figure map, bare paths resolve against the manuscript directory, `repo/` against this checkout and `archive/` against the runs directory. The SHA-256 fingerprints in the table inventory cover UTF-8 JSON consisting of ordered rows of trimmed cell text, with compact separators.
