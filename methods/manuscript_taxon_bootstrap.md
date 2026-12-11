# Taxon-resampling stability in the 548-study primary manuscript cohort

The primary analysis uses 548 studies, 935 paired case–control experiments and 1,870 direction-specific taxon lists in the BugSigDBExports v1.3.1 Tier 1 and Tier 2 phenotype run. The release retains the within-patient colorectal comparison `bsdb:40013792-1`. Its 342 tested traits include the merged facultative feature `METPO:1000608`, which combines `METPO:1000605`, `METPO:1000608` and `METPO:1000612`. [Approved cohort and enrichment methods](https://github.com/CultureBotAI/microbial-trait-profiling/blob/edb779004722ebe40bee14dcd635cf6f81f00c87/methods/anatomical_15site_cooccurrence_and_supp.md)

## Results

The production taxon procedure reproduced the original 37,324 enrichment calls across 945 lists and 327 traits. Across 200 taxon resamples, eight of the manuscript's nine convergent Table 1 traits had an enrichment call in every draw. Lignin catabolism had calls in 60 original lists and at least one call in 188 draws (94%). The six reference traits for Figures 2A, 6 and 7 remained active in all 200 draws. These results assess the enrichment component of Table 1. [Feature-by-feature results](manuscript-taxon-bootstrap/feature_activity.tsv)

| Measure on the same 548 studies | Production taxon counts | Annotation-count sensitivity |
|---|---:|---:|
| Original profile–trait calls | 37,324 | 27,708 |
| Total calls per resample, median (5th–95th percentile, rounded) | 49,127 (29,285–69,861) | 26,272 (22,646–30,419) |
| Average fraction of original calls retained per resample | 75.2% | 63.1% |
| Original ORA-active traits active in every resample | 238 of 327 | 200 of 278 |
| Resamples with all nine Table 1 convergent traits ORA-active | 188 of 200 | 58 of 200 |
| Original calls with a conditional 95th-percentile q above 0.001 | 30,533 of 37,324 | 19,927 of 27,708 |
| Original calls with a conditional median q above 0.001 | 1,057 of 37,324 | 697 of 27,708 |

Each repeat of a taxon contributes another copy of its profile and reference counts to that draw. In the taxon procedure, the median number of calls across draws was 31.6% higher than in the original fit. Trait activity in a draw can include calls in new profiles. Lignin catabolism had zero calls in the original assertion-count fit and at least one call in 58 resamples. The other eight traits were active in all 200 draws under both procedures. [Aggregate estimates](manuscript-taxon-bootstrap/summary.json)

The two q-percentile columns condition on different tests. For an eligible profile and trait with zero overlap, the taxon procedure includes q = 1. The assertion procedure leaves that test undefined and omits it from the percentile. The unconditional retention row includes the loss of a call in either case.

Requiring calls in at least two lists ranked 318 traits in the production fit and 263 in the assertion-count fit. Of those, 233 and 182, respectively, qualified in all 200 resamples. The production ranking divides called profiles by all eligible profiles for the trait. The assertion ranking divides by profiles with positive counts for that trait. Among traits ranked by both procedures, the median within-draw Spearman correlation was −0.192 (5th to 95th percentile −0.353 to −0.019). The two top-ten lists shared zero traits in 199 draws and one trait in the remaining draw. These comparisons reflect the choice of denominator as well as the enrichment calculation. [Trait ranks](manuscript-taxon-bootstrap/trait_ranks.tsv) · [Paired comparisons](manuscript-taxon-bootstrap/cross_procedure.tsv)

![Retention of original enrichment calls and ranked traits across the 548-study bootstrap](manuscript-taxon-bootstrap/stability.png)

## Methods

Each resample draws 5,829 taxa with replacement from the original 5,829-taxon reference. Every annotation and every occurrence of the same taxon across profiles receives the same weight. Studies, profile directions and trait definitions stay fixed. Both procedures run on the same draw. The production procedure counts each taxon once per annotated trait and reweights the complete reference. The assertion-count sensitivity uses all counts carried by each taxon and pools the reweighted profile counts for its reference. Its BH family includes only observed-positive cells. The production BH family includes all nonempty profiles crossed with traits present in the reference, including cells with no observed hit.

Each fit uses the upper hypergeometric tail, global Benjamini–Hochberg q ≤ 0.001, and enrichment fold ≥ 1.5. Table 1's enrichment rule requires a call in at least one list. The separate ranking comparison requires two called lists. The report follows both the nine traits identified as convergent in the manuscript and the six reference traits tracked in Figures 2A, 6 and 7. Three traits belong to both groups. The resampled outcome for these groups is activity in the over-representation analysis (ORA). Their composition results and study-level Benjamini–Yekutieli (BY) classifications come from the manuscript. The frequencies describe sensitivity to the sampled taxa with the studies held fixed. Empirical false-positive rates require a null analysis.

## Reproduction

The two cohorts use the same checkpoint and summary publication code. Its filesystem requirements and recovery steps are described in the [historical reproduction instructions](observed_taxon_bootstrap.md#reproduction).

Use the retained `P-358485d/runs/tier12-phenotype` release or a copy preserving its relative members. The original fitted taxon arm contains the input profile and background tables and the deposited full ORA and rank exports. The core steps supply the independent profile count table used for checking assertion q-values. The output includes source-coordinate labels and distinguishes undefined tests from numerical zero. Quantiles condition on having a defined q. Call and feature activity frequencies count all replicates. [Nominal fit checks](manuscript-taxon-bootstrap/nominal-check.json) · [Independent quantile check](manuscript-taxon-bootstrap/quantile-audit.json)

```bash
release=/path/to/P-358485d/runs/tier12-phenotype
arm="$release/arms/ilyas"
steps="$release/core/run-45e0c71a8fe14187b887a50644283250/steps"
out=/path/to/new-manuscript-bootstrap
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
just manuscript-taxon-bootstrap check "$arm" "$out" --steps "$steps"
just manuscript-taxon-bootstrap run "$arm" "$out" --stop 1 --workers 4
just manuscript-taxon-bootstrap summarize "$arm" "$out" --stop 1
just manuscript-taxon-bootstrap run "$arm" "$out" --start 1 --stop 200 --workers 4
just manuscript-taxon-bootstrap summarize "$arm" "$out" --stop 200
uv run python scripts/adhoc/verify2773_manuscript_bootstrap.py "$steps" "$arm" "$out"
uv run python scripts/adhoc/verify263_bootstrap_quantiles.py "$out" --replicates 200
uv run python scripts/adhoc/plot_bootstrap263.py "$out" "$out/figures" --show-studies
```

The 200 draws use NumPy PCG64 with seed 277320261209 and a separate stream for each zero-based replicate index. Full cell-level estimates are in `full-summary/profile_trait_q.npz`. The human-readable `summary/feature_activity.tsv` includes all 342 features under both procedures. Checkpoints permit resuming each replicate independently. The historical comparison covers 959 studies. [Historical report](observed_taxon_bootstrap.md)
