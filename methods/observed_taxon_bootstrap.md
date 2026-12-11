# Stability of historical enrichment results under taxon resampling

For the primary manuscript results, see the [548-study taxon bootstrap](manuscript_taxon_bootstrap.md).

This analysis addresses experiment 3 in [issue 263](https://github.com/CultureBotAI/microbial-trait-profiling/issues/263). It uses the 959-study cohort that produced the original 267-trait ranking. The 548-study primary manuscript cohort and the 932-study rerun have different membership.

## Results

All six historical Table 1 features entered both rankings in every one of the 200 resamples. Individual enrichment calls were more sensitive to which taxa were drawn. On average, an original profile–trait call returned in 64.4% of resamples under the historical assertion procedure and 75.0% under the production taxon procedure. At the trait level, 200 of the 267 original assertion-ranked traits and 239 of the 298 original taxon-ranked traits appeared in every resample. [Trait ranks and frequencies](observed-taxon-bootstrap/trait_ranks.tsv) · [Retention figure, PDF](observed-taxon-bootstrap/stability.pdf)

The historical facultative feature used the single annotation term `METPO:1000608`. The current manuscript definition combines that term with `METPO:1000605` and `METPO:1000612`. This bootstrap evaluated the historical definition. [Table 1 trait definitions](https://github.com/CultureBotAI/microbial-trait-profiling/blob/edb779004722ebe40bee14dcd635cf6f81f00c87/docs/table1_trait_semantics_audit.md)

| Result on the 959-study cohort | Historical annotation assertions | Production taxon counts |
|---|---:|---:|
| Original profile–trait calls | 64,063 | 66,240 |
| Total calls per resample, median (5th–95th percentile, rounded) | 61,891 (51,241–70,638) | 92,783 (61,625–135,116) |
| Original calls with a bootstrap 95th-percentile q above 0.001 | 44,935 (70.1%) | 54,500 (82.3%) |
| Original calls with a bootstrap median q above 0.001 | 1,316 (2.1%) | 2,204 (3.3%) |
| Ranked traits per resample, median (5th–95th percentile, rounded) | 280 (268–290) | 300 (285–313) |
| Historical Table 1 profile–trait calls retained, averaged over all replicates | 66.7% of 3,428 | 75.4% of 2,167 |

The q-value rows summarize the replicates in which each cell was testable. Every original call was testable in at least one replicate. The call-retention rates include all replicates and require the fold criterion as well. A cell can meet the q threshold whenever it is tested and still lose its call when it becomes untestable or its enrichment fold falls below 1.5. [All-trait q summaries](observed-taxon-bootstrap/trait_q_stability.tsv) · [Aggregate results](observed-taxon-bootstrap/summary.json)

Within a resample, a median 97.9% of the assertion-ranked traits also entered the taxon ranking (5th–95th percentile 94.9%–100%). Their ordering differed. Among shared traits the median Spearman rank correlation was −0.153 (−0.328 to 0.011), and the procedures shared zero top-ten traits in all 200 resamples. In the original fit, 253 of 267 assertion-ranked traits entered the taxon ranking and their rank correlation was −0.011. Eligibility, the BH family and the prevalence denominator differ as well as the sampling unit. [Paired replicate comparisons](observed-taxon-bootstrap/cross_procedure.tsv)

![Share of original profile–trait calls and ranked traits retained across 200 observed-taxon resamples](observed-taxon-bootstrap/stability.png)

## Resampling and inference

One replicate draws 5,829 reported taxon IDs with replacement from the historical 5,829-taxon reference. A single multiplicity for each taxon applies to its entire annotation row and every occurrence in all 4,670 paired profiles. Study, experiment and direction labels stay fixed. The profile-by-taxon incidence matrix has 42,267 memberships. The 4,967 taxa represented in these profiles can affect profile counts. The remaining 862 contribute only to the taxon-based reference.

Both procedures use the same draw. In the historical assertion analysis, a taxon's original integer annotation counts travel together. The reference counts are recomputed by pooling the reweighted paired profiles. Each positive profile–trait cell enters its replicate's global Benjamini–Hochberg (BH) family. In production ORA, a taxon contributes binary presence for each trait. The weighted reference contains 5,829 draws and its trait totals use the same weights as the profiles. Every combination of a nonempty profile and a background-positive trait enters BH, including observed zero counts. Both procedures use the inclusive upper hypergeometric tail, global BH q ≤ 0.001, and enrichment fold ≥ 1.5.

At least two called profiles are required for a trait to enter a ranking. The historical prevalence denominator counts profiles positive for the trait. The production denominator counts all eligible profiles. Within each procedure, ranking uses decreasing prevalence, increasing best q and decreasing maximum fold. Each bootstrap replicate repeats testing, adjustment, selection and ranking.

The 200 replicate indices use independent, reproducible NumPy PCG64 streams derived from seed 26320261209 and the zero-based index. Reported ranges span the empirical 5th and 95th percentiles. Per-cell q quantiles condition on the test being defined. Unconditional call frequencies use all 200 replicates and require both q and fold. Rank ranges condition on the trait entering the ranking. Numerical zeros in the historical hypergeometric tails are retained as stored, and zero counts are reported. With 200 replicates, Monte Carlo standard error for a single frequency is at most 3.54 percentage points.

These quantities describe sensitivity to the observed taxon labels and their annotations. They hold the sampled studies, the trait catalog and the treatment of related taxonomic ranks fixed. A bootstrap frequency describes reproducibility under this resampling scheme. Estimation of false discovery rates under a specified null is a separate analysis. [Production calibration](https://github.com/CultureBotAI/microbial-trait-profiling/blob/edb779004722ebe40bee14dcd635cf6f81f00c87/methods/calibration.md)

## Reproduction

Use the `steps` directory of verified historical core `run-49a0c712ad3d4fc59d10804951fe511a` and the `issue720` production refresh directory that contains `enrichment/all_results.tsv` and `strata/`. The assertion export comes from Git commit `c75744aa3c43eec90bd63858c2b77ebaf6a40236`; a shallow checkout must first fetch that object. The loader verifies six input hashes, reconstructs both profile matrices, and checks all profile draw sizes. The identity-weight run compares every deposited assertion call, every production adjusted p-value, all call flags and both ranked lists with the archived outputs. [Original export](https://github.com/CultureBotAI/microbial-trait-profiling/blob/c75744aa3c43eec90bd63858c2b77ebaf6a40236/data/derived/trait_enrichment_traits_overall_ranked.tsv) · [Production audit](https://github.com/CultureBotAI/microbial-trait-profiling/blob/edb779004722ebe40bee14dcd635cf6f81f00c87/docs/reviews/2026-10-19-ora-provenance-refresh-audit.json)

The retained evidence archive is `398c1e82-f07a-4f30-af16-fbeb3a9a726b`. Set `evidence` to its `historical-ora-refresh` directory and `work` to a new directory for the run. These bindings assemble the separately deposited production files. If the original `issue720` directory is available, use it directly as `refresh`. [Archive record and location](https://github.com/CultureBotAI/microbial-trait-profiling/pull/732)

```bash
evidence=/path/to/data/derived/provenance_archives/issue726/historical-ora-refresh
work=/path/to/new-bootstrap-run
steps="$evidence/data/0003/run-49a0c712ad3d4fc59d10804951fe511a/steps"
refresh="$work/refresh"
output="$work/results"
figure_dir="$work/figures"
mkdir -p "$refresh"
ln -s "$evidence/data/0014/enrichment" "$refresh/enrichment"
ln -s "$evidence/data/0016/strata" "$refresh/strata"

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
just observed-taxon-bootstrap check "$steps" "$refresh" "$output"
just observed-taxon-bootstrap run "$steps" "$refresh" "$output" --start 0 --stop 1 --workers 4
just observed-taxon-bootstrap summarize "$steps" "$refresh" "$output" --stop 1
just observed-taxon-bootstrap run "$steps" "$refresh" "$output" --start 1 --stop 200 --workers 4
just observed-taxon-bootstrap summarize "$steps" "$refresh" "$output" --stop 200
uv run python scripts/adhoc/verify263_bootstrap_quantiles.py "$output" --replicates 200
uv run python scripts/adhoc/plot_bootstrap263.py "$output" "$figure_dir"
```

The run writes checksummed replicate files under the supplied output directory and supports resuming by replicate index. Use the same archive and output directory for the nominal check, the first replicate and the rest of the run. The nominal check reproduced all 64,063 archived assertion calls (largest absolute q difference 2.17 × 10⁻¹⁸), all 1,480,390 production q-values exactly, and all published ranks. [Nominal verification](observed-taxon-bootstrap/nominal-check.json)

Choose an output filesystem that supports hard links, symbolic links and advisory directory locks. To recover a damaged replicate, initialize a fresh run with the same inputs, copy the verified small and full checkpoint pairs there, and rerun the range that includes the missing index. The original directory remains available for diagnosis.

Each successful summary publishes its tables and full-cell archive together. An interrupted update preserves the last published generation. To use a directory containing older, flat summary exports, copy `nominal.npz`, `rep-*.npz`, and `full/` into a fresh output directory and rerun the summary there. The verified checkpoints support this without repeating the resampling.

The full export is `full-summary/profile_trait_q.npz`. It holds coordinates, nominal q and call, eligibility and call counts, numeric-zero counts, and conditional q percentiles for every profile and trait in each procedure. The human-readable six-trait export is `summary/profile_trait_q.tsv.gz`. The smaller [replicate](observed-taxon-bootstrap/replicates.tsv) and [trait](observed-taxon-bootstrap/trait_ranks.tsv) tables accompany this report.

An independent calculation checked 79 profile–trait cells across all 200 replicates, including 2,604 untested values and 461 numerical zeros. Its largest absolute difference from the exported q percentiles was 2.07 × 10⁻²⁵. [Quantile audit](observed-taxon-bootstrap/quantile-audit.json)
