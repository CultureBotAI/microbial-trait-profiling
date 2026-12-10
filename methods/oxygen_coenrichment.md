# Oxygen co-enrichment and annotation depth (#2506)

`just oxygen-coenrichment <ranked ORA table>` (`src/mtp/oxygen_coenrichment.py`) tests whether
profiles that the oxygen-group Sankeys (#2464, `just guild-sankeys`) count as ORA-enriched for
several oxygen groups at once owe that to how many traits they clear overall, rather than to an
oxygen-preference pattern. It reads the same inputs and group definitions as the Sankeys:
- the ranked ORA table, checked to be the complete upper-tail export
- `experiments.tsv`
- `taxa_trait_matrix_columns.tsv`
- the ORA profile matrix `study_trait_profiles_ora_wide.tsv`

It writes `data/derived/oxygen_coenrichment/` (gitignored), with a provenance file recording the code
commit, the inputs' paths and SHA-256s, the ORA thresholds, the null's settings and the library
versions.

## What is tested

- **Annotation depth** of a profile: the number of retained (non-MediaDive) trait labels its
  reported taxa carry, divided by its reported taxa. These are the same columns the ORA tests.
  Unmapped taxa count in the denominator, so depth mixes how many of a signature's taxa are in
  KG-Microbe with how richly those taxa are annotated.
- **Association.** Depth, taxa count and the profile's number of significant ORA traits, by the
  number of oxygen groups (0–3) the profile is enriched for, with Spearman correlations.
- **Conditional null.** The profile × trait matrix of significant calls is randomized with a
  curveball chain (Strona et al. 2014): 200 burn-in sweeps, then 1,000 draws 10 sweeps apart,
  seed 2506. Every profile keeps its number of significant traits and every trait its number of
  significant profiles. A group counts as enriched in a profile when any of its terms is.
  - Observed counts are compared with the null's mean and 95% interval, with empirical p-values
    for each direction.
  - The null removes associations between traits beyond what the two margins imply. So a pair of
    groups above or below it shows co-occurrence structure in the ORA calls, not necessarily
    biology.
- **Stratification.** The share of profiles enriched for all three groups, by depth quartile and by
  taxa-count tercile × depth quartile (quartiles and terciles of ranks).
- **Not done.** The density-matched ORA background and the PC1 adjustment suggested in #2506 were
  not run; this is a test on the existing ORA calls.

## Result on the final rerun

Inputs: the final-rerun ORA table (`trait_enrichment_trait_study_pairs_ranked.tsv`, SHA-256
`cce407cc…`): 4,514 profiles, 932 studies, 342 tested traits, 66,936 significant calls.

| Profiles enriched for | Profiles | Median depth | Median taxa | Median significant traits |
|---|---|---|---|---|
| no oxygen group | 3,253 | 35.0 | 3 | 0 |
| one group | 891 | 45.2 | 13 | 7 |
| two groups | 187 | 69.2 | 17 | 64 |
| all three | 183 | 84.1 | 23 | 129 |

Spearman correlations with the number of groups: significant traits ρ = 0.77, taxa count ρ = 0.66,
depth ρ = 0.21 (all p < 1e-40).

| Groups | Observed | Null mean (95% interval) | Ratio | p (≥ null) | p (≤ null) |
|---|---|---|---|---|---|
| aerobe + facultative | 267 | 215 (203–228) | 1.24 | 0.001 | 1.0 |
| aerobe + anaerobe | 263 | 419 (404–433) | 0.63 | 1.0 | 0.001 |
| facultative + anaerobe | 206 | 292 (284–300) | 0.71 | 1.0 | 0.001 |
| all three | 183 | 211 (198–224) | 0.87 | 1.0 | 0.001 |

All-three share by depth quartile (lowest to highest): 0.2%, 0.6%, 4.0%, 11.4%.
- **By signature size:** no profile in the smallest taxa-count tercile (1–3 taxa) is enriched for all
  three groups, at any depth.
- **In the largest tercile (9 or more taxa):** the share rises from 0.6% to 41% across depth quartiles.

## Reading

- **All three groups.** The 183 profiles enriched for all three oxygen groups are fewer than
  expected (211, 95% 198–224) from how many traits each profile clears and how often each trait is
  significant. Three-group co-enrichment is therefore no more frequent than the number of
  significant traits predicts, and it should not be read as a joint oxygen pattern.
- **What drives it.** These profiles are large signatures (median 23 taxa) clearing many traits
  (median 129). Signature size and annotation depth both raise that count. All-three enrichment
  needs both: it is absent in small signatures, and common only in large, deeply annotated ones.
- **Pairs.** Aerobe and facultative co-enrichment exceeds the null (1.24×). Aerobe or facultative
  together with anaerobe falls below it (0.63×, 0.71×). These describe co-occurrence among ORA calls
  on reported taxon signatures, not organism physiology or abundance; whether the aerobe and
  facultative labels sit on the same taxa was not measured here.
