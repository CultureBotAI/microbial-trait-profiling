# Oxygen co-enrichment and annotation depth (#2506)

`just oxygen-coenrichment <ranked ORA table>` (`src/mtp/oxygen_coenrichment.py`) tests whether
profiles that the oxygen-group Sankeys (#2464, `just guild-sankeys`) count as ORA-enriched for
several oxygen groups at once owe that to how many curated labels their reported taxa carry,
rather than to an oxygen-preference pattern. It reads the same inputs and group definitions as the
Sankeys:
- the ranked ORA table, checked to be the complete upper-tail export
- `experiments.tsv`
- `taxa_trait_matrix_columns.tsv`
- the ORA profile matrix `study_trait_profiles_ora_wide.tsv`

It writes `data/derived/oxygen_coenrichment/` (gitignored), with a provenance file recording the code
commit, the inputs' paths and SHA-256s, the seed and the permutation count.

## What is tested

- **Annotation depth** of a profile: the number of retained (non-MediaDive) trait labels its
  reported taxa carry, divided by its taxa count. These are the same columns the ORA tests.
- **Association.** Depth, taxa count and the profile's total number of significant ORA traits, by
  the number of oxygen groups (0–3) the profile is enriched for, with Spearman correlations.
- **Conditional null.** Each profile keeps its total number of significant traits *K* and each
  trait its overall hit rate. Which *K* traits a profile is enriched for is then redrawn (weighted
  sampling without replacement, Gumbel top-*k*; 1,000 redraws, seed 2506), and a group counts as
  enriched when any of its terms is drawn. If co-enrichment were explained by how many traits a
  profile clears, the observed counts would fall inside this null. The null ignores trait
  correlations other than through hit counts, so a pair of groups that co-occurs less than the null
  shows structure beyond hit counts, not necessarily biology.
- **Stratification.** The share of profiles enriched for all three groups within quartiles of depth.

## Result on the final rerun

Inputs: the final-rerun ORA table (`trait_enrichment_trait_study_pairs_ranked.tsv`, SHA-256
`cce407cc…`): 4,514 profiles, 932 studies, 342 tested traits.

| Profiles enriched for | Profiles | Median depth | Median taxa | Median significant traits |
|---|---|---|---|---|
| no oxygen group | 3,253 | 35.0 | 3 | 0 |
| one group | 891 | 45.2 | 13 | 7 |
| two groups | 187 | 69.2 | 17 | 64 |
| all three | 183 | 84.1 | 23 | 129 |

Spearman correlations with the number of groups: depth ρ = 0.21, taxa count ρ = 0.66, significant
traits ρ = 0.77 (all p < 1e-40).

| Groups | Observed | Null mean (95% interval) | Ratio | p (observed ≥ null) |
|---|---|---|---|---|
| aerobe + facultative | 267 | 203 (184–222) | 1.31 | 0.001 |
| aerobe + anaerobe | 263 | 358 (337–378) | 0.73 | 1.0 |
| facultative + anaerobe | 206 | 259 (238–279) | 0.80 | 1.0 |
| all three | 183 | 191 (172–209) | 0.96 | 0.81 |

All-three share by depth quartile (lowest to highest): 0.2%, 0.6%, 4.0%, 11.5%.

## Reading

- **All three groups.** The 183 profiles enriched for all three oxygen groups are as many as
  expected from their total number of significant traits. Those profiles have many taxa, deep
  annotation and many significant traits: 129 at the median, against 0 for profiles enriched for no
  group. Three-group co-enrichment is therefore what a signature's annotation load predicts, and it
  should not be read as a joint oxygen pattern. In the Sankeys, a profile counted in all three panels
  says little about oxygen preference.
- **Pairs.** The pairs are not uniformly inflated. Aerobe and facultative co-enrichment exceeds the
  null (1.31×), consistent with the two annotations travelling together on the same taxa. Aerobe or
  facultative together with anaerobe falls below it (0.73×, 0.80×). These are statements about
  annotation co-occurrence in reported taxa, not about organism physiology or abundance.
