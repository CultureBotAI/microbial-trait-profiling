# HIV condition names and contrast scopes

Condition-keyed analyses group BugSigDB experiments by their recorded condition. Three
recorded labels name people living with HIV (#2605):

| BugSigDB condition | Ontology ID | Relation | Human studies | Experiments |
| --- | --- | --- | --- | --- |
| HIV infection | EFO:0000764 | canonical | 30 | 53 |
| Human immunodeficiency virus | NCBITaxon:12721 (the virus) | synonym | 4 | 15 |
| HIV-1 infection | EFO:0000180 | subtype | 1 | 2 |

The labels also hold comparisons that are not HIV against no HIV. `mtp.condition_harmonization`
reads two committed files:

- [`condition_aliases.tsv`](condition_aliases.tsv): the labels that share one harmonized name.
- [`hiv_contrast_audit.tsv`](hiv_contrast_audit.tsv): for each of the 70 experiments, both group
  names, the BugSigDB description, what is compared and why. Two models independently classified
  the 70 records with the previous assignments hidden. A subsequent AI review of the primary
  sources resolved the five disputed records at signature level (#2675).
  Names and descriptions are the contrast manifest's, which collapses repeated spaces in
  four rows. Read the description: the groups of 38045684-3 and -4 are named HIV-infected and
  HIV-uninfected, but their signatures are taxa linked to inflammation markers within each group
  (#2656).

| Scope | Experiments | What is compared |
| --- | --- | --- |
| `hiv_vs_control` | 40 | people with HIV and people without |
| `mixed_support` | 1 | only the specified signature meets the direct-comparison rule |
| `multiclass_unverified` | 4 | multiclass results with no separate published test for the curated subgroup versus controls |
| `within_hiv` | 18 | both with HIV: CD4 count, therapy, time, another illness |
| `neither` | 7 | not HIV status: HIV-exposed uninfected infants (3), taxa linked to inflammation markers within each HIV group (2), sexual orientation (1), men who later acquired HIV (1) |

## Five adjudicated records

For **31078141-1**, the increased signature `bsdb:31078141-1-2` contains *Veillonella*.
Figure 2 marks its early HIV (under six months) versus HIV-negative comparison at the
0.05 level. The decreased signature `bsdb:31078141-1-1` contains *Dorea*. Its displayed
comparisons involve later HIV and reach only the 0.10 tier. The early HIV versus control
comparison for *Haemophilus* also has one star. Its two-star comparison uses chronic,
treated HIV as the comparator. The direct set therefore retains only the recorded increase.
[Figure 2 and caption](https://link.springer.com/article/10.1186/s40168-019-0687-5#Fig2)

For **29411528-2, -3, -5 and -6**, Figures 6B and 7C each show one three-class LDA plot.
Neither plot reports a separate result for each curated subgroup versus controls. All four
are excluded from the strict analysis. Experiment -1 remains a direct comparison and -4
remains within HIV. The original `neither` assignment for **28743816-1** is supported by
sample timing: all participants were HIV-negative at enrollment, before later seroconversion.
[Multiclass figures](https://pmc.ncbi.nlm.nih.gov/articles/PMC5867062/) ·
[Enrollment methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5527312/)

In the release profile metadata the direct set contains **73 directional profiles from 41
experiments and 28 publications**, before site or other analysis-specific filters. Of these
experiments, 32 have profiles in both directions. The earlier experiment-only rule admitted
80 profiles from 45 experiments, including 35 with both directions.

## Rules

- The recorded condition and ontology ID are never edited. `with_contrast_scope` adds
  `harmonized_condition` and `contrast_scope` beside them.
- Directional analyses include `hiv_vs_control` experiments plus the specified signature
  and direction from `mixed_support`. A paired analysis excludes the mixed experiment. Missing
  support for its decreased profile cannot supply a zero in a paired difference.
- For deck Figures 1 and 3, an HIV experiment enters the condition and body-site ranking
  only when its input profile table contains both an increased and a decreased row for that
  experiment. A measured trait count of zero on either row is valid (#2687).
- In this release, 31078141-1 has one raw signature per direction. That allows a collapsed
  increased profile to identify its supported signature. If a newer release combines several
  signatures in that direction, rebuild the strict profile from the eligible raw signature
  before using the combined trait counts.
- `within_hiv`, `neither` and `multiclass_unverified` experiments belong to no strict
  condition stratum. Pooled analyses retain the source records for all scopes.
- `condition_strata(..., all_contrasts=True)` groups all 70 experiments: the sensitivity result.
- Condition groups ("Infectious disease" and the like) keep every HIV comparison (owner decision,
  2026-12-04). `GROUPS_HIV_VS_CONTROL_ONLY` in the module changes this: the
  outputs, slides and tests follow it after a regeneration, and "Condition groups" below is rewritten
  by hand.
- An experiment with one of the labels that the audit does not cover stops the run, and so does one
  whose recorded label or group names changed since the audit. Read what it compares and add or
  update its row: the recorded fields, a scope from the table above and the reason.

**HIV is restricted to HIV-vs-control contrasts; every other condition keeps all its contrasts.**
Results that compare HIV with other conditions compare strata built by different rules and say so.

## Not merged

These labels hold HIV-vs-control comparisons too, but do not name HIV alone:

- HIV mother to child transmission (36073815: mothers with and without HIV)
- Response to antiviral drug (25057045, 33324725, 37660163)
- two-valued conditions: HIV infection with oral candidiasis (29808701, 41011452) or with human
  papilloma virus infection (41011452)
- Periodontitis (28328799), Cervical cancer (32675252), Chronic obstructive pulmonary disease
  (36790203) and Non-alcoholic fatty liver disease (38162648), where the groups differ in HIV status

`mtp.cellulose_decr` keeps its own rule: exact labels in the primary analysis and the same aliases
as a sensitivity (#561). A test keeps the two alias lists the same.

## Where the recorded labels are

Tables of one row per condition use the harmonized name in their `condition` column. The recorded
labels and IDs of the experiments behind a row are in `hiv_contrast_audit.tsv`, and in the
per-experiment tables: `trait-visualization/study_trait_profile_study_metadata.tsv`,
`data/derived/experiments.tsv` and `data/derived/experiment_ontology_terms.tsv`.

## Fecal oxygen-switch score (slide 8)

The strict HIV stratum has 11 fecal aerobe-only taxon occurrences (4 increased and 7 decreased)
across five studies. A score requires at least 12 occurrences and two studies in each oxygen
class. The [sensitivity table](../trait-visualization/trait-profile-investigation/taxa-oxygen-switches/hiv_contrast_sensitivity.tsv)
therefore records the strict counts and leaves the score blank. Using all HIV contrasts gives
a score of 0.00 with 34 aerobe-only and 378 anaerobe-only occurrences.

## Condition groups

The primary grouped screen keeps all HIV comparisons. Applying the strict signature rule removes
one or more fecal profiles from 23 experiments. Eight two-sided associations pass BH correction
under the primary rule and six under the strict rule. For infectious disease, coccus changes from
q = 0.035 to 0.188 and cellulose from q = 0.035 to 0.130. The increased-only view goes from
eight selected cells to two, and the decreased-only view retains four. The two-sided result and
the one-sided results use separate testing families. The [sensitivity table](../trait-visualization/trait-profile-investigation/six-shared-traits/six_shared_trait_grouped_hiv_sensitivity.tsv)
reports both sets of adjusted values. The owner chose the broad grouped rule on 2026-12-04.

## Where it is used

Every analysis that groups by condition, except the cellulose deep dive (its own rule, #561),
pinned historical runs, and tables that record labels: the oxygen-switch scores, the six-trait
single-condition maps, the fecal condition screens, the ORA summary figures and Sankeys, the
oxygen-guild and Table 1 maps, deck figures 1 and 3 (`just deck-figures`), the condition-by-body-site
maps and the condition summaries. A BugSigDB release with a new HIV experiment stops them until the
audit covers it.
