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
  names, what they compare and why. Coding agents read the group names and definitions, and the
  abstracts where these were unclear. No human has checked the readings. Group names are the
  contrast manifest's, which collapses repeated spaces (four rows).

| Scope | Experiments | What the two groups are |
| --- | --- | --- |
| `hiv_vs_control` | 47 | people with HIV and people without |
| `within_hiv` | 18 | both with HIV: CD4 count, therapy, time, another illness |
| `neither` | 5 | no difference in HIV status: HIV-exposed uninfected infants (3), sexual orientation (1), men who later acquired HIV (1) |

## Rules

- The recorded condition and ontology ID are never edited. `with_contrast_scope` adds
  `harmonized_condition` and `contrast_scope` beside them.
- The `HIV infection` stratum is the `hiv_vs_control` experiments of all three labels
  (`condition_strata`). No HIV-1 infection experiment is among them.
- `within_hiv` and `neither` experiments belong to no condition stratum. They stay in analyses
  that pool all conditions, whose results do not change.
- `condition_strata(..., all_contrasts=True)` groups all 70 experiments: the sensitivity result.
- Condition groups ("Infectious disease" and the like) keep every HIV comparison (owner decision,
  2026-12-04). `GROUPS_HIV_VS_CONTROL_ONLY` in the module is the one line that changes this;
  regenerate the grouped outputs after it.
- An experiment with one of the labels that the audit does not cover stops the run, and so does one
  whose recorded label or group names changed since the audit.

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

The HIV score, aerobe-up minus anaerobe-down, is -0.22 from HIV-vs-control contrasts and 0.00 from
all HIV contrasts (`hiv_contrast_sensitivity.tsv` beside the score table). It rests on 12
aerobe-only taxon occurrences, the smallest number a score needs; 5 of their 7 decreases come from
one experiment (26962942-1, CD4 below 200 against uninfected). Without 33102244-1, a pooled
re-analysis of 12 published studies, 11 remain and HIV has no score. Both experiments are kept as
recorded, and HIV is not among the strata slide 8 draws.

## Condition groups

The infectious-disease coccus and cellulose findings of the grouped screen depend on the inclusion
rule. The group keeps every HIV comparison, 16 of whose fecal experiments do not compare people with
and without HIV. Without the HIV comparisons other than HIV versus control, 8 significant associations
become 6; BH q rises from 0.035 to 0.138 for infectious-disease coccus and from 0.035 to 0.072 for
cellulose. In the one-sided increased view 8 significant
cells become 2, three of the six lost ones in other groups that share the correction family. The two
versions are in `six_shared_trait_grouped_hiv_sensitivity.tsv` beside the six-trait
outputs, and slides 16 and 19 state them. The owner chose the rule on 2026-12-04; the single-condition
HIV analysis stays restricted to HIV versus control.

## Where it is used

Every analysis that groups by condition, except the cellulose deep dive (its own rule, #561),
pinned historical runs, and tables that record labels: the oxygen-switch scores, the six-trait
single-condition maps, the fecal condition screens, the ORA summary figures and Sankeys, the
oxygen-guild and Table 1 maps, the condition-by-body-site maps and the condition summaries. A
BugSigDB release with a new HIV experiment stops them until the audit covers it.
