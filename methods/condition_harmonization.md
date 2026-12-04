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

## Where it is used

`just taxa-oxygen-switches` (slide 8). `hiv_contrast_sensitivity.tsv` there holds the score for both
sets of contrasts.
