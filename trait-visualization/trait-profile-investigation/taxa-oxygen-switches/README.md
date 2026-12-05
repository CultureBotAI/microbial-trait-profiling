# Taxa Oxygen Switch Investigation

## Scope

- Human-host disease-like profile universe: 4,102 profiles, 860 studies.
- Genus/species taxon-profile occurrences after metadata join: 27,057.
- Oxygen classes are based on direct KG-Microbe trait columns: aerobic = aerobic, microaerophilic, obligately aerobic; anaerobic = anaerobic, obligately anaerobic, strictly anaerobic; facultative = facultative (aerobe or anaerobe).
- Note: this taxon oxygen-switch classification (`OXYGEN_SWITCH_AEROBIC_TERMS`) is its own construct and is not the shared oxygen guild (`OXYGEN_GUILDS`); its aerobic side includes microaerophilic (`METPO:1000604`) and obligately aerobic (`METPO:1000606`) assertions by design. The facultative column (`METPO:1000608`) is its own class, `facultative_only`, on neither side: under the `facultative_union_v1` trait-key policy it also holds facultative anaerobes (`METPO:1000605`, `METPO:1000612`) (#2437). The facultative annotation counts only for a taxon with no aerobic or anaerobic annotation; a taxon with both aerobic and anaerobic annotations is `mixed_oxygen_annotation` (#2462). The condition switch scores compare `aerobic_only` with `anaerobic_only` taxa only.
- Disease-like filtering excludes Healthy/reference rows, broad cohort/design labels, measurements, exposures, diet/intervention response labels, and other non-disease metadata labels.
- The `HIV infection` row includes source-supported HIV-versus-control signatures recorded under HIV infection or Human immunodeficiency virus. Paired analyses require qualifying signatures in both directions. Other individual conditions retain all their contrasts (#2605, #2675). HIV profiles outside the direct comparison contribute to the global balance and the all-contrast HIV sensitivity analysis.

## Global Direction Balance by Oxygen Class

| oxygen_class | taxon_profile_count | taxon_count | study_count | increased_taxon_profile_count | decreased_taxon_profile_count | direction_balance |
| --- | --- | --- | --- | --- | --- | --- |
| anaerobic_only | 12679 | 956 | 762 | 6403 | 6276 | 0.010 |
| mixed_oxygen_annotation | 7758 | 392 | 760 | 4315 | 3443 | 0.112 |
| aerobic_only | 3348 | 954 | 436 | 1762 | 1586 | 0.053 |
| unannotated | 3133 | 1445 | 435 | 1616 | 1517 | 0.032 |
| facultative_only | 139 | 70 | 60 | 90 | 49 | 0.295 |

## Strongest Condition-Level Oxygen Switches

Positive scores mean aerobic-only taxa skew increased while anaerobic-only taxa skew decreased.

| condition | body_site_display | aerobe_up_anaerobe_down_score | aerobic_only_direction_balance | anaerobic_only_direction_balance | aerobic_only_taxon_profile_count | anaerobic_only_taxon_profile_count |
| --- | --- | --- | --- | --- | --- | --- |
| COVID-19 | Lower airway / lung | 1.008 | 0.941 | -0.067 | 34.0 | 30.0 |
| Irritable bowel syndrome | Feces | 0.983 | 0.810 | -0.174 | 21.0 | 380.0 |
| Polycystic ovary syndrome | Feces | 0.975 | 0.852 | -0.123 | 27.0 | 203.0 |
| Crohn's disease | Feces | 0.924 | 0.615 | -0.308 | 26.0 | 133.0 |
| COVID-19 | Feces | 0.665 | 0.333 | -0.332 | 48.0 | 377.0 |
| Colorectal cancer | Feces | 0.657 | 0.677 | 0.020 | 31.0 | 545.0 |
| Stroke | Feces | 0.538 | 0.538 | 0.000 | 13.0 | 104.0 |
| Alzheimer's disease | Feces | 0.428 | 0.385 | -0.043 | 13.0 | 69.0 |

Negative scores mean the reciprocal pattern: anaerobic-only taxa skew increased while aerobic-only taxa skew decreased.

| condition | body_site_display | aerobe_up_anaerobe_down_score | aerobic_only_direction_balance | anaerobic_only_direction_balance | aerobic_only_taxon_profile_count | anaerobic_only_taxon_profile_count |
| --- | --- | --- | --- | --- | --- | --- |
| Colorectal cancer | Intestinal / GI mucosa | -1.033 | -0.700 | 0.333 | 20.0 | 12.0 |
| Colorectal cancer | Lower GI tract | -0.936 | -0.520 | 0.416 | 25.0 | 185.0 |
| Rheumatoid arthritis | Oral cavity / dental | -0.912 | -0.579 | 0.333 | 38.0 | 129.0 |
| Periodontitis | Oral cavity / dental | -0.819 | -0.360 | 0.459 | 25.0 | 74.0 |
| Type II diabetes mellitus | Oral cavity / dental | -0.775 | -0.684 | 0.091 | 19.0 | 22.0 |
| Gestational diabetes | Feces | -0.740 | -0.778 | -0.037 | 72.0 | 295.0 |
| Head and neck squamous cell carcinoma | Oral cavity / dental | -0.723 | -0.692 | 0.030 | 13.0 | 33.0 |
| Glaucoma | Ocular / eye | -0.661 | 0.000 | 0.661 | 60.0 | 118.0 |

## HIV Infection: HIV-vs-Control and All Contrasts

Each oxygen class needs at least 12 taxon-profile occurrences across at least 2 studies for a score.

| hiv_contrasts | body_site_display | aerobe_up_anaerobe_down_score | aerobic_only_taxon_profile_count | anaerobic_only_taxon_profile_count |
| --- | --- | --- | --- | --- |
| hiv_vs_control | Feces | Below threshold | 11.0 | 219.0 |
| all | Feces | 0.000 | 34.0 | 378.0 |

## Top Cross-Disease Taxon Switches

These taxa have at least one disease condition where they are predominantly reported increased and at least one where they are predominantly reported decreased.

| taxon_name | taxonomic_rank | oxygen_class | switch_score | increased_dominant_condition_count | decreased_dominant_condition_count | top_increased_conditions | top_decreased_conditions |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Bacteroides | genus | mixed_oxygen_annotation | 176.58 | 10 | 10 | Obesity (15 profiles, 5 studies); Chronic constipation (12 profiles, 5 studies); Gestational diabetes (7 profiles, 3 studies); Type II diabetes mellitus (5 profiles, 2 studies) | HIV infection (19 profiles, 12 studies); Diarrhea (8 profiles, 2 studies); Parkinson's disease (6 profiles, 6 studies); Gastric cancer (5 profiles, 3 studies) |
| Prevotella | genus | anaerobic_only | 126.73 | 13 | 8 | HIV infection (10 profiles, 9 studies); Colorectal cancer (10 profiles, 7 studies); Obesity (9 profiles, 5 studies); Rheumatoid arthritis (8 profiles, 4 studies) | Irritable bowel syndrome (10 profiles, 5 studies); COVID-19 (9 profiles, 9 studies); Ulcerative colitis (5 profiles, 4 studies); Gestational diabetes (4 profiles, 2 studies) |
| Lactobacillus | genus | mixed_oxygen_annotation | 105.36 | 8 | 7 | Parkinson's disease (16 profiles, 13 studies); Gastric cancer (8 profiles, 3 studies); Endometriosis (6 profiles, 5 studies); Obesity (6 profiles, 3 studies) | Human papilloma virus infection (8 profiles, 5 studies); Chronic constipation (7 profiles, 4 studies); Cervical glandular intraepithelial neoplasia (6 profiles, 4 studies); Gestational diabetes (5 profiles, 2 studies) |
| Bifidobacterium | genus | mixed_oxygen_annotation | 105.16 | 5 | 7 | Parkinson's disease (26 profiles, 14 studies); Gestational diabetes (6 profiles, 3 studies); Gastric cancer (3 profiles, 3 studies); Ulcerative colitis (3 profiles, 3 studies) | Irritable bowel syndrome (11 profiles, 6 studies); Eczema (8 profiles, 2 studies); COVID-19 (6 profiles, 3 studies); Chronic constipation (6 profiles, 3 studies) |
| Streptococcus | genus | mixed_oxygen_annotation | 74.94 | 20 | 5 | Gastric cancer (14 profiles, 7 studies); Colorectal cancer (12 profiles, 9 studies); Parkinson's disease (10 profiles, 9 studies); Obesity (10 profiles, 4 studies) | COVID-19 (8 profiles, 7 studies); Chronic constipation (4 profiles, 3 studies); Eczema (4 profiles, 3 studies); Chlamydia trachomatis (4 profiles, 2 studies) |
| Ruminococcus | genus | anaerobic_only | 68.62 | 4 | 9 | Obesity (14 profiles, 3 studies); Gestational diabetes (5 profiles, 2 studies); Chronic constipation (4 profiles, 4 studies); Type II diabetes mellitus (3 profiles, 2 studies) | COVID-19 (9 profiles, 8 studies); Parkinson's disease (9 profiles, 6 studies); Irritable bowel syndrome (9 profiles, 2 studies); Colorectal cancer (5 profiles, 5 studies) |
| Veillonella | genus | anaerobic_only | 50.14 | 10 | 3 | COVID-19 (12 profiles, 6 studies); Parkinson's disease (5 profiles, 4 studies); Schizophrenia (5 profiles, 4 studies); Type II diabetes mellitus (5 profiles, 2 studies) | Gestational diabetes (8 profiles, 3 studies); Colorectal cancer (7 profiles, 7 studies); Food allergy (4 profiles, 3 studies) |
| Roseburia | genus | anaerobic_only | 50.06 | 3 | 15 | Gestational diabetes (8 profiles, 4 studies); Glaucoma (5 profiles, 2 studies); Irritable bowel syndrome (4 profiles, 2 studies) | Parkinson's disease (33 profiles, 20 studies); Stroke (11 profiles, 3 studies); COVID-19 (9 profiles, 7 studies); Colorectal cancer (8 profiles, 8 studies) |
| Clostridium | genus | mixed_oxygen_annotation | 45.56 | 6 | 4 | Cervical glandular intraepithelial neoplasia (4 profiles, 2 studies); Chronic constipation (3 profiles, 3 studies); Colorectal adenoma (3 profiles, 2 studies); Polycystic ovary syndrome (3 profiles, 2 studies) | Colorectal cancer (11 profiles, 7 studies); Parkinson's disease (10 profiles, 7 studies); COVID-19 (8 profiles, 4 studies); HIV infection (6 profiles, 5 studies) |
| Coprococcus | genus | anaerobic_only | 44.73 | 3 | 8 | Obesity (12 profiles, 6 studies); Autism spectrum disorder (3 profiles, 2 studies); Major depressive disorder (3 profiles, 2 studies) | Colorectal cancer (11 profiles, 9 studies); Parkinson's disease (11 profiles, 8 studies); COVID-19 (7 profiles, 5 studies); Irritable bowel syndrome (7 profiles, 2 studies) |

## Within-Condition Direction Conflicts

200 condition/taxon rows have at least 3 increased and 3 decreased profile occurrences. These are not necessarily contradictions; many combine different experiments, cohorts, or body sites under the same condition label.

## Files

- `global_oxygen_direction_summary.tsv`
- `condition_oxygen_direction_summary.tsv`
- `condition_oxygen_switch_scores.tsv`
- `hiv_contrast_sensitivity.tsv`
- `taxon_condition_direction_summary.tsv`
- `taxa_cross_disease_switch_summary.tsv`
- `taxa_within_condition_direction_conflicts.tsv`
- `condition_oxygen_switch_scores.png`
