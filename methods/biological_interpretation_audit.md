# Biological interpretation claim audit (#179)

Audit date: 2026-09-14 (updated 2026-10-07; interpretation port and selected
revision pins refreshed 2026-10-30). Policy: [shared interpretation guide](biological_interpretation.md).
This is a wording/provenance audit, not a reanalysis or validation of mechanisms.
`Corrected here` means the source prose/template on this branch is changed;
previously exported images still require regeneration. `Proposed correction`
records reviewable wording for another branch, not an assertion that its owner
has applied it. `Retain` means the scoped wording/evidence limit is appropriate.

## Inspected scope and reproducibility

| Surface | Inspected revision and coverage | Responsible adoption |
| --- | --- | --- |
| Current checkout | `c9b51a7` / `3b73376`: README, CONTRIBUTING, AGENTS, generated Copilot instructions, PR template, all methods, docs, profile aggregation and enrichment/depletion scripts | All contributors; Noel for current guild/Table 1 methods and figures; manuscript/public-description owners to be identified by coordinators |
| Proposed overlay, PR #173 | PR #173 closed unmerged on 2026-10-30 at head `bf235552cf58e0400fa24d6fc4836c44bc4a99f4`; its rebuild is tracked in [#172](https://github.com/CultureBotAI/microbial-trait-profiling/issues/172). The P01-P10 findings below retain their historical basis at `85f97ac714c6d7c580c3a548b7f428229d58b634`: Table 1 methods, `guild_maps.py::_significance_note`, overlay source and output schema; figure captions inspected in generator source. The closing head has revised rules and counts; this pin refresh does not recertify the historical findings against it. | Noel, with Jed and Ilyas for their statistical labels |
| Rosalind archive/review, PR #192 | `8268ccce657629c60268bc47e6fd9b9fa99529ac`: `docs/rosalind-six-trait-interpretation.md` and the separately marked, unreviewed `docs/rosalind-six-trait-interpretation-response-2.md`; archive attribution/status, oxygen-versus-anaerobic-respiration separation, and added mechanism/site predictions. The first archived review describes its own evidence at `f22b31bd4bdef6e6e55bb5830ca631b81e3d4319` | All narrative authors; follow-up leads below |
| Taxon contribution/influence audit, PR #194 | `04aca04c730a06d9b3e73d67664e45ff8441922d`: targeted review of `methods/table1_taxon_influence.md`, `methods/table1_taxon_influence_results.md`, `methods/table1_native_influence.md` and the compact native review bundle/manifests; contribution/concentration, shared-fraction, rule-declared lineage exclusions, native composition and native ORA summaries | Jed with Noel and Ilyas; #190 closed 2026-10-12 and PR #194 merged 2026-10-13. Retain the annotation-level limits; tracker closure is not biological validation. |
| Composition branch | `a2b2df98e9beec98b772c9cb5af7aa090d033a98`: targeted review of generated narrative/title sites in `analyze_parkinsons_disease_trait_profiles.py`, `investigate_facultative_aerobe_expansion.py`, `investigate_gut_anaerobe_depletion.py`, and figure annotation templates | Jed; remaining branch artifact owners to inventory |
| Enrichment branch | `c9b51a7`: `scripts/generate_enrichment_summary.py`, `scripts/generate_depletion_summary.py`, `docs/milestone_taxon_model_before_after_summary.md`, and `docs/draft_pr_overview_and_merge_guide.md` | Ilyas |

The original review fetched PR revisions through `refs/pull/173/head` and
`refs/pull/192/head`. The 2026-10-30 port uses Jed's public pull-request revisions
`refs/pull/193/head` (`7b58bce208df0fb2ad7b9f735dc05e1dc12188b0`) and
`refs/pull/245/head` (`fb355a3acb7bdc759fce4dcf1585c63e080c9ed6`), with the
selected PR pins above inspected through Git objects. No changes were made to
those PRs. Other branches were inspected with `git show`/`git grep`. Reproduce a claim lookup with
`git show <revision>:<path>` and the quoted phrase below. The separate-branch
reviews are targeted, not exhaustive certification of every historical image.
Unpublished manuscripts, slides and public pages not present in this checkout
remain to be inventoried by Jed, Ilyas and Noel, with a named owner and revision.
The source evidence audits and validation work were tracked in #188-#191;
their closure dates are recorded below.

## Status checkpoint (2026-10-30)

Dates are UTC, from the linked GitHub issue and pull-request records. These
tracker closures do not establish patient-level effects or validate a mechanism.
Historical findings retain their inspected revisions and evidence limits; this
status update does not reanalyse or recertify their scientific results.

| Record | Tracker status | Date (UTC) |
| --- | --- | --- |
| [#118](https://github.com/CultureBotAI/microbial-trait-profiling/issues/118), ORA background stratification and density sensitivity | Closed | 2026-10-07 |
| [#120](https://github.com/CultureBotAI/microbial-trait-profiling/issues/120), per-body-site composition statistics | Closed | 2026-10-16 |
| [#131](https://github.com/CultureBotAI/microbial-trait-profiling/issues/131), enrichment sampling unit | Closed | 2026-10-07 |
| [#132](https://github.com/CultureBotAI/microbial-trait-profiling/issues/132), depletion structural zeros | Closed | 2026-10-07 |
| [#165](https://github.com/CultureBotAI/microbial-trait-profiling/issues/165), guild/Table 1 dependence and ties | Closed | 2026-10-13 |
| [#182](https://github.com/CultureBotAI/microbial-trait-profiling/issues/182), calibration | Closed | 2026-10-12 |
| [#183](https://github.com/CultureBotAI/microbial-trait-profiling/issues/183), log-ratio zero-exclusion and reference sensitivity | Closed | 2026-10-12 |
| [#188](https://github.com/CultureBotAI/microbial-trait-profiling/issues/188), contrast orientation | Closed | 2026-10-11 |
| [#189](https://github.com/CultureBotAI/microbial-trait-profiling/issues/189), trait semantics | Closed | 2026-10-08 |
| [#190](https://github.com/CultureBotAI/microbial-trait-profiling/issues/190), taxon influence | Closed | 2026-10-12 |
| [#191](https://github.com/CultureBotAI/microbial-trait-profiling/issues/191), validation feasibility | Closed | 2026-10-11 |
| [PR #194](https://github.com/CultureBotAI/microbial-trait-profiling/pull/194), contribution/influence implementation | Merged | 2026-10-13 |

## Current prose, workflow and generated captions

| ID / location | Affected claim or omission | Correction / evidence and disposition |
| --- | --- | --- |
| C01 `methods/guild_condition_body_site_heatmap.md`, Cell states and row selection | "no taxon ... carried" the guild; "guild is simply absent" | **Corrected here:** no recorded guild annotation signal under selected sources/mappings. Distinguish unsampled, low support and zero signal; none establishes biological absence. |
| C02 `src/mtp/guild_maps.py`, `write_figure` and `write_body_site_panels` captions/docstrings | Dark grey means "no taxon carried" the trait; "an absent trait" | **Corrected here:** no recorded annotation signal; captions retain annotation-share units and state the patient-level evidence limit and curated meaning of direction. Historical rendered panels still need regeneration. |
| C03 `methods/table1_trait_condition_body_site_maps.md`, cell states, ties and empty sides | "trait is absent from both sides"; profiles whose taxa "carry none" | **Corrected here:** zero recorded counts, not biological absence; empty-side handling is an analytical policy. |
| C04 same methods, right-panel correlations; `table1_trait_maps.py` comments/docstring | Contrast correlations "do not share that artefact"; coccus/sphere are "close to the same measurement" | **Corrected here:** shared denominators, taxa and selection can induce dependence even across paired contrasts. Correlation does not establish semantic equivalence, independent mechanisms or justify merging IDs. At the original audit, #165/#182 and #189 tracked the statistical-dependence, calibration and trait-semantics work; see the [status checkpoint](#status-checkpoint-2026-10-30) for their subsequent closures (closing them does not establish semantic equivalence or validate a mechanism). |
| C05 `methods/three_arm_statistics.md`, Compositionality and Vintage | Any pair of fractions is negatively correlated "by construction"; paired tests "do not share the artefact"; same dump implies valid comparison | **Corrected here:** closure constrains dependence for positive denominators but does not force every pair negative; paired contrasts remain denominator-sensitive. Match populations, denominator, transformation, background and family, not just vintage. |
| C06 `table1_trait_maps.py::write_shift_figure`, title, subtitle and axis | "directional shift" without an explicit annotation qualifier on the standalone figure | **Corrected here:** paired annotation contrast; show study support, ties, intervals, q-family and curated direction, with no patient measurement claim. Numerical computation is unchanged. |
| C07 README, methods index and per-figure methods | Public project scope and per-figure descriptions lack a common interpretation contract | **Corrected here:** link the guide/audit and state annotation scope, contrast-orientation restriction and descriptive heatmap uncertainty limits. |
| C08 CONTRIBUTING, AGENTS, Copilot instructions, PR checklist | Review workflow does not require biological claim/provenance review | **Corrected here:** guide applies to every author/reviewer and output; require effect/uncertainty/support/inference/scope, caption/template review and audit updates. Regenerate Copilot via `just sync-agent-docs`. |
| C09 Table 1 methods, agreement with composition arm | Explicitly describes shared-matrix agreement as robustness rather than independent evidence | **Retain**, with denominator/selection/calibration qualifications from the guide. Do not promote agreement to replication. |
| C10 `MANUSCRIPT_AUDIT.md` (moved to the private manuscript records, #3033), #131/#132/#133 and uncertainty notes | Existing warnings about assertion-level inference and incomplete manuscript access | **Corrected here:** add the biological interpretation companion linking the guide and this audit; retain the statistical warnings. A statistical audit or corrected implementation does not validate biological interpretations. |
| C11 `docs/origin-story.md`, "taxa and their abundance directions"; access/benchmark docs | Ingestion history describes the original curated direction; access docs describe data acquisition | **Retain** as provenance descriptions, not claims of patient-level trait measurement. No mechanistic result claim identified in those documents. |

## PR #173: proposed overlay and narrative

Source: [PR #173](https://github.com/CultureBotAI/microbial-trait-profiling/pull/173),
historical revision `85f97ac714c6d7c580c3a548b7f428229d58b634`,
`methods/table1_trait_condition_body_site_maps.md`, "Third layer"
and "What the outlines show"; `src/bsdbng/guild_maps.py::_significance_note`.
All entries below are **proposed corrections for the PR owner**, not edits to
the separate branch. Reported numbers are historical values in that PR and have
not been recomputed or approved here. PR #173 closed unmerged on 2026-10-30 at
the head listed above; its rebuild is tracked in
[#172](https://github.com/CultureBotAI/microbial-trait-profiling/issues/172).
Its later rule/count changes need review in that rebuild; the historical 62-cell
discussion below is not a result for the closing head. Issue references in the
"Owner / remaining work" column record the 2026-09-14 review state (P09 and P10
were updated in #1314), and the
[status checkpoint](#status-checkpoint-2026-10-30) dates their closures.

| ID / affected claim | Replacement or supporting evidence | Owner / remaining work |
| --- | --- | --- |
| P01 Both arms answer whether a cell's share is "more than chance" | The outline summarizes profile-level annotation enrichment calls against a specified corpus background. A triangle reports a body-site pooled paired composition test. Neither supplies a common cell-level test. | Noel with Ilyas/Jed; state each null, unit, family, background and display aggregation rule. |
| P02 Black outline: studies "are significantly enriched ... on their own" | For enrichment-derived marks: "Outline: a strict majority of studies contributing to this cell have qualifying profile-level annotation calls against the filtered corpus (at least two total studies; enrichment uses profile q <= 0.001 and fold >= 1.5). This aggregation has no separately calibrated cell-level p/q." State which verdicts actually contribute; see P10 for the implementation/display mismatch. The figure's masking still applies. | Noel/Ilyas; attach called/eligible counts, observed/expected/fold values and profile-to-study aggregation; #131/#182 limitations remain. |
| P03 Triangle points to the side "carrying more of it" | "Triangle: significant increased-minus-decreased transformed annotation-share contrast pooled across this body site (q <= 0.05 in its stated family); points to the higher-share direction. It does not test each condition in the column." | Noel/Jed; carry transformed units, effect, uncertainty and study counts. |
| P04 Fecal six-trait pattern is "the oxygen hypothesis stated in one line"; organisms rising in "a dysbiotic gut" are oxygen-tolerant | "In the retained fecal corpus, the reported transformed annotation contrasts favor the increased signatures for five traits and decreased signatures for cellulose catabolic process. These associations motivate an intestinal redox/substrate hypothesis; they do not establish oxygen exposure, functional activity or disease causation." | Noel; verify disease/control orientation (#188), trait semantics (#189) and actual measurements (#191). Do not translate all five traits into oxygen tolerance. |
| P05 Only one contrast survives outside the gut | "Under these filters/tests, only one non-fecal contrast passes the stated threshold; other effects and their uncertainty/support must also be reported." A non-significant or unavailable result is not absence of a biological effect. | Noel; retain #118/#120/#176 stratum scope and #183 sensitivity. |
| P06 Chronic constipation outline is the "opposite of the fecal contrast" and what "slow transit favouring fibre degraders would look like" | "Cellulose-associated annotations meet the enrichment display rule in increased constipation signatures. Enrichment against a background is not the same estimand as the pooled paired fecal contrast. Slow transit is a hypothesis requiring measured transit/substrate data and a within-stratum contrast." | Noel with #188/#191; an outline alone does not prove a reversed paired effect. |
| P07 Cervical "direction inverts"; "vaginal community is rod-dominated at baseline" | "Coccus-associated annotations meet the enrichment display rule in decreased signatures for the named cervical/vaginal strata. This is not a test of a reversed paired effect or of baseline community morphology." A baseline claim needs a scoped source and matched observations. | Noel; #188/#189, exact anatomical/condition scope; do not generalize a gut mechanism. |
| P08 Named condition patterns are a "coherent set"; pattern "crosses" feces and saliva | Describe the specific annotation calls and per-cell study support. Shared studies, traits and corpus selection do not make these independent confirmation or multiple independent mechanisms. | All three coordinators; carry overlapping-study IDs and #165/#182 limitations. |
| P09 Outline means "unusually assertion-rich", not "taxon-rich"; depends on unresolved urn issue | **Retain** that limit, but explicitly tie "unusually" to the specified background/test and calibration. A fixes-in-progress warning is not evidence that the biological explanation is correct. | Ilyas/Noel; in the historical PR #173 review, #131/#132/#182 were separate statistical requirements (subsequently closed; see the [status checkpoint](#status-checkpoint-2026-10-30); their closure does not validate the biological explanation). |
| P10 `trait_significance.py::build_overlay` versus `_significance_note` | The code counts studies with any nonempty verdict toward the majority, labels enrichment/depletion by their relative counts, and can mark a cell for condition-level composition alone or both arms. The legend describes all outlines as enrichment. Require a legend keyed to the actual mark kind and verdict, or restrict marks to the declared rule; report any depletion threshold and its test. Do not label every outline as an enrichment majority. | Noel with Ilyas/Jed; reconcile the generated legend and actual mark provenance in #172 before interpreting the 62-cell summary. |

## PR #192: worked claim corrections from the separate review

Source: [archived transcript and repository review](https://github.com/CultureBotAI/microbial-trait-profiling/pull/192).
These reflect repository reviewer corrections to the archived conversation;
original claims are hypotheses requiring the evidence in the second column.

| ID / original claim | Replacement or required evidence | Coordinator lead |
| --- | --- | --- |
| R01 Six traits are "probably causal ecological readouts" | Descriptive annotation contrasts across curated differential signatures. Testing causality requires verified disease/control contrast orientation, eligible comparisons, and an appropriate causal design with suitable independent data. | #188 / #179 |
| R02 A unifying gut-redox mechanism for the six traits | Candidate hypothesis in selected intestinal settings. Requires explicit disease/control orientation (#188), exact anatomical scope (#118/#120), effect sizes and uncertainty. Does not extrapolate to oral, skin, airway or other anatomical sites. | #188 / #179 |
| R03 *Veillonella* as "facultative-adjacent" support for oxygen use | The cited Rojas-Tapias (2022) example demonstrates anaerobic mucosal nitrate respiration, not facultative aerobiosis or direct oxygen utilization. Distinguish nitrate/tetrathionate electron acceptance from oxygen tolerance. | #189 |
| R04 Merge coccus and sphere into an opportunist signal | METPO:1000668 (*coccus shaped*) and METPO:1000683 (*sphere shaped*) are sibling classes originating from distinct upstream sources (Madin et al. vs. Bactotraits/BacDive). Retain separate identifiers and testing families unless formally deduplicated with an explicit feature universe. | #189 |
| R05 Arsenate reduction means *arsC* detoxification / plasmid passenger | `METPO:2000103\|pathways:arsenate_reduction` does not identify specific genes (*arsC* vs. *arrAB*), plasmids, or heavy metal co-selection. Mechanism is unresolved; retain literal label and report unresolved fraction. | #189 |
| R06 Moderately halophilic indicates halotolerance / osmotolerance | METPO:1000623 defines an explicit requirement for $\ge 0.2$ M NaCl (halophily), not osmotolerance without salt requirement. Recover quantitative growth parameters before reinterpreting; missing culture data remains unresolved. | #189 |
| R07 Cellulose signal indicates SCFA loss or impaired cross-feeding | `METPO:2000103\|GO:0030245` annotates pathway capacity, not in vivo degradation, metabolite flux, or butyrate production. Primary cellulolytic microbes ferment cellulose to acetate and succinate, not butyrate. | #189 / #191 |
| R08 Dominant genera drive the signal; exclusions should weaken it | Falsifiable predictions, not assumed findings. Reconcile all trait contributions, allow null or opposite outcomes, and evaluate sensitivity without treating exclusions as causal interventions. | #190 |
| R09 Inflammation and SCFA correlations will validate the model | Inventory actual measured markers at the usable observation level, covariates and cohort overlap; define a feasible independent protocol before testing. Disease labels and exclusion flags are not measured inflammation or exposure. | #191 |

The PR review's cited primary studies support mechanisms in their own settings;
they do not explain these six repository directions by themselves. Its finding
of missing upstream KG artifacts applies to its inspected revision/environment,
not a claim that the original publications lack richer evidence.

## Other generated summaries, scripts, and documentation

For G14, the documented raw and adjusted Wilcoxon q-values were separately
recomputed under `mt-script-doc-table-bh-raw` and
`mt-script-doc-table-bh-adjusted`: BH over all six documented trait rows in
each column, at q <=0.05. They are not the full-screen or native composition
families. Their p-values, including the #375 comparison, are nominal.
For G16, the focal-arm and within-trait profile families are separately
identified in [trait_coupling_sensitivity.md](trait_coupling_sensitivity.md);
the profile family size cannot be inferred from the reported hit counts.
The correlation/VIF values in G14/G16 describe their named historical inputs;
no clinical severity or causal curation mechanism is established by them.

| ID / source | Affected claim | Replacement and required evidence | Owner / Status |
| --- | --- | --- | --- |
| G01 `scripts/generate_enrichment_summary.py`, `summary_text` | "clinical functional burden independent of cohort size" | "Mean number of annotation-enrichment calls per eligible profile under the specified background and thresholds." Neither clinical burden nor independence from cohort size follows from profile normalization. | Ilyas; **Corrected here** |
| G02 `scripts/generate_enrichment_summary.py`, Panel C/text headers | "Anatomical Enrichment", "Hits/100 Samples" | "Anatomical Annotation Representation", "Calls / 100 Reported Samples". Normalized calls relative to reported sample totals, with note that this is an aggregate call ratio across signatures, not sample-level trait frequency. | Ilyas; **Corrected here** |
| G03 `scripts/generate_depletion_summary.py`, `summary_text` | "Functional Blind Spots", "average functional loss", traits "avoided in disease signatures", "functional depletion" | "Under-Represented Trait Scope", "mean under-representation calls per profile against the specified background (zero mapped counts do not establish biological loss or absence)." | Ilyas; **Corrected here** |
| G04 `scripts/generate_depletion_summary.py`, Panel C/colorbar and text output | "Anatomical Depletion", "Losses / 100 Samples" | "Anatomical Under-Representation", "Calls / 100 Reported Samples". Aggregate call ratio across signatures, not patient-level functional losses. | Ilyas; **Corrected here** |
| G05 `analyze_parkinsons_disease_trait_profiles.py`, title and generated narrative | "PD feces anaerobe-depletion target taxa"; "Anaerobe depletion profile-level effect" | "Anaerobe-associated annotation contrasts in retained Parkinson's disease-labeled fecal signatures," or "taxon signature occurrence counts" where that is the plotted quantity. Preserve its existing non-causal caveat and supply orientation/support before disease-level wording. | Jed; Proposed correction (#188/#190) |
| G06 expansion/depletion investigation script titles, output slugs and figure annotation templates | "aerobe expansion" / "anaerobe depletion" can read as biological measurements | Preserve historical filenames/IDs for traceability; qualify display titles and generated narratives with the actual annotation or signature-occurrence metric and source-defined direction. Candidate-taxon predictions remain hypotheses. | Jed; Proposed correction |
| G07 `trait-visualization/trait-profile-investigation/paired_contrast_interpretation_notes.md` | Notes distinguish z-scores from raw abundance and curated direction, and warn against combining dependent p-values | **Retain** these useful starting rules. Name the actual denominator/version, support and uncertainty; descriptive screening language does not remove calibration requirements. | Jed |
| G08 same notes, interpretation/integration grids | Positive mean z means "enriched"; single-trait enrichment treated as prevalence; "High enrichment" implies "Common trait" | Replace with "above-average transformed annotation signal" for z-scores. Define ORA as a comparison against its background; a large fold need not mean common/high-prevalence. Keep prevalence, background enrichment and paired contrast in separate columns. | Jed with Ilyas; Proposed correction |
| G09 `trait-visualization/trait-profile-investigation/six-shared-traits/interpretations.md`, Overall/Cross-Disease Patterns | Traits "are not disease-specific"; "shared microbial phenotype axis" including "aerotolerance/oxygen exposure" and "halophily/osmotic tolerance" | "Selected annotation signals recur across the displayed condition/site groups." Display recurrence does not test disease specificity, measure oxygen exposure or justify salt-label translation. Keep native semantics, eligible orientation and anatomical limits (#188/#189). | Jed; Proposed correction |
| G10 `trait-visualization/figure_methods.md`, taxon heatmap legend | Zero "cells indicate absence/no annotation" | "Zero cells indicate no recorded annotation under the selected mappings." Distinguish missing mapping/coverage and biological absence; update the generator and rendered legend too. | Jed; Proposed correction |
| G11 PR #194 contribution/influence results | Largest contributing genera, pooled baseline contrasts and largest changes in a rule-declared 24-scenario panel, with native composition and fixed/recomputed-background ORA reruns | **Retain as provisional annotation influence diagnostics:** carry resolved-rank coverage, exact corpus/denominator, pairs/studies, effect units, conditional intervals, ambiguity, selection limits and distinct correction families. Count concentration is not an additive fraction-effect contribution, and an exclusion is not a causal intervention. Do not infer patient abundance, oxygen exposure, SCFA production or a mechanism. The original review required orientation, source-semantics, native-owner and calibration review; see the [status checkpoint](#status-checkpoint-2026-10-30) for the subsequent #188/#189/#182/#190 closures and #194 merge. | Jed with Noel/Ilyas; historical PR #194 / #190 evidence |
| G12 `docs/milestone_taxon_model_before_after_summary.md` | Claimed restored exchangeability, calibrated probabilities, genuine biological drivers, demonstrated recovery power, and specific disease/control trait rankings while referencing historical artifacts with p=0 rows | **Corrected here:** Replace unsupported completion and biological claims with measured implementation status. Separate intended taxon urn architecture from demonstrated empirical benchmark results. Clarify that binary presence alone does not establish independent sampling or universal biological exchangeability across phylogenetically correlated taxa. State that exact discrete hypergeometric p-values need not be uniform under the null. Describe recurrent annotation signals as representation in curated signatures rather than genuine biological drivers or disease/control rankings. The historical `c75744a` artifacts contained p=0 rows; the original audit awaited empirical calibration benchmarking under #263 / #182. The status checkpoint records #182's subsequent closure. | Ilyas; **Corrected here** |
| G13 `docs/draft_pr_overview_and_merge_guide.md` | Claimed completion of calibrated probabilities, unified production adapter, and demonstrated recovery power across branch deliverables | **Corrected here:** Separate implemented infrastructure/interfaces from demonstrated calibration results. Note that calibration benchmarking requires execution of the full synthetic and empirical battery (#263 / #182) and that biological wording is governed by `methods/biological_interpretation.md`. | Ilyas; **Corrected here** |
| G14 `docs/density_adjustment_audit.md`, `scripts/audit_trait_density_correlation.py`, Table 1 density adjustment and METPO ontology redundancy audit | Trait correlation, annotation density adjustment, near-twin collinearity, and METPO ontology redundancy | **Delivered here:** Across $P = 317$ non-MediaDive traits (`off` scope, $N = 5,629$ wide count profiles), PC1 (the dominant shared axis, interpreted as curation density) accounts for 66.50% of baseline trait variance (Spearman 60.42%), and PC1 regression centers median pairwise Pearson $r$ from $+0.7049$ to $-0.0268$. Pairwise correlation between *facultatively aerobic* (`METPO:1000608`) and *moderately halophilic* (`METPO:1000623`) attenuates from $r = +0.8957$ to $+0.6256$ after PC1 regression and $+0.1651$ under profile composition normalization. Under the #1321 Benjamini-Hochberg rule ($q \le 0.05$, raw and adjusted Wilcoxon $p$-values corrected separately over the 6 reported Table 1 traits in $N = 2,257$ paired experiment contrasts of rolled-up annotation counts; $q$ recomputed over the six documented pre-#1321 $p$-values by `scripts/adhoc/issue1321_doc_table_bh_q.py`), all six documented contrasts remain at $q \le 0.05$ in the same direction: *cellulose catabolic process* (`METPO:2000103\|GO:0030245`) is `enhanced (significant, larger magnitude)` (mean $\Delta$: $-1.78 \to -4.85$, raw $p = 4.98 \times 10^{-2}$, $q = 4.98 \times 10^{-2}$; adjusted $p = 5.61 \times 10^{-6}$, $q = 1.12 \times 10^{-5}$), while *facultatively aerobic* (raw $p = 8.05 \times 10^{-13}$, $q = 4.83 \times 10^{-12}$; adjusted $p = 2.97 \times 10^{-12}$, $q = 1.78 \times 10^{-11}$), *coccus shaped* (`METPO:1000668`, raw $q = 5.10 \times 10^{-8}$, adjusted $q = 1.32 \times 10^{-3}$), *sphere shaped* (`METPO:1000683`, raw $q = 5.70 \times 10^{-7}$, adjusted $q = 1.32 \times 10^{-3}$), *arsenate reduction* (`METPO:2000103\|pathways:arsenate_reduction`, raw $q = 5.10 \times 10^{-8}$, adjusted $q = 1.51 \times 10^{-4}$), and *moderately halophilic* (raw $q = 1.55 \times 10^{-6}$, adjusted $q = 1.94 \times 10^{-8}$) are `survived (significant post-adjustment)` (with sensitivity to binarized presence/absence representations noted in #375, read from uncorrected $p$-values). These labels describe paired contrasts of rolled-up trait annotation counts among reported taxa, not in vivo trait activity or biological depletion (`methods/biological_interpretation.md`). *Coccus shaped* and *sphere shaped* have profile $r = +0.7970$, VIF = 2.74 (paired $r = +0.7573$, paired VIF = 2.34) and should not be included simultaneously as unregularized predictors in multivariate models. The METPO ontology redundancy audit identified 24 redundant pairs across 10 concept clusters, collapsing 16 features and bounding distinct trait space to 301 features; branch collapsing alone leaves PC1 variance essentially unchanged (66.80% native survivor, 66.81% deduplicated max vs. 38.66% after PC1 adjustment), so ontology duplication does not account for the dominant correlation axis. | Ilyas & Jed; **Delivered here** (#264, #1321, #1329) |
| G15 `methods/calibration_composition.md`, `src/mtp/composition_calibration/composition.py`, Paired composition arm calibration | Complete-null study-flip diagnostics and observed trait calls | **Historical benchmark:** Under complete direction-label permutation null (100 replicates, seed 182, 959 paired studies, 317 non-MediaDive traits under `off`), `mt-core-calibration-composition-null` gives the following diagnostics: BH q <= 0.001 yields 0.00 false discoveries (0/100 replicates, max 0); BH q <= 0.05 yields 0.09 false discoveries (max 7, 97/100 replicates call zero; family error 3.0%, 95% CI 0.6%–8.5%); BY q <= 0.05 yields 0.02 false discoveries (max 2, family error 1.0%). These finite complete-null observations do not guarantee mixed-signal FDR control. Observed BH q values from the separate all-supplied-trait family `mt-core-calibration-composition-observed` are cellulose catabolism (q = 1.06e-3, 0/100 reach |t_obs|), coccus (q = 1.06e-3, 0/100 reach |t_obs|), sphere (q = 5.37e-5, 0/100 reach |t_obs|), arsenate reduction (q = 1.66e-4, 0/100 reach |t_obs|), and moderately halophilic (q = 3.54e-5, 0/100 reach |t_obs|); facultatively aerobic does not pass that observed BH rule (q = 0.184, 11/100 reach |t_obs|). Both families have 317 members in this historical benchmark, separately per replicate where applicable; the methods note identifies the source artifacts and missing immutable execution pin. | Jed; historical #263 evidence |
| G16 `methods/trait_coupling_sensitivity.md`, `src/mtp/coupling.py`, Table 1 coupling sensitivity | Trait coupling via shared denominators and shared urns; LOTO and LCO sensitivity | The [current saved raw-count report](../data/derived/trait_coupling_report.txt) records maximum composition \|Delta effect\| = 0.005833 over 30 LOTO entries and 0.005330 over four LCO entries, against the baseline minimum adjacent gap of 0.005054. Two LOTO entries and one LCO entry exceed that gap. Dropping sphere changes coccus by -0.000004; dropping coccus changes sphere by +0.003280, both below that gap. These named comparisons do not establish unchanged rankings for every leave-out. Across the reported leave-outs, maximum \|Delta share_up\| is 0.006017 and maximum \|Delta mean_fold\| is 0.073128. The historical binarized-profile extrema (composition LOTO 0.000636 and LCO 0.001008, with reference gap 0.002040) belong to the earlier evaluation displayed in the methods note; they are not current raw-count results. Arm-level q-values in `coupling.py` are focal-set BH sensitivity checks (m=6 baseline, m=5 LOTO, m=4 LCO), not full-family Table 1 q-values (#478, #479). The coccus/sphere association summaries (historical binarized-profile VIF = 5.88; historical 317-trait raw-count profile VIF = 2.74, paired VIF = 2.34, #264; the current saved report gives profile r = +0.807, VIF = 2.87) do not establish semantic equivalence or independent biological mechanisms. Source assertions and ontology relations require separate assessment; these descriptive sensitivities do not identify the cause of the association. | Jed; reported sensitivity, with historical and current saved outputs distinguished (#260) |

## Adoption record

Jed's guide and audit from PR #193 reached main through PR #427, but the C01-C04,
C06 and C10 corrections listed there were not all present. The #1262 port
restores the remaining source/method wording and manuscript companion, and
adapts PR #245's revision pins and adoption record to current main. It does not
reanalyse historical results or change their zero-total policy. Subtitle wrapping
is handled by #1276; historical figures still require regeneration. Later main
additions, including G14-G16, remain in this ledger without
being reanalysed or recertified by this port.

The repository guide, claim audit, workflow integration, generator corrections
(G01-G04) and milestone documentation updates (G12-G13) remain recorded here.
The dated tracker closures above supersede the original pending-review status
for #131, #132, #165, #194/#190, #182 and #188-#191. PR #173 closed unmerged; its rebuild remains
tracked in #172. Separate analysis branches, unpublished manuscript sections and
public outputs require their owners to apply applicable corrections and record
artifact revisions. No coordinator sign-off or outside-branch modification is
asserted here. Add each newly
identified output to this ledger; record its owner, source revision, exact claim,
evidence or replacement, and completion revision. #188-#191 complement this
guide and do not close biological validation.
