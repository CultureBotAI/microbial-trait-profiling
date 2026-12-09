# The integrated evidence table

Produced by `src/mtp/integrated_evidence.py`, driven by `just integrated-evidence`,
which writes `data/derived/integrated_evidence/`: the machine-readable table
(`integrated_evidence.tsv`), three tidy side-cars for the feature-to-column map,
the correction families and the assessments, a generated view with the data
dictionary (`integrated_evidence.md`) and a provenance record. It implements
[#178](https://github.com/CultureBotAI/microbial-trait-profiling/issues/178) and follows
the shared comparison basis in [`three_arm_statistics.md`](three_arm_statistics.md).

That basis requires excluding a whole experiment pair whose retained-annotation
total is zero on either side, and this table's own tests now do (#294). `Profile.fraction`
returns 0.0 for a zero total, so such a pair would otherwise enter the contrast
as a measured share of nothing, produce a contrast of exactly zero, and be
counted by the sign test as a tie - merging zero-annotation studies into the
all-tied count, which is the collapse the basis forbids. On the historical
`off` corpus (`519a095b…`) this removed **55 of
2,257 experiments** and took the study count from **932 to 922**; on the
`phenotype` table now committed it removes 43 and leaves 923
(`zero_total_experiments` and `studies_after` in `data/derived/integrated_evidence/integrated_evidence_provenance.json`). The historical exclusion changed the tie counts rather
than the directions: facultatively aerobic 32 to 24, arsenate reduction 324 to
316, moderately halophilic 101 to 93. All six fraction traits remain significant
at BH q <= 0.05 within `mt-supp-table1-direction`, the six requested fraction
traits of that run. Since #783 the oxygen guild figure, and with it the figure-cell
inventory, leaves those pairs out too. Every test and figure cell computed here
shares one population, chosen by the repository owner on 2026-10-22 for the
reasons given in [`three_arm_statistics.md`](three_arm_statistics.md). The rows
say so: their `population` reads "human, paired experiments; pairs with a zero
retained-annotation total excluded". The imported native rows keep their
sources' populations, and the provenance record lists both sets. Before, the
fraction and McNemar rows read "human, paired experiments" while running on the
excluded set.

## What problem it solves

Three frameworks report on one matrix and mean different things by "significant", and
a blank cell in any of their outputs can mean at least five different things:
untested, all tied, no annotation signal, masked from a figure, or tested and not
significant. Joining them into one "results" table is where those distinctions get
lost, and losing them is how a figure ends up implying that a method found nothing
when it was never run.

This table keeps every result in its own row, with its own family, units and states.
It is a **contract, not a verdict**: it does not pool p-values, average effects across
methods, rank methods against each other, or claim a false discovery rate for a set
defined as significant under any method. Separate corrections do not combine into one
guarantee, and the table says so on every row and in its own summary.

## The contract

One row per (method, feature, inference level). The fields, grouped:

- **Identity**: `method`, `method_version`, `inference_level`, `feature_type`,
  `trait` and `reference`, each with two identifier columns, `stratum_kind` and
  `stratum`, and `source` (the input file and a hash prefix). `trait_qualifier`
  and `reference_qualifier` carry the term ids the analysis declared;
  `trait_columns` and `reference_columns` carry the raw matrix columns those
  terms resolved to. The two differ: `GO:0030245` is carried in the matrix as
  `METPO:2000103|GO:0030245`, so only the raw column joins back to it, and a
  ratio row that named the numerator alone described half of its own hypothesis
  (#294). `integrated_evidence_features.tsv` is the same mapping in tidy form,
  one row per (feature, term, column), because a pooled guild lists several
  columns in one cell of the main table.
- **Population**: `population`, `eligibility_rule`, `denominator`, `background`, and
  the counts that are never interchangeable - `unique_studies`,
  `paired_experiments`, `profiles`, `testable_units`, `ties`. A ratio population
  is conditional on the pair, so it also carries `studies_total`,
  `studies_excluded`, `studies_partially_observed`, `experiments_eligible` and
  `experiments_excluded_zero_count`. These are blank, not zero, for a method that
  declares no such rule.
- **Effect**: `effect_value` with its `effect_units`, and `interval_low`,
  `interval_high` and `interval_type`. A standardized mean contrast, an ORA fold and
  a directional proportion are different quantities and are never put in one column.
  Where no interval was computed, `interval_type` is `unavailable` rather than blank.
  `study_effect_mean`, `study_effect_median` and `study_effect_units` describe the
  per-study distribution the test ran over rather than the tested estimate, which
  is why they survive on a row whose `effect_value` is blanked. The ratio mean
  previously existed only as a sentence inside `notes`.
- **Inference**: `p_value`, `q_value`, `correction_method`, `family_id`,
  `family_size`, `effect_threshold`, and two thresholds with their decisions -
  `q_threshold`/`decision` and `strict_q_threshold`/`strict_decision`, each with a
  `*_source` naming where the cutoff comes from (#294). A decision holds only
  inside its own family, and neither threshold is native to all three families.
- **States**, kept apart because they overlap: `test_status` (`tested`, `untested`,
  `insufficient_support`, `all_tied`, `zero_annotation_signal`, `not_sampled`,
  `source_not_supplied`), `decision` (`significant`, `not_significant`,
  `undecided`), `display_status` (`drawn`, `masked_below_min_studies`, `not_drawn`,
  `not_applicable`) and `zero_annotation_state`.
- **Standing**: `selection_note`, and one status field per open assessment -
  `calibration_status` (#182), `sensitivity_status` (#183), `coverage_status` (#184),
  `orientation_status` (#188) and `taxon_influence_status` (#190). Each reads from
  that analysis's own output when it exists and is `pending` otherwise, and each
  carries the state for **this row's own procedure**. An assessment does not have
  a single verdict: #182 reports one per procedure and separately names the arms
  it does not cover, which read `not_calibrated_here`, and #183 reports counts per
  scenario, which is not a verdict at all and says so. A concatenation of every
  verdict copied onto every row attached a calibration result to procedures that
  assessment had explicitly excluded (#294). Per-scenario and per-contrast-class
  detail stays in `integrated_evidence_assessments.tsv`, attached to the scope it
  describes. A status file that is not a JSON object, or that holds something
  other than a string where a verdict belongs, reads `unreadable` with the
  reason rather than crashing the run or being written through verbatim.

Two rules are enforced in code rather than left to the reader. A row that was not
tested has its effect, interval, p and q blanked, because a source may carry a
placeholder - the fraction analysis reports share 0 and a q derived from p = 1 for an
all-tied trait before #165 - and a placeholder read as an effect is the confusion this
table exists to prevent. And a method whose output was not supplied gets a row per
feature with `source_not_supplied`, so that its absence is visible rather than being
read as a negative result.

## What is in it now

On the committed corpus, **4,200 rows: 40 method results and 4,160 figure
cells**. That is the run that wrote `data/derived/integrated_evidence/`. Its
profiles are sha256
`dd20b920308d1ab9dd9ff58681e17de2526d2e70cc2cbce0b55e924e0a661ba2` (the
`phenotype` profile table under the facultative-union trait-key policy), its experiments
`16271237a70f61c8195d9f2acdd16f71e88f65859160f95bb734626bc1328e06`, and its
BugSigDB export `2026-04-24_00:41_UTC` (full dump
`af84bfca7bfe76913a20c1fedbaadbfad4e4bf78605a2cfd7d00eb0c0fdd5788`). The
provenance record carries every other input's hash. The current run (#1003) adds
the native influence evidence and records its own code commit; the run before it
recorded code commit `34fe02c3`. Main's code at 35ece98 (#808) wrote the earlier files; #810 regenerated
them at 68d4e27 with its own change, which reworded one sentence of the view, added
the provenance fields #813 introduced and changed no number. The record's
`code_commit` names the branch commit the run was made from, which a squash
merge does not keep on main (#643).

The final rerun at 511c891 did not regenerate these files. They have now been
regenerated from 342 retained traits under the primary `phenotype` scope.
The composition arm's pooled input is now `60615ca6…`, replacing the earlier
`3f89fca8…` input. The provenance records the current status files, enrichment
exports and full screen alongside the native input hashes. This replaces the
unregenerated outputs previously described here under #1003.

| Method | Records | Family | Tested | q <= 0.05 | q <= 0.001 |
| --- | --- | --- | --- | --- | --- |
| directional consistency, fraction sign test | 6 | BH over six traits | 6 | 6 | **3** |
| directional consistency, log-ratio sign test | 15 | BY over 15 pairs | 15 | 3 | **0** |
| oxygen guild McNemar | 1 | single uncorrected test | 1 | no q | no q |
| composition arm, native transformed contrast | 6 | the arm's BH over 338 support/variance-eligible traits | 6 | 6 | **4** |
| enrichment arm, profile hypergeometric | 6 | global BH over 1,543,788 profile tests | 0 (6 profile summaries) | no trait-level q | no trait-level q |
| aggregated profile support | 6 | - | 0 | not a test | not a test |
| oxygen guild cell support | 4,160 | - | 0 | not a test | not a test |

The historical source-family IDs and executed sizes are retained in
`integrated_evidence.tsv` (`family_id`, `family_size`, `correction_method`,
`q_threshold`, `strict_q_threshold`) and `integrated_evidence_families.tsv`.
The row count of a displayed six-trait subset is not the size of its imported
native family. Current imports map study t-values to `mt-core-native-study-t`
and secondary pair t-values to `mt-core-native-pair-t`; they must not be used
to relabel an archived result without its recorded estimator/population.
The focal fraction and ratio rows use `mt-supp-table1-direction` (BH) and
`mt-core-jed-log-ratio-sign` (BY), respectively, with the historical sizes shown
above. No correction combines those families or the two displayed thresholds.

The guild McNemar is a single nominal, uncorrected test. In the historical run described here it
carried nominal p = 3.6e-06 over 922 studies (current values below); it leaves q blank, so it has no threshold decision in either column: a
decision in this table is a decision on a corrected value and there is no
corrected value here. Since #783 the figure's own McNemar is the same test on the
same population: 410 and 287 discordant studies, nominal p = 3.6e-06. Before, the figure
kept zero-total pairs and reported nominal p = 2.0e-06 over 932 studies.
An earlier version wrote the uncorrected p into `q_value` as well, which made it
look like a one-member FDR family (#294).

These historical McNemar numbers predate #1237 and used an aerobe guild that
included METPO:1000608. The regenerated guild rows use METPO:1000602 and
METPO:1000604 only; their McNemar nominal p is 0.000661553 over 923 studies
and 2,214 pairs. The cell counts below remain unchanged.

The cell rows are the oxygen guild figure's own inventory, one per cell of its
condition-by-body-site grid: 52 condition rows (51 conditions and the pooled
Other) by 20 body-site blocks (19 sites and the pooled Other), each block four
guild-by-direction columns wide, of which
**340 are drawn, 10 drawn as sampled-without-signal, 306 masked for too little
support and 3,504 never sampled**. The figure's own builder,
`guild_maps.build_figure_matrix`, makes them at the figure's parameters and over
its population. Since #783 that population is the tests' shared basis, so the 43
zero-total pairs are left out of the cells as they are of the tests. With those
pairs kept, the grid was a different one: it had rows for Hypertension and
Non-alcoholic fatty liver disease where it now has Attention deficit-hyperactivity
disorder and Periodontitis, and it counted 20 sampled-without-signal, 296 masked
and 3,504 never sampled. An earlier version rebuilt the grid here, at an 8-site cut
the figure had left for 20, so its 1,872 cells described a grid the figure never
drew (#770). They report support and
display, never a test, which is why they are
counted in the generated view rather than listed row by row. Before they
existed, nothing in the table set `drawn` or `masked_below_min_studies` and
`not_sampled` was never emitted at all, so three of the four display states named
something the table could not produce.

Both columns are reported because **no single cutoff is native to all three
families** (#294). An earlier version applied one `--q-threshold` to all of them
and reported only the q <= 0.05 count, which read as a property of the results
rather than of the threshold chosen for display. Every row now carries a decision
at each, and each threshold names its source: q <= 0.05 is chosen by this
integration for display, matching the overlay of PR #173, while q <= 0.001 is the
manuscript's rule as the enrichment arm's committed run applies it. The
composition arm publishes q with no cutoff at all, so neither is that arm's own
rule. At the stricter threshold coccus shaped (q = 0.0111), sphere shaped
(0.00101) and arsenate reduction (0.00274) drop out of the fraction family, and the
whole ratio family does.

The composition and enrichment arms are read from their own exports (#551).
`--arm1-pooled-stats` takes the composition arm's native study-level t-tests,
which keep their own BH family over the arm's support/variance-eligible traits
(338 here). This table exports six of them (`source_subset`), and the pair-level
tests stay secondary fields. `--arm2-enrichment-results` and
`--arm2-depletion-results` take the enrichment arm's complete profile-level
exports, summarized per trait (`tested_profiles_summarized`). They come from a
global BH family over every profile test, and no trait-level q or decision is
defined from them. The aggregated profile support rows are descriptive and stay
untested; the support rule itself lives on the #173 branch. A method whose
export is not supplied still gets `source_not_supplied` rows. An earlier
version of this note said none of the three could be supplied.

These rows cover the six Table 1 traits only. That is their declared scope, not
an inventory of what each arm reports: the composition arm's family covers 338
traits, and the enrichment arm covers every retained trait in the matrix. The
corpus-wide directional screen (#255, PR #276) is attached to the six
fraction rows only, as their `full_screen_*` columns from its own 342-trait
family (the primary `phenotype` scope of these files), with BY as
its primary correction.

At q <= 0.05, six of the six fraction results and three of the fifteen ratio
results are significant in their own families; at q <= 0.001 it is three and
none. Those are not nine findings, or four: the ratios are
measured on their own eligible populations, the families are corrected separately,
and the two ask different questions. The table reports them side by side precisely so
that a reader cannot silently add them up.

## Standing of the results in it

Every row carries the same caveats as fields rather than as prose. The statuses
below are those of the committed rows (`integrated_evidence_method_results.tsv`
and `integrated_evidence_assessments.tsv`), written by the run named under "What is
in it now" on profiles `dd20b920…`, experiments `16271237…` and BugSigDB export
`2026-04-24_00:41_UTC`. Each status reports one assessment's state for the row's own
procedure. None of them is a verdict on a trait, and none makes a selected result
confirmatory ([`biological_interpretation.md`](biological_interpretation.md)). An
earlier version of this note said every status column read `pending` (#800), and
one before that stated the assessments' branch findings as established (#294).

- **Selection.** The six Table 1 traits were chosen on this corpus by the composition
  arm, which every row records in `selection_note` regardless of any assessment.
  These results are exploratory on that ground alone.
- **Calibration (#182).** The status file is `calibration-v3` at code commit
  83c90ae5, sha256 `537d6b40…`, bound to this table's corpus (`matched`).
  - It reads `pass #182` on 22 rows: the six fraction sign tests, the 15 log-ratio
    sign tests and the McNemar test. The criteria are the per-test level (a sanity
    check), the family error and, except for the McNemar, the reported power. The
    side-car keeps each criterion and the completed replicates: 1,400 for each
    complete-null stream and 400 for each injected effect.
  - It names the enrichment arm's urn, the composition arm's native test and the
    aggregated support rule as `not_calibrated_here`, so those 18 rows carry no
    verdict.
  - What it does not settle: a pass says these procedures hold their error rates
    on traits fixed in advance. The same file reports a screened fraction sign test,
    which selects traits on the data it then tests, as `fail` on both criteria, with
    the selection inflation measured. No row here is that procedure, but the six
    traits were selected on this corpus.
  - A status file that gives one verdict string per procedure is refused as
    unreadable. That was the contract under which a five-replicate run with a failed
    family criterion reached this table as a pass (#240 review, 2026-10-03).
- **Sensitivity (#183).** The status file, sha256 `40693a64…`, declares profile and
  experiment input hashes, so its binding reads `matched`.
  - Each correction family names its kind, and the table maps a kind onto the
    procedure whose population its scenario restricts: `six_fractions` onto the
    fraction sign test and `fifteen_ratios` onto the log-ratio sign test. So the
    6 fraction rows (families S0, S1, S4) and the 15 ratio rows read `scenarios
    reported, no verdict #183`. The other 19 rows read `no sensitivity scenario for
    this procedure #183`: the file was read and none of its scenarios restricts
    those procedures. Neither is a pass. Earlier runs wrote `pending #183` on 25
    rows, which read as waiting on an issue that is closed.
  - The side-car keeps one record per correction family, with its scenario, size
    and correction. These are read from #237's `family_status` records because its
    `scenario_status` pools the two S4 families (6 fractions under BH, 15 ratios under
    BY) into tested=21. For example, all six fractions reach q <= 0.05 in the
    baseline scenarios (S0, S1) but two do on the six traits' common support (S4).
    Three of the 15 ratios do on complete cases (S2) and four on common support (S4).
  - What it does not settle: it reports counts per scenario and reaches no verdict,
    so no row is assessed as robust or fragile to these population choices.
- **Orientation (#188).** The status file is `contrast-orientation-v6` at code commit
  83c90ae5, sha256 `ed12168d…`, bound to this table's corpus (`matched`).
  - All 40 rows read `contrast population described, hand_review_agreed, no verdict
    #188`: the 60 hand-reviewed experiments all agree with the classifier.
  - The side-car keeps the contrast classes with their orientation and counts. For
    example, 1,005 experiments in 574 studies are natively oriented disease vs
    healthy, and one is reversed.
  - What it does not settle: it describes the population and gives no verdict. These
    rows run on the historical paired population, not on the disease-vs-healthy
    subset, so none of them is a disease-versus-control result. The verified-subset
    comparison is `disease_control_comparison.tsv` in
    `data/derived/contrast_orientation/`, which is not imported here.
- **Coverage (#184).** The committed run was given no coverage sidecar, so all 40
  rows read `pending #184`. No row should be read as accounting for annotation
  coverage. `--coverage-status` now reads the profile coverage sidecar
  (`count-input-v1`) when one is supplied; see Reproducing.
- **Influence (#190).** All 40 rows read `native influence results reported; no
  procedure-level verdict supplied #190`. The evidence is the native influence
  run's review copy in `methods/table1-native-results/` (protocol `190-native-v2`,
  25 rule-declared genus/family exclusions, four scopes).
  - That run read the all-host profile table, sha256 `da0189d4…` (7,111 profiles,
    2,678 columns), not this table's human profile table `dd20b920…` (5,629
    profiles, 2,635 columns). Both come from the same count step. The influence
    status needs an exact input match, so the run before this one left all 40 rows
    `pending #190: influence evidence not supplied`.
  - This run binds the evidence through a projection that it checks from both files
    (`--influence-profile-source`, `mtp.profile_projection`, #1003). Every one of
    the 5,629 human profiles is in the all-host table, in the same order, with equal
    cells on all 2,632 shared trait columns (14,815,528 cells, none different). The
    43 extra columns are MediaDive medium columns and are zero on every human
    profile. The 1,482 extra profiles all belong to non-human experiments. The
    influence producer drops MediaDive columns and non-human profiles when it reads
    a table, so it reads the same profiles and values from either one. The provenance
    record keeps the check under `assessment_status.taxon_influence_status.source.profile_projection`
    and the side-car keeps its counts.
  - What it does not settle: the run reports execution and per-scenario results, not
    a verdict. No row is assessed as robust or fragile to lineage exclusion, and no
    row should be read as accounting for taxonomic concentration.
- **Validation data (#191).** Whether measured inflammation or SCFA data could
  validate the trait directions independently is assessed in
  [`validation_feasibility.md`](validation_feasibility.md). It identifies evidence
  pointers, not validation: an independent check would need sample-level data, so
  no row here carries a validation status from it.
- **Guild grouping.** The guild rows previously claimed the oxygen guilds were
  fixed a priori. Nothing in this repository records where or when they were
  declared, and the aerobe guild then contained METPO:1000608, which is also one
  of the six traits selected on this corpus - so that grouping was not independent
  of the selection either (#294). Since #1237 neither oxygen guild contains
  METPO:1000608, under either trait-key policy. The guild rows' note still says
  there is no record here of where or when the guilds were declared, and now says
  their membership was revised once (#1237), on semantic grounds and not because
  of results, to separate facultative from aerobe annotations. The guild numbers
  above that predate #1237 are marked where they are quoted.

## Reproducing

`just integrated-evidence` on the pinned inputs writes seven files into
`data/derived/integrated_evidence/`: the table (`integrated_evidence.tsv`), the
feature-to-column map (`integrated_evidence_features.tsv`), the correction
families with their declared sizes (`integrated_evidence_families.tsv`), each
assessment against the procedure and scenario it assessed
(`integrated_evidence_assessments.tsv`), the non-cell rows kept for version control
(`integrated_evidence_method_results.tsv`), the generated view
(`integrated_evidence.md`) and the provenance record. The family
export is the #236/#289 requirement that no exported q appears without the
family it was corrected in and that family's size. The Table 1 direction-shift TSV
written by `table1_trait_maps.write_shift_table` now carries the same
`family_id`, `family_size` and `correction_method` columns, which closes the
source-export half of that requirement that #236 deferred here. The run fails if a declared
size and the rows exported for that family disagree, because a q corrected over
a different set of tests than the table shows cannot be read. The provenance
record carries the zero-total pair exclusion as counts, the kept study IDs and a rule, both decision
thresholds with their sources, the resolved feature columns, and any declared
term that matched no column.

It reads
`data/derived/calibration/calibration_status.json`,
`data/derived/table1_composition_sensitivity/sensitivity_status.json` and
`data/derived/contrast_orientation/contrast_orientation_provenance.json` when they
exist, and `--coverage-status` and `--influence-status` take the #184 and #190
outputs once those exist. The recipe passes the native influence evidence by default
(#2607), so the committed files are written by

```bash
just integrated-evidence-influence-input PATH   # once, see below
just integrated-evidence
```

The recipe gives `--influence-status methods/table1-native-results/publication_manifest.json`,
`--influence-profile-source data/derived/table1_native_influence_input/study_trait_profiles_wide.tsv`
and `--provenance-root .`, so every recorded path is relative to the repository root
whatever inputs a run is given. It stops with a message when the all-host table is
missing, and a profile source that is not a projection of `--profile-input` stops the
run too. For another corpus, clear the defaults, for example
`just influence_status= influence_profile_source= provenance_root= integrated-evidence --profile-input ...`.

The all-host table is gitignored. It is the `count_profiles` output of the
full-phenotype core run `run-c06d9783cd8a41c9bc904cfd5abf55a9` (code 559ab0b, the
run the native influence bundle in `methods/table1-native-results/` read), at
`runs/full-phenotype/core/run-c06d9783cd8a41c9bc904cfd5abf55a9/steps/count_profiles/derived/study_trait_profiles_wide.tsv`
under the `P-358485d` run root, also archived under
`C2-final-559ab0b-assembled-20261123/archives/native/full-phenotype/`. The P2 canary
run copied the same bytes to `runs/full-phenotype/arms/*/inputs/`.
`just integrated-evidence-influence-input PATH` copies it into place only if its
sha256 equals the `study_trait_profiles_wide.tsv` digest in
`methods/table1-native-results/run_manifest.json` (`da0189d4…`) (#2610). Under `--require-complete-sources`, which the cross-arm
comparison stage passes, a native table or a calibration, sensitivity, orientation or
influence status that is not supplied or does not exist is an error rather than a
pending row (#814). So is a supplied status that reads as unreadable, or whose binding
is one of `UNBOUND_STATUSES`: `mismatch_or_missing_identity`,
`missing_producer_identity` (#844), `incomplete_inputs` or `inputs_not_declared`
(#816). Every status is read against this table's own input hashes, and what binds it
depends on the assessment:

- **Calibration (#182) and orientation (#188).** The status must carry
  `profile_sha256`, `experiments_sha256` and `full_dump_sha256` (calibration under
  `inputs`, orientation at the top level), each a 64-character hex digest equal to
  this table's input. A full dump that is absent has no digest, so neither binds
  without it. A missing or different digest is `mismatch_or_missing_identity`. The
  producer must also name itself: a nonempty version (`version` or
  `classifier_version`), `code_commit` and `analysis_source_sha256`, plus
  `protocol_sha256` for calibration, or the binding is `missing_producer_identity`.
- **Sensitivity (#183), and a coverage status given as JSON (#184).** The status must
  declare its input hashes, nested under `inputs` or at the top level. Sensitivity is
  checked for `profile_sha256` and `experiments_sha256`; a JSON coverage status is
  checked for those and `full_dump_sha256`. A status that declares no hashes is
  `inputs_not_declared`, one that declares some but lacks an expected name is
  `incomplete_inputs`, and an empty or different value is
  `mismatch_or_missing_identity`. All three are rejected. Sensitivity's taxa and
  analysis identity are not checked.
- **Influence (#190).** The evidence must list `input_sha256` digests equal to this
  table's `study_trait_profiles_wide.tsv` (or the verified projection's source) and
  `experiments.tsv`. Evidence for other input bytes reads as unreadable.
- **Coverage sidecar (#184).** A `.tsv` or `.tsv.gz` sidecar records no input hashes.
  It is bound by its profile keys, vocabulary and counts, as described below.

The comparison stage does not pass a #184 coverage sidecar yet, so it may be left out
and then reads as not supplied; a coverage path that is supplied must exist.

A `--coverage-status` path ending in `.tsv` or `.tsv.gz` is read as a profile coverage
sidecar with the strict `count-input-v1` reader, such as the `.coverage.tsv` a core
consumer writes for the retained non-MediaDive vocabulary. It is bound to this table
in three ways. Its `trait_filter_id` must equal the fingerprint of the retained
columns that form every profile total here. It must have a row for every analysed
profile (human, paired, before the zero-total exclusion). And each row must agree
with that profile's retained-annotation total. Each annotated taxon adds at least one
retained annotation and other taxa add none, so a profile with a positive total
needs at least one `matched_taxa_with_annotations` and no more of them than its
total, and a zero-total profile needs none. A row that reports no taxa for a profile
with 1,968 retained annotations therefore fails the check (#2746). The core run's own
`count_coverage` product counts MediaDive annotations too, so it is rejected as
another vocabulary.

A bound sidecar states the denominator that applies to each row, where incomplete is
anything other than `complete_annotation_coverage` (#2747):

- The procedures computed here on the shared comparison basis (the fraction-sign and
  log-ratio sign tests, the guild McNemar and the guild cell rows) read `source
  coverage described, K of M compared profiles incomplete after the zero-total pair
  exclusion (K' of N source profiles incomplete before the zero-total pair
  exclusion), no verdict #184`.
- Every other row keeps its source's population and reads `source coverage
  described, K' of N source profiles incomplete before the zero-total pair
  exclusion, no verdict #184`.

The exclusion removes whole pairs, and a pair can hold one complete and one
incomplete profile. So the exclusion removes N − M profiles, of which only K' − K were
incomplete. The side-car
keeps the per-status profile counts and the taxon totals for the analysed profiles,
the compared profiles, and the profiles the zero-total pair exclusion removed. Those
three things stay separate: source coverage says how many reported taxa found a
matrix row and a retained annotation, `pair_exclusion` records the analytical zero
rule, and `display_status` records figure masking. A sidecar that fails the reader,
including a truncated `.tsv.gz` (#2748), or any binding check, is unreadable with the
reason. A permissive run writes that status on every row, and
`--require-complete-sources` rejects it. A path with any other suffix is still read
as a JSON status.
The provenance record carries the code revision, input
hashes, the corpus cascade, the assessment statuses and the per-method summary.

`tests/test_integrated_evidence.py` covers the states the contract exists to
preserve: an all-tied trait, a pair with no eligible experiment, a method that was
not supplied, two methods keeping separate families and units, the four figure-cell
support states taken from the real matrix, the cell inventory, in all four
states, and the McNemar equal to the figure's own cell-status table and McNemar
on one corpus, no
zero-total pair reaching the figure's matrix or either McNemar whatever the caller
passes, a masked cell leaving a tested result
alone, each assessment reaching only the procedure it assessed, ten malformed
status files, both thresholds deciding independently, the ratio populations and
effect summaries reconciling with their source run, the McNemar keeping its p with
q blank, an undefined odds ratio coming out missing, and the CLI end to end with
its exports and provenance record. Each test was checked against a deliberately
broken version of the code it covers.

The table, the contract and this description were drafted with the assistance of a
coding agent (Claude Code) and require confirmation by the method owners before any
part of it goes into the paper.
