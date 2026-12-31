# Execution-checked core workflow

Issue [#629](https://github.com/CultureBotAI/microbial-trait-profiling/issues/629)
implements the raw BugSigDB snapshot to downstream core-product specification.
The authoritative graph is [`workflows/bugsigdb_core.yaml`](../workflows/bugsigdb_core.yaml).
The [product and stage tables](workflow-products.md) are generated from that file.
The Python operation registry provides implementations; it does not maintain a
second dependency graph. Just recipes expose the interface.

## Run and verify

Install the declared environment with `just sync`. Validate definitions with
`just workflow-check`, and run the offline synthetic fixture with
`just core-fixture`. Each attempt creates a new directory and prints its
`run.json` path. The fixture needs no downloads or production data.

Run existing local production inputs in a new output root:

```bash
just core-run workflows/bugsigdb_core.yaml \
  --input raw_dump=/absolute/path/data/raw/full_dump.csv \
  --input kg_edges=/absolute/path/data/kg-microbe/merged-kg_edges.tsv \
  --input kg_nodes=/absolute/path/data/kg-microbe/merged-kg_nodes.tsv \
  --parameter source_mode=pinned \
  --output-root /absolute/path/core-runs
just core-validate /absolute/path/core-runs/run-ID/run.json
just core-lineage /absolute/path/core-runs/run-ID/run.json ora_profiles
```

`source_mode=pinned` checks the actual BugSigDB bytes against the repository's
pinned release checksum and length. An arbitrary supplied file is not promoted
to a pinned release by a filename or user label. The source identity product
records actual consumed files and the dump's embedded timestamp. The external
raw snapshot is the workflow boundary: download execution predating this run
is not reconstructed. Existing download provenance remains a source declaration.
The separately downloaded live studies, experiments, and signatures CSVs are
not inputs to this core workflow. Only the full dump is ingested.

The supplied KG export used for the production check has a header continuation,
repeated agent-field names and
manual-agent metadata continued across physical lines. Its input contract
reconstructs these known records, assigns distinct names to repeated fields,
counts the repairs and rejects unfamiliar malformed rows. It preserves the
native builder's taxon/predicate/object tuples; it does not silently discard
short physical lines or rewrite the source files.

To query the fixture's overlapping genus and species annotations:

```bash
just core-lineage /absolute/path/run-ID/run.json count_profiles \
  --profile bsdb:1 bsdb:1-1 inc --feature METPO:1000608
```

The query verifies the run, reads the recorded KG inputs, and reconciles source
taxa with the stored matrix count. It distinguishes a direct assertion subject
from a descendant subject, returns supporting source edges, and reports source
taxa reused by multiple reported taxa. A higher-rank row with inherited positive
counts does not establish a universal genus or family phenotype.

## Contracts and biological units

[`schema/workflow.yaml`](../schema/workflow.yaml) defines workflow/product
definitions, parameter declarations, executions, artifacts, validations,
downstream bindings, and unverified historical imports. Its generated Pydantic
classes validate actual persisted records. Graph validation separately rejects
duplicate IDs, unresolved references, cycles, overlapping paths, duplicate
producers, incompatible bindings, and undeclared parameters.
[`schema/core_products.yaml`](../schema/core_products.yaml) defines scientific
row contracts alongside the existing Study and taxon/trait model. Wide TSVs
remain the efficient physical representation; validators stream their rows.
The legacy files named `*_long.tsv` are transposes, not tidy observation tables.

| Product | Counting and selection rule |
| --- | --- |
| Studies | Exactly the YAML members emitted by this ingest attempt, individually hashed and validated. Earlier YAML files cannot enter through a shared directory glob. |
| Flattened tables | Explicit study, experiment, signature and occurrence keys, parent references, and declared multiplicities. Taxon occurrences can repeat across signatures. |
| Feature catalog | Qualified feature identifiers retain predicates where needed. Culture-medium features are explicitly classified. Core products retain MediaDive. |
| Taxon-trait matrix | Each cell counts distinct source taxa at or below the reported row taxon with the annotation. Duplicate source edges do not create extra source taxa. |
| Count profiles | Sum matrix count vectors over distinct reported taxon IDs per study/experiment/direction. All hosts are retained by default; only 16S and shotgun (`WMS`) experiments are kept (#742). |
| ORA profiles | Count distinct reported IDs whose inherited matrix count is positive. `taxa_count` is the number of distinct reported IDs present in the matrix. Default host: `Homo sapiens`; only 16S and shotgun (`WMS`) experiments are kept (#742). |
| Coverage | Reported = matched + unmatched; matched = annotated + unannotated. Status and sorted unmatched/unannotated IDs accompany the retained-feature digest. |

Matrix matching and KG membership are different. The current matrix builder
emits every reported taxon, including a zero row when the KG provides no
annotation. Such a taxon is matrix-matched and remains in ORA's denominator.
No annotation is not evidence of biological absence. Aggregate coverage says
`lineage_resolution=unresolved`; the selected-cell query resolves direct versus
descendant evidence from the original KG instead of guessing from counts.

Count profiles can reuse the same source annotation through a reported ancestor
and its reported child. In the fixture, G has three annotated descendants,
including A, and the reported sequence is G, G, A. Deduplicating reported IDs
gives a count-profile value of 4 and an ORA value of 2 with N=2. These are
annotation representation units, not four organisms or independent observations.

The default `all_paired` core's increased/decreased direction is the curated report for Group 1
relative to Group 0. It does not by itself establish disease-case versus
healthy-control orientation; downstream contrast classification must make that
determination explicitly.

Strict `count-input-v1` validation is adapted from issue #184 / PR #224 while
preserving the current binary ORA builder. Duplicate headers/keys, ragged rows,
blank counts, negative counts, and non-ASCII or noninteger count strings fail.
Legacy blank-as-zero handling is available only as an explicit reader mode;
the core workflow uses the complete-count contract.

For enrichment and depletion, each profile needs a unique study, experiment
and direction key, an explicit `taxa_count` and a complete row of counts.
Each reference taxon needs a unique `taxon_id`. Every candidate trait must
have a reference column, even when all its counts are zero. Both readers validate the
whole input before choosing paired experiments or filtering the reference
population. These readers accept integer-valued decimal text such as `1.0`
and reject fractional values before any conversion to floating point.
They reject counts above the largest finite double in any spelling.

The core writes separate coverage tables for the count and ORA profiles.
Each row reconciles distinct reported taxa with matched and unmatched IDs.
Among matched taxa it separates those with retained annotations from those
without any. Consumer coverage reflects the selected feature set before
analysis exclusions. The [integrated evidence reader](../methods/integrated_evidence.md)
checks that coverage against its input profiles. Keep the coverage file with
the count table. A zero in the table alone cannot recover lookup failures.

Host filtering is an explicit parameter at the profile stage. Pairing,
zero-total exclusions, MediaDive removal, background construction and multiple
testing are downstream analysis choices; the raw core does not silently apply
them. A cohort override changes the recorded artifact cohort, and consumers
can reject a bundle that does not match their expected cohort.

## What execution records establish

Every attempt has a unique run ID. Its deterministic fingerprint binds the
workflow definition, actual external input content, resolved parameter values,
code inventory, lockfile and runtime identity. Time and output destination do
not define scientific identity. Source hashes include the working tree's actual
Python and schema bytes, so a Git revision alone cannot hide uncommitted edits.
Only declared environment variables can supply parameter values.

Collection identity is a canonical sorted inventory of relative member paths,
sizes and SHA-256 hashes. Adding, removing or changing a YAML member changes
identity. The run embeds its definition and product bindings; it does not infer
provenance by searching for similarly named files.

Each stage writes to a fresh run-scoped staging directory on the publication
filesystem. Declared outputs are checked before the stage bundle is renamed
into place. The runtime verifies inputs before and after operations, rejects
undeclared outputs, and checks for changes to code, specification or lockfile
during execution. A failed attempt persists diagnostics but cannot be opened
as a complete core bundle. Successful earlier stages remain available for
inspection; they are not mislabeled as a complete downstream run.

`core-validate` has three distinct responsibilities: schema/graph validation,
actual artifact and inventory verification, and scientific cross-product
validation. The last reconciles study membership and metadata with raw source
records and documented exclusions, flattened exports with the Study collection,
and matrix annotation counts and metadata with the consumed KG. It also
recomputes profile aggregates and denominators from the recorded reported-taxon
and matrix products and checks their catalogs, cohort membership, coverage,
keys and parent references. Source identity claims must agree with actual bytes.

These records establish consistency of explicit-I/O Python execution. They are
not an operating-system audit of every file open, a cryptographic signature by
a trusted producer, or proof that an upstream biological annotation is true.
Historical runs can be read after checkout code changes; their recorded code
inventory remains evidence of the bytes used then. External input files must
remain accessible for complete revalidation.

## Downstream consumption and migration

### Owner rerun commands

The standard owner reruns require a verified core manifest and a fresh output
directory. They never run the old profile-builder prerequisites or infer their
inputs from the checkout's `data/derived` files. Prepare one shared core bundle
and use the printed `run.json` path for all three arms:

```bash
just rerun-core /absolute/path/core-runs \
  /absolute/path/data/raw/full_dump.csv \
  /absolute/path/data/kg-microbe/merged-kg_edges.tsv \
  /absolute/path/data/kg-microbe/merged-kg_nodes.tsv

just rerun-ilyas /absolute/path/core-runs/run-ID/run.json /absolute/path/reruns/ilyas
just rerun-noel  /absolute/path/core-runs/run-ID/run.json /absolute/path/reruns/noel
just rerun-jed   /absolute/path/core-runs/run-ID/run.json /absolute/path/reruns/jed

just rerun-verify /absolute/path/reruns/ilyas/arm_run.json
just rerun-verify /absolute/path/reruns/noel/arm_run.json
just rerun-verify /absolute/path/reruns/jed/arm_run.json
```

`rerun-core` defaults to `source_mode=pinned` and verifies the actual BugSigDB
release bytes. The final optional argument can select another declared source
mode; an unverified file never becomes a verified release through this option.
Use a checkout containing the merged implementation and run `just sync` first.
The Noel native influence publication stage also enforces its existing clean-code
and pinned-KG protocol requirements; incompatible inputs fail with diagnostics.

| Command | Standard suite |
| --- | --- |
| `rerun-ilyas` | Enrichment, depletion, full rankings, background strata, ORA calibration, and standard Figures 1–5 with a freshly computed density audit. |
| `rerun-noel` | Directional screen, shared study-flip assignments, directional calibrations, contrast orientation, taxon/native influence, validation evidence, and integrated evidence. |
| `rerun-jed` | Paired composition, log-ratio sensitivity, calibration, density/coupling audits, ordinary heatmaps, guild maps, Table 1 maps, and taxa coverage. |

Stage-specific replicate counts, seeds and statistical thresholds retain their
existing defaults. `--replicates N` and `--seed N` explicitly override supported
stochastic stages; `--figures` explicitly requests the default rendering, and
`--no-figures` omits optional stages. For Jed, it drops the entire taxa-coverage
stage, including its tables, README, provenance and core-consumption record,
as well as its figures. The two switches are mutually exclusive. Options are
captured in the execution record. Fixed scientific protocols remain explicit in the
individual command arguments. Figure rendering requires the existing rendering
dependencies, including Chrome for Plotly/Kaleido; install it separately with
`just get-chrome` if needed.

Noel's shared-flip artifact retains its fixed 100 draws. The screen generates
the reproducible study-flip sequence at the requested seed and replicate count;
the empirical power component uses at most 400 replicates. The existing
`matches_shared_flip_artefact` flag describes the seed-182/100-draw protocol,
so a custom seed or more than 100 screen replicates does not receive that label.

The original `scripts/rerun_*_arm_*.sh` entrypoints forward to these recipes and
now require the same two paths. A no-argument invocation fails with usage instead
of silently choosing old derived tables. Historical PD, six-trait exploration,
PPTX replacement, and branch-only directional scripts are outside this standard
suite. Their previous command lists remain in Git history; they must not be
represented as rerun by an `arm_run.json` from this suite.

The historical deck's pooled and per-site composition tables require the
separate [body-site regeneration step](#regenerate-historical-body-site-composition-tables-824).
Run it after rebuilding the legacy profiles and heatmap pair metadata; the owner
arm commands alone do not refresh those checkout tables.

Choose durable output roots. The rerun commands, `core-run` and `evidence-archive`
refuse an output root under the system temporary directory unless
`--allow-temporary-output` marks a throwaway run. Archive every run a record cites
before the record merges; see
[Keep cited outputs out of temporary storage](evidence-archives.md#keep-cited-outputs-out-of-temporary-storage)
(#1049).

Each attempt records its complete command plan before execution, actual command
exit status, logs, input/output checksums, code/configuration inventory, runtime,
and the upstream core manifest checksum in `arm_run.json`. The tracked LinkML
`ArmRun` class validates these records. A failed command leaves a failed record
and stops later stages; a failed attempt cannot pass `rerun-verify`. Outputs go
to the selected fresh directory, with verified core files copied into `inputs/`.
The source bundle and existing analysis outputs are preserved.

The strain-rollup compatibility rule permits a missing `--strain-rollup` only
when the verified core recorded no strain-rollup parameter; that historical
scope is `off` (#881). A core that declares a scope requires its scoped commands
to name the same scope.

Verification checks each recorded direction basis against its core. The profile
and taxa-guild heatmap commands must explicitly name `--direction-basis`; a new
record cannot acquire that meaning by inference after execution (#843, #944).
Legacy Jed plans recorded before these options were required do not satisfy this
current contract. Verify a historical fallback run in a detached worktree at the
run's recorded Git commit, using that implementation and its locked environment.
If `git_dirty=true`, the commit alone cannot reproduce the implementation: retain
the original modified code and check it against the recorded code inventory. A
clean checkout at that commit does not establish the bytes of a dirty execution.
Keep the original checkout as well as the recorded inputs, output paths and
execution record. Recorded step inputs can live inside that checkout, including
`data/raw/full_dump.csv` and protocol JSONs; a new detached worktree at the recorded
commit supplies verifier code without recreating those inputs. This also applies
to `rerun-verify-comparison`: current comparison verification checks its arms and
therefore rejects pre-option Jed plans. Use the comparison's recorded implementation
and preserve its original paths for historical verification.
A pass under that historical verifier describes that execution;
it does not establish a new run under the current workflow. This also avoids
applying newer core-verification contracts to unsupported older records (#955).

Plan validation uses the complete execution parsers for the profile, taxa-guild,
and condition-module heatmaps. It rejects `--help` without printing help text.
The condition-module command accepts `--direction` but not `--direction-basis`.
Other entrypoints still receive an exact-option direction-basis check rather than
complete parser validation. Registering every planned CLI is deferred until its
parser interface can be shared explicitly; verification never executes an
arbitrary recorded script to discover its parser. Parser acceptance does not
establish that data-independent post-parse checks or input-dependent execution
would succeed; sharing post-parse validation is tracked separately in #968.

With the default population, count profiles retain all hosts in the core. Legacy
commands whose numerical algorithms assume human-only input receive an execution-recorded human subset
derived from `experiments.tsv`; no pairing, zero-count, or feature filtering is
added by that subset step. ORA uses the distinct human ORA count product. Native
consumers retain their own documented cohort and eligibility filters.

Final verification reconciles upstream core bytes, the ordered executed plan,
stage file snapshots, and the exact final output inventory. A directory snapshot
may gain files in a later declared stage; its already-recorded members must stay
unchanged. This records explicit command execution and file contracts; it is
not an operating-system audit of every file read or evidence that an annotation
is biologically true. Noel's integrated-evidence output retains its existing
explicit placeholders for unavailable native cross-arm results; running that
command does not imply that it imported Ilyas's or Jed's separate result tables.

The cross-arm comparison imports them from the three verified arm runs:

```bash
just rerun-compare /absolute/path/core-runs/run-ID/run.json \
  /absolute/path/reruns/noel/arm_run.json /absolute/path/reruns/jed/arm_run.json \
  /absolute/path/reruns/ilyas/arm_run.json /absolute/path/reruns/comparison
just rerun-verify-comparison /absolute/path/reruns/comparison
```

Noel and comparison reruns accept an optional `--provenance-root ROOT` for their
integrated-evidence records (#1780). For example, append it to `just rerun-noel`
or `just rerun-compare`. The root must be an existing safe source directory
containing every input that the integrated-evidence producer binds. Its existing
privacy and containment checks still apply. Jed and Ilyas reject this option
with "supported only for the Noel arm" before execution; their plans do not
invoke that producer.

A supplied root is checked against the producer's located sources, including ORA
profiles, existing native tables and assessment files, and the planned pooled-statistics
file, before the comparison creates its output. Raw BugSigDB and KG inputs, count
profiles and experiments are hashed without locators; they need not lie beneath
this root. Noel checks ORA profiles and its output
layout before planning, then checks sources selected by the actual integrated-evidence
arguments and earlier planned outputs before execution. Missing optional assessments
that no earlier step produces do not acquire locators. Existing assessment files are
parsed with the producer's status reader and the verified core input identities;
the check includes the metadata and diagnostic locators that reader retains. This
also uses the native influence reader where applicable, rather than scanning JSON
strings for paths. Both checks share the producer's source selector and path policy.
The workflow preflight requires `--core-run`; the standalone integrated-evidence CLI
still supports its existing no-core inputs. The final producer rechecks actual files
and references inside metadata; preflight cannot guarantee that later filesystem
changes or newly produced metadata will be acceptable.

Noel's own outputs are bound sources, so its root must contain its located core
and native inputs and arm output. The option can select an accepted root at or above the
inferred root, for example to align with a bundle root; it cannot make a layout
that inference refuses acceptable. Inputs and outputs with no safe common
ancestor remain unsupported. The comparison can use a report outside its
source tree, as described below.

For a comparison report outside the source tree, supply `--arm1-pooled-stats`
from inside the declared root. Otherwise the comparison creates that source
inside its output directory, which must then also lie beneath the root. A report
outside its supplied root declares `supplied-root-v1`; verifying its source
references requires `just verify-integrated-provenance RECORD
--provenance-root ROOT`. Noel retains the option in its hash-bound command plan.
Omitting it preserves the existing commands, parameters and root inference.
New `ArmRun` and `ComparisonRun` records also declare `provenance_root_supplied`
as `true` or `false`, including `false` for Jed and Ilyas, which do not accept the
option. This field contains only the execution decision, never a root locator.
An absent or null field on a historical record means unrecorded, not false; old
records remain readable without rewriting them. The declaration does not identify
which root was used or replace the integrated record's path basis and verification
requirements. Noel's plan and the integrated record retain their existing
provenance conventions.

Forward compatibility is limited: the generated models use `extra="forbid"`, so
a verifier from before the schema addition in #1884 rejects an `ArmRun` or
`ComparisonRun` containing `provenance_root_supplied`, even when its value is
`false`. Verify new records with a checkout that includes this field. This does
not change the newer verifier's ability to read older records without the field.

A hyphen preceded by a word character in a directory name, such as `x-home` or
`noel-delta-home`, does not start a local home prefix. Leading or standalone
hyphens do not grant this exemption. The trade-off is that the text-prefix checks
also accept site-specific homes beneath parents ending in `-home` or `-Users`,
such as `/nfs-home/<account>/x.tsv` and `/srv/data-Users/<account>/x.tsv`, and
temp-like spellings such as `x-private/tmp/...` and `x-var/folders/...`. These
patterns do not recognize every site's home or temporary-directory layout.
Standard Unix home prefixes and Windows user-profile prefixes remain refused in
bare, quoted, JSON and prose text. Windows forms include drive-rooted and
drive-relative paths, rooted paths without a drive, UNC paths containing a
backslash-delimited `Users` component, and relative paths with `Users` followed by
a backslash separator. Single, doubled/JSON-escaped and mixed separators are
recognized. Relative Windows spellings keep the same word/internal-hyphen
boundary as slashless Unix spellings: a directory such as `x-Users` is accepted,
while a leading or standalone hyphen does not exempt `Users`. The repository
text guard uses these Windows patterns case-sensitively; provenance uses them
case-insensitively. Custom share layouts without a `Users` component remain
outside these text checks (#1682).

For the added drive-relative, driveless-rooted, UNC and relative Windows forms,
a separator must be followed by a Unicode word character (including an
underscore), a dot or a hyphen. Both consumers use Unicode string patterns,
without the ASCII flag. A single backslash
followed by a JSON escape introducer (`n`, `t`, `r`, `b`, `f`, `"`, `/` or `u`)
is accepted as ambiguous text. Thus a raw relative Windows spelling with `Users`,
a single backslash and the account `nancy` is accepted; its JSON serialization
has doubled backslashes and is refused. Uppercase initials such as `Nancy` are
not JSON escapes and are refused. A trailing escaped backslash pair without
an account is accepted. This deliberate false-negative trade-off lets ordinary
JSON diagnostics mention users before a newline, tab, quote or Unicode escape.
Serialize real Windows paths as JSON to avoid that raw-text ambiguity. Existing
drive-rooted Windows and Unix prefix checks retain their previous behavior.

The opposite trade-off is conservative refusal of some ordinary raw text. Apart
from the JSON escape introducers above, `Users` followed by a backslash and an
account character is refused even when it denotes regex source, Markdown or
LaTeX, a Python repr, or a Windows principal rather than a home directory. Examples
are `Users` + `\s+` or `\d+`, `Users` + `\_per\_study`, `Active Users` + two
backslashes + `Total`, `Users` + `\x08`, and `DOMAIN` + backslash + `Users` +
backslash + `Admins`. Doubly serialized JSON can contain these spellings too.
Provenance also refuses lowercase `users`; the repository guard keeps its
case-sensitive rule. Literal test fixtures that need these strings should follow
`tests/test_no_absolute_local_paths.py`: split the directory token from its
separators and concatenate at runtime. This preserves the fixture value without
placing an intact path-like spelling in scanned source; it is not a bypass for
publishing a local path in a provenance record.

Path locators still undergo the separate root, containment and writer-account
checks. The writer-account check refuses a directory containing the writer's
account token, including two- and three-character names; the generic `root` login
and single-character names retain their existing exemptions. That account check
does not scan non-locator metadata for names.

Verification derives each analysis basis again from the verified core: its recorded
strain rollup scope, its feature catalog and the retained features of its count and ORA
profile tables. A record whose bases differ, in any field, number or order, is refused
(#817, #860). A comparison recorded before #828 and #860 holds a catalog-hash
`feature_filter_id` and fixed `off`/317 bases, so it fails; run the compare stage again
rather than verifying it with the current verifier. Historical verification uses
the recorded implementation and preserved paths under the rule above.

Declaration erratum (#1497–#1500, #1604–#1606): the committed
[`integrated_evidence_provenance.json`](../data/derived/integrated_evidence/integrated_evidence_provenance.json)
and older archived comparison records retain inaccurate declaration strings under
the same stable `*_v1` spec IDs. The corrected declarations in
[`STANDARD_ANALYSIS_SPECS`](../src/mtp/workflow/downstream_contracts.py) describe
the existing producers; they do not change their statistical calculations or rewrite
archived evidence. In particular, `jed_pooled_contrast_fraction_diff_v1` describes
the primary two-sided one-sample t test of study means of paired shifts in profile-column z scores of
`log1p(1000 * trait_fraction)` (population standard deviation, `ddof=0`), retaining
zero-total profiles as zero fractions before transformation. Contrasts are averaged
within each study, and the primary test weights those study means equally.
The producer also exports a secondary per-contrast t test. The
[`native_composition_records`](../src/mtp/integrated_evidence.py) consumer imports
`study_p_value` and `study_q_value` as primary, with one testable unit per study;
it retains `p_value` and `q_value` only as secondary pair-test results.
`ilyas_signature_hypergeometric_ora_v1` uses separate global BH families for
enrichment and depletion, each across eligible profile–trait tests.

Comparison of the literal declarations at the producer commits identifies two
historical groups. Records produced before #1464 (`1c5bbfc`) differ from the
corrected declarations in all five specs below. This includes the committed
provenance (producer `29dc1bb`), F (`511c891`), P (`358485d`), and the P2 canary
producer (`559ab0b`): **P2's records carry all five historical declarations**.
Records produced from `1c5bbfc` through `ee819b2`, before this erratum's corrections,
differ in only the pooled native and ORA specs. These are declaration differences;
no result or archived record is regenerated by this correction.

| Spec ID | Correction relative to pre-#1464 declarations |
| --- | --- |
| `jed_pooled_contrast_fraction_diff_v1` | All seven methodological fields differ: estimand, kernel, transformation, sampling unit, weighting, eligibility and MT policy. The current declaration describes the study-mean test above and BH across the support- and variance-selected non-MediaDive traits. Records from `1c5bbfc` already have this MT policy but retain the other six old fields. |
| `ilyas_signature_hypergeometric_ora_v1` | MT policy: `global_BH_fdr_across_signature_trait_tests` → `global_BH_q_per_tail_across_eligible_profile_trait_tests`. |
| `jed_table1_paired_log_ratio_sign_test_v1` | MT policy: `BH_and_BY_q_across_15_trait_pairs` → `BY_q_across_15_trait_pairs`. |
| `jed_composition_arcsine_sqrt_ttest_calibration_v1` | MT policy: `BH_q_across_6_focal_traits` → `BH_and_BY_q_across_retained_non_MediaDive_catalog_traits`. |
| `historical_native_taxon_influence_experiment_weighted_v1` | MT policy: `descriptive_influence_delta_audit` → `BH_q_in_mt-supp-native-influence-composition_selected_per_scenario_scope_and_mt-supp-native-influence-ora-enrichment_mt-supp-native-influence-ora-depletion_selected_per_scenario_scope_tail_plus_mt-supp-native-influence-shared-sign_executed_focal_per_scenario_scope_reference_or_background_and_before_after_before_matched_after_matched_matched_change_population` (via `BH_q_within_selected_native_influence_families_per_scenario_scope_tail` before #1522). |

The historical list used in the verification regression test is preserved in
[`analysis_specs_f0cb5b7.json`](../tests/fixtures/comparison_specs/analysis_specs_f0cb5b7.json).

`verify_comparison_sources` parses `analysis_specs` through the schema but does not
compare their methodological strings with current declarations. It verifies upstream
executions, hashes, bases and output contracts; success does not certify the accuracy
of those strings. Historical and arbitrary schema-valid labels can therefore survive
verification unchanged (#1498).

Each `integrated_evidence` input is the file its producing step recorded in that
arm's `arm_run.json`: Ilyas's `enrichment` and `depletion`, Noel's
`directional_screen`, `empirical_calibration`, `contrast_orientation` and
`native_taxon_influence`, and Jed's `composition` (`core_consumption.coverage.tsv`
for the retained non-MediaDive vocabulary) and `composition_sensitivity`.
Before writing, the comparison verifies the composition receipt against the
same core execution and checks that it binds the selected coverage file.
`--require-complete-sources` rejects a native table or status input that is missing
or unreadable, or a status that is unbound (mismatched, incomplete or undeclared input
hashes, missing producer identity, or an incompatible coverage sidecar).

The `ComparisonRun` calibration verdicts and its eligibility ledger are built before
the stage writes anything, so a bad input leaves no partial directory behind (#844).

- **Noel's verdict.** It is read from `calibration_status.json`. That file covers
  `fraction_sign_test` and `screened_fraction_sign_test`, and each overall status must
  agree with its criteria.
- **The screened procedure.** It is the protocol's negative control, declared in
  advance to fail the acceptance criteria, so its failure is the expected outcome and
  says nothing against the production procedure. A null criterion counts toward the
  Table 1 verdict only where the control failed it as declared. Where the control
  passed it, the criterion is too weak to be evidence, and certification is withheld.
  The control's procedure, outcome and whether it behaved as declared are recorded in
  their own `CalibrationVerdict` fields (#855).
- **Selection of the six traits.** The traits were selected on this same corpus, so
  their p-values are exploratory. The control's inflation does not bound that
  selection's cost in either direction (#363). The verdict records the qualifier in
  `selection_uncertainty` and repeats it in `summary_message` instead of putting it in
  the label. A `partially_calibrated` Table 1 label is therefore not a validation of the
  post-hoc six-trait analysis. Labelling the selected traits anti-conservative instead is
  a single switch, `SELECTION_LABELS_ANTI_CONSERVATIVE`, left off as the protocol
  declares.
- **Noel's overall status.** It maps explicitly. `not_certified` is an unmet replicate
  budget. `fail` is anti-conservative for a failed production null criterion and failed
  power for the power criterion. Noel's protocol sets no threshold on power itself
  (#850).
- **Jed's budget.** It counts a replicate in `composition_calibration_replicates.tsv`
  only when it has one row for every declared correction and threshold, with the
  summary's seed, stream, unit and family size. The table must number its replicates
  from 0 without gaps or duplicates, and must agree with the per-cell counts in
  `composition_calibration_summary.json`. A truncated table is an error (#856).
- **The ledger.** It lists the studies that the shared basis keeps after the zero-total
  pair exclusion, computed from the core's count profiles. After integrated evidence
  runs, its recorded exclusion must match the ledger, with studies before equal to
  studies after plus studies lost (#814, #815, #844, #855, #856).

### Contrast populations and disease-oriented inputs

Select a population once when preparing the core. Use fresh destinations for the
core and every arm; the canonical checkout tables are not overwritten:

```bash
just rerun-core /absolute/path/disease-core \
  /absolute/path/full_dump.csv \
  /absolute/path/merged-kg_edges.tsv \
  /absolute/path/merged-kg_nodes.tsv \
  --contrast-population disease_vs_healthy_tier1_2_subject_controls

# Substitute the run.json printed by rerun-core:
just rerun-jed /absolute/path/disease-core/run-ID/run.json /absolute/path/disease-jed
just rerun-noel /absolute/path/disease-core/run-ID/run.json /absolute/path/disease-noel
just rerun-ilyas /absolute/path/disease-core/run-ID/run.json /absolute/path/disease-ilyas
just rerun-verify /absolute/path/disease-jed/arm_run.json
just rerun-verify /absolute/path/disease-noel/arm_run.json
just rerun-verify /absolute/path/disease-ilyas/arm_run.json
```

`just core-run --contrast-population ...` exposes the same selection through the
general workflow CLI. The optional positional source mode still works before the
flag, for example `fixture --contrast-population ...`; omitting it keeps the
verified pinned-source requirement.

`just rerun-core-548 OUTPUT RAW EDGES NODES [STRAIN_ROLLUP] [SOURCE_MODE]`
is a shorthand for the Tier 1+2 rule above. Its optional positional values
default to `phenotype` and `pinned`; it requires the four explicit paths and
parses with CI's just 1.39.0. The historical name describes a selection rule,
not an asserted study count. Use the printed `run-ID/run.json` for the arm
commands; no `run.json` is assumed directly under `OUTPUT`. Other core options
remain available through `rerun-core`.

| Population | Selection and direction |
| --- | --- |
| `all_paired` (default) | Preserve the existing unfiltered core, including unpaired rows, and original Group 1 versus Group 0 directions. Human pairing and other eligibility remain downstream rules; the profiles still keep 16S and shotgun experiments only (#742). The name does not assert that every ingested record is human or paired. |
| `disease_vs_healthy_tier1_2_subject_controls` | Paired human disease-versus-healthy classifications with subject controls and Tier 1 healthy/normal or Tier 2 condition-negative/screened comparisons. |
| `case_vs_control_subject` | Paired human disease-versus-healthy classifications with subject controls, including Tier 3 hospital/comorbid controls. |
| `disease_vs_healthy_oriented` | All paired human disease-versus-healthy classifications, including paired-tissue and within-disease comorbidity comparisons. |

The three non-default selections require both ingested signature directions and
a 16S or shotgun (`WMS`) sequencing type; an experiment that fails only the latter
is recorded with exclusion reason `sequencing_type` (#742).
They do not impose trait-total eligibility, a strong-evidence-only filter or a
treated-disease flag exclusion. Later analysis filters can reduce support further.
Tier 2 condition-negative and Tier 3 subject controls are not claims of general
health; the broad population is not a pure disease-versus-normal subject cohort.
Counts are measured from execution, never fixed at a historical 959-study total.

The tracked [subset graph](../workflows/bugsigdb_core_subset.yaml) retains the
original ingested `source_studies` and complete source exports, then publishes an
exact selected Study collection plus `contrast_selection.json`. The selector uses
the classifier's `read_experiment_records` and `classify` APIs (there is no
`classify_corpus` API at this revision), and applies `oriented_profiles` to the
selected direction identities. Reversed experiments swap increased/decreased
once. Original group names, definitions, sample sizes, signature IDs and repeated
taxon occurrences remain intact.

Canonical experiment, signature, reported-taxon, count-profile, ORA-profile and
coverage products all derive from that same selected collection. Their direction
is disease relative to the selected comparison. The trait matrix and feature
catalog still derive from the **full source population**, preserving the ORA
background and vocabulary. Subset statistics are recomputed; they are not a
post-filter of the historical discoveries.

The core manifest's LinkML class is `WorkflowRun`. Both it and `ArmRun` record
`contrast_population` and `direction_basis`; verification checks these against
the executed parameter, selection stage and upstream core. The selection audit
records inclusion/exclusion decisions, reversed IDs, source and output inventories,
raw-input fingerprint and classifier version/source fingerprint. Its validator
reconstructs the permitted projection and rejects missing, added or altered
records, taxa, metadata, directions and audit values.

Jed passes the core's `direction_basis` to the taxa-guild and profile heatmap
commands. The profile direction legend and paired increased-minus-decreased
colorbar name that basis explicitly (#842). The standalone profile command
requires `--direction-basis`; it labels the supplied profiles without reorienting
their values. `just trait-heatmaps` names the canonical Group 1 versus Group 0
basis, while verified subset arm plans use disease versus comparison.

The optional Jed taxa-coverage stage also consumes the verified core directly
(#1344, adapted from Jed Dongjin Kim-Ozaeta's #1219). Its command declares the
core count profiles, reported taxa, matrix, experiments, raw dump, KG edges and
nodes, and source identity. It checks the plan's population, direction and strain
scope against that core and writes `taxa_coverage/core_consumption.json` with
the tables, figures and provenance. It uses the source identity already bound
to the core, not a checkout download-provenance file. Human 16S/WMS filtering
and zero-trait and unpaired human profiles retain the coverage producer's rules.
Already oriented subset profiles are never classified or swapped a second time.

For explicit standalone selection, `create_taxa_coverage_histogram.py` accepts
`--contrast-population` and `--direction-basis`. Its `as_supplied` population
default preserves the previous standalone behavior. A requested subset uses
the shared population-table helper and the supplied profiles, experiment table
and raw dump; its source direction basis determines whether reversed contrasts
need swapping. Verified-core mode derives this information from the manifest.
The existing native composition, composition-denominator and contribution-input
loaders do not select a population from a filename or a checkout default.

All 522 files proposed for removal in #1219 stay tracked, and `.gitignore`
remains unchanged. [PR #1351](https://github.com/CultureBotAI/microbial-trait-profiling/pull/1351)
summarises the externally retained file/reference inventory and the separate
owner decision on file retirement and ignore-pattern adoption. The proposed
patterns also cover handwritten PD-cellulose Markdown; they are not limited
to generated figures and tables.

Noel's non-default workflow route uses an assessment adapter that requires a
verified core manifest and consumes its already oriented profiles directly.
It retains original raw classifications in its manifest and binds the exact
profile, experiment, raw-input and selection products from that core;
it does not reverse those profiles again. Hand-review counts are limited to
reviewed experiments inside the analysed population. This is classification
evidence, not physiological validation.

Run from the intended classifier revision. Selection does not repair classifier
rules, and verification uses the recorded classifier contract against the executing
implementation. After classifier changes, regenerate the subset core rather than
relabel an older manifest. Track 2 owns those rule changes and the final production
subset rerun.

The native trait screen, paired composition analysis, guild and Table 1 trait plots,
validation-evidence inventory, and ORA command accept `--core-run /absolute/path/run.json`. They obtain input paths
from the verified run and write a `core_consumption.json` binding (ORA places
it beside the report with the `.core_consumption.json` suffix). Conflicting
explicit input paths fail. Count and ORA profiles are not interchangeable.
The binding contains the run-manifest hash, product/artifact references, cohort,
feature policy and hashes of the downstream outputs.

Core consumers reject output paths that collide with their binding or coverage
sidecars, or overlap the immutable core run and source files. Directory-based
consumers require a dedicated analysis output directory; existing symlink or
hardlink aliases cannot redirect writes into protected artifacts.

Each binding also includes a checked annotation-coverage TSV for the consumer's
actual retained feature vocabulary. Thus a MediaDive-only taxon is recorded as
matched without retained annotations when the analysis excludes MediaDive.
This coverage describes the input cohort before analysis-specific pairing,
host/body-site restrictions or zero-total exclusions; those exclusions remain
in the analysis's own statistics and provenance.

```bash
just core-screen /absolute/path/run.json /absolute/path/screen
just core-composition /absolute/path/run.json /absolute/path/composition
just core-ora /absolute/path/run.json /absolute/path/ora
just core-ora /absolute/path/run.json /absolute/path/ora-depletion lower
just core-strata /absolute/path/run.json /absolute/path/strata
just core-verify-consumer /absolute/path/screen/core_consumption.json
```

`core-ora` writes `report.txt`, the selected `results.tsv`, the complete
`all_results.tsv`, and the report's consumer/coverage sidecars. Both tails use
global BH with q ≤ 0.001; enrichment requires fold ≥ 1.5 and depletion requires
fold ≤ 0.5. The complete export records the actual profile and taxa-matrix
SHA-256 values required by core-bound integrated evidence. Use a fresh output
directory when regenerating historical exports; adding fingerprints to an old
file does not establish that it was executed with those inputs.

`core-strata` binds human ORA profiles, experiments and the taxa matrix from the
verified core. It writes pooled, feces and feces-excluded partitions, complete
and selected ORA results, rankings, complete-trait summaries, density diagnostics
and sensitivity summaries. Its `core_consumption.json` inventories all these
products and the coverage sidecar; verify it with `just core-verify-consumer`.
The coverage describes the core input cohort before anatomical-site and
paired-profile eligibility restrictions. Extra analysis arguments, such as
`--site saliva`, follow the output directory. Explicit input overrides must
resolve to the bound core paths.

Partitioning rejects conflicting experiment body sites and missing experiment
keys before writing partitions. A present experiment with an unknown body site
still belongs to `feces_excluded`, which means "not identified as feces", not
"confirmed non-fecal". Identical metadata rows may be collapsed. The feces and
feces-excluded partitions are disjoint and together retain the pooled profiles.
Direct-path commands remain available without verified core provenance. This
standalone binding complements the owner rerun orchestration in #658 / PR #660.

### Regenerate historical body-site composition tables (#824)

The core-bound Jed arm and comparison stage write pooled statistics. They do
not regenerate the historical `trait_profile_paired_contrast_trait_stats_<site>.tsv`
tables. The rerun operator must run the following steps in order on the rebuilt
legacy full-corpus inputs:

```bash
just study-trait-profiles
just trait-heatmaps
just trait-profile-site-stats
```

The final step uses `data/derived/study_trait_profiles_wide.tsv`,
`data/derived/taxa_trait_matrix_columns.tsv`, and the heatmap producer's
`trait-visualization/study_trait_profile_paired_enrichment_metadata.tsv`.
It writes both pooled aliases (`trait_profile_paired_contrast_trait_stats.tsv`
and `trait_profile_paired_contrast_trait_stats_pooled.tsv`), the eligible site
tables, their manifest, and
`trait-visualization/trait-profile-investigation/stratified_stats_provenance.json`,
without rendering figures. Pooled and site tables are refreshed from the same
inputs in one invocation. Input overrides
(`--profiles`, `--pair-metadata`, `--trait-labels`, `--output-dir`) follow the
recipe name. For a separate population, rebuild its heatmap metadata from its
own profiles and use a separate output directory; do not mix full and subset
files.

The new heatmap metadata records SHA-256 identities for its profile and label
inputs (and its raw dump and studies inputs). The site-statistics step rejects
missing or mismatched profile/label bindings, absent profiles, and mismatched
study/experiment/direction identities. Metadata from before this change must
be rebuilt, even when its filenames match. The JSON inventories every consumed
file, the producer code, parameters, emitted tables, and the manifest. It is
explicitly `legacy_inputs_hashed_not_core_verified`: it does not establish a
verified core lineage or independently certify the strain-rollup scope.
Paths inside the checkout are repository-relative; external inputs are named
by basename and SHA-256, without publishing local directory prefixes. Selection
parameters from the heatmap producer, including the effective `--max-profiles`
and `--max-body-site-categories`, are copied into the record. Older bound metadata
without those columns is explicitly marked as unavailable. Scope remains
unverified until the upstream scope-record contract in #847 is available; a
retained-trait count is not evidence of scope.

These populations retain the historical heatmap's profile filters and grouped
`body_site_group` labels, including `Other`; they are not the pooled core cohort
or necessarily exact anatomical sites. The pooled tables use all matched pairs
selected by that heatmap metadata, while site tables use its eligible groups.
Default eligibility requires 50 matched
pairs per group, at least six annotated profiles per trait, at most 95% profile
support, and variable annotation fractions. Feces and feces-excluded partitions
retain their existing definitions. Native standardization, study averaging,
zero-total handling, and within-stratum BH correction remain unchanged.
`--min-stratified-pairs` overrides the site eligibility threshold only for this
recipe; it is rejected outside `--stratified-stats-only` rather than ignored.

The number and names of emitted site tables depend on eligibility. The manifest
is authoritative for the site groups in this invocation; the JSON also inventories
both refreshed pooled aliases. Existing historical statistics tables outside the
emitted output set, the condition and body-site summaries, and the infographic PNG
are listed with hashes under `not_regenerated` in the JSON. Schema version 1.2
distinguishes `existing_stratum_table_not_refreshed` from
`not_produced_by_site_stats_mode` (the summaries and figure). No record is
committed: a full render (`just trait-profile-investigation`) deletes
`trait-visualization/trait-profile-investigation/stratified_stats_provenance.json`,
because it rewrites the tables the record lists, so the schema 1.1 record from the
final rerun (#1004) was retired in the #2397 regeneration (#2432); each
`just trait-profile-site-stats` run writes a fresh record under schema version 1.2,
and nothing reads it. These files are not
covered by this record; their freshness depends on their own producing execution.
In particular, running full mode immediately before this step can produce fresh
summaries and a figure. The rerun PR must either regenerate each
intended table or figure or list these omissions explicitly; this implementation
PR does not regenerate tracked data.
The full infographic mode and pooled-only mode remove any previous site-stat
JSON before overwriting its bound tables, so that a later invocation cannot leave
an old success record beside newly computed tables. Regenerate the JSON with
`just trait-profile-site-stats` after those modes when a complete inventory is needed.

The shared `verify_consumer_record` API is the integration boundary for deck
builders such as PR #575: verify the input analysis binding before accepting
its results or figures. A legacy figure/deck manifest cannot acquire verified
core lineage merely because its filenames match new products. Rebuild its
analysis/figure producer using a verified core run first. Existing direct-path
analysis commands remain available for historical reproducibility; they do not
emit a verified core binding.

Preserve old provenance claims without endorsing them:

```bash
just core-import-legacy /absolute/path/old-provenance.yaml /absolute/path/legacy.json
just core-compare /absolute/path/run.json /absolute/path/old-derived \
  /absolute/path/comparison.json
```

The import uses the tracked `LegacyImportRecord` schema. It hashes the original
document and retains its claims as `imported_unverified`; nonexistent historical
commands and paths do not become execution records. No ignored figure schema is
needed to read or validate the new workflow's provenance.

The comparison matches typed numerical cells by IDs and qualified features,
reports added/removed rows and columns, and distinguishes MediaDive differences.
Even identical values do not establish a historical baseline's producer or
inputs. Comparison never overwrites baseline or current products.

## Additive per-trait evidence

`just three-test-table --comparison-run COMPARISON --output OUTPUT --scratch-dir SCRATCH`
reads a completed, verified comparison and its core and three arms. It exports
one row per retained trait, full-family study t/BY/BH and secondary signed-rank
results, native study votes, ORA enrichment preference, and the experiment/study
delta-z ledgers. Each test retains its own correction family; ORA is explicitly
uncalibrated and never determines a headline call.

Use fresh durable output and scratch directories, disjoint from the source
bundles and each other. Verify the complete record and replay the results with
`just three-test-verify --comparison-run COMPARISON --output OUTPUT --scratch-dir SCRATCH`.
Optional `--multiplicity-run` and `--label-support` inputs must be supplied again
on replay. Preserve the recorded producer commit and environment for verification.
See [the per-trait methods and output contract](../methods/three_test_table.md)
for weighting, support, native-estimate checks and the separate historical
reproduction command. Generated tables remain dependent on the chosen execution
basis; adding this code does not establish a completed historical reproduction.

## Additive presence and depth sensitivity

`just presence-depth-sensitivity --core-run RUN_JSON --output-dir OUTPUT` consumes
the verified count and binary ORA products in a new sidecar directory. It compares
annotation fractions, breadth-normalized binary fractions, and taxon prevalence
using the native directional screen, and raw versus binary focal composition
using the native paired-ratio test. Equal-study HC3 depth models, full-family
BY/BH, a distinct six-trait BH comparison, coverage/eligibility ledgers and
LinkML multiplicity records are emitted without changing an arm plan or output.
See [the methods](../methods/presence_depth_sensitivity.md) for the depth metric,
conditional estimand, denominators, missing-feature policy and provenance scope.
The `presence-depth-focal-export-v2` focal table aligns generic IDs with the full
family and names six-trait IDs explicitly. The methods also document how these
identities differ from historical unversioned exports; existing outputs are not
rewritten.

## Declared sensitivity runs

`just sensitivity-runs --three-test-run MANIFEST --three-test-sha256 SHA256
--comparison-run COMPARISON --family-size N --output OUTPUT` reads one pinned
completed three-test table and the verified comparison behind it. It first
rebuilds the released list counts, paired shifts, study t results and study
sign-test votes from the bound core products, and refuses to continue unless
they equal the release. It then writes one table and one run record for each
declared run: the two tests within the stool site and within all other sites,
the paired contrast after leaving out taxa reported above family or above genus
rank, and the paired contrast on comparisons in which both lists carry
annotations. In these runs every population is corrected over the whole retained
trait family, whose size the caller declares with `--family-size`. Two more runs
read a declared trait list within single stool conditions: `condition_left_out`
compares each condition with a direction re-estimated without it, for the
condition sets named with `--condition-set`, and `stool_conditions` reports
every harmonized stool condition with at least three studies.

The five runs above remain the default. Pass `--run lineage_exclusions`,
`--run regional_traits`, `--run joint_directions` or `--run oxygen_rules`
for the additional manuscript analyses. The first needs the archived lineage
scenarios from the bound arm. The last streams the bound knowledge graph and
checks all nine oxygen columns before applying alternative counting rules.
`--run corpus_ledger` writes the study, comparison and list counts of the
population by condition, body site and region, and runs no test.
`--run selection_flow` writes what each selection rule leaves of the export.
`--run oxygen_sources` traces the oxygen annotations of the stool carrier genera
to graph edges and compares stool with other sites under each counting rule.
`--run stool_heterogeneity` writes the spread of five declared traits between
stool conditions and the shifts their tests could detect, also without a test.
`--run trait_carriers` names the families and genera that carry each called trait
in stool and repeats the paired contrast without them. It reads the bound graph.
`--run site_variants` compares stool with other sites under every variant above.
`--run joint_null` compares the joint stool directions with two nulls.
`--run contrast_variants`, `--run list_sizes` and `--run enrichment_background` repeat
the contrast by sequencing type and as log ratios, measure the lists and change the
background of the enrichment calls.
`--run trait_lineage_recurrence` scores traits, families and genera on held-out stool
studies. It reads the bound graph.

Use a new durable output directory, disjoint from the source bundles. `--run
NAME` restricts the invocation to one declared run and can be repeated. See
[the methods](../methods/sensitivity_runs.md) for the gate, its tolerance, the
populations, the two z bases, the condition sets and the provenance each record
carries.

## Checks and maintenance

After a full-corpus rebuild of `data/derived` with phenotype strain rollup, run
`just taxa-coverage --strain-rollup phenotype` to
regenerate `trait-visualization/trait-profile-investigation/taxa-coverage/`
before rebuilding decks or plates that cite its tables and README (#820/#821).
The recipe consumes `bugsigdb_taxa.tsv`, `taxa_trait_matrix.tsv`,
`study_trait_profiles_wide.tsv` and `experiments.tsv`, plus the explicit taxonomy
edge input (default `data/kg-microbe/merged-kg_edges.tsv`). It filters profiles and
taxon occurrences to recorded `Homo sapiens` hosts sequenced by `16S` or `WMS`,
using the same experiment-selection function as the canonical profile builder.
Unrecognized signature directions and empty taxon IDs are skipped by the same
normalization rules. Pre-#742 metadata receives an explicit regeneration error.
The audit applies no
contrast-tier, pairing or orientation restriction. This is coverage of the
full canonical corpus, not coverage of a disease-vs-healthy subset.

`--strain-rollup` is required and accepts `off`, `phenotype` or `full`. Supply the
scope actually used upstream; identical paths or feature counts do not identify
it. For example, use `just taxa-coverage --strain-rollup off --matrix PATH
--profiles PATH --output-dir DIR` for an off-scope bundle (also supply its matching
taxa and experiment paths when different). The README and provenance record this
as `declared_unverified`: input hashes and count reconciliation bind the supplied
tables but do not verify the upstream rollup scope. Keep distinct scopes in
separate output directories; accepting `full` here does not authorize a full-scope
production rerun.

The generated README includes a shell-quoted regeneration command naming the
four consumed tables, taxonomy edges, declared scope, output directory and rendering mode. It
also preserves the KG sidecar path, any consumed raw-dump path and any explicit
vintage override; inferred header vintages remain inferred when replayed.
Run it from the repository root. Repo-local paths keep their lexical spelling,
including symlinks into shared data; external inputs retain their actual absolute
paths. This command reuses paths, so compare the provenance hashes if their
contents may have changed. Decompress committed profile archives before this
coverage command; direct gzip input remains the pre-existing limitation noted
in #970.

The audit reconciles profile counts with distinct signature taxa and the matrix;
missing experiment metadata, missing canonical profiles, missing matrix taxa,
duplicate keys and count disagreements fail before publication. Only reported
taxa from the selected corpus enter taxon totals. Trait vocabulary comes from
the profile table. Zero-trait profiles remain in audit tables; selected figure
panels explicitly show mapped profiles only. No mapped annotation is not
evidence of biological absence.

Zero-trait diagnoses use `--taxonomy-edges PATH` (#957), with the shared strict
KG edge parser and cycle-checking ancestor traversal. Only exact
`biolink:subclass_of` edges between valid NCBITaxon identifiers establish placement.
The complete file is parsed, including the known split-header and agent-field
encodings; the graph retains taxonomy edges only. Duplicate edges are counted
but deduplicated for traversal. Subclass edges from named NCBITaxon rank classes
(such as `NCBITaxon:biotype`) to `OBO:NCBITaxon#_taxonomic_rank` describe rank
vocabulary, not organism ancestry. They are skipped and counted separately as
`taxonomy_rank_class_edge_records_skipped` in the provenance parser audit (#1008).
Malformed NCBITaxon identifiers in organism ancestry edges and non-rank NCBITaxon subjects under OBO:NCBITaxon#_taxonomic_rank still fail. An input
without usable taxonomy edges fails, including a file containing only rank classes.
All selected reported taxa are checked before output publication: reachable
cycles and ancestry spanning multiple recognized roots fail; multiple paths to
one root are allowed. This is not a cycle audit of unrelated parts of the KG.

The top-zero table adds `taxonomy_group` (`bacteria`, `archaea`, `eukaryota`,
`viruses`, `unresolved`), `taxonomy_status` (`resolved_root`,
`not_in_taxonomy_edges`, `no_recognized_root_path`, `non_ncbi_identifier`) and
JSON `taxonomy_root_ids`. Roots are NCBITaxon:2, 2157, 2759 and 10239 respectively.
Missing edges do not establish a deleted/invalid taxon or bacterial placement.
Explicit unresolved labels and slash composites keep their distinct diagnosis
even when a domain is known; the placement fields preserve that domain evidence.
Eukaryotic and viral ancestry precedes Candidatus/cultivation name heuristics; the existing
`Non-Bacterial / Fungal Eukaryote` category is retained for consumer compatibility
and also includes non-fungal eukaryotes. `Non-Bacterial / Viral Taxon` is separate.
Generic labels `uncultured organism`, `unidentified`, `unclassified` and `unknown`
(case/whitespace normalized) receive `Unresolved Taxonomic Label`; actual slash
composites retain `Ambiguous Taxon / Bin Slash`. Missing placement receives
`Taxonomy Unresolved`, except for explicit unresolved labels/composites and
existing alias-review suggestions. Those suggestions never transfer ancestry
or annotations from a proposed alias. Candidatus and cultivation-related labels
remain review heuristics for resolved bacterial/archaeal taxa; missing annotations
alone do not prove rarity, novelty, cultivation status or biological absence.

Provenance records the taxonomy input hash, parser audit, classification policy,
recognized roots and parser/Graph implementation hashes. Its identity as the
matrix's producing KG is explicitly **not verified**. The input is rehashed before
the provenance record is published; this boundary check does not promise immunity
to transient edits restored between checks. Changing taxonomy can change diagnoses
without changing any population, matrix, profile or coverage count. Plates I and
VI already map all nine producer categories, including `Unresolved Taxonomic Label`,
`Taxonomy Unresolved` and `Non-Bacterial / Viral Taxon`, and reject an unknown
category (#920, #1009); the slide deck reads the category only to list TaxID alias
candidates. This change does not regenerate scientific outputs.

The recipe generates five TSVs, six PNG/SVG figure pairs, a data-derived README,
and `provenance.json` with input/output SHA-256 hashes, producer and lockfile
hashes, Git revision (`+dirty` when applicable), corpus/KG identity, explicit
population rules and exclusion counts. Paths are repository-relative, or
`external/<basename>` for supplied external inputs; content hashes identify the
bytes. `--bugsigdb-vintage` supplies a declared vintage; when omitted, the producer
reads the header of `--raw-dump`, whose default is the repository's
`data/raw/full_dump.csv`. Explicit derived inputs from another corpus do not
change that default: supply their matching raw dump or an explicit vintage to
avoid attributing the repository dump's date to them. The consumed raw dump is
hashed; the recorded vintage alone does not verify that it produced the derived
tables. Without a declaration or a readable vintage header, the provenance source
is `unavailable`; a missing default dump is not evidence of a vintage.
`--kg-provenance` supplies the KG download sidecar. Its release and source-file
claims are declared evidence, not proof of which KG built the matrix; the
consumed sidecar itself is hashed. These are standalone
execution provenance records, not verified core or arm manifests. Rerun them
after changing the profile population, matrix or strain-rollup scope; keep
different scope outputs in separate directories. Explicit `--taxa`, `--matrix`,
`--profiles`, `--experiments`, `--taxonomy-edges` and `--output-dir` arguments are supported.
`--tables-only --output-dir PATH` supports an isolated table audit; it refuses a
directory with existing figures so those cannot silently remain stale. The
profile-rank denominator column is now `pct_of_mapped_profiles`; the columns in
the rank and taxon-detail tables read by existing deck builders are preserved.
The README reports both all-annotation coverage (including MediaDive) and
non-MediaDive coverage, plus the numbers of taxa and profiles with MediaDive
annotations only. These are distinct quantities; a deck must name the one it
cites rather than treating them as interchangeable.
Empty rank rows are omitted from the exported rank table and README, avoiding
undefined `0/0` percentages in the plate consumer. Nonempty unrecognized ranks
remain in `other`. TaxID alias candidates require review, and higher-rank
annotations do not establish leaf-taxon traits; the companion Plate 6 update
(#864) must preserve those cautions. #820/#821 remain open until the coordinated
rerun regenerates and reviews the tracked outputs.

`just check` includes generated-model consistency, schema lint, graph checks,
and the offline pytest fixtures. CI also executes `just core-fixture` and saves
its run evidence. Tests cover mixed ranks, duplicate observations/source edges,
MediaDive-only and zero-annotation taxa, missing matrix matches, incomplete
pairs, nonhuman hosts, malformed counts, stale collections, changed inputs,
failed publication and consumer incompatibility.

The guild and Table 1 layout regressions render synthetic PNGs through Kaleido
and measure subtitle/header ink clearance. Each fixture asserts at least eight
distinct condition rows, avoiding Plotly's minimum plot-height behavior in a
one-row diagnostic. Their regression bounds are specific to these fixtures:
30 layout pixels for the guild fixtures and
70 for the Table 1 fixtures. The Table 1 fixture's single-line `Feces` header
accounts for its larger measured gap; the guild header wraps onto two lines.
The 70-pixel bound is tied to that site-name geometry. Adding a two-line note
within one entry may change clearance by at most 4 layout pixels. These bounds
are independent of the renderer's margin constants. This checks vertical
spacing, not overall figure design. Diagnostic recoloring includes both the
main title and Plotly's native `title.subtitle`, with a rendered two-line native
subtitle control. The retained `issue839_probe_guild_layout_mutants.py` records
each parameterized case separately: only call-phase failures of the named
clearance assertions count as detected mutations. Crashes, unrelated assertions,
setup/collection errors and missing cases invalidate the probe. Its inner pytest
runs disable the cache provider so deliberate failures do not change `--lf` or
`--ff` selections. It requires local Chrome/Chromium, available
through `just get-chrome` if needed; it does not read production analysis tables.

Change schema first, regenerate with `just gen-pydantic`, update the executable
specification, and run `just workflow-describe` to refresh the product table.
Change the workflow version when its scientific contract changes. Do not edit
run manifests to make an old result pass a new contract.
