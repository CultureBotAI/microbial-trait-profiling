# Methods

Prose descriptions of how each result in this repository was produced, written so
that the text can be used directly in the Methods section of the paper. Each file
names the script that produced the figure, the `just` recipe that runs it, and the
BugSigDB vintage the numbers came from.

| Figure | Produced by | Recipe | Methods |
| --- | --- | --- | --- |
| `guild_condition_body_site_heatmap.png` | `src/mtp/guild_maps.py` | `just guild-maps` | [`guild_condition_body_site_heatmap.md`](guild_condition_body_site_heatmap.md) |
| `table1_traits_condition_body_site_heatmap.png`, with evidence marks from `src/mtp/table1_evidence.py` (tables `table1_traits_cell_support.tsv`, `table1_traits_composition_contrasts.tsv`, `table1_traits_composition_screen.tsv`, `table1_traits_evidence_provenance.json`) | `src/mtp/table1_trait_maps.py` | `just table1-trait-maps` | [`table1_trait_condition_body_site_maps.md`](table1_trait_condition_body_site_maps.md) |
| `table1_traits_first_last_body_site_panels.png` | `src/mtp/table1_trait_maps.py` | `just table1-trait-maps` | [`table1_trait_condition_body_site_maps.md`](table1_trait_condition_body_site_maps.md) |
| `table1_traits_direction_shift.png` | `src/mtp/table1_trait_maps.py` | `just table1-trait-maps` | [`table1_trait_condition_body_site_maps.md`](table1_trait_condition_body_site_maps.md) |
| `gram_{positive,negative}_{inc,dec}_sankey.png`, `gram_sankey_edges.tsv`, `gram_sankey_summary.json`, `corpus_identity.json` | `src/mtp/gram_sankey.py` | `just gram-sankey` | [`gram_stain_sankey.md`](gram_stain_sankey.md) |
| `table1_map_<name>.png`, `.svg` (the review deck's slide versions) | `src/mtp/table1_map_slides.py` | `just table1-map-slides` | [`table1_trait_condition_body_site_maps.md`](table1_trait_condition_body_site_maps.md#slide-versions-of-the-maps) |
| Matched-corpus Table 1-trait analog source contributions and genus/family influence TSVs | `src/mtp/taxon_contributions.py` | `just table1-taxon-influence` | [`table1_taxon_influence.md`](table1_taxon_influence.md); [measured results and cross-scale interpretation flags](table1_taxon_influence_results.md) |
| Additional lineage exclusions, removed annotation mass and study omissions (no figure) | `src/mtp/influence_extension.py` | `just table1-influence-extension` | [`table1_influence_extension.md`](table1_influence_extension.md) |
| `trait_direction_screen.tsv` (no figure) | `src/mtp/trait_screen.py` | `just trait-direction-screen` | [`trait_direction_screen.md`](trait_direction_screen.md) |
| `oxygen_coenrichment_report.md`, `null_comparison.tsv`, `by_depth_quartile.tsv` (no figure) | `src/mtp/oxygen_coenrichment.py` | `just oxygen-coenrichment` | [`oxygen_coenrichment.md`](oxygen_coenrichment.md) |
| `trait_coupling_loto_matrix.tsv`, `trait_coupling_lco_summary.tsv`, `trait_coupling_report.txt` (no figure) | `src/mtp/coupling.py` | `just audit-trait-coupling` | [`trait_coupling_sensitivity.md`](trait_coupling_sensitivity.md) |
| Five standard runs plus optional `lineage_exclusions`, `regional_traits`, `joint_directions`, `oxygen_rules` and `corpus_ledger`, each with a TSV and a JSON run record | `src/mtp/sensitivity_runs/` | `just sensitivity-runs` | [`sensitivity_runs.md`](sensitivity_runs.md) |

Figures write to `data/derived/guild_maps/`, `data/derived/table1_traits/` and
`data/derived/gram_sankey/` alongside the tab-separated tables backing them, so
every number quoted in a methods file can be checked without measuring pixels. Those outputs are
gitignored and are meant to be regenerated from the recipe rather than committed.
PNG export needs a headless Chrome (kaleido 1.x); run `just get-chrome` once —
it fetches a version-pinned Chrome for Testing build (~170 MB) that kaleido
then prefers over a system Chrome, which is what makes the renders reproducible.

[`integrated_evidence.md`](integrated_evidence.md) documents
`just integrated-evidence`: the shared result contract in which every method keeps its
own row, family, units and states, with nothing pooled across methods and every absent
input recorded as a state rather than a blank.

[`three_arm_statistics.md`](three_arm_statistics.md) is not about one figure. It
records how the three analyses built on `study_trait_profiles_wide.tsv` differ,
and defines the shared corpus, paired quantities and evidence levels required
before choosing comparison thresholds or ranking scores. It also explains why
the native p-values are not on comparable scales.

[`multiple_testing_policy.md`](multiple_testing_policy.md) is the project-wide
multiple-testing policy: every reported q names its family, size and procedure, every
uncorrected p is labelled nominal, and every correction family is registered in
[`multiple_testing_families.yaml`](multiple_testing_families.yaml), which a test keeps
in step with the code.

[`multiple_testing.md`](multiple_testing.md) documents the additive full-family
BY/BH policy, explicit hypothesis inventories and v1.1 scientific coordinates,
reserved untestable members, and provenance replay. It leaves native arm calls
unchanged and does not remove data-driven selection bias.

[`contrast_orientation.md`](contrast_orientation.md) documents
`just contrast-orientation`: what each BugSigDB experiment compares, which way its
direction points, the disease-versus-healthy population with its review, and the
six Table 1 directions and 15 ratios on that population beside the historical corpus.

[`condition_harmonization.md`](condition_harmonization.md) documents which BugSigDB labels
name HIV infection, what each of their experiments compares, and which of them count in
the HIV condition stratum.

[`table1_paired_log_ratios.md`](table1_paired_log_ratios.md) documents
`just table1-compositional-stats`: paired log-ratio direction tests for all 15
Table 1-trait pairs as a matched-corpus analog, with explicit references, zero exclusions, study-level
coverage, and a separate correction family. It emits statistics and a Markdown
report without rendering figures.

[`calibration.md`](calibration.md) documents `just calibration-report`: what the
directional tests do when their own nulls are true, their power against a declared
injected effect, and what selecting traits on the data costs, against criteria fixed
in [`calibration_protocol.json`](calibration_protocol.json). That protocol is on its
second version; every amendment, what prompted it and what was already known when it
was made are recorded in its `amendments` array rather than edited in quietly.
`just calibration-flip-assignments` writes only the shared flip-assignment table the
other two arms would need to be measured on the same null (#263).
[`calibration_screen.md`](calibration_screen.md) documents
`just calibration-screen`: the full-trait directional screen (317 traits under `off`
in the run it documents; 342 under `phenotype`) run under that same
study-flip null, counting the traits each correction calls when nothing is there.

[`calibration_composition.md`](calibration_composition.md) documents
`just calibrate-composition`: the paired composition arm calibrated against the
shared study-flip complete null (#263), measuring empirical Type I error control,
family-wise error rates, and Table 1 canonical trait calibration.

[`table1_log_ratio_validation.md`](table1_log_ratio_validation.md) records the
pinned-corpus rerun of all 15 ratios alongside the original six fraction
directions as a matched-corpus Table 1-trait analog sensitivity analysis (not a
reproduction of the published Table 1 baseline), including study coverage,
uncertainty and interpretation limits.

[`table1_log_ratio_sensitivity.md`](table1_log_ratio_sensitivity.md) documents
`just table1-log-ratio-sensitivity`: predeclared scenarios separating population,
estimand, reference, stratum and single-study effects on the 15 ratios, with the
protocol in [`table1_log_ratio_sensitivity_protocol.json`](table1_log_ratio_sensitivity_protocol.json).

[`cellulose_decr.md`](cellulose_decr.md) documents `just cellulose-decr` and
`just cellulose-decr-figures`, which build `data/analysis/cellulose_decr/`. That
analysis covers feces-decreased taxa annotated with cellulose catabolic process
in Parkinson's disease, HIV infection and colorectal cancer:

- their overlap across the three conditions, tested against six null models
  (U1–U6) and compared with a within-condition reference;
- the direction of the cellulose annotation shift at experiment and study level,
  under exact and synonym condition labels.

Its tables are committed and its figures are regenerated. The code is the
`mtp.cellulose_decr` package (`src/mtp/cellulose_decr/`).

[`cellulose_decr_selection_scan.md`](cellulose_decr_selection_scan.md) declares the
selection scan of #835: the same overlap statistics and U6 null for every triple of
eligible conditions and the top decreasing traits, with the rule fixed in
[`cellulose_decr_selection_scan_protocol.json`](cellulose_decr_selection_scan_protocol.json)
before any run on real data. Protocol v2,
[`cellulose_decr_selection_scan_protocol_v2.json`](cellulose_decr_selection_scan_protocol_v2.json),
amends it after the results of both scopes had been seen: phenotype is the primary
strain-rollup scope and off the declared sensitivity. Because that is a post-results choice
of primary scope, the two are always reported side by side (#1050).

[`study_split_selection.md`](study_split_selection.md) documents the additive
whole-study training/held-out assessment of those exploratory selections. Its
[`protocol`](study_split_selection_protocol.json) reserves both overlap statistics
in a full BY/BH family per split, retains untestable and empty selections, and
reports repeated-split stability descriptively rather than as independent replication.

The selected-figure slide deck in `data/derived/figure_review_2026-09-21/` is built
by `scripts/build_slide_deck.py` (`just figure-review-deck`), which places the
methods and Tufte plates drawn by `scripts/generate_tufte_plates.py`
(`just figure-review-plates`). The figure provenance YAML it starts from is written by
`src/mtp/figure_provenance.py` (`just figure-provenance <input root>`) from the input
root's tables: corpus counts, hashed data artifacts with row counts, three-arm rows and
statistical results with family sizes from the data (#2594). It records the deck's pinned
commit, so it is written again whenever that pin moves (#2621). A result is linked to every
figure that reads its source table, whichever rows the figure shows (#2620). The deck
refuses a YAML whose commit, date, hashes, counts or statistics disagree with those tables,
adds the figure records, validates the result against
`schema/figure_provenance_schema.yaml` and prints the PDF with headless Chrome
(`just html-to-pdf`). The deck, its assets, the plates and the provenance YAML are
gitignored local outputs, and the builder reads gitignored inputs as well (the
earlier deck manifests and figures under `data/derived/`), so a fresh clone cannot
rebuild the deck (#573). Each slide shows the SVG its generator drew beside the
figure's PNG, or else the PNG; the September decks' `svg_sources/` copies are not used,
because no rerun redraws them (#661). Both builders write to the checkout that holds
them, whatever `--input-root` points at, and the deck reads the plates and the
cellulose_decr figures from that checkout too; everything else comes from the input root.
They refuse to replace an existing deck or plates without `--overwrite`; there is no other
copy, so back up `slides/`, `provenance/` and `data/derived/tufte_plates/` first. The
Table 1 numbers the cover, the plates and their slides quote are read from
`data/derived/contrast_orientation/disease_control_comparison.tsv` and the tables behind
each figure, so they follow the contrast classifier of the rerun (#579, #606). So are
Arm 2's tests and calls (the ORA tables' headers), the oxygen-guild McNemar test
(`guild_aerobe_anaerobe_correlation.tsv`), the screened sign test's rejection rate
(`calibration_criteria.tsv`, refused below its replicate budget), Plate V's PD split, Plate
II's stratum sizes and Plate VII's counts (#680, #683, #704). The fraction sign tests are
quoted with the studies left after the zero-total exclusion, the log-ratios with each
population's studies, since their eligibility is decided pair by pair.

The slides are stamped with the rerun revision (`COMMIT` in the builder, `RERUN_COMMIT` in
the plate script, which a test keeps equal) and link their committed files at it. Before
writing anything, `just figure-review-deck` checks each linked figure and evidence table,
each committed table the slide text quotes, each plate's recorded inputs and the
cellulose_decr tables against the revision their slides cite, using `git ls-tree` listings
the recipe writes. It refuses when a file differs. `--allow-unverified` builds a review
deck instead: the files that differ are not linked, their slides say so, and the cover and
every stamp read "review build" (#637). Slides whose code was never merged into main
(closed PR #315's) link that code at the pull request's head commit, and their stamp reads
"not rerun on main" (#614). Five Table 1 map slides show the maps `just table1-map-slides`
draws for the slide's shape from the tables of `just table1-trait-maps`, so run both before a
build (#2637); the direction-shift slide shows `just table1-trait-maps`'s own figure. Their
text is read from the tables; PR #173's maps and the PR #148 / #315 figures the paper does not cite have left the
deck (#2596). The build also stops, or with
`--allow-unverified` names the reason as a review build, when the plates' record lacks a
count the slides quote (#682) or the cellulose_decr tables were built on another contrast
classifier than the Table 1 tables (#679).
Gitignored figures cannot be checked against a revision; the provenance records their
SHA-256. The check reads the local repository, so push the commits that drew the plates and
cellulose figures before sharing a deck: the slides link them on GitHub. The provenance folder's `figure_provenance_and_results.json`,
`figures_manifest.tsv` and `figure_statistical_results.tsv` have no generator and are not
updated by a rebuild (#639).

To build into other folders, set them as
`just deck_slides=DIR deck_provenance=DIR figure-review-deck`, so the validation, PDF and
copy steps use them too; the recipe ends by writing `deck_build_status.json`.

The [GPT Rosalind discussion and review](../docs/rosalind-six-trait-interpretation.md)
archives proposed biological explanations for the six traits, with a separate
evidence review and assigned follow-up issues. It records hypotheses to evaluate;
it is not an approved Results or Discussion section.
The [second exchange](../docs/rosalind-six-trait-interpretation-response-2.md)
preserves the follow-up questions and Rosalind's revised response, including its
prediction and discriminating-evidence tables. It is archived without a separate
evidence review.

[`validation_feasibility.md`](validation_feasibility.md) documents
`just validation-evidence`: what measured inflammation, SCFA, redox, exposure and
covariate evidence is reachable, which BugSigDB experiments are stratified by a
measured marker, what the SCFA-related annotations actually assert, which external
cohorts overlap the discovery corpus, and the protocol a real validation would need.

[`biological_interpretation.md`](biological_interpretation.md) specifies project-wide
biological interpretation standards, distinguishing organism trait annotation from in vivo
metabolic flux, formalizing the 4 meanings of direction, providing defensible wording
rules and caption contracts, and illustrating them with worked examples.

[`biological_interpretation_audit.md`](biological_interpretation_audit.md) audits all
claims across methods, protocols, and documentation against these standards (findings
C01–C11, P01–P10, R01–R09, G01–G13), recording resolution status for each finding.

[`table1_trait_semantics_audit.md`](../docs/table1_trait_semantics_audit.md) documents
the semantic scope, source ontology mappings, approved vocabulary, and unverified
inferences for each of the six Table 1 traits.

[`coassertion_audit.md`](coassertion_audit.md) defines the scope-specific KG
node and strain co-assertion census, the generated count-bearing methods table,
and the proposed oxygen-guild carrier-exclusion sensitivity. It distinguishes
annotation unions from physiological contradiction; final counts and the
resolution decision remain pending under #846.
