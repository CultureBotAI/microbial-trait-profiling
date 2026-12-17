# Gram-stain directional Sankey

Figures: `gram_positive_inc_sankey.png`, `gram_positive_dec_sankey.png`,
`gram_negative_inc_sankey.png`, `gram_negative_dec_sankey.png`, with the edge table
`gram_sankey_edges.tsv`, `gram_sankey_summary.json` and `corpus_identity.json`, which
records the profile and experiment table hashes. Produced by
`src/mtp/gram_sankey.py`, driven by `just gram-sankey`, written to
`data/derived/gram_sankey/` (#147, #223). `scripts/create_gram_sankey.py --core-run
<run.json>` reads the same three inputs from a verified core run instead and writes
`core_consumption.json` beside the outputs.

Interpret all outputs using the [shared guide](biological_interpretation.md). The
figures show trait-annotation shares of reported taxa, not abundance, cell density or
cell-wall chemistry measured in samples. `inc`/`dec` are curated comparison
directions; they are not verified as disease versus control (#188).

## Input corpus

The corpus is the one the oxygen guild figure reads
([`guild_condition_body_site_heatmap.md`](guild_condition_body_site_heatmap.md)):
`study_trait_profiles_wide.tsv` from `just study-trait-profiles`, which keeps human
hosts and 16S and shotgun (WMS) experiments only (#742), joined to `experiments.tsv`
for condition and body site. `load_profiles` keeps experiments carrying both an
increased and a decreased profile and removes MediaDive growth-medium columns before
any total is computed. Experiments with a zero retained-annotation total on a side are
removed whole (`drop_zero_total_pairs`), as are experiments with no condition or body
site. Condition aliases (`condition_aliases.tsv`) are harmonized, and HIV-labeled
records are restricted to source-supported direct HIV-versus-control experiments with
qualifying signatures in both directions (`hiv_contrast_audit.tsv`;
[HIV contrast definitions](condition_harmonization.md)), while every other condition
retains all its contrasts (#2605, #2675, #2743). The two classes are METPO:1000698
(gram positive) and METPO:1000699 (gram negative), each a single-term group in
`GRAM_GUILDS`.

## Quantity

Gram positive and gram negative are near exhaustive and near equal across KG-Microbe,
so raw per-direction hit counts mirror each other by construction (#132). The unit is
therefore a paired contrast: for one study within one condition and body site, its mean
increased gram-class fraction minus its mean decreased fraction, averaged within the
study first through the guild figure's paired helper, which refuses a study whose
increased and decreased profile counts differ. Within one flow a study votes once, so
each sign test's n is a count of distinct studies (#133). A study that spans several
conditions or body sites contributes one unit to each, so flows are dependent with each
other through shared studies.

The contrast does not remove the mirror; it moves it one level up. Each gram-negative
diagram largely mirrors a gram-positive one, and the four figures are not four
independent readouts. `gram_sankey_summary.json` reports the agreement directly as
`complementarity`.

## Tests

A test needs at least `min_studies` (default 3) informative studies. The rule reads
support only and is fixed before testing.

- **Sign test per flow.** For each gram class and each condition -> body site flow with
  at least three non-tied studies, an exact two-sided binomial test of studies up
  against studies down. Family `gram_sankey_flow_sign:<gram class>` (registry
  `mt-supp-gram-sankey-flow-sign`): the tested flows of one gram class. The families are
  per class rather than pooled because each class is a separate question drawn in its own
  figures, and because the two classes are near-complementary shares of one denominator:
  pooling them would count nearly the same evidence twice.
- **McNemar per condition and body site.** For each condition and body site with at
  least three studies whose two gram contrasts have opposite signs, an exact McNemar
  test (`guild_maps.exact_mcnemar_p`, the test the guild figure applies to aerobes
  against anaerobes). Family `gram_sankey_site_mcnemar` (registry
  `mt-supp-gram-sankey-site-mcnemar`).

Both families report BH q (primary, threshold q <= 0.05) and BY q beside it. Every row
of the edge table carries its family id, the selected family size, the unfiltered
inventory size, the procedure and the threshold (methods/multiple_testing_policy.md R1,
R6). The McNemar result belongs to the condition and body site, so both gram rows of a site
repeat it; count it once per site. Flows and sites below the support rule are written with blank p and q and are
outside the family.

## Figures

A flow is drawn once, in the direction most of its studies take, with link width equal to
the absolute study-count difference `|up - down|` (`up - down` on net-increased panels,
`down - up` on net-decreased panels), so both a 6-up/5-down split and a 5-up/6-down split
are one study wide (#2745). Untested flows and even splits are not drawn. A flow passing
its sign test is drawn dark and the rest faded. Each panel's subtitle reports how many
displayed flows in that direction pass BH alongside the pass count and tested size of the
full gram-class sign-test family, so a panel with zero passing flows never claims that no
flow passes in the opposite direction (#2745). When no displayed flow passes, every link
in that panel is faded and the subtitle states that the panel shows study-count lean
rather than tested shifts. Outputs are staged in a sibling folder and promoted atomically,
removing any obsolete generator-owned figure files not emitted by the current run while
recording the written figure list in both `gram_sankey_summary.json` and
`corpus_identity.json` (#2744).

## Results on the committed corpus

Run against the committed `phenotype`-scope `study_trait_profiles_wide.tsv.gz`
(decompressed sha256 `dd20b920…e0a661ba2`, BugSigDB 2026-04-24_00:41_UTC, KG-Microbe
20260120) and `experiments.tsv` (sha256 `16271237…1328e06`), with `min_studies` 3.
These numbers describe that run; rerun the recipe for current values.

- 2,257 paired experiments across 932 studies; 43 removed for a zero total on a side
  (leaving 2,214 experiments across 923 studies); 19 HIV experiments excluded outside
  source-supported direct HIV-versus-control paired contrasts, leaving 2,195 paired
  experiments across 916 studies. Those 916 studies give 1,186 study-within-site units
  over 672 harmonized condition and body-site pairs. 165 studies appear in more than one
  pair.
- The two classes shift in opposite directions in 929 units, the same direction in
  245, and at least one is tied in 12.
- 85 flows per gram class meet the support rule (73 drawn for gram positive, 77 for
  gram negative). **No flow passes its sign test.** The smallest BH q is 0.32: taxa
  annotated as gram negative were reported increased in 22 colorectal cancer feces
  studies and decreased in 6 (nominal p 0.0037). One of 170 tested flows has a nominal p
  below 0.05.
- 63 harmonized condition and body-site pairs meet the McNemar support rule. **None
  passes.** The smallest BH q is 0.45 (colorectal cancer, feces: 4 studies gram positive
  up and gram negative down, 17 the reverse; nominal p 0.0072).

These results match the earlier, unmerged implementation (#148) in direction and
size, though that version ran before the corpus was narrowed to 16S and shotgun
experiments and before HIV condition harmonization (#2605, #2675), so its counts differ.
