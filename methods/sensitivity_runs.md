# Declared sensitivity runs of the paired contrast and the study sign test

Issue #2952 asks for one declared, run-bound recipe for sensitivity runs that
until now existed only outside this repository. Issue #2953 adds four more. This
page covers the common verification step, five default runs and four opt-in
analyses. Issue #2979 adds an opt-in ledger of the counts those runs rest on and
the flow of the study selection, and issue #2980 an opt-in trace of oxygen annotations to their sources. Issue #2981
adds an opt-in summary of the spread between stool conditions. Issue #2983
adds an opt-in run on the lineages that carry each trait, and issue #2982 an opt-in
table of stool against other sites under every variant.
The default selection is unchanged.

- `site_strata`, `reported_rank` and `complete_pairs` (#2952 runs 1 to 3)
  restrict or rebuild the population of one completed `three-test-per-trait-v1`
  bundle and repeat the study-level tests on it for the whole trait family.
- `condition_left_out` (#2952 run 4) and `stool_conditions` (#2953 run 2) read a
  declared trait list within single stool conditions.
- `lineage_exclusions` (#2952 run 5) replays the taxon exclusions.
- `regional_traits`, `joint_directions` and `oxygen_rules` (#2953 runs 1, 3
  and 4) examine differences among regions, combinations of directions in
  stool studies and sensitivity to the rules for counting annotations.
- `corpus_ledger` (#2979) counts the studies, comparisons and lists of the
  population by condition, body site and region. It runs no test.
- `selection_flow` (#2979) counts what each selection rule leaves of the
  BugSigDB export. It runs no test.
- `oxygen_sources` (#2980) traces oxygen annotations of selected taxa to their
  source records and compares stool with other sites under each counting rule.
- `stool_heterogeneity` (#2981) summarizes how much a short declared trait list
  varies between stool conditions and what the condition tests could detect. It
  runs no test.
- `trait_carriers` (#2983) names the families and genera that carry each called
  trait in the stool lists and repeats the paired contrast without them.
- `site_variants` (#2982) puts all sites, stool and the other sites side by side
  under every analysis variant, for five traits.
- `joint_null` (#3017) compares the joint directions with two nulls.
- `contrast_variants`, `list_sizes` and `enrichment_background` (#3018) cover
  sequencing type, short lists, a log-ratio transform, sign flips, identical traits,
  the sizes of the lists and the background of the enrichment calls.
- `trait_lineage_recurrence` (#3016) compares how well traits, families and genera
  repeat across stool studies.

Delta-z compares the shares of trait annotations among taxa reported increased
and among taxa reported decreased. It is a standardized annotation contrast.
It is not a measured change in physiological activity, and a sensitivity run
says how that contrast depends on a population or an input rule, nothing more.
The parent quantities are defined in [`three_test_table.md`](three_test_table.md).

## Inputs and binding

The inputs are a completed three-test bundle, the SHA-256 of its manifest
supplied by the caller, and the verified comparison it was built from. The
completed-table reader checks the manifest hash, the bundle inventory, the
recorded producer and the parent contracts, and verifies the comparison, the
core and the arms.

Four file products of the verified core are then read: the count profiles, the
experiments table, the reported taxa and the taxon trait matrix. Each is read
once. The bytes consumed must carry the digest the core records and must be
listed among the inputs of the pinned parent. A product that fails either check
refuses the run. The body site, the recorded condition and the two group names
of each comparison come from the experiments table.

A list is one direction of one comparison: the taxa reported increased, or the
taxa reported decreased. A comparison is one `(study_id, experiment_id)` pair
that has both lists. The population is the parent's: human comparisons with
both lists.

The caller also declares the size of the correction family with
`--family-size`. It must equal the number of retained traits of the bound run
and the family size the parent records. The family is every retained trait of
the bound run, in the parent's order. The run record stores its size and the
hash of its ordered trait identifiers.

## The gate

No run is computed until the released tables have been rebuilt from the bound
sources with the same functions the sensitivity populations use. The rebuild
must equal the release in four respects.

1. **List counts.** Summing the matrix rows of each list's distinct reported
   taxa must give back every count of the bound count profiles. A reported
   taxon absent from the matrix contributes nothing, as in the core.
2. **Paired shifts.** The per-comparison Delta-z, the per-study means and the
   per-trait mean of the study means must equal the parent's two ledgers and
   its evidence table. The numbers of input lists, paired lists, zero-total
   lists, comparisons and studies must equal the parent's.
3. **Study t test.** The test status, the p-value and the BY and BH values of
   every trait must equal the parent's.
4. **Study sign test.** The numbers of studies voting up, down and tied, the
   test status, the p-value and the BY and BH values of every trait must equal
   the parent's. The sign test and the paired contrast must also cover the same
   comparisons.

Counts, votes, statuses and trait order are compared exactly. Floating-point
values are compared within a declared tolerance: relative `1e-10` or absolute
`1e-12` for shifts and their means, and relative `1e-10` with no absolute
allowance for probabilities and adjusted values. A value missing on one side
only is a difference. The tolerance absorbs arithmetic differences between
library builds; the record stores the largest absolute difference seen in each
check. Any difference raises an error that names the check and the first
differing value, and nothing is written.

The parent stores the sign-test probabilities and adjusted values as the native
screen exported them, at six significant digits. The rebuilt values are
therefore rounded with the screen's own cell formatter before they are
compared, and the record says so for those three checks. The votes behind them
are compared exactly.

Each statistic is rebuilt under its own population rule. The paired contrast
keeps a list with no retained annotation as a zero share. The sign test leaves
out a comparison with such a list. The gate therefore also shows that the
functions used for every sensitivity population reproduce the release when
applied to the whole population.

## Tests and the correction family

**Paired contrast.** For the lists supplied, compute each list's share of
every retained trait among all its retained annotations, take
`log1p(1000 * share)`, and standardize each trait across those lists with the
population standard deviation. A trait whose standard deviation is at most
`1e-12` gets z scores of zero. The comparison value is the increased list's z
score minus the decreased list's. Study values are equal-weight means of a
study's comparisons. The test is a two-sided one-sample t test of the study
values against zero. A trait is untestable with fewer than two studies or with
a standard deviation of the study values of at most `1e-12`.

**Study sign test.** This is the native directional screen. Comparisons with a
zero-total list are left out. Each study votes once per trait by the sign of
its mean difference in raw shares, and the two-sided exact binomial test uses
the studies that are not tied.

**Welch test.** A two-sided unequal-variance t test of two disjoint sets of
study values. A trait is untestable when either set has fewer than two studies
or when neither set varies.

In `site_strata`, `reported_rank` and `complete_pairs` every test is corrected
over the whole declared family in every population. The two condition runs read a
short declared trait list; their corrections are described with them.
An untestable trait keeps its slot at p = 1 inside the correction, and its
probability and adjusted values are written missing. BY is the primary
procedure and BH is written beside it. The family size never shrinks to the
traits that happen to be testable in a stratum.

One family is one population, z basis and test. The registry
[`multiple_testing_families.yaml`](multiple_testing_families.yaml) declares
them as `mt-sensitivity-runs-study-t`, `mt-sensitivity-runs-study-sign` and
`mt-sensitivity-runs-site-welch`; each run record names the ones it uses. The
family size is written in the `family_size` column. The default threshold of
the [policy](multiple_testing_policy.md) applies, BY q at most 0.05; the tables
carry q values and no call column. No correction is made across populations,
and a q value of one population is not compared with the released q value of
the same trait as if both came from one family.

## Z bases

Two bases are reported where both are defined.

- `all_lists`: the per-comparison Delta-z of the gate-checked whole population.
  Only the set of comparisons entering the study means changes.
- `population_lists`: z scores refitted on exactly the lists of the comparisons
  kept. The standardization and the set of comparisons both change.

The sign test uses raw shares and has no z basis (`not_used`). The two condition
runs use `all_lists` only.

For one fixed set of comparisons the two bases give the same t statistic,
p-value and adjusted values for every trait. Refitting divides all of a
trait's comparison values by one positive number, the trait's standard
deviation across the lists of the population in place of across all lists, and
a one-sample t statistic does not change under such a rescaling. The bases
differ in the reported mean shift and its standard deviation, which are in
units of the standard deviation of the lists they were fitted on. A trait that
does not vary across the lists of the population has a shift of zero under both
bases.

## Run `site_strata`

Comparisons are split by `experiments.body_site`. The `feces` stratum holds the
comparisons whose value is exactly `Feces`; the `other` stratum holds every
other comparison, including multi-site values that contain the word. A case or
whitespace variant of `Feces` refuses the run. The strata are checked to be
disjoint by comparison and to cover the population exactly once.

Within each stratum the table reports the paired contrast under both z bases
and the study sign test. A study can have comparisons in both strata; the
record states how many do. The Welch test compares the `all_lists` study values
of studies whose comparisons all lie in `feces` with those of studies whose
comparisons all lie in `other`. Studies with comparisons in both strata are
left out of the Welch test, so the two sets share no study. The refitted basis
is not used for the Welch test because the two strata would then be
standardized on different scales.

## Run `reported_rank`

Each reported taxon carries the rank it was reported at. The declared ladder
runs from broadest to narrowest: superkingdom, phylum, class, order, family,
genus, species, subspecies, strain, isolate. A reported rank outside the
ladder, including a blank, refuses the run.

Two floors are applied separately. `family_or_below` keeps taxa reported at
family rank or narrower. `genus_or_below` keeps taxa reported at genus rank or
narrower. List counts are rebuilt from the kept taxa only. A comparison stays
only if both of its lists keep at least one retained annotation. The z scores
are refitted on the lists of the comparisons kept, and the paired contrast is
tested on them. Only the `population_lists` basis is defined here, because the
list counts themselves change.

This filter acts on the rank at which a taxon was reported. Annotations that a
narrow taxon inherits through the taxonomy are unchanged.

## Run `complete_pairs`

Comparisons in which either list has no retained annotation are left out. The
paired contrast is reported on the remaining comparisons under both z bases.
The released paired contrast keeps those lists as zero shares, so this run
shows how much that rule matters. The sign test already leaves those
comparisons out and is not repeated.

## Stool conditions

`condition_left_out` and `stool_conditions` group comparisons by condition. The
groups are the paired strata of
[`condition_harmonization.md`](condition_harmonization.md): recorded names that
mean the same condition are joined, and a condition whose comparisons were
audited keeps only the comparisons of the scope that page declares. A
comparison without a recorded condition belongs to no group but stays in every
reference population. Within a group only the comparisons whose body site is
exactly `Feces` are used.

The traits are those of
[`headline_ten_phenotype.txt`](trait_lists/headline_ten_phenotype.txt). Every
declared trait must belong to the bound family. The *released direction* of a
trait is the sign of its equal-study mean Delta-z over the whole population, the
effect of the released paired contrast. A condition matches a direction when its
own mean has the same sign. A mean of at most `1e-12` in absolute value has no
direction and matches nothing.

## Run `condition_left_out`

A condition with many comparisons helps to set the direction it is then compared
with. This run takes the condition out of the reference first.

A *condition set* is a declared rule that picks the conditions:

- `most-comparisons:N` takes the N stool conditions with the most comparisons.
- `min-studies:N` takes every stool condition with at least N unique studies.

Conditions are ordered by the quantity the rule names, largest first, then by
name. The defaults are `most-comparisons:7` and `min-studies:10`;
`--condition-set` replaces them.

For each condition the reference leaves out every comparison whose recorded label
is that condition or an alias of it, at any body site and with any contrast
scope. The other comparisons of the same studies stay. A label that lists several
conditions is a condition of its own, so a comparison recorded under
"Schizophrenia,Metabolic syndrome" stays in the reference of schizophrenia. Two
references are reported:
`all_sites` holds the remaining comparisons of the whole population, and `feces`
the remaining comparisons in stool.

Each mean is computed with equal study weights (`equal_studies`) and with equal
comparison weights (`equal_comparisons`), and a condition is always compared with
a reference of the same weighting. The table gives the mean of the condition, the
mean and direction of the reference, and whether the condition matches the
released and the re-estimated direction. The run record counts, for each set,
weighting and reference, the cells, both kinds of match, and the cells in which
the match or the reference direction changed. The released direction always comes
from equal study weights over all body sites. With comparison weights, or with
the stool reference, a change can therefore also come from the weighting or the
site; only the rows with equal study weights and the `all_sites` reference show
the effect of leaving the condition out alone.

This run makes no test. A match is a statement about two signs; it carries no
probability.

## Run `stool_conditions`

The conditions are all stool conditions with at least three studies. The traits
are the declared list with aerobic (`METPO:1000602`) and obligately anaerobic
(`METPO:1000607`) added, as #2953 asks. The table holds four kinds of row, named
in its `test` column.

- `study_t`, one row per condition and trait: the equal-study mean, its 95%
  interval from the t distribution, the one-sample t test, the comparison and
  study counts, and the votes of the study sign test. The votes use raw shares
  and leave out comparisons with a zero-total list, so they can cover fewer
  studies than the mean.
- `direction_count`, one row per trait and floor: the number of conditions with
  at least 3, 5 and 10 studies, how many of them match the released direction,
  and how many have no direction because their mean shift is zero. The last group
  is part of `conditions` and does not match, so the share of matches among
  conditions with a direction is `conditions_matching` divided by `conditions`
  minus `conditions_without_direction`.
- `welch_t`, one row per trait and condition with at least ten studies: the
  condition's study means against those of the stool studies that have no stool
  comparison whose recorded label is the condition or an alias of it. A study that
  records the condition only in a label with several conditions is in the
  reference. A study that reports
  the condition only in a contrast outside its declared scope is in neither set.
- `kruskal_wallis`, one row per trait: the test of equal distributions of the
  study means across the conditions, and the variance between and within
  conditions from a one-way random-effects decomposition (method of moments, a
  negative between-condition variance set to zero). `share_between` is the
  between-condition part of their sum.

A study that compares two conditions gives one study mean to each. The
Kruskal-Wallis test and the decomposition treat those means as independent; the
run record states how many studies this concerns.

Each test is one correction family over all of its rows in the table: every
condition and trait for `study_t` and `welch_t`, every trait for
`kruskal_wallis`. BH is the primary procedure and BY is written beside it. #2953
asks for BH across the condition-by-trait cells; it names no correction for the
other two tests, which use BH to match. The registry entries are `mt-sensitivity-runs-condition-mean`,
`mt-sensitivity-runs-condition-welch` and `mt-sensitivity-runs-condition-spread`,
and the `correction_family` column names the family of each row. The conditions
are chosen by their number of studies; the run record also gives the number of
stool conditions before that rule.

## Additional runs for the manuscript

Request each of these runs explicitly. They start from the same verified
baseline as the default runs. The producer records additional input files
for the selected runs and checks their hashes again before publication.

### Run `lineage_exclusions`

Read the archived taxon influence scenarios under the bound arm. Rebuild
counts for the full trait family from the sparse removals. Check the saved
profile subset and the archived comparison-weighted effects before
interpreting any study means. The manuscript release contains a baseline
and 25 exclusions across four scopes (pooled, stool, saliva and stool in
Parkinson's disease). Report the study t test for each scenario and scope
after refitting z scores within that scope. Also show study and comparison
means using all lists for standardization. Compare each exclusion with
the baseline on the same scale. Attenuation describes dependence on the
reported taxa and their annotations.

### Run `regional_traits`

Partition comparisons among the 15 released regions. Check the 60 published
cells against the reference table, including vote counts and comparison
means rounded to four decimal places as in the release. For all 14
traits report study and comparison means, study votes, the study t test
and 95% intervals. For each non-stool region also report the difference
from stool (region minus stool) and its Welch interval. Exclude studies
shared by the two regions from both arms of that contrast only.

For the six prespecified traits, adjust all 14 non-stool regions together.
The tests against zero and the contrasts with stool form separate families
of 84. Report BH as the primary exploratory adjustment and BY alongside it.
Leave other adjusted cells blank. A difference from stool does not in
itself establish a reversal in a region.

### Run `joint_directions`

Select the harmonized conditions with at least ten distinct stool studies
before restricting to pairs with annotations on both sides. Report the
before and after denominators, including the pooled stool population.
Evaluate positive facultative and negative xylan and cellulose breakdown
directions on two bases, study mean Δz and the study contrast in raw
fractions. Values within 1e-12 of zero count as ties.

Report all three matches, at least two, none, all opposite and any tie.
Give the counts for all eligible studies and again for studies with three
nonzero directions. Expectations under independence use the marginal
match rates on the stated denominator. These expectations are descriptive.
For each pair, use Fisher's exact test of matches among studies with two
nonzero directions. For Spearman correlation use the original continuous
study means for Δz and the observed signs (−1, 0, +1) for votes. Keep all
eligible studies, including zero votes, and retain the observed orientation
of each trait before aligning signs to the reference. Each test and basis has its own BY
family spanning the three pairs and all populations, with BH for comparison.

### Run `joint_null`

`joint_directions` counts the studies that show the three declared directions
together. This run uses the same studies, bases and tie limits, and stops unless its
counts are the same. It writes every pattern of the three signs, each as a match with
the declared direction, a tie or the opposite, with the number of studies observed
and the number expected under two nulls.

- `independence` permutes the signs of each trait over the studies. The numbers of
  matches, ties and opposites of each trait stay as observed. It asks whether the
  three directions meet in the same studies more often than their frequencies imply.
- `direction` reverses all three signs of a study with probability one half, as if
  its increased and decreased lists had been exchanged. The link between the traits
  stays. It asks whether the declared pattern is more frequent than its mirror image.

`expected` is exact. `range_low` and `range_high` hold 95% of 100,000 draws with a
fixed seed. The declared pattern has a one-sided p-value, the share of draws that
reach the observed count, with one added to both numbers. Under the direction null
`exact_p_value` gives the binomial probability of the same event. The four p-values
of the two nulls and two bases form one family.

Neither null removes shared taxa. Two traits carried by the same families move
together for that reason alone, so an excess over independence does not show that the
functions are linked in the gut. The declared pattern was chosen after the three
separate directions were known, so the direction null describes the joint pattern
and is not a new test of the directions.

### Run `contrast_variants`

The paired contrast for the whole trait family, at all sites and in stool, under seven
variants. The first four use the released z scores of the comparisons they keep.

- `released` is the released contrast.
- `sixteen_s_only` and `shotgun_only` keep the comparisons of one recorded sequencing
  type. `sequencing_difference` rows compare the two with a Welch test on the studies
  that have only one of them.
- `three_or_more_taxa` keeps a comparison when both of its lists name at least three
  taxa.
- `centred_log_ratio` replaces the released values, log1p of 1000 times the
  annotation share, by the logarithm of each count plus 0.5, minus the mean of these
  logarithms over all retained traits of the list. The values are then standardized
  over all lists as in the release. A list without annotations has the value zero for
  every trait.
- `centred_log_ratio_equal_total` first scales every list to 1,000 annotations.
- `centred_log_ratio_total_only` is a control without any difference in composition.
  Both lists of a comparison get their pooled shares, each with its own total.

The last two were added after the first results of `centred_log_ratio` were known.
Increased stool lists carry more annotations than decreased ones (`list_sizes`). With a
constant of 0.5 added to every count, a larger total raises the log ratio of a trait
that most lists have, relative to the many rare traits. The control shows how large
that effect is. The share-based release does not depend on the total in this way.

**Sign flips.** The sign of every study mean is reversed at random 10,000 times with a
fixed seed. `flip_p_value` is the two-sided p-value of one trait, and
`flip_family_p_value` compares its |t| with the largest |t| over the whole family in
each flip. The second controls the family-wise error and allows for the dependence
between traits. Both assume that the study means are symmetric around zero.

**Identical traits.** Some traits have the same annotation count for every taxon of
the matrix, so their results are copies. `identical_traits` rows name each such trait
and the first trait of its group. The `one_per_group` columns repeat the correction
with the first trait of each group and are blank for the copies. The released family
is not replaced.

### Run `list_sizes`

For every list, the reported taxa, the reported taxa with at least one retained
annotation and the sum of their annotation counts, at all sites, in stool and at the
other sites. Medians and means are over lists. The study value is the mean of
log2((increased + 1) / (decreased + 1)) over the comparisons of a study, with a t test,
its 95% interval and a sign test. A difference in size does not bias a share by
itself. It changes how variable the share is and how often a list reaches an
enrichment threshold.

### Run `enrichment_background`

The released enrichment calls draw every list from all taxa of the taxon-by-trait
matrix, which are the taxa reported at any site and for any host. This run repeats the
released call rule and the study vote of [`three_test_table.md`](three_test_table.md)
for three combinations: all lists against every matrix taxon, stool lists against
every matrix taxon, and stool lists against the taxa that at least one stool list
reports. The calls are corrected over the lists and traits of each combination. The
first combination must return the released calls, backgrounds and votes, or the run
stops. The released vote remains uncalibrated, and so are these.

### Run `trait_lineage_recurrence`

This run asks whether traits repeat across stool studies better than the families or
genera of the same reported taxa. It uses the stool comparisons in which both lists
have an annotation. No test is made.

**Features.** The share of a trait is its released annotation share. The share of a
family or genus is the fraction of a list's reported taxa at or below it, with ranks
from the reported taxa and the bound taxonomy. Every share is transformed as
log1p(1000 x share), and the difference between the two lists is averaged within each
study. The sign of the study mean is the vote of the study.

**Splits.** Each split puts half of the studies, chosen at random, in a selection
half. That half gives every feature its direction and gives the leading feature, or
the five leading features, of each kind. The other half scores them. The leading
features are the ones with the largest absolute mean vote (`study_vote`) or with the
largest absolute mean over standard deviation (`standardized_effect`).

**Scores.** All four are taken on the held-out half.

- `mean_vote`: studies in the selected direction minus studies against it, divided by
  all held-out studies. A tie counts as zero, so a rare lineage scores low
- `agreement`: the share of studies with a vote that are in the selected direction
- `coverage`: the share of studies with a vote
- `effect`: mean over standard deviation of the study means, in the selected direction,
  and zero when the studies do not differ

**Rows.** `kind` rows give the scores of the leading features, and `kind_difference`
rows the paired difference between traits and each rank. `declared` rows score the
traits of `sensitivity_trait_carriers.json` and their carrier families and genera on
the same splits. `declared_difference` rows compare each trait with whichever of its
carriers leads in the selection half. `feature` rows describe every feature over all
studies. `share_of_splits_higher` compares `mean_vote` under both criteria and counts
an equal score as half.

**Carriers.** A trait has up to five carriers of each rank. They are the lineages with
the most annotations of that trait on taxa reported at or below them, in at least 20
stool studies. No effect enters the choice. This is not the ranking of
`trait_carriers`, which also counts annotations that reach a list through a phylum or
class. The first version of this run used that ranking. A review found that some of
its carriers were named in one or two studies (#3025), and the rule was changed after
those results were known.

**Taxa above family rank** belong to no family or genus and still carry annotations.
The `mentions` row counts them. The basis `family_or_below` leaves them out of all
three kinds.

**Reading the scores.** The ranges are the central 95% over splits of one set of
studies. They are not confidence intervals. Traits are also built from many taxa, so
they get a vote from more studies than a genus does. Read `mean_vote` beside
`agreement` and `coverage`. The declared traits were called on all of these studies
and their carriers were not, so `declared` and `declared_difference` rows are
descriptive and favor the trait. Several traits share taxa, and the five leading
traits can repeat one signal.

### Run `oxygen_rules`

First verify oxygen counts in the taxon matrix against the bound graph,
including the union of facultative terms. Read the declared groups from
`methods/sensitivity_oxygen_groups.json`. Keep the release rule as a
reference. In the majority variant keep only the oxygen group with the
largest positive count per taxon, retaining all ties. Presence replaces
all positive trait counts by one, including non-oxygen traits. The combined
rule applies the group restriction before converting counts to presence.

Rebuild list profiles and repeat the study t and sign tests on the pooled,
stool and other comparisons. Within each rule, population and test adjust
the full trait family. A call means BY q ≤ 0.05. Compare retention against
the matching release population and test. A higher total can coexist with
fewer retained calls. Carrier rows describe the taxa contributing counts.
The count variants change the weighting of annotations throughout the
profile and do not measure oxygen exposure.

### Run `corpus_ledger`

Count the paired population of the bound run at each level that a table or a
display quotes. Every row gives studies, comparisons and lists for one cell in
one population: `all_sites`, `feces` (body site exactly `Feces`) or `other`.
A cell has a row in each population where it has a comparison, so a body site
has a row under `all_sites` and under the one site stratum it belongs to. The
run performs no test and needs no correction family.

A list here is one direction of a paired comparison. A paired comparison
contributes two lists, so the lists of a row are twice its comparisons. A list
with no retained annotation still counts, as in the composition contrast. Lists of
comparisons that lack a direction are outside the paired population and are
not counted.

| Level | One row for | Labels it fills |
|---|---|---|
| `whole` | each population | none |
| `condition` | each harmonized condition and counting | `harmonized_condition`, `counting` |
| `recorded_condition` | each recorded label, joined and by contrast scope | `recorded_condition`, `harmonized_condition`, `relation`, `contrast_scope` |
| `body_site` | each recorded body site, joined and by region | `body_site`, `region` |
| `region` | each of the 15 regions | `region` |

Comparisons add across the cells of a level. Studies do not: a study with
comparisons in several cells is counted in each of them. The label and body
site levels therefore carry a joined row beside their cells. The row with
`contrast_scope` `all_scopes` counts a recorded label over all its scopes, and
the row with `region` `all_regions` counts a body site over all its regions.
Every label and every body site has a joined row, so one filter gives one row
for each. The other rows of the two levels are the cells.

A condition has two countings. `recorded` holds every comparison recorded under
a label of that condition. `stratum` holds the comparisons its paired stratum
keeps under [`condition_harmonization.md`](condition_harmonization.md): those of
a label outside the alias table, and audited comparisons with the scope
`hiv_vs_control`. `condition_left_out` and `stool_conditions` analyze the
`stratum` rows of the `feces` population. The `stratum` rows of `all_sites` and
`other` apply the same rule at every body site and at the sites other than
stool. No sensitivity run analyzes them. The two countings differ only for a condition whose
comparisons were audited. A condition is listed in a population only when it is
recorded there, and its `stratum` row can then be zero. A comparison without a
recorded condition has no `condition` row.

The `recorded_condition` level is the crosswalk from recorded label to
harmonized condition. `relation` is the relation declared in
[`condition_aliases.tsv`](condition_aliases.tsv) (`canonical`, `synonym` or
`subtype`), `unaliased` for a label that table does not list, or `not_recorded`
for comparisons without a label. A label made only of whitespace counts as no
label. On a scope row, `contrast_scope` is the audited scope of an aliased
comparison and empty for any other comparison. On a joined row it is
`all_scopes`. Labels that are not aliased are never joined, however similar
their names. The ledger does not say which studies two conditions share.

The `body_site` level is the crosswalk from recorded body site to region. A
body site has one cell for each region its comparisons are assigned to, because
a few comparisons are assigned by a declared override. The ledger does not give
the number of distinct studies over several body sites or regions.

The run refuses to write in each of these cases.

- The recorded labels, the body sites or the regions do not each cover the
  population exactly once.
- The paired strata differ, at any body site, from the comparisons that the
  audited scopes keep.
- The condition groups differ from those of the stool-condition runs.
- A region differs from its released counts, or the stool region is not the
  set of comparisons at the stool site.
- A relation in the alias table is not one of the three declared ones, or a
  label other than the harmonized name is marked `canonical`.
- The rows to be written repeat a key at a level, carry an unknown label, lack
  a comparison where only a whole population or a stratum may be empty, do not
  add up to their population at a level, disagree between levels, or give a
  cell over all sites that is not the sum of its stool and other rows.

The alias and audit tables are bound through the code inventory of the record.

### Run `selection_flow`

The core run archives the export it read, its ingest log and one selection
decision for every experiment. This run joins them into one table and applies no
rule of its own.

**`step` rows.** The studies, experiments and signatures left after each rule, in
the order in which the code applies the rules, with the rule in words, the code
that applies it, and the experiments and signatures it removes. An experiment is
removed by the first rule it fails, so the numbers removed depend on the order and
the numbers left at the end do not. The last step joins the signatures of one
experiment and direction into one list and adds the number of lists.

**`decision` rows.** Studies and experiments for every combination of the archived
reason, contrast class, contrast type and control tier. The rows with the reason
`selected` split the population by control tier. A study can have experiments in
several rows.

**`shared_studies` rows.** Every two harmonized conditions that have a study in
common, at all sites and at the stool site, with the number of studies.
`corpus_ledger` counts each condition alone, so these rows say by how much the
study counts of two conditions overlap. They count recorded comparisons, not only
those a paired stratum keeps.

The rules that assign a body site to a region are those of `corpus_ledger`. They do
not select experiments.

The run refuses to write when an archived file differs from the hash the core run
recorded, when the export without the logged signatures is not the ingested corpus,
when an experiment has no decision or an undeclared reason, or when the experiments
left at the end are not the paired comparisons of the released contrast.

### Run `oxygen_sources`

A reported genus or phylum counts every annotated taxon at or below it, so it can
carry several oxygen classes. This run shows which records are behind the
released counts. [`sensitivity_oxygen_sources.json`](sensitivity_oxygen_sources.json)
declares the genera and traits of the stool carrier panel and the number of taxa
traced. The oxygen groups and rules are those of `oxygen_rules`.

**Verification.** The run reads the oxygen edges of the bound graph with their
sources. The annotated taxa it finds must add up to the released count of every
matrix taxon and oxygen class.

**Taxa.** The panel genera, and for each direction the 20 reported taxa that
supply most of the stool facultative count, which is the number of stool lists
naming the taxon times its released count.

**`oxygen_class` rows.** One row for each traced taxon and oxygen class.
`annotated_taxa` equals `released_count`. `taxon_records` and `strain_records`
are the graph edges behind it, from a taxon or from a strain linked to one, and
`sources` counts those edges by primary knowledge source. Several edges can
support one annotated taxon. `group_share` is the share of the taxon's oxygen
annotations in the group of the class. `conflict` marks a taxon with annotations in
more than one oxygen group. Groups can differ because member species differ, so a
conflict is not by itself an error of the graph.

**`evidence` rows.** For the panel genera, one row for each edge and annotated
taxon, with the edge identifier, the strain or taxon it describes, the object it
names and its source.

**`panel` rows.** The count behind each cell of the carrier panel as released, and
with only the leading oxygen group of each taxon kept (`majority_count`). Traits
outside the oxygen groups do not change. The released panel is not replaced.

**`site_difference` rows.** The Welch contrast of `site_strata`, studies of stool
only against studies of other sites only, repeated under each rule with z scores
refitted on all lists. Each rule is one correction family over all retained traits.
The `released` rule has to return the released contrasts.

### Run `stool_heterogeneity`

`stool_conditions` tests each condition. This run asks how far the condition
means spread around a common mean, and how large a shift the test of each
condition could have found. It makes no test and needs no correction family.
[`sensitivity_stool_heterogeneity.json`](sensitivity_stool_heterogeneity.json)
declares its traits, its label groupings and one positive control.

**Population.** The harmonized stool conditions with at least three studies, as
in `stool_conditions`, on the `all_lists` z basis. The value of a condition is
the mean of its study means. A study that compares two conditions gives a mean
to each; the record lists those pairs, and the model treats them as independent.

**Groupings.** `separate` keeps the harmonized conditions. The other groupings
join the labels the declaration names and leave the rest as they are. A joined
condition averages all comparisons of a study under either label. A grouping
shows how much a summary depends on a label. It does not declare the labels
synonyms, which is the question of #2657.

**Random-effects summary.** Each condition mean has a sampling variance and the
true condition means have a common variance `tau2` around `mean_delta_z`.

- The sampling variance under `pooled_within_condition`, the primary rule, is one
  within-condition variance of study means divided by the studies of the
  condition. Conditions have as few as three studies, so their own variances are
  unstable. `own_condition` uses them instead and is the comparison.
- `tau2` is the Paule-Mandel estimate: the value at which the weighted sum of
  squares of the condition means equals the number of conditions minus one, or
  zero when it is already smaller. Its 95% interval is the Q-profile interval.
- The 95% interval of the mean uses t with the number of conditions minus one
  degrees of freedom. Its variance is scaled by the weighted mean square when that
  exceeds one, and is never reduced.
- The 95% prediction interval is the range expected for the true mean of a
  further condition of the same kind. It uses t with the number of conditions
  minus two degrees of freedom.
- `i2` is `tau2` divided by `tau2` plus the typical sampling variance. It is a
  share of the variance of condition means, which depends on the number of
  studies, and is not the size of the spread. Its interval follows from that of
  `tau2`. `cochran_q` is the weighted sum of squares at `tau2` zero.

**Detectable shift.** `detectable_shift` is the mean shift that the two-sided
study t test of a condition finds with 80% power at p = 0.05, for its number of
studies and the pooled within-condition standard deviation.
`detectable_shift_corrected` replaces 0.05 by 0.05 divided by the
condition-by-trait cells of the grouping, the level one cell has to reach when no
other cell passes. Both describe the design. They are not computed from the
observed shift of the condition.

**Rows.** For each grouping and trait, the conditions come first, by number of
studies and then name, each with its mean, t interval from its own standard
deviation and signed study votes. The means and `studies` include comparisons in
which one list has no annotation, whose shares are zero for every trait. The votes
leave those comparisons out, so a row can have fewer votes than studies, and in a
small condition the mean and the votes can disagree. The pooled mean and the
prediction interval follow for each variance rule. `row_order` keeps this order for a plot.
`positive_control` marks the ulcerative colitis row, because the oxygen pattern
was first described for inflammatory bowel disease. No stool comparison of the
bound corpus is recorded as inflammatory bowel disease itself.

### Run `trait_carriers`

`lineage_exclusions` replays archived scenarios. Their lineages were chosen for
other traits, and the later stool scenarios for cellulose breakdown are not among
them. This run starts from each called trait.
[`sensitivity_trait_carriers.json`](sensitivity_trait_carriers.json) declares its
traits, limits and alternative mapping. All rows are for the comparisons whose
body site is exactly `Feces`.

**Counts.** The count of a trait in a list is the number of annotated taxa at or
below each reported taxon, added over the reported taxa. The run rebuilds every
list from the bound graph and refuses to continue unless all cells equal the
released profiles.

**Carriers.** Each annotated taxon belongs to the family and the genus among its
ancestors, when there is exactly one ancestor whose reported rank says so. A
`carrier` row gives the share of the trait's count that a lineage supplies to the
increased or the decreased lists, largest first. Counts without such an ancestor
stay in the denominator and have a row of their own, `unresolved_rank` or
`ambiguous_rank`, when they are large enough to be listed. Ranks are recorded only for
reported taxa and taxa of the matrix. Most unresolved counts have a family or genus in
the graph whose rank is not recorded.

**Removals.** For each trait the run removes the five families and five genera
with the largest count over both directions, among lineages found in at least 20
stool studies, and its two leading families together. No shift or p value enters
that choice. The 14 single removals and the joint removal of the archived table
[`figure7-whole-family.tsv`](../docs/manuscript-evidence/figure7-whole-family.tsv)
are always included, and the run refuses to continue unless it reproduces their
populations and share differences. A removal subtracts every annotated taxon of
the lineage from all reported taxa above it, for all traits.

**Same comparisons before and after.** A comparison is eligible when both lists
have an annotation, and is kept when both still have one after the removal.
`before_matched_share_difference` and `after_share_difference` are equal-study
means of the increased minus decreased annotation share on the kept comparisons,
and `matched_attenuation_percent` is the relative change between them. The
columns without `matched` start from all eligible comparisons, as the archived
table does. Shares have one scale, so they carry the attenuation. The Delta-z
columns are refitted on the kept lists before and after, and the standard
deviation can change with the removal. The study t test is that of Delta-z after
the removal, corrected over the whole trait family in each scenario. A small
remaining shift is not evidence that a trait is absent elsewhere. Percentages are
not meaningful for a trait whose difference before the removal is near zero.

**Alternative mapping.** Two reported identifiers have no annotated taxon in the
graph, so their mentions count as empty under the release. NCBITaxon:541000 is an
older identifier of the family that the graph holds as NCBITaxon:216572; both are
named Oscillospiraceae in the reported taxa. NCBITaxon:1940338 is the combined
label *Escherichia/Shigella*. Rows with `mapping` `alternative` replace the first
by NCBITaxon:216572 and the second by the genera *Escherichia* and *Shigella*,
once per list. They cover the baseline and the removals that touch those taxa. The
record gives the number of lists concerned. The released mapping is unchanged.

**The 336 traits of an earlier table.** The composition table of the comparison
stage tests only traits annotated in at least 6 and in at most 95% of its lists,
which leaves out six of the 342 retained traits, among them the anaerobic trait.
This run and the other sensitivity runs always test and correct the whole family.

### Run `site_variants`

The other runs each report their variant for some populations only. This run gives
every variant for all sites, stool and the other sites, for five traits. It adds no
estimator. A cell that another run also reports is computed by the same functions
from the same bound inputs, and the tests compare the two.

**Variants.** `released`; `refitted_within_site`, with z scores fitted on the lists
of one site; `family_or_below` and `genus_or_below` of `reported_rank`; `majority`,
`presence` and `majority_presence` of `oxygen_rules`; and
`without_two_leading_families`, which leaves out the two leading families of a trait
at every site. Those are the joint removals of `trait_carriers`, chosen from stool
lists, and [`sensitivity_site_variants.json`](sensitivity_site_variants.json) names
them. The run stops when they are no longer the two leading families. Rank and lineage variants keep a comparison when both of its lists still have
an annotation, and fit the z scores on the lists kept.

**`site` rows.** Study mean, standard deviation, 95% t interval and study t test,
then the study sign test on annotation shares. As in `stool_heterogeneity`, the means
include comparisons with one unannotated list and the votes do not.
`share_in_released_direction` is the
share of untied study votes in the direction of the released mean over all sites.
`detectable_shift` is the mean shift the study t test finds with 80% power at
p = 0.05, for the number of studies and the standard deviation of that row. Read a
site without a detected shift against it. The number does not allow for the
correction over the trait family, so a corrected test needs a larger shift.

**`site_difference` rows.** The Welch contrast of `site_strata` under each variant
except `refitted_within_site`, whose two sites have separate z scales, with its 95%
interval. Studies with comparisons at both kinds of site are left out.
A trait that passes in stool and not at other sites does not show a difference
between them; this contrast tests the difference.

**`study_in_both` rows.** The released means of the studies left out of the
contrast, one row for each site.

Every q value is corrected over all retained traits within one variant and
population, although only five traits are written.

## Products

Run:

```
just sensitivity-runs --three-test-run <manifest> --three-test-sha256 <sha256> \
  --comparison-run <comparison> --family-size <N> --output <fresh-durable-directory>
```

`--run <name>` restricts the invocation to one named run and can be repeated.
Without it the five default runs are published. For the four additional
analyses, append the following flags to the command above, using a fresh output
path. `--run corpus_ledger` adds the ledger, `--run selection_flow` the
study selection, `--run oxygen_sources` the
sources of the oxygen annotations, `--run stool_heterogeneity` the
spread between stool conditions, `--run trait_carriers` the carrier lineages, and
`--run site_variants` the comparison of sites. `--run joint_null` tests the joint
pattern against its two nulls. `--run contrast_variants`, `--run list_sizes` and
`--run enrichment_background` add the further checks of #3018.

```sh
--run lineage_exclusions --run regional_traits --run joint_directions --run oxygen_rules
```

`--condition-set <rule>` names a condition set of `condition_left_out` and
can be repeated.

Each run writes `<run>.tsv` and `<run>.json` into the output directory. The
tables of the condition and optional runs are described above. The table of each other default
run is long: one row per population, z basis, test and trait, always with
the whole family. Its columns are the run, population, z basis and test; the
trait and its label; the family size; comparison and study counts, with the
counts of the reference set for the Welch test; the status and the reason a
trait is untestable; the effect columns of the test; and the p-value with its
BY and BH values. Columns that do not apply to a test are empty.

The record stores the producer commit and code inventory, the numerical
environment, the parent run and manifest hash, the core and comparison run
identifiers, the source commits, the family, the gate result with every check,
the declared rules of the run, with the identifiers and SHA-256 of a declared
trait list, the population ledger with comparison and study
counts, the hashes and sizes of every input, and the hash of the table.

Inputs and the producer are checked again after the tables are computed and
again before publication. The output directory must be new, durable and
disjoint from the source bundles. Publication is one exclusive rename of a
staging directory, so either every requested run is published or none is. A
failed run removes its own staging directory and any empty parent directory
it created.

## Reading the results

These runs are sensitivity analyses of one released table. They do not select
traits, replace the released tests or define a new headline family. A trait
that is untestable in a small stratum is reported as untestable, not as
unchanged. Differences between the two z bases describe the effect of the
standardization population. The tests share studies across traits, and the
correction makes no claim about independence between populations of the same
run: a study's lists appear in several populations.

A condition with few studies gives wide intervals, and its sign can turn with one
study. A count of matching conditions does not weigh conditions by their studies,
and conditions can share studies.

The declared traits are among the strongest shifts of the same corpus, and the
stool comparisons tested here are part of it. Agreement of a condition with the
released direction is therefore expected to some degree, and the q-values of
`stool_conditions` do not correct for the choice of traits.
