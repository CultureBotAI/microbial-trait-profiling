# Declared sensitivity runs of the paired contrast and the study sign test

Issue #2952 asks for one declared, run-bound recipe for sensitivity runs that
until now existed only outside this repository. This page covers the gate and
the first three runs. Each run restricts or rebuilds the population of one
completed `three-test-per-trait-v1` bundle and repeats the two study-level tests
on it. The remaining runs of #2952 are separate named runs of the same module
and are not implemented here.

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
refuses the run.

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

Every test is corrected over the whole declared family in every population.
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

The sign test uses raw shares and has no z basis (`not_used`).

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

## Products

Run:

```
just sensitivity-runs --three-test-run <manifest> --three-test-sha256 <sha256> \
  --comparison-run <comparison> --family-size <N> --output <fresh-durable-directory>
```

`--run <name>` restricts the invocation to one named run and can be repeated.
Without it every declared run is published.

Each run writes `<run>.tsv` and `<run>.json` into the output directory. The
table is long: one row per population, z basis, test and trait, always with
the whole family. Its columns are the run, population, z basis and test; the
trait and its label; the family size; comparison and study counts, with the
counts of the reference set for the Welch test; the status and the reason a
trait is untestable; the effect columns of the test; and the p-value with its
BY and BH values. Columns that do not apply to a test are empty.

The record stores the producer commit and code inventory, the numerical
environment, the parent run and manifest hash, the core and comparison run
identifiers, the source commits, the family, the gate result with every check,
the declared rules of the run, the population ledger with comparison and study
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
