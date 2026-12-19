# Matched-corpus Table 1-trait analog by condition and body site, and paired directional shift

> [!IMPORTANT]
> **Matched-Corpus Table 1-Trait Analog (Issue #210)**
> The figures and numbers described here are a matched-corpus Table 1-trait analog sensitivity analysis, not a reproduction of the published Table 1 baseline. They use the pinned human paired KG-Microbe profile corpus (932 studies, 2,257 pairs under `count_input_16s_wms_v1`) and do not reproduce published Table 1 baseline values (e.g. facultatively aerobic $q = 2.8 \times 10^{-10}$).

Figures: `table1_traits_condition_body_site_heatmap.png`, the four cuts
`table1_traits_focus_feces.png`, `table1_traits_focus_feces_other.png`,
`table1_traits_focus_cervical.png`, and `table1_traits_focus_oral.png`, and
`table1_traits_direction_shift.png`. Produced by
`src/mtp/table1_trait_maps.py`, driven by `just table1-trait-maps`. How this
analysis differs from the composition and enrichment arms is set out in
[`three_arm_statistics.md`](three_arm_statistics.md).

Interpret these annotation summaries using the
[shared guide](biological_interpretation.md). Curated increased/decreased
directions do not by themselves establish disease/control orientation (#188).
Fractions and shifts describe annotation representation, not patient-level trait
abundance or pathway activity.
Heatmap cells are descriptive means without cell-level confidence intervals;
the pooled paired test does not establish significance for individual cells.

The figures described here repeat the oxygen guild analysis
([`guild_condition_body_site_heatmap.md`](guild_condition_body_site_heatmap.md))
over the six individual traits named in manuscript Table 1 rather than over the two
pooled oxygen guilds, with all six traits combined into one figure each. The
traits are facultatively aerobic (METPO:1000608; labelled facultative (aerobe or
anaerobe) in the final-run tables, whose `facultative_union_v1` trait-key policy
merges METPO:1000605 and METPO:1000612 into it), cellulose catabolic process
(GO:0030245), coccus shaped (METPO:1000668), sphere shaped (METPO:1000683),
arsenate reduction (pathways:arsenate_reduction), and moderately halophilic
(METPO:1000623). Trait slugs, display names, and per-trait colours were taken
verbatim from six_shared_trait_selection.tsv on the composition-arm branch, so a
given trait is the same colour in both arms' figures.

## Input corpus

Inputs, corpus filters and population are the same code path as the guild figure
and are not re-derived here; the population rule ends this section.
BugSigDB differential-abundance signatures were ingested from
the full_dump.csv of the **pinned BugSigDBExports v1.3.1 release** (Zenodo
10.5281/zenodo.19740674; the dump's internal timestamp, 2026-04-24_00:41_UTC, is
stamped on every output row) into per-study YAML records, flattened to
per-experiment tables, and joined to KG-Microbe taxon-trait assertions to give a
study/experiment/direction by trait count matrix. Non-human samples are excluded
on the per-experiment host_species field, experiments were
restricted to those carrying both an increased and a decreased signature, and
growth-medium columns carrying a mediadive.medium marker were removed from the
trait space before any total was computed. Of 5,629 profile rows read under the
`count_input_16s_wms_v1` profile policy, from 1,047 studies, none was dropped as
non-human, because the matrix holds human profiles only (#656), and 1,115
experiments were dropped as unpaired; 2,290 trait columns were MediaDive,
leaving 317 traits (the `off` scope; 342 under `phenotype`), 2,257 experiments,
4,514 profiles, and 932 studies — the
same corpus as the composition arm's 2,257 pairs.

The host filter drops 0 rows on the canonical `count_input_16s_wms_v1` profile
matrix identified below (`519a095b…` before the final rerun, `dd20b920…` in it;
5,629 profile rows each), which
is built upstream from human-host 16S and shotgun profiles only (#656, #742).
Earlier revisions of this note and the dated log-ratio snapshot named earlier
all-host wide matrices of 2,653 header columns (2,333 MediaDive, 317 retained)
where the host filter did drop non-human rows: sha256 `6e70724e…` over 7,329
profile rows, where 1,500 rows were dropped as non-human (#333), and sha256
`a0c28978…` over 7,111 profile rows, where 1,482 rows were dropped as
non-human (#222).

The matrix these counts were measured on is
`data/derived/study_trait_profiles_wide.tsv`, sha256
`519a095b09e179dc92fb51f9d892984a52dd100dece4dadf6c94b036a5323e6c`, the `off`-scope
`study_trait_profiles_wide.tsv.gz` committed until the rerun at 511c891 replaced
it with run F's `phenotype` table (`43b2e230…`: 2,637 header columns, 344 retained),
which the final rerun's inputs replaced in turn (#2397) with `dd20b920…`: 2,635
header columns (3 identifier, 2,290 MediaDive, 342 retained) over the same 5,629
profile rows, as that run's `corpus_identity.json` records (code commit
`3815ec0e`). The `519a095b…` table,
decompressed, has 2,610 header columns (3 identifier, 2,290 MediaDive, 317 retained) over 5,629 profile rows, joined
from BugSigDB `2026-04-24_00:41_UTC` and KG-Microbe release 20260120 (nodes md5
`dd76b4656f9341db25a7c4afa96cd58e`), as the download sidecar
`data/kg-microbe/provenance.json` declares it. The experiment metadata table is
sha256 `16271237a70f61c8195d9f2acdd16f71e88f65859160f95bb734626bc1328e06` and the
full dump sha256 `af84bfca7bfe76913a20c1fedbaadbfad4e4bf78605a2cfd7d00eb0c0fdd5788`.
These are the guild figure's inputs too
([`guild_condition_body_site_heatmap.md`](guild_condition_body_site_heatmap.md)).
Naming the dump does not identify the matrix, so the run writes this record to
`corpus_identity.json` beside its outputs (#222).

Every figure here then runs on the shared comparison basis of
[`three_arm_statistics.md`](three_arm_statistics.md), as the guild figure does
(#783): an experiment pair whose retained-annotation total is zero on a side is
left out, both directions together. A profile with no retained annotation has
an undefined trait share, not a share of 0. Scored as 0, it lowered a cell's
mean, added a study to the cell's count, and could mark the cell as sampled
without signal. The paired directional shift has left these pairs out since
#228. The maps did not until #811: they now build their matrix with the guild
figure's `build_figure_matrix`, which drops the pairs whatever its caller passes.
Because the top-N cuts rank conditions and body sites by profile counts, the
exclusion can also change which rows and site blocks are drawn. The run prints
the number of pairs excluded, writes it as `excluded_experiment_pairs` on every
row of `table1_traits_direction_shift.tsv`, and states it in the subtitle of the
combined figure and of each cut. A cut names a requested condition that only
such pairs carried. It does not report that condition as absent from the export
or as cut by width. Unless a sentence says it states the final run, the map
counts quoted in the first two figure sections below are a dated record measured
before the final rerun, with this exclusion, on the inputs identified above
(matrix `519a095b…`, experiment table `16271237…`), where it removes 55 pairs
and leaves 922 studies. On the final-rerun matrix (`dd20b920…`, same experiment
table) it removes 43 pairs and leaves 923 studies; the grid's cell counts, its
body sites and the cuts' condition counts below were checked against that run's
`table1_traits_condition_body_site_cell_status.tsv` on 2026-11-30 (#2580), and
the third figure's section carries its own final-run provenance. The axis-cut
shares, the dropped-condition list and the condition ranks were not re-derived
for the final run (#908).


## Resolving the six traits to columns

Two of the six traits reach the profile matrix behind a METPO qualifier, as
METPO:2000103|GO:0030245 and METPO:2000103|pathways:arsenate_reduction. The
qualifier records how the term was attached rather than which term it is, so
trait lookup matches either the whole column identifier or the segment after the
final pipe. Because a term that resolved to two columns would be counted twice in
a trait sum and once in the denominator, the loader raises rather than proceeding
if any term matches more than one column. Across the full 2,610-column header of
the v1.3.1 matrix the only suffix shared by two columns is a MediaDive medium,
which is dropped before lookup runs.

## First figure: trait fraction by condition and body site

Each cell is a mean trait fraction. Within a profile, the trait's count was
divided by that profile's total count across the retained traits; profile
fractions were averaged within a study before being averaged across the studies
in a cell, and the companion count matrix reports contributing studies rather
than experiments. Rows are conditions and columns are body sites crossed with the
twelve trait-by-direction combinations, so each body site contributes the
six-by-two table unrolled into twelve adjacent columns, separated from the next
site by a rule. Cells supported by fewer than three studies were masked.

Three axis decisions differ from the guild figure, and all three follow from
fitting six traits rather than two guilds into one figure.

First, the conditions outside the top-60 cut are **excluded rather than pooled
into an Other row**. Such a row mixes hundreds of unrelated conditions, so no cell
in it reads as one condition, and at twelve columns per body site it is expensive
to draw something that cannot be interpreted. Excluding them keeps every drawn row
a single label at the cost of showing only part of the corpus, and the cost is
reported on every run: the condition axis keeps the top 60 labels and drops 367
labels carrying 40.4 per cent of profiles. The HIV infection row uses experiments
with direct HIV-versus-control signatures in both directions. [HIV contrast definitions](condition_harmonization.md).
Passing `--include-other-conditions`
restores the pooled row. Note that BugSigDB records study variables such as Diet,
Age, and Extraction protocol in the same Condition field as diseases, so the
condition axis is not purely a disease axis.

The body-site axis is treated differently and **does keep its Other block**, which
pools 138 labels carrying 21.2 per cent of profiles. A pooled body site still
reads as a coherent quantity, everywhere the corpus sampled outside the eight
commonest sites, in a way a pooled condition does not, and keeping it means the
figure accounts for the whole corpus along that axis. `--drop-other-body-sites`
removes it.

Second, a body site whose column block carries fewer than two drawn conditions is
dropped, because twelve columns to show a single row is not worth the width;
`--min-site-conditions` sets the threshold. On this run that removed Mouth, Oral
cavity, and Throat, leaving Feces, Saliva, Subgingival dental plaque, Uterine
cervix, Vagina, and Other. Before the zero-total exclusion it removed Subgingival
dental plaque too: periodontitis, which joins rheumatoid arthritis there, was
outside the condition cut (see the oral cut below).

Third, cells where a site was sampled for a condition but no trait annotation
signal was recorded are **left blank by default rather than shaded dark grey**.
The guild figure shades them, because a guild has zero mapped signal rarely
enough that the shading marks an
exception. Four of the six Table 1 traits are rare enough that the shading would
cover most of the figure and read as the dominant signal. The state is still
recorded per cell in the companion status table either way, and `--mark-no-signal`
turns the shading back on. Because a condition kept solely by such cells now
renders blank, it is dropped before clustering: on this run 9 conditions were
dropped (Atopic asthma, Cervical cancer, Head and neck squamous cell carcinoma,
Helminthiasis, Metabolic toxicity, Phenylketonuria, Population, Psoriasis
vulgaris, Smoking behaviour measurement).

On the final rerun the grid is 51 conditions by 72 columns; of 3,672 cells, 814
carry a value, 420 fall below the study threshold, 146 are sampled with no signal
for that trait, and 2,292 were never sampled. On the `519a095b…` corpus it was
also 51 by 72, with 814, 419, 147 and 2,292 cells in those states; before the
exclusion there it was 51 by 60, with 806, 399, 151 and 1,704 of 3,060 cells. Condition rows are
ordered by hierarchical clustering of their value vectors under Euclidean
distance with Ward linkage, cut into six groups separated by blank rows, with
masked cells treated as zero for the distance calculation only — the same
procedure as the guild figure.

The guild figure draws its two guilds on one shared colour range, because a
guild's share is directly comparable to the other guild's share. The six Table 1
traits are not comparable in that way: their corpus-wide prevalence spans more
than an order of magnitude, and on a shared range the four rarer traits would be
uniformly white. Each trait is therefore drawn on its own colour range, each
colour bar carries its own maximum, and the figure states that magnitudes are
readable within a trait and not across traits. Separately, in each trait's own
range a single extreme cell was flattening the rest of the distribution to one
pale tint, so ramps are cut at the 98th percentile of that trait's observed cells
and cells above the cut saturate at the top colour.

## Second set of figures: four cuts of the same matrix

Seventy-two columns across one figure leave each column too narrow to label legibly,
and the Feces block, which carries 42 of the 51 drawn conditions, sets the eye's
scale so that every other block reads as empty beside it. The combined heatmap
therefore answers what was measured where rather than showing a result. The same
matrix is cut into four smaller heatmaps, each holding conditions that were
sampled in the same places:

- `focus_feces`, the 42 conditions drawn in Feces, on that block alone.
- `focus_feces_other`, the same conditions plus those drawn only in the pooled
  Other block, 48 in total, over the two blocks. That is 48 of the combined
  figure's 51 conditions: cervical glandular intraepithelial neoplasia, oral
  squamous cell carcinoma, and periodontitis carry no drawn Feces or Other cell,
  so none of them appears here.
- `focus_cervical`, cervical glandular intraepithelial neoplasia and human
  papilloma virus infection, over Uterine cervix, Vagina, and Other.
- `focus_oral`, asked for as the cluster of gingivitis, periodontitis, smoking
  behavior, and rheumatoid arthritis. On this corpus it draws three of those
  four, over Feces, Saliva, Subgingival dental plaque, and Other; before the
  zero-total exclusion it drew two, without periodontitis. Gingivitis is in the
  pinned v1.3.1 export — 2 human paired studies under that exact condition label
  — but does not reach the drawn matrix. The figure names it as outside the
  top-60 cut rather than drawing a smaller group under the same title, and the
  reason no width would draw it is given below.

That last cut is worth stating plainly, because it was proposed from a figure
built on the unpinned devel export. There, gingivitis, periodontitis, smoking
behavior, and rheumatoid arthritis clustered together, and rheumatoid arthritis
grouping with three oral conditions rather than with the other systemic diseases
was the observation the cut was meant to show. That observation cannot be checked
in full here, because gingivitis is not drawn. The reason is the display rules,
not the vintage, and the two conditions meet different rules:

- **Periodontitis sits at the edge of the width cut.** Of 429 distinct conditions
  it ranks 58th on 20 profiles, so it is drawn, and it joins rheumatoid arthritis
  in Subgingival dental plaque, which keeps that block under
  `--min-site-conditions 2`. The zero-total exclusion keeps all 20 of its
  profiles but takes three conditions ranked above it down to its count or
  below: hypertension to 18 profiles, non-alcoholic fatty liver disease to 16,
  and response to transplant to 20, which then loses the deterministic
  alphabetical tiebreak in `_top_labels`. Before the exclusion it ranked 61st of
  437 on the same 20 profiles, level with the 60th-ranked condition and behind it
  only on that tiebreak, and raising `--max-conditions` to 61 drew it and the
  same Subgingival dental plaque block.
- **Gingivitis is cut by support, so no width draws it.** It ranks 205th on 4
  profiles (206th before the exclusion), and its two studies sit in different
  body sites, leaving at most one study per cell against `--min-studies 3`.
  Widening the cut to admit it only drops the row again as entirely blank. Only
  lowering `--min-studies`, which would weaken every other cell in the figure,
  would draw it.

So drawing all four together is not a matter of widening the cut. It needs a
corpus where gingivitis carries at least three studies in one body site.

**Flagged for the rerun (#908).** This account, like the other map counts in
this note, was measured on the committed corpus before the final rerun. On the
final rerun periodontitis is still drawn, in Subgingival dental plaque beside
rheumatoid arthritis, and gingivitis is still not drawn (2026-11-30, #2580); of the
427 conditions in the map data, periodontitis ranks 58th on 20 profiles and gingivitis 204th on 4 (#2605). The
rerun must re-derive it from its own outputs rather than carry it over: it builds
its matrix under #828's strain rollup default, and periodontitis sits close
enough to the width cut that another matrix can move it back out, taking the
Subgingival dental plaque block and the cuts' contents above with it.

With `--include-other-conditions`, conditions outside the width cut are
assigned to a pooled Other row. The panel note uses the build's recorded
membership to distinguish this from omission and reports whether that row is
drawn in the particular panel. Assignment is not contribution: when a pooled
condition's body site is binned out, or its Other cells are masked, none of its
profiles reach a drawn Other cell, so the note says "assigned to" rather than
"included in". A masked pool or a condition-focused cut that excludes Other
does not display those conditions. Repeated requested labels are reported once,
in their first-request order.

Each cut fixes one axis and derives the other from the data: naming conditions
keeps the body sites those conditions were actually drawn in, naming body sites
keeps the conditions drawn in them, and rows or column blocks left carrying no
value are dropped either way. So a cut never asserts that a condition was studied
in a site where it was not, and never renders a blank band.

Every cell is the same size in every figure, the combined one included. A cut
holding only a few conditions is padded with blank rows rather than stretched to
fill the panel, so a cell in the three-row oral cut is the same square as a cell
in the 42-row Feces cut and the two can be compared by eye. The six colour bars lie
flat in a band under each cut rather than stacked down its side: stacked, their
height would set the figure's height, and a two-row cut would have to be padded
out with empty rows to give them room or let them collapse into hairlines.

The cuts are a redraw and not a re-analysis. They use the same cell values, the
same masking, the same row order and cluster ids from the single clustering of
the full matrix, and the same per-trait colour ranges, taken from the full matrix
rather than recomputed per cut, so a given cell is the same colour in every
figure it appears in.

What these figures do not yet do is state a condition's increased-versus-decreased
signature directly: they place the two directions side by side and leave the
comparison to the reader. The paired contrast that would state it is already
computed for the third figure, one value per study per trait, and could be drawn
per condition on a diverging scale; that is a change of quantity, not of layout,
and is not attempted here.

## Slide versions of the maps

At slide size the publication maps' row labels cannot be read, so the review deck shows
versions drawn for the slide's shape by `just table1-map-slides`
(`src/mtp/table1_map_slides.py`, #2637), which writes `table1_map_<name>.png` and `.svg`
to `data/derived/table1_map_slides/`. The publication maps are unchanged.

They are a redraw of the same cells. The module rebuilds the matrix with this recipe's own
code and defaults and stops unless it reproduces the four tables `just table1-trait-maps`
wrote, byte for byte; the row selection, the colours and the 98th-percentile colour ranges
are the publication maps'. Only the layout differs:

- `focus_feces` and `focus_feces_other` keep one row per condition in the clustered order,
  wrapped into two side-by-side panels.
- `condition_body_site_heatmap`, `focus_cervical` and `focus_oral` draw one row per drawn
  condition and body site, grouped by site, so undrawn combinations take no room. The
  combined map wraps into three panels; the two small cuts print each share in its cell.
- Columns are numbered by trait, or named on the two small cuts, with `+` for increased and
  `−` for decreased signatures. A key under the cells gives each trait's name and colour range.

Every label is at least as large as the slide's caveat text (17 slide pixels); the recipe
stops when one does not fit, as the combined map's do not in DejaVu Sans, so it needs Arial or
Liberation Sans. The deck build refuses a slide whose text leaves the image too little room. The statements in the publication maps' headers are in the
slide's caveat and in `table1_map_slides_provenance.json`, with the code commit, the inputs'
SHA-256s and what each map draws. The deck build stops when the images are
missing. It refuses, or marks as a review build with `--allow-unverified`, images that changed,
were drawn from other tables or were drawn by older code, and does the same when the tables
predate the code of `just table1-trait-maps` (#2619).

## Third figure: paired directional shift

There is no aerobe-against-anaerobe contrast to test here, so each trait is
tested against itself across the two directions. Every study contributes one value
per trait, the mean increased fraction minus the mean decreased fraction over that
study's paired experiments; collapsing to the study first is the correction that
issue #133 asks for, since 512 of the 923 studies (55.5 per cent) contribute
more than one experiment.
A study counts as shifted up for a trait when that difference is positive and down
when it is negative; a difference within 1e-12 of zero is treated as a tie, since
at that magnitude it is floating-point residue of summing fractions rather than a
direction (no nonzero study contrast falls inside that band on the final-run
corpus). Ties are recorded
in the output table and excluded from the test rather than split between the
sides, which is why the denominator differs between traits. A trait whose every
study ties has no defined share: its share, interval, p and q are written blank
with status `all_tied`, it keeps its place in the six-trait family at p = 1, and
the figure draws no marker for it rather than a point at 0 that would read as
every study shifting down. Ties are common for the rarer traits — 317 studies for
arsenate reduction against 14 for facultative (aerobe or anaerobe) — and almost all of them
are studies with zero recorded trait annotations on both sides. This does not
establish biological absence. Each trait then gets a
two-sided exact binomial test against a half-and-half null with an exact
binomial 95 per cent interval, and the six p-values are Benjamini-Hochberg
corrected together as one family.
This focal family is registered as `mt-supp-table1-direction` in
`methods/multiple_testing_families.yaml` and written to the run's table as
`family_id` `table1_six_fractions`, containing every requested
trait-order entry, including unscored slots. The run's
`table1_traits_direction_shift.tsv` carries `family_id`, `family_size` and
`correction_method`. All q-values in the six-trait
paragraph below are BH within that family, not full-catalog Noel BY values;
unadjusted binomial p-values are nominal.

One boundary case is dropped rather than scored: a profile with no retained
annotation has no defined fraction, so its whole experiment pair is left out
(#228), as it is from the maps. Of the 43 such pairs, 17 have an empty decreased
side only, 7 an empty increased side only and 19 both. Scored as 0, the first
would push their studies toward "up", the second toward "down", and the third
would add zero contrasts: a small net push toward "up". Dropping them leaves
2,214 experiments and 923 studies. Scoring them as 0 instead, as this test did
before #228, keeps all 932 studies and changes no conclusion — the largest
movement is moderately halophilic's share, 0.573 with them against 0.571
without.

This figure reads the profile table directly rather than the heatmap matrix, so
it is unaffected by the axis cuts above: every study on the shared basis
contributes, not only those on a drawn row.

The counts, shares, q-values and correlations in this section are the final
rerun's `table1_traits_direction_shift.tsv` and
`table1_traits_contrast_correlation.tsv` (run at code commit `3815ec0e`,
matrix sha256 `dd20b920…`), checked against those tables on 2026-11-30 (#2552).

Over 923 studies, five of the six traits sit on the increased side and one on
the decreased side. Facultative (aerobe or anaerobe) shifts up in 530 of 909 scored
studies (share 0.583, q = 3.7e-06), moderately halophilic in 473 of 829
(0.571, q = 0.00016), arsenate reduction in 341 of 606 (0.563, q = 0.0027),
sphere shaped in 466 of 833 (0.559, q = 0.0010), and coccus shaped in 487 of 897
(0.543, q = 0.011). Cellulose catabolic process runs the other way, shifting up
in only 331 of 763 studies (0.434, q = 0.00058). These directions agree
trait-for-trait with the composition arm's paired t-test on the same matrix,
which also places cellulose catabolic process alone on the decreased side — the
same corpus and the same six traits, so this is a robustness check against
study-level dependence (issue #133), not an independent line of evidence and
not a reproduction of the published Table 1 baseline. The
effect sizes are small: every trait sits within about eight points of 0.5, and
the significance comes from the number of studies rather than from the size of
the shift, which is worth stating explicitly next to the q-values.

The right panel reports descriptive Spearman rank correlations between traits
across those per-study contrasts. These still depend on the profile totals:
differencing and study-level averaging do not remove compositional effects.
Closure can produce positive as well as negative component correlations, so
neither sign alone establishes biological association. Coccus shaped and sphere
shaped correlate at rho = 0.47 over 923
studies, which is high enough to treat them as overlapping evidence rather than
two independent lines of it. This is descriptive overlap, not proof of semantic
equivalence or independent mechanisms. Keep their distinct IDs unless source
evidence justifies a separately defined grouping (#189).
Facultative (aerobe or anaerobe) correlates positively with coccus shaped (0.46),
arsenate reduction (0.39), and moderately halophilic (0.39), and negatively with
cellulose catabolic process (-0.26); arsenate reduction and moderately halophilic
correlate at 0.36, and cellulose catabolic process and moderately halophilic at
-0.20. A pair is omitted rather than written as a
missing value if either series is constant, since Spearman is undefined there.
The fifteen pairwise Spearman p-values are reported uncorrected, unlike the six
binomial p-values; they describe the redundancy between traits rather than
supporting a claim of their own. `table1_traits_contrast_correlation.tsv` appends
`p_value_type` (`nominal` when tested, `not_tested` when no finite p-value exists)
and `n_tests` (the number of finite Spearman p-values in the table).

The separate [paired log-ratio analysis](table1_paired_log_ratios.md) tests
reference-explicit relative contrasts for all 15 trait pairs. It reports zero
exclusions and the resulting conditional study populations. It does not replace
these fraction results or turn them into absolute abundance claims.

### Exported correction-family columns

`table1_traits_direction_shift.tsv` exports the correction family and its size on
every row alongside `binomial_p`, `bh_q`, and `status`. The exported family columns
were added in commit `c86a312` (PR #241). In `src/mtp/table1_trait_maps.py`,
`write_shift_table` writes the header columns `family_id`, `family_size`, and
`correction_method`, populated with `SHIFT_FAMILY_ID` (`table1_six_fractions`),
`len(result.shifts)` (the length of the supplied trait list), and
`SHIFT_CORRECTION` (`Benjamini-Hochberg`). Every trait in `trait_order` is included
in the family: `compute_direction_shifts` pads it at `p = 1.0` when it has no
scored study and applies Benjamini-Hochberg correction to the whole list.
Untestable traits stay inside the correction family
(`family_size = len(result.shifts)`) while their exported `binomial_p` and `bh_q`
cells remain blank. A reader joining this table to the composition arm's
per-stratum BH tables or to the enrichment arm's global FDR can therefore
distinguish the production `family_id = "table1_six_fractions"`
(`family_size = 6`, `correction_method = "Benjamini-Hochberg"`) directly from the
exported row (#178, #289, #1415).

`family_id` remains the constant `table1_six_fractions` even when the supplied
trait list is not six long; the production callers `table1_trait_maps.main`,
`calibration.fraction_sign_test`, `calibration.screened_fraction_sign_test`,
`contrast_orientation.comparison_rows`, and `integrated_evidence.fraction_sign_records`
all use the six Table 1 traits through `TRAIT_ORDER`, explicitly or by default.

## Evidence marks on the maps (#172)

The combined figure and the four cuts carry three kinds of evidence. Each has its
own rule, its own mark and its own legend line, and none of them is a cell-level
significance test. Produced by `src/mtp/table1_evidence.py` inside
`just table1-trait-maps`; drawn by `src/mtp/guild_maps.py`.

- **Aggregated profile-level support (solid outline).** The enrichment arm's own
  per-profile calls are read from its unfiltered global-FDR results
  (`scripts/trait_enrichment.py --all-results-output`, which `just analyze` writes to
  `data/derived/trait_enrichment_all_results.tsv`), not recomputed. The reader verifies
  upper-tail global Benjamini-Hochberg adjustment (`FDR-Scope: global` and global BH
  q-values across the full profile-by-trait table, #2739) and binds the result file to
  the plotted corpus and ORA profile eligibility (`#2740`). For support, supply the
  original ORA profiles and full taxon matrix in the core run or as sibling tables
  beside the profile input. Their SHA-256 hashes must match those in the results.
  For a `profile_corpus` background, pass the original taxon membership file with
  `--corpus-taxa-file`. Its bytes must match the recorded corpus hash, and only
  those taxa contribute to background trait counts.
  The expected family crosses every paired profile with a positive taxon draw and
  every retained ORA trait carried by at least one background taxon, including traits
  outside Table 1. Before drawing support, the reader verifies that the full family
  is present and that every call agrees with the declared q and minimum-fold thresholds.
  A study supports a
  cell when at least one of its tested profiles there is called; the cell is outlined
  when a strict majority of at least two eligible studies support it. That is a
  descriptive rule. It has no cell-level p- or q-value, and
  `table1_traits_cell_support.tsv` carries none. Matching the arm's profile calls says
  nothing about the calibration of this rule (#177). The same table reports the
  stricter alternative, where a study supports a cell only when most of its own tested
  profiles there are called, so a study with many experiments gets no more chances
  than a study with one. A corpus profile with no result row (for example, zero
  matched background taxa in ORA) is counted as untested, never as a miss. Without the
  enrichment results (or if an auto-discovered sibling
  `trait_enrichment_all_results.tsv` fails validation and is skipped with a warning)
  the figures say that support is not drawn, and rerunning without
  enrichment removes any earlier `table1_traits_cell_support.tsv` so disk outputs match
  provenance (#2741). Any Table 1 trait with zero rows in a valid ORA export (for
  example, zero background carriers in a subset corpus) is flagged in the run report,
  the figure legend and `table1_traits_evidence_provenance.json`. In `--core-run` mode,
  enrichment support binds strictly to the core bundle's `ora_profiles` and
  `taxa_matrix` products. The count and ORA profile types have different cohorts and
  coverage rules. The core run records ORA consumption in
  `table1_traits_ora_core_consumption.json` and binds that record in the count
  `core_consumption.json`. Each record has its own coverage table. An explicit-input
  run requires a different output directory when the destination contains the core
  ORA record or its coverage table.
- **Body-site composition contrast (triangle above a trait's two columns).** The
  composition arm's study-level paired test, run per exact body-site label. A triangle
  (`▲` higher share in increased signatures, `▼` higher share in decreased signatures)
  is drawn once per trait when at least one cell in those two columns is visible. It is a
  statement about the whole site and tests no single condition in the column. A site
  clearing the pair floor where fewer than two traits pass selection is recorded as
  `site_fewer_than_two_selected_traits` rather than aborting the run.
- **Condition-by-body-site composition contrast (dotted inner outline).** The same
  test inside one harmonized condition cohort of a tested site (merging HIV condition
  aliases and restricting HIV to paired HIV-versus-control contrasts, matching the
  plotted condition rows; #2605, #2675, #2738), drawn on the side it favours.

Inference never reads the figure (#176). Site-level tests run on exact source
body-site labels over the population the maps draw (human by default, or all hosts with
`--include-non-human`, paired, zero-total pairs
excluded; blank condition or body-site strings never form strata or cells), cell-level evidence uses the harmonized condition cohorts and paired HIV
contrast policy of `mtp.condition_harmonization` (#2738), and the correction families
are fixed before anything is drawn. Top-N cuts, masking and the pooled Other row and
column only decide where a result lands; `display_status` in each table records that
(`drawn`, `no_signal`, `below_min_studies`, `not_sampled`, `condition_not_drawn`,
`trait_not_drawn` when the body site is drawn in the figure but the trait is outside
the six displayed Table 1 columns, `site_not_drawn` when the body site itself is
absent or pooled into Other, and `site_drawn` for displayed traits on drawn site-level
rows; #2742). The pooled Other block is never marked, because it is not one label. A
study enters a site's test once, as the mean of all its pairs in that site, however
many conditions or experiments it has. The legend counts only the marks a figure draws
and states the corpus-wide count beside it (#216).

What the composition marks take from the arm unchanged:

- denominator: the sum of every retained non-MediaDive trait column
- trait selection, log1p(per-mille share) transform and z-scoring: mtp.native_composition
- sampling unit: each pair's increased-minus-decreased z contrast, averaged to one value per unique study in the stratum, whatever its conditions
- test: two-sided one-sample t-test of the study values against 0
- site family: Benjamini-Hochberg over every trait the stratum selects, with untestable traits entering at p = 1

Every way they differ, from `COMPOSITION_DEPARTURES`, which the figure legend also
renders (#215):

| aspect | composition arm (`scripts/create_trait_profile_infographic.py` on main) | these marks |
| --- | --- | --- |
| strata | body_site_group from the heatmap pair metadata: the top body sites plus a pooled Other, each kept at 50 or more pairs, plus Feces and Feces-excluded | exact source body-site labels with 50 or more eligible pairs; no pooled Other or Feces-excluded stratum, because those pools are defined by a display cut |
| zero totals | zero-total profiles stay in, with every share 0, through selection, z-scoring and the test | a pair with a zero retained-annotation total on either side is left out first, as the maps leave it out, because its shares are undefined |
| condition contrasts | none; conditions are only summarised descriptively | the site test repeated inside each harmonized condition cohort (with paired HIV-vs-control eligibility) having at least 2 studies, on the site's selection and z scale, in one Benjamini-Hochberg family over every such condition, site and trait |
| cutoff | q-values published without a cutoff | q <= 0.05, chosen here for display |

The six traits were selected on this corpus, so no mark confirms them independently.
Each contrast row also carries the q-value in a six-trait family, labelled as a
sensitivity column only.

### The #215 departures table, re-read against `3afeecd`

The table posted on #215 for the closed PR #173 compared that reimplementation with
the arm at `3afeecd`. Re-reading `3afeecd`'s
`scripts/create_trait_profile_infographic.py`:

- **Correction family.** The arm computes `benjamini_hochberg(p_value.fillna(1.0))`, so
  a selected trait it cannot test enters the family at p = 1. #173 corrected over
  tested traits only, so "the same selection and family" was not exact. These marks
  follow the arm.
- **Strata.** `body_site_group` holds the heatmap's top body sites plus a pooled Other
  (521 of 2,335 pairs in that commit's
  `trait-visualization/study_trait_profile_paired_enrichment_metadata.tsv`), so the arm
  itself tests a display-defined pool. The row was accurate about the floor
  of 50 pairs but did not say this.
- **Zero totals.** At `3afeecd` zero-total profiles enter selection and z-scoring as
  well as the test, so excluding them changes the z scale, not only the test
  population. The row named only the test.
- **Test floor.** The arm refuses a column with fewer than 3 pairs; #173 required 3
  unique studies. Not listed.
- Sampling unit, denominator and cutoff were described correctly.

Since then the arm on main has moved: it uses the non-MediaDive denominator and emits
study-level `study_p_value` and `study_q_value` alongside the pair-level test. These
marks use that study-level path through `mtp.native_composition`, so the denominator
and sampling unit are no longer departures.

### First run

From `just table1-trait-maps` on the committed final-rerun `study_trait_profiles_wide.tsv.gz`
(decompressed sha256 `dd20b920…`, `.gz` sha256 `c95d4776…`; 5,629 profile rows, 342 retained
traits under `facultative_union_v1`; 923 studies after 43 zero-total pairs are excluded),
without enrichment results, so no support outlines:

- Only Feces (1,393 pairs) and Saliva (155 pairs) clear the 50-pair floor; the other
  145 sites are recorded as below it. Feces selects 335 traits and Saliva 307.
- In Feces, over 583 studies and 298 source conditions, all six traits are significant within
  the site's family (`n = 335`): facultative (aerobe or anaerobe) +0.306 z (q 5.1e-08),
  moderately halophilic +0.272 z (q 5.1e-08), arsenate reduction +0.241 z (q 1.5e-04),
  coccus shaped +0.197 z (q 1.1e-03), sphere shaped +0.182 z (q 1.4e-03), and cellulose
  catabolic process -0.197 z (q 1.7e-03). Across fecal studies, five traits contributed
  a higher share of retained annotations to increased signatures, while cellulose
  catabolism contributed a higher share to decreased signatures.
- In Saliva (64 studies) none of the six reaches q <= 0.05; the smallest q is 0.97.
- Of 28,866 tested harmonized condition-by-site contrasts (642 across the six Table 1
  traits), none reaches q <= 0.05 (smallest q 0.32), so no dotted outline is drawn.

### Manuscript cohort of 548 case–control studies

The manuscript run starts with 935 pairs (1,870 profiles) and 342 retained traits.
Fifteen pairs have zero retained annotations on at least one side, leaving 920
pairs from 541 studies for the maps. The original enrichment arm tested 639,540
profile–trait combinations and called 37,324 at global BH q ≤ 0.001 and fold ≥ 1.5.
The maps use those calls, including their thresholds and complete testing family.

| Aggregated profile-level support | Any called profile in a study | Majority of that study’s tested profiles called |
| --- | ---: | ---: |
| Supported direction-specific cells, across all exact sites and conditions | 17 | 11 |
| Supported direction-specific cells visible on the combined map | 11 | 10 |
| Visible condition–site–trait combinations with support in at least one direction | 9 | 8 |
| Visible combinations with support in both directions | 2 | 2 |

Each rule requires a strict majority of at least two eligible studies. Of
4,044 condition–site–trait–direction records, 924 met that study floor. The two
combinations with support in both directions were coccus-shaped and sphere-shaped
annotations in fecal signatures from gastric cancer studies. For coccus shape,
two of three studies supported each direction. For sphere shape, all three did.
Both findings persisted under the stricter rule. These outlines describe how
often the profile-level calls recur. None of the six traits passed the separate
condition-by-site composition test at BH q ≤ 0.05.

Feces (351 studies, 589 pairs) and Saliva (42 studies, 67 pairs) cleared the
50-pair floor for pooled site contrasts. All six Table 1 traits met the site
threshold in Feces. Five had higher standardized annotation shares in increased
signatures, and cellulose catabolism had a higher share in decreased signatures.
None of the six met the site threshold in Saliva. The global ORA correction
retained the seven studies whose pairs lacked nonzero annotation totals for the maps.

The cervical focus panel shows human papilloma virus infection in pooled Other
sites. The oral focus panel shows rheumatoid arthritis in Feces. Gingivitis and
periodontitis fall outside the top 60 conditions. Neither panel estimates a
site-specific oral or cervical effect on this cohort.

To reproduce the 548-study maps from the accepted run, set `arm` to its
`P-358485d/runs/tier12-phenotype/arms/ilyas` directory, and use a fresh output
directory. The count matrix SHA-256 begins `35cf3754`, the ORA profile matrix
`16206b7f`, the taxa matrix `6638849b` and the full enrichment results `54d8a59d`.
The output `table1_traits_evidence_provenance.json` records all four full hashes.
[Accepted run record](../docs/reviews/2026-11-27-final-rerun-record.md)

```sh
uv run python scripts/create_table1_trait_maps.py \
  --profile-input "$arm/inputs/study_trait_profiles_wide.tsv" \
  --column-labels "$arm/inputs/taxa_trait_matrix_columns.tsv" \
  --experiments-input "$arm/inputs/experiments.tsv" \
  --full-dump-input "$arm/inputs/full_dump.csv" \
  --enrichment-results "$arm/trait_enrichment_all_results.tsv" \
  --output-dir "$out" --code-commit "$(git rev-parse HEAD)"
```

The `table1_traits_cell_support.tsv` columns `support_status`,
`alternative_support_status` and `display_status` give the row-level evidence
for the table above. The six PNGs in the same directory include the combined
map, four focus panels and the paired directional shift.

## Reproducing

### Dump dates and output ownership

The Table 1 figures and both JSON records identify the source of the BugSigDB
date. A verified core run binds the dump to the tables through its manifest.
With explicit inputs, `--full-dump-input` declares the source. The operator is
responsible for supplying the matching dump. If either `--profile-input` or
`--experiments-input` is supplied without a dump, the date is unknown. Only
the default table paths used without either flag can inherit the repository
default dump. A missing date stays blank in the TSVs and null in JSON.

Use a fresh destination when switching from a verified core run to explicit
inputs. The count consumer owns `core_consumption.json` and its coverage TSV.
The enrichment consumer has a separate `table1_traits_ora_core_consumption.json`
and coverage TSV. Even the original count-only record protects the entire
output directory. An explicit-input run stops before writing if it encounters
either consumer's receipt or coverage file.

### Outputs

All statistics use scipy (binomtest, false_discovery_control, spearmanr) rather
than hand-rolled implementations. The six figures, their six map and directional-shift
tables, the composition and optional cell-support evidence tables, and their provenance
JSON sidecars (`corpus_identity.json` and `table1_traits_evidence_provenance.json`)
are produced by `src/mtp/table1_trait_maps.py`, driven deterministically by
`just table1-trait-maps`, which shares its zero-total pair exclusion, matrix
construction, masking, row clustering, and table writing with
`src/mtp/guild_maps.py` rather than duplicating them. The BugSigDB export
timestamp is read from the dump's leading comment line and recorded in every
output table. PNG export runs through kaleido
1.x, which drives a headless Chrome. For a reproducible figure run, run
`just get-chrome` once first: it downloads (~170 MB) a version-pinned Chrome for
Testing build that kaleido then prefers over any system Chrome, which would
otherwise be whatever version the machine carries (plotly's `plotly_get_chrome`
is equivalent). Without any Chrome the recipe fails only at the figure-writing
step, with every backing table already written to disk; the corpus-cascade
report prints to stdout either way. None of the statistics depend on Chrome.

## Vintage

All numbers in this note are from the **pinned BugSigDBExports v1.3.1 release**
(Zenodo 10.5281/zenodo.19740674, downloaded with SHA verification by main's
`download_exports`), the same vintage both other arms pin (issues #115/#130,
resolved by PR #150). The dump's internal timestamp, 2026-04-24_00:41_UTC, is
recorded in every output table. An earlier draft of this note carried numbers
from an unpinned devel-branch export; those are superseded.

The pipeline code and this description were drafted with the assistance of a
coding agent (Claude Code) and reviewed by the author.
