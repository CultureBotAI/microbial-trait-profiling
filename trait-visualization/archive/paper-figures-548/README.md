# Tables behind four figures of the 548-study paper (#2978)

The figures are drawn by `scripts/adhoc/issue2978_paper_figures.py`, which checks the
SHA-256 of every table before it reads it:

```sh
just paper-figures-548 FRESH_DIRECTORY                 # all four
just paper-figures-548 FRESH_DIRECTORY disease-tests   # one
```

| Figure | Tables |
| --- | --- |
| `trait-calls` | `fig8_trait_shift_vs_ora_342_traits.tsv` of `trait-profile-investigation/manuscript-draft-figures-548/tables/` (#3006), not copied here |
| `shift-counts` | `marked_shifts_per_trait.tsv`, `marked_shifts_per_comparison.tsv` |
| `disease-tests` | `pd_condition_taxon_trait_network_condition_taxon_tests.tsv`, `pd_condition_taxon_trait_network_condition_trait_tests.tsv` |
| `parkinson-profile` | the three `pd_ecological_reporter_combined_*.tsv` tables, and the trait tests above as a cross-check |

The five `pd_*` tables share their names with files in
`trait-profile-investigation/PD-cellulose/`. Those describe the larger human corpus of
5,629 profiles; these describe the 548 case-control studies with 1,870 profiles.

## How the tables were made

**The five `pd_*` tables** come from the phenotype core run
`run-45e0c71a8fe14187b887a50644283250` (commit `358485dd`). On 31 December 2026 the
generators at commit `ec5ce266` reproduced all five byte for byte. The generators write
over tracked files, so use a scratch checkout. With `CORE_RUN` set to the run directory:

```sh
for f in export_tables/derived/studies.tsv export_tables/derived/bugsigdb_taxa.tsv \
  taxa_matrix/derived/taxa_trait_matrix.tsv taxa_matrix/derived/taxa_trait_matrix_columns.tsv \
  count_profiles/derived/study_trait_profiles_wide.tsv; do
  ln -sf "$CORE_RUN/steps/$f" "data/derived/$(basename "$f")"
done
uv run python scripts/create_study_trait_profile_heatmap.py \
  --direction-basis group_1_vs_group_0 --full-dump-input "$FULL_DUMP"
just pd-significant-ecological-network
just pd-ecological-reporter-combined
```

`FULL_DUMP` is the BugSigDB export v1.3.1 named in `data/raw/download_provenance.json`.
The outputs are in `trait-visualization/trait-profile-investigation/PD-cellulose/`.

**The two `marked_shifts_*` tables** count the paired shifts with |Δz| ≥ 1 in
`composition_pair_delta_z.tsv` (935 comparisons by 342 traits), written by the three-test
table at commit `559ab0b8` from the same core run. The script checks the SHA-256 of the
matrix, which is too large to keep here:

```sh
just paper-figures-548-shift-counts composition_pair_delta_z.tsv FRESH_DIRECTORY
```

Compared on 31 December 2026 with the images made before this script was added:
`disease-tests` and `parkinson-profile` have identical pixels. `trait-calls` differs only
in how matplotlib 3.10 and 3.11 render letters. `shift-counts` shows the same bars in a
new layout, because the earlier image cut off the lower axis title.

Fonts and graphics libraries can change the bytes and the edges of letters. Each output
directory gets a `receipt.json` with the commit, library versions and hashes.
