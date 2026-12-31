# Manuscript Figures 1, 8A, 8B, and S7 (548-Study Human Case–Control Corpus)

Self-contained publication figure scripts (`PNG`, `PDF`, `SVG`), table producer, and
SHA-256–verified backing tables (`TSV`) for **Figures 1, 8A, 8B, and S7** on the curated
548-study human case–control corpus (935 paired comparisons, 1,870 directional taxon lists,
342 `facultative_union_v1` non-MediaDive KG-Microbe/METPO traits).

All values summarize curated KG-Microbe/METPO trait annotations among reported BugSigDB
differential-abundance taxon signatures rather than direct *in vivo* organism abundance or
physiological activity.

## Print Sizing, Typography & Automated Collision Checks

Every figure is drawn at **7.0 in width** without in-artwork suptitles or bottom footnotes so
that when placed at **6.5 in page width** in print (`scale = 6.5 / 7.0`):

- Every text element renders at **≥ 6.0 pt** (minimum drawn text ≥ 6.5 pt).
- Every line and border renders at **≥ 0.50 pt** (minimum drawn stroke ≥ 0.56 pt).
- Both drawing scripts share `_figure_utils.py`, which automatically verifies placed-width font
  sizes, stroke weights, canvas containment, zero text-on-text overlaps, zero leader-line
  crossings, zero leader-line-against-text intersections, and (for the scatter landscapes) zero
  text-against-marker collisions before saving.

## Included Scripts, Backing Tables, and Figures

1. **Main Figure 1 — Head-to-Toe 15-Site Anatomical Trait-Annotation Sankey:**
   - **Script:** `draw_fig1_anatomy_15site_sankey.py`
   - **Inputs (`tables/`):**
     - `anatomy_15site_three_arm_summary.tsv` (`SHA-256 = a79e461635f7c92ac771924ac751fed54c9fe7b7b2026016e01eaf6233deca74`)
     - `anatomy_15site_all_traits_detail.tsv` (`SHA-256 = 57d25d363f6a73e407552364d312a98178734acd51edb6477ab6e8f871a56bad`)
     - Byte-identical to the archived outputs in
       `trait-visualization/trait-profile-investigation/anatomical-15site-tier1-2-subject-controls/`
       (produced by `python -m mtp.anatomical_15site_synthesis` on core run
       `run-45e0c71a8fe14187b887a50644283250` at commit `d40e9061bc658fa8755ab09ad92ea4bb767ed59b`).
   - **Output (`figures/`):**
     - `fig_anatomy_15site_fig1_sankey.{png,pdf,svg}` (`7.0 × 8.15 in`): 15 head-to-toe anatomical
       regions colored by six non-red/non-blue organ systems, `O₂` shift circles matching Table S-5
       (`○` open = 3, `●` filled = 4, `◐` Mixed / Neutral = 8), 59 Sankey ribbons, thickness-ordered
       candidate traits (`Cellulose breakdown`, `Xylan breakdown`, `Lignin breakdown†`,
       `Arsenate reduction†`, `Thiosulfate oxidation†`, `Coccus shaped‡`, `Sphere shaped‡`), and
       15-cell connected-site mini-heatmaps.
   - **Size scales (`#3004`):** Both visual size encodings use compressed square-root scales rather
     than linear proportion, with real count anchors shown in their respective keys:
     - *Anatomical site circles:* circle area increases with the region's trait-profile count (`12`
       to `1,190`) on a square-root scale with a minimum size: relative area equals
       `0.095 + 0.905 * sqrt(count / max_count)` (`r_max = 0.112 in`).
     - *Sankey ribbons:* ribbon thickness in inches equals `0.0080 * sqrt(n_conditions)` across the
       regional BugSigDB condition counts (`4` to `138`).
   - **Regional link-selection rule (`#3005`):** Each region connects to up to two disease-increased
     and two disease-decreased traits (59 links total) among the 14 candidate traits whose
     study-level sign vote does not contradict `study_dz`. Matching
     `mtp.anatomical_15site_synthesis`, `select_directional` first prefers candidate traits with at
     least two non-tied studies (`noel_active >= 2`, `MIN_SCORED_STUDIES_PRIMARY = 2`) and only then
     ranks by `|study_dz|` (selecting `aerobic` over `lignin breakdown` for Skin decreased, and
     `acetogenesis` over `thiosulfate oxidation` for Stomach & esophagus increased).

2. **Main Figures 8A & 8B and Supplementary Figure S7 — Paired-Shift & ORA Landscapes:**
   - **Drawing script:** `draw_fig8_and_figS7_landscapes.py`
   - **Table producer (`#3006`):** `build_fig8_ora_table.py`
   - **Input (`tables/`):**
     - `fig8_trait_shift_vs_ora_342_traits.tsv` (`SHA-256 = e93272d3efc1c1956ab7218e6b3152aad9f66c43ce7a634ae5f280014514a30c`)
   - **Outputs (`figures/`):**
     - `fig8a_paired_trait_shift_landscape.{png,pdf,svg}` (**Figure 8A**, `7.0 × 4.30 in`):
       equal-weight study-mean paired shift (`Δz`) vs. percentage of non-tied studies shifting
       up across 314 active traits (`r = 0.78`; 9 BY and 27 BH calls at `q ≤ 0.05`).
     - `fig8b_paired_shift_vs_ora_direction.{png,pdf,svg}` (**Figure 8B**, `7.0 × 3.75 in`):
       equal-weight study-mean paired shift (`Δz`) vs. percentage of ORA-enriched lists increased
       in disease across 294 traits with ≥10 enriched lists (`r = 0.49`; 209 of 294 traits and 8 of
       9 BY calls agree in sign).
     - `figS7_ora_direction_landscape.{png,pdf,svg}` (**Figure S7**, `7.0 × 4.65 in`,
       single-panel): equal-weight study-mean binary ORA call difference (`ΔORA`) vs. percentage
       of non-tied studies favoring increased signatures across 294 traits (`r = 0.72`; 0 BY and
       2 BH calls at `q ≤ 0.05`).
   - **Unified highlight set (`#3003`):** All three panels mark the **nine traits that pass
     Analysis A**, `study_t_q_by <= 0.05` on the equal-weight study-mean paired shift (`#3030`):
     - *Passes Analysis A, higher in disease (4 traits, red upward triangles `▲`):* `Facultative (aerobe/anaer.)`
       (`METPO:1000608`), `Arsenate reduction` (`METPO:2000103|pathways:arsenate_reduction`),
       `Lignin breakdown` (`METPO:2000103|GO:0046274`), and `Aerobic` (`METPO:1000602`).
     - *Passes Analysis A, lower in disease (5 traits, blue downward triangles `▼`):* `High temp. optimum`
       (`METPO:1000447`), `Acetogenesis` (`METPO:1000845`), `Low pH delta` (`METPO:1000474`),
       `Cellulose breakdown` (`METPO:2000103|GO:0030245`), and `Xylan breakdown`
       (`METPO:2000103|GO:0045493`).
     - *Other labeled traits (5 traits, dark-gray circles `●`/`○`):* `Anaerobic` (`METPO:1000603`),
       `Thiosulfate oxidation` (`METPO:2000103|pathways:thiosulfate_oxidation`),
       `Moderately halophilic` (`METPO:1000623`), `Coccus shaped` (`METPO:1000668`), and
       `Fermentation` (`METPO:1002005`), plus an orange diamond (`◆`) in Figure S7 for
       `Cell length very small` (`METPO:1000883`, `ORA BH q = 0.012`).

## Provenance & Column Rules for `fig8_trait_shift_vs_ora_342_traits.tsv` (`#3006`)

`build_fig8_ora_table.py` builds the 342-row, 35-column table by joining the committed 17-column
paired-shift and sign-test summary table
`trait-visualization/archive/manuscript-figs-3-5-s5/slide40_342_union_traits_summary.tsv`
(`SHA-256 = 79c5ce5ebe40c533f219d77deff850fe78c13d9ff1f3b9414ad553ffda11f525`) with directional
ORA columns computed from the accepted 548-study Tier 1+2 phenotype core run
**`run-45e0c71a8fe14187b887a50644283250`** produced at commit
**`358485dd62b804254babe4a9b6d27f0b371205df`**:

| Input file (relative to `--core-run`) | SHA-256 |
| :--- | :--- |
| `steps/count_profiles/derived/study_trait_profiles_wide.tsv` | `35cf3754bad880cd25d72fa5ffa4b50376050781e0bb92de93a553804dc09e24` |
| `steps/ora_profiles/derived/study_trait_profiles_ora_wide.tsv` | `16206b7f85e20988342a377d3255a86ce895b228a5bee75ae1795da9971ece4b` |
| `steps/taxa_matrix/derived/taxa_trait_matrix.tsv` | `6638849b04137de73cad556446a1de024765b2a64301f841386fd9ed7bf389af` |
| `steps/taxa_matrix/derived/taxa_trait_matrix_columns.tsv` | `db8cdc96a95a758d4685807a7eedc9967c468299d83c85c02e5102eb81774cae` |

### ORA Column Definitions

1. **List-level binary ORA call (`mtp.anatomical_15site_cooccurrence.compute_tier12_ora_upper_global`):**
   For each of the `1,870` directional taxon lists (`935` comparisons × `{inc, dec}`) and `342`
   `facultative_union_v1` traits, a one-tailed upper hypergeometric survival test $P(X \ge k)$ is
   evaluated against the $M = 5,829$ unique background BugSigDB taxa in `taxa_trait_matrix.tsv`
   ($K = \text{background\_k}$ taxa with annotation count $> 0$, list size $n = \text{taxa\_count}$).
   *P* values are adjusted globally with Benjamini–Hochberg across all `639,540` testable
   `(list, trait)` cells (`1,870 × 342`). A list is called enriched ($h_{s,e,d,t} = 1$, else `0`) at
   **`BH q <= 0.001`** and **fold enrichment `(k / n) / (K / M) >= 1.5`**.
2. **List-balance columns (Figure 8B y-axis):**
   - `ora_inc_lists`: sum of $h_{s,e,\text{inc},t}$ across all 935 increased-in-disease lists.
   - `ora_dec_lists`: sum of $h_{s,e,\text{dec},t}$ across all 935 decreased-in-disease lists.
   - `ora_total_lists`: `ora_inc_lists + ora_dec_lists` (`>= 10` selects the 294 traits in 8B and S7).
   - `ora_net_lists`: `ora_inc_lists - ora_dec_lists`.
   - `ora_pct_inc_lists`: `100 * ora_inc_lists / ora_total_lists` when `ora_total_lists > 0`, else empty (`NaN`).
3. **Study-level paired ORA direction & sign-test columns (Figure S7):**
   Within each study $s \in \{1, \dots, 548\}$ with $m_s \ge 1$ comparisons, each comparison's paired
   binary call difference $d_{s,e,t} = h_{s,e,\text{inc},t} - h_{s,e,\text{dec},t} \in \{-1, 0, +1\}$
   is summed to $S_{s,t} = \sum_{e=1}^{m_s} d_{s,e,t}$ and averaged to $\bar{d}_{s,t} = S_{s,t} / m_s$:
   - `ora_studies_up`: count of studies with $S_{s,t} > 0$.
   - `ora_studies_down`: count of studies with $S_{s,t} < 0$.
   - `ora_studies_scored`: `ora_studies_up + ora_studies_down` (non-tied studies).
   - `ora_studies_tied`: `548 - ora_studies_scored`. Studies with $S_{s,t} = 0$ (either unenriched or
     with equal `inc` and `dec` hit counts within the study) are excluded from the sign-test
     denominator and `ora_study_pct_up`, and retained as `0` in `ora_study_mean_delta`.
   - `ora_study_pct_up`: `100 * ora_studies_up / ora_studies_scored` when `ora_studies_scored > 0`, else empty (`NaN`).
   - `ora_study_mean_delta`: equal-weight mean of $\bar{d}_{s,t}$ across all 548 studies.
   - `ora_direction_p`: two-sided exact binomial test *p* value
     (`scipy.stats.binomtest(ora_studies_up, ora_studies_scored, p=0.5, alternative="two-sided")`)
     when `ora_studies_scored > 0`, else empty (`NaN`).
   - `ora_direction_by_q`, `ora_direction_bh_q`: BY and BH adjusted *q* values across all 342 traits
     (`family_size = 342`, substituting `p = 1.0` when `ora_studies_scored == 0`).

## Regeneration Commands

From the repository root:

```bash
# Optional: rebuild and verify tables/fig8_trait_shift_vs_ora_342_traits.tsv from CORE_RUN
uv run python trait-visualization/trait-profile-investigation/manuscript-draft-figures-548/build_fig8_ora_table.py \
  --core-run "$CORE_RUN"

# Render Figures 1, 8A, 8B, and S7 from the SHA-256-verified tables in tables/
uv run python trait-visualization/trait-profile-investigation/manuscript-draft-figures-548/draw_fig1_anatomy_15site_sankey.py
uv run python trait-visualization/trait-profile-investigation/manuscript-draft-figures-548/draw_fig8_and_figS7_landscapes.py
```
