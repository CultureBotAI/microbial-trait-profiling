# 15-Site Human Anatomical Three-Arm Trait-Annotation Synthesis

- **Host / sequencing scope:** `Homo sapiens`; `16S`, `WMS`.
- **Contrast population:** `disease_vs_healthy_tier1_2_subject_controls` (primary 548-study cohort retaining `bsdb:40013792-1`; pass `--exclude-within-patient` for the 547-study exclusion sensitivity); direction basis: `disease_vs_comparison` (#188).
- **Upstream trait matrix scope:** `phenotype` strain rollup (#788); `facultative_union_v1` trait-key policy (`342` retained non-MediaDive traits, merging `METPO:1000605`, `METPO:1000608`, and `METPO:1000612` into `METPO:1000608` displayed as `facultative (aerobe or anaerobe)`, #1129/#1138).
- **Corpus totals:** `548` unique studies, `211` recorded condition labels, `935` paired comparisons (`1870` profiles). Exact unmodified literal `body_site == "Feces"` defines stool (#1093, #1157, #2759), and the six source-verified experiment overrides match `mtp.anatomical_15site_cooccurrence` (#2713, #2752).
- **Candidate trait set:** declared 13-trait list `methods/trait_lists/density_headline_table1_phenotype.txt` (#1045/#1123) plus `METPO:1000602` (`aerobic`).
- **Journal-width figure geometry (`#2761`):** `7.2 x 9.6` in (1:1 double-column width), minimum font `6.10` pt, minimum stroke `0.55` pt, `0` text overlaps, `0` text/line crossings.

## Three-Arm Quantities & Concordance Rules

1. **Arm A (Trait shift, `study_dz`):** equal-weight study-mean paired transformed annotation-share contrast (`log1p(1000 * fraction)` standardized across paired input profiles with `ddof=0`; `comp_dz` and full-precision nominal `study_t_p` are persisted in `anatomy_15site_all_traits_detail.tsv`, #2756).
2. **Arm C (Noel `% up`):** percentage of non-tied studies (`|mean share diff| > 1e-12`) with higher untransformed trait-annotation share in increased than decreased lists, excluding complete experiment pairs where either direction has zero retained annotations (`methods/three_arm_statistics.md`). Candidate selection requires `>= 2` scorable studies when available; `50/50` study-vote splits are labeled `[C tied]` and never earn a strict three-arm concordance star (`★`, #2754).
3. **Arm B (ORA `inc/dec`):** profile counts enriched in the global upper-tail hypergeometric family (`mt-core-ora-upper-global`, Benjamini-Hochberg `q <= 0.001`, `fold >= 1.5`, validated against unique background `taxon_id` and hypergeometric support, #2758).
4. **Row 2 oxygen classification (`#2755`):** compares only `METPO:1000608` (`Facultative`) and `METPO:1000607` (`Obligately anaerobic`). Pair-level discordant quadrants (`Q a:b`) count `(Fac > 0, Obl < 0)` vs `(Fac < 0, Obl > 0)` pairs, while regional badges additionally require opposite regional study-mean signs (`Fac ↑ / Obl ↓` requires `μ_Fac >= +0.20`, `μ_Obl <= -0.20`, `Qa > Qb`; `Obl ↑ / Fac ↓ (Inv)` requires `μ_Obl >= +0.20`, `μ_Fac < 0`, `Qb > Qa`; positive means on both traits are labeled `Co-inc. (both +)`).

## Top-7 Well-Powered Anatomical Regions (`studies >= 12`, Ranked by `max |study_dz|`, `#2753`)

| Rank | Anatomical region | Pairs | Studies | Max `|study_dz|` | Row 2 oxygen (`Q`, `μ Fac/Obl`) | Lead increased trait (`study_dz`, `Arm C`, `ORA`) | Lead decreased trait (`study_dz`, `Arm C`, `ORA`) |
| ---: | --- | ---: | ---: | ---: | --- | --- | --- |
| 1 | Ocular surface & conjunctiva | 22 | 12 | `1.0924` | Mixed / Neutral (`Q 1:6`, `μ +0.27/+0.18`) | Arsenate reduction† ★ (`+0.39`, `82% (9/11)`, `2/1`) | Lignin catabolism† (`-1.09`, `38% (3/8)`, `0/0`) |
| 2 | Dental plaque & gingiva | 29 | 21 | `0.7312` | Co-inc. (both +) (`Q 4:13`, `μ +0.06/+0.73`) | Obligately anaerobic ★ (`+0.73`, `83% (15/18)`, `5/2`) | Aerobic ★ (`-0.45`, `26% (5/19)`, `1/3`) |
| 3 | Vagina & reproductive tract | 32 | 25 | `0.5370` | Co-inc. (both +) (`Q 5:10`, `μ +0.15/+0.47`) | Sphere shaped‡ ★ (`+0.54`, `61% (14/23)`, `9/5`) | High temp. optimum ★ (`-0.44`, `26% (5/19)`, `5/6`) |
| 4 | Uterine cervix & uterus | 21 | 15 | `0.5241` | Fac ↓ (Obl ≤ 0) (`Q 5:9`, `μ -0.52/-0.10`) | Lignin catabolism† ★ (`+0.39`, `80% (4/5)`, `1/0`) | Facultative (aerobe/anaerobe) (`-0.52`, `40% (6/15)`, `5/5`) |
| 5 | Oral mucosa & tongue | 31 | 19 | `0.4615` | Obl ↑ / Fac ↓ (Inv) (`Q 8:15`, `μ -0.35/+0.22`) | Acetogenesis (`+0.46`, `67% (6/9)`, `0/0`) | Facultative (aerobe/anaerobe) (`-0.35`, `37% (7/19)`, `2/2`) |
| 6 | Feces (stool) | 595 | 355 | `0.4301` | Fac ↑ / Obl ↓ (`Q 263:140`, `μ +0.40/-0.30`) | Arsenate reduction† ★ (`+0.43`, `64% (148/230)`, `49/25`) | Cellulose catabolism ★ (`-0.42`, `36% (111/311)`, `67/91`) |
| 7 | Upper airway, nasal & pharynx | 43 | 22 | `0.4011` | Obl ↑ / Fac ↓ (Inv) (`Q 6:14`, `μ -0.08/+0.21`) | Thiosulfate oxid. ★ (`+0.35`, `83% (5/6)`, `2/1`) | Cellulose catabolism ★ (`-0.40`, `27% (4/15)`, `1/3`) |

## Interpretation Limits (`methods/biological_interpretation.md`)

- Values measure alignment between taxa reported in BugSigDB differential-abundance signatures and organism-level KG-Microbe/METPO annotations; they do not measure in vivo physiological activity, patient-level trait abundance, oxygen exposure, or metabolite flux (#179).
- `Arsenate reduction` and `Lignin catabolism` (`†`) reflect narrow taxonomic rollup in Enterobacterales / *Escherichia*, and `Coccus shaped` / `Sphere shaped` (`‡`) are sensitive to per-taxon curation density (#189, #190).
- Anatomical strata with fewer than 10 studies are marked exploratory on the figure and in `low_support_lt10_studies`. All regional p-values in `anatomy_15site_all_traits_detail.tsv` are nominal.

## Regeneration

Regenerate the primary 548-study synthesis (and optional 547-study `--exclude-within-patient` sensitivity) from a verified Tier 1+2 `phenotype` core run (`facultative_union_v1`):

```sh
just anatomical-15site-tier1-2 <path-to-tier12-core-run> --overwrite
just anatomical-15site-tier1-2 <path-to-tier12-core-run> --exclude-within-patient --overwrite
```

Input and output SHA-256 digests are recorded in `provenance.json`.
