# 15-Site Human Anatomical Three-Arm Trait-Annotation Synthesis

- **Host / sequencing scope:** `Homo sapiens`; `16S`, `WMS`.
- **Contrast population:** `disease_vs_healthy_tier1_2_subject_controls`; direction basis: `disease_vs_comparison` (#188).
- **Upstream trait matrix scope:** `phenotype` strain rollup (#788); `facultative_union_v1` trait-key policy (`342` retained non-MediaDive traits, merging `METPO:1000605`, `METPO:1000608`, and `METPO:1000612` into `METPO:1000608` displayed as `facultative (aerobe or anaerobe)`, #1129/#1138).
- **Corpus totals:** `548` unique studies, `211` conditions, `935` paired comparisons (`1870` profiles). Exact literal `body_site == "Feces"` defines stool (#1093, #1157).
- **Candidate trait set:** declared 13-trait list `methods/trait_lists/density_headline_table1_phenotype.txt` (#1045/#1123) plus `METPO:1000602` (`aerobic`).

## Three-Arm Quantities

1. **Arm A (Trait shift, `study_dz`):** equal-weight study-mean paired transformed annotation-share contrast (`log1p(1000 * fraction)` standardized across paired input profiles with `ddof=0`; `comp_dz` is persisted alongside it in the TSV tables).
2. **Arm C (Noel `% up`):** percentage of non-tied studies (`|mean share diff| > 1e-12`) with higher untransformed trait-annotation share in increased than decreased lists.
3. **Arm B (ORA `inc/dec`):** profile counts enriched in the global upper-tail hypergeometric family (`mt-core-ora-upper-global`, Benjamini-Hochberg `q <= 0.001`, `fold >= 1.5`; `ora-study-enrichment-direction-v1`). Enrichment in decreased lists is upper-tail over-representation among decreased signatures, distinct from lower-tail depletion.

## Top-7 Well-Powered Anatomical Regions (`n >= 12` Studies)

| Anatomical region | Pairs | Studies | Row 2 oxygen quadrant (`Fac:Obl`) | Lead increased trait (`study_dz`, `Noel %`, `ORA`) | Lead decreased trait (`study_dz`, `Noel %`, `ORA`) |
| --- | ---: | ---: | --- | --- | --- |
| Feces (stool) | 595 | 355 | Facultative ↑ / Obl.↓ (`263:140`) | Arsenate reduction† (`+0.43`, `64%`, `49/25`) | Cellulose catabolism (`-0.42`, `36%`, `67/91`) |
| Dental plaque & gingiva | 29 | 21 | Obl. anaerobe ↑ (Inverts) (`4:13`) | Obligately anaerobic (`+0.73`, `83%`, `5/2`) | Aerobic (`-0.45`, `26%`, `1/3`) |
| Intestinal & colorectal mucosa | 33 | 16 | Obl. anaerobe ↑ (Inverts) (`7:11`) | Obligately anaerobic (`+0.37`, `69%`, `1/3`) | High temp. optimum (`-0.27`, `42%`, `0/0`) |
| Vagina & reproductive tract | 32 | 25 | Obl. anaerobe ↑ (Inverts) (`5:10`) | Sphere shaped‡ (`+0.54`, `61%`, `9/5`) | High temp. optimum (`-0.44`, `26%`, `5/6`) |
| Uterine cervix & uterus | 21 | 15 | Facultative ↓ (`5:9`) | Lignin catabolism† (`+0.39`, `80%`, `1/0`) | Facultative (aerobe/anaerobe) (`-0.52`, `40%`, `5/5`) |
| Upper airway, nasal & pharynx | 43 | 22 | Mixed / Balanced (`6:14`) | Thiosulfate oxid. (`+0.35`, `83%`, `2/1`) | Cellulose catabolism (`-0.40`, `27%`, `1/3`) |
| Ocular surface & conjunctiva | 22 | 12 | Mixed / Balanced (`1:6`) | Arsenate reduction† (`+0.39`, `82%`, `2/1`) | Lignin catabolism† (`-1.09`, `38%`, `0/0`) |

## Interpretation Limits (`methods/biological_interpretation.md`)

- Values measure alignment between taxa reported in BugSigDB differential-abundance signatures and organism-level KG-Microbe/METPO annotations (including descendant and BacDive `phenotype` strain rollup); they do not measure in vivo physiological activity, patient-level trait abundance, oxygen exposure, or metabolite flux (#179).
- `Arsenate reduction` and `Lignin catabolism` (`†`) reflect narrow taxonomic rollup in Enterobacterales / *Escherichia*, and `Coccus shaped` / `Sphere shaped` (`‡`) are sensitive to per-taxon curation density (#189, #190).
- Anatomical strata with fewer than 10 studies are marked exploratory on the figure and in `low_support_lt10_studies`. All regional p-values in `anatomy_15site_all_traits_detail.tsv` are nominal.

## Regeneration

Regenerate from a verified Tier 1+2 `phenotype` core run (`facultative_union_v1`):

```sh
just anatomical-15site-tier1-2 <path-to-tier12-phenotype-core-run> --overwrite
```

Input and output SHA-256 digests are recorded in `provenance.json`.
