# Anatomical variation in microbial trait annotations across 15 human body regions

## Cohort and anatomical assignments

The primary analysis retains the 548 studies in the BugSigDBExports v1.3.1 `disease_vs_healthy_tier1_2_subject_controls` release cohort. It includes 935 experiments with paired increased and decreased taxon signatures, yielding 1,870 profiles across 211 condition labels. We assigned each experiment to one of 15 anatomical regions by specimen site. A study can contribute to more than one region. We oriented each pair toward the disease group using `mtp.contrast_orientation`. A positive difference means a trait annotation has a higher relative fraction among taxa reported as increased in disease than among taxa reported as decreased.

We used the source publications to resolve six paired experiments in the 548-study cohort (and two unpaired experiments from the same sampled cohorts in downstream all-profile maps) in which a generic specimen label or a multi-site label obscured the anatomical region.

The December 6 manuscript’s Figure 1 summarizes the eight best-sampled sites and colors them by the decreased-list anaerobe score. Here the 15-region map labels six body systems, and the symbols summarize the regional oxygen-axis comparisons.

| BugSigDB experiment | Source label | Region and evidence |
| --- | --- | --- |
| 39469457-5 | Mucosa of pyloric antrum | **Stomach & esophagus.** Sternes et al. sampled the gastric antrum by endoscopic biopsy. Both released signatures cite Figure 2A and Supplementary Table 3. The authors assign ulcerative colitis to panel A and Crohn’s disease to panel B. The gastric-antrum rows in Supplementary Table 3 identify all four taxa and their directions in the Crohn’s disease comparison. [Figure 2 and Supplementary Data Sheet 1](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2024.1454910/full) |
| 33565055-1, -3, -4 (paired); 33565055-2 (unpaired) | Cheek,Forehead | **Skin.** Kim et al. collected external swabs from the forehead and right cheek of 33 Korean women with acne (n = 17) and healthy controls (n = 16), recording per-subject facial skin moisture, transepidermal water loss, pH and sebum in Supplementary Table S1. Paired experiments `-1`, `-3` and `-4` enter the 548-study cohort, and unpaired `-2` reports the remaining forehead bacterial LEfSe panel in Supplementary Figure S3 on the same skin swabs. [Sampling methods](https://pubmed.ncbi.nlm.nih.gov/33565055/) · [Supplementary Figure S3 and Table S1](https://static-content.springer.com/esm/art%3A10.1007%2Fs12275-021-0647-1/MediaObjects/12275_2021_647_MOESM1_ESM.pdf) |
| 33879972-2 (paired); 33879972-1 (unpaired) | Mucus | **Intestinal & colorectal mucosa.** Sugitani et al. collected one endoscopic cytology-brush sample from the sigmoid colon per participant across 15 men with functional constipation and 14 healthy male controls (p. 188, *Patients and sample collection*). Paired experiment `33879972-2` (Figure 3 LEfSe) enters the 548-study cohort, and unpaired `33879972-1` (Figure 2 phylum comparison) analyzes the same sigmoid mucosal brush samples. [Abstract](https://pmc.ncbi.nlm.nih.gov/articles/PMC8046005/) · [Full text](https://www.jstage.jst.go.jp/article/jcbn/68/2/68_20-93/_pdf) |
| 40013792-1 | Mucosa | **Intestinal & colorectal mucosa.** Qin et al. sampled tumor and matched normal tissue from the same 19 patients with colon cancer. Normal tissue was collected at least 10 cm from the tumor. The primary analysis retains this within-patient tissue comparison to preserve the release cohort. [Sampling methods and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11915798/) |

## Regional trait estimates and selection

We screened the [13 headline traits](trait_lists/density_headline_table1_phenotype.txt) and the aerobic annotation (`METPO:1000602`) in each region. These traits cover oxygen preference, carbohydrate catabolism, acetogenesis, inorganic metabolism, temperature and salt preference, and cell shape. We used the phenotype rollup and the `facultative_union_v1` policy, which combines `METPO:1000605`, `METPO:1000608` and `METPO:1000612` under `METPO:1000608`. All three analyses use the same reported taxon signatures and describe their trait annotations. [Biological interpretation](biological_interpretation.md)

- **Arm A, composition contrast per comparison.** We divided each non-MediaDive trait count by the sum of trait counts in its profile. We retained profiles with a zero total and assigned every trait fraction a value of zero. We then transformed each fraction as `log1p(1,000 × fraction)` and standardized each trait across profiles using the population standard deviation. For each experiment we subtracted its oriented decreased-profile score from its increased-profile score. The regional mean Δz gives equal weight to each comparison. A study contributing several comparisons can therefore contribute more weight.
- **Arm C, direction per study.** We computed the corresponding differences in raw relative fractions across complete experiment pairs with positive retained trait-annotation totals on both sides, and averaged them within each region and study. Each study cast one vote per trait based on the sign of its mean. A study with an absolute mean difference of 10⁻¹² or less, or with no positive-total pair on both sides, contributed no vote. The reported percentage is 100 × up votes / studies with a signed vote. An even split among those votes provides no majority in either direction.
- **Arm B, enrichment per profile.** For each profile and each of 342 traits we tested for over-representation with an upper-tail hypergeometric test against the release background of 5,829 reported taxa, counting a taxon with one or more annotations once per trait. Tests required at least one annotated background taxon for the trait and at least one eligible profile taxon. We adjusted across the full family of 639,540 tests using Benjamini–Hochberg and retained hits with q ≤ 0.001 and fold enrichment ≥ 1.5. The primary cohort yielded 37,324 hits in 945 profiles. For each regional trait we report the numbers of oriented increased and decreased profiles passing both cutoffs. These are descriptive counts of globally screened hits. [Multiple-testing family `mt-core-ora-upper-global`](multiple_testing_families.yaml)

We required at least two studies with signed votes. Traits with a positive regional mean Δz and at least 50% up votes qualified as increased. Traits with a negative mean Δz and at most 50% up votes qualified as decreased. Within each direction we retained the two qualifying traits with the largest absolute mean Δz. All 15 regions yielded two traits in each direction. A star requires a strict majority of study votes **and** a greater number of enriched profiles in the direction of Δz. Thirty-four of 60 calls met both criteria. Vaginal obligately anaerobic had 11 up votes among 22 studies and 9 increased versus 2 decreased enriched profiles, so Arms A and B agreed while Arm C tied. Two selected traits in the lower airway had three up votes among six studies and one enriched profile on each side. Only Arm A supported a direction for those two calls.

## Oxygen-axis figure and directional co-occurrence heatmap

**Oxygen-axis figure.** The anatomical schematic shows all 15 regions. Colors and text identify the body system. Circle size summarizes the number of profiles on a compressed scale, and circle border width summarizes the number of recorded condition labels in each region on a compressed scale; the legend draws both encodings at plot scale. Exact sampling denominators appear in Table S-4. Each region’s oxygen symbol uses its facultative mean Δz and the average of its anaerobic (`METPO:1000603`) and obligately anaerobic (`METPO:1000607`) means. Three regions had facultative Δz ≥ +0.10 and anaerobe Δz ≤ −0.10 (○). Four had anaerobe Δz ≥ +0.10 and facultative Δz < 0 (●). The other eight received the mixed symbol (◐). [Oxygen-axis figure](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/anatomy_15site_main_figure.pdf)

**Directional co-occurrence heatmap.** The 60 regional Top-2 selections yielded 25 distinct directional traits (increased `↑` and decreased `↓` calls kept separate). From the binary incidence matrix `M` (15 anatomical regions × 25 directional traits, where `M_ij = 1` when directional trait `j` is among region `i`'s Top-2 increased or Top-2 decreased selections), we formed the symmetric co-occurrence matrix `C = MᵀM`. Each off-diagonal cell counts anatomical regions in which both directional traits co-occurred, while each outlined diagonal cell counts the total number of regions featuring that directional trait. To order rows and columns, we computed pairwise **Jaccard distance** between directional traits across the 15 regions (`d_J = 1 − |R_i ∩ R_j| / |R_i ∪ R_j|`) and applied **average-linkage (UPGMA) hierarchical clustering** (`scipy.cluster.hierarchy.linkage(..., method="average")`; cophenetic correlation `r = 0.8405`), ordering both axes by the resulting dendrogram leaf sequence (`leaves_list`). [Co-occurrence heatmap](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/anatomy_15site_trait_cooccurrence_heatmap.pdf) · [Cluster analysis](anatomical_cluster_enrichment.md)

## Sensitivity to the within-patient tissue comparison

We repeated the complete analysis after excluding 40013792-1. This left 547 studies, 934 comparisons, 1,868 profiles and 210 condition labels. We restandardized composition scores across those profiles and recomputed the Benjamini–Hochberg adjustment over all 638,856 eligible tests. The intestinal and colorectal mucosa group changed from 35 comparisons in 18 studies to 34 in 17. Its mean Δz for the obligately anaerobic trait rose from +0.5396 to +0.6298, with 12 up votes among 18 and 17 studies, respectively. The anaerobic mean rose from +0.4118 to +0.4256, with 10 up votes in each cohort. The exclusion preserved all 60 ranked selections, the 15 regional oxygen symbols and the total of 34 three-arm calls. [Sensitivity table](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/without-within-patient/Table_S_anatomy_15site_three_arm.tsv)

## Supplementary Table S-4. Regional trait estimates in the primary cohort

Each row gives the regional comparison and study counts, one selected trait’s mean Δz (Arm A), its up votes among studies with a signed vote (Arm C), and its significantly enriched increased/decreased profile counts (Arm B). Concordance lists the arms that support the selected direction. [Machine-readable primary table](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/Table_S_anatomy_15site_three_arm.tsv)

<!-- table-s4:start -->

| Anatomical region | Pairs (studies) | Oxygen symbol | Direction and rank | Trait | Arm A mean Δz | Arm C %↑ (up/scored) | Arm B ORA (inc/dec) | Concordance |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: | --- |
| Saliva | 68 (43) | ◐ Mixed / Neutral | ↑ Increased #1 | Facultative (aer./anaer.) | +0.2782 | 52.4% (22/42) | 6/9 | 2/3 (A+C) |
| Saliva | 68 (43) | ◐ Mixed / Neutral | ↑ Increased #2 | Anaerobic | +0.1616 | 57.1% (24/42) | 12/10 | ★ (3/3) |
| Saliva | 68 (43) | ◐ Mixed / Neutral | ↓ Decreased #1 | Thiosulfate oxid. | -0.2299 | 38.5% (5/13) | 1/1 | 2/3 (A+C) |
| Saliva | 68 (43) | ◐ Mixed / Neutral | ↓ Decreased #2 | Lignin catabolism | -0.1135 | 22.2% (2/9) | 1/1 | 2/3 (A+C) |
| Ocular surface & conjunctiva | 22 (12) | ◐ Mixed / Neutral | ↑ Increased #1 | Arsenate reduction | +0.3432 | 81.8% (9/11) | 2/1 | ★ (3/3) |
| Ocular surface & conjunctiva | 22 (12) | ◐ Mixed / Neutral | ↑ Increased #2 | Facultative (aer./anaer.) | +0.3384 | 58.3% (7/12) | 5/6 | 2/3 (A+C) |
| Ocular surface & conjunctiva | 22 (12) | ◐ Mixed / Neutral | ↓ Decreased #1 | Lignin catabolism | -0.6138 | 37.5% (3/8) | 0/0 | 2/3 (A+C) |
| Ocular surface & conjunctiva | 22 (12) | ◐ Mixed / Neutral | ↓ Decreased #2 | Mod. halophilic | -0.0986 | 41.7% (5/12) | 4/7 | ★ (3/3) |
| Upper airway, nasal & pharynx | 43 (22) | ◐ Mixed / Neutral | ↑ Increased #1 | Thiosulfate oxid. | +0.5730 | 83.3% (5/6) | 2/1 | ★ (3/3) |
| Upper airway, nasal & pharynx | 43 (22) | ◐ Mixed / Neutral | ↑ Increased #2 | Sphere shaped | +0.5262 | 55.0% (11/20) | 2/7 | 2/3 (A+C) |
| Upper airway, nasal & pharynx | 43 (22) | ◐ Mixed / Neutral | ↓ Decreased #1 | Cellulose catabolism | -0.4548 | 26.7% (4/15) | 1/3 | ★ (3/3) |
| Upper airway, nasal & pharynx | 43 (22) | ◐ Mixed / Neutral | ↓ Decreased #2 | Facultative (aer./anaer.) | -0.3229 | 42.9% (9/21) | 5/9 | ★ (3/3) |
| Oral mucosa & tongue | 31 (19) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #1 | Acetogenesis | +0.4818 | 66.7% (6/9) | 0/0 | 2/3 (A+C) |
| Oral mucosa & tongue | 31 (19) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #2 | Cellulose catabolism | +0.3335 | 70.0% (7/10) | 0/0 | 2/3 (A+C) |
| Oral mucosa & tongue | 31 (19) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #1 | Facultative (aer./anaer.) | -0.2712 | 36.8% (7/19) | 2/2 | 2/3 (A+C) |
| Oral mucosa & tongue | 31 (19) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #2 | Coccus shaped | -0.1556 | 42.1% (8/19) | 5/5 | 2/3 (A+C) |
| Dental plaque & gingiva | 29 (21) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #1 | Anaerobic | +0.7613 | 63.2% (12/19) | 6/4 | ★ (3/3) |
| Dental plaque & gingiva | 29 (21) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #2 | Obligately anaerobic | +0.7301 | 83.3% (15/18) | 5/2 | ★ (3/3) |
| Dental plaque & gingiva | 29 (21) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #1 | Aerobic | -0.4001 | 26.3% (5/19) | 1/3 | ★ (3/3) |
| Dental plaque & gingiva | 29 (21) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #2 | Facultative (aer./anaer.) | -0.0764 | 47.4% (9/19) | 3/6 | ★ (3/3) |
| Lower airway, bronchus & lung | 10 (6) | ◐ Mixed / Neutral | ↑ Increased #1 | Obligately anaerobic | +0.3748 | 60.0% (3/5) | 2/1 | ★ (3/3) |
| Lower airway, bronchus & lung | 10 (6) | ◐ Mixed / Neutral | ↑ Increased #2 | Facultative (aer./anaer.) | +0.0688 | 50.0% (3/6) | 1/1 | 1/3 (A; C tied) |
| Lower airway, bronchus & lung | 10 (6) | ◐ Mixed / Neutral | ↓ Decreased #1 | Coccus shaped | -0.6223 | 50.0% (3/6) | 1/1 | 1/3 (A; C tied) |
| Lower airway, bronchus & lung | 10 (6) | ◐ Mixed / Neutral | ↓ Decreased #2 | High temp. optimum | -0.5543 | 25.0% (1/4) | 1/2 | ★ (3/3) |
| Breast & human milk | 6 (5) | ○ Facultative ↑ / Anaerobe ↓ | ↑ Increased #1 | Coccus shaped | +0.8756 | 80.0% (4/5) | 1/0 | ★ (3/3) |
| Breast & human milk | 6 (5) | ○ Facultative ↑ / Anaerobe ↓ | ↑ Increased #2 | Aerobic | +0.7910 | 60.0% (3/5) | 1/0 | ★ (3/3) |
| Breast & human milk | 6 (5) | ○ Facultative ↑ / Anaerobe ↓ | ↓ Decreased #1 | Arsenate reduction | -0.9595 | 33.3% (1/3) | 1/0 | 2/3 (A+C) |
| Breast & human milk | 6 (5) | ○ Facultative ↑ / Anaerobe ↓ | ↓ Decreased #2 | Obligately anaerobic | -0.9102 | 0.0% (0/4) | 0/1 | ★ (3/3) |
| Stomach & esophagus | 8 (4) | ○ Facultative ↑ / Anaerobe ↓ | ↑ Increased #1 | Sphere shaped | +0.5093 | 75.0% (3/4) | 1/0 | ★ (3/3) |
| Stomach & esophagus | 8 (4) | ○ Facultative ↑ / Anaerobe ↓ | ↑ Increased #2 | Coccus shaped | +0.4658 | 100.0% (4/4) | 0/0 | 2/3 (A+C) |
| Stomach & esophagus | 8 (4) | ○ Facultative ↑ / Anaerobe ↓ | ↓ Decreased #1 | Mod. halophilic | -0.7417 | 25.0% (1/4) | 0/2 | ★ (3/3) |
| Stomach & esophagus | 8 (4) | ○ Facultative ↑ / Anaerobe ↓ | ↓ Decreased #2 | Aerobic | -0.4121 | 25.0% (1/4) | 0/0 | 2/3 (A+C) |
| Skin | 15 (10) | ◐ Mixed / Neutral | ↑ Increased #1 | Coccus shaped | +0.7238 | 88.9% (8/9) | 2/1 | ★ (3/3) |
| Skin | 15 (10) | ◐ Mixed / Neutral | ↑ Increased #2 | Facultative (aer./anaer.) | +0.4106 | 66.7% (6/9) | 1/0 | ★ (3/3) |
| Skin | 15 (10) | ◐ Mixed / Neutral | ↓ Decreased #1 | Thiosulfate oxid. | -0.3376 | 0.0% (0/2) | 0/0 | 2/3 (A+C) |
| Skin | 15 (10) | ◐ Mixed / Neutral | ↓ Decreased #2 | Aerobic | -0.1048 | 44.4% (4/9) | 1/1 | 2/3 (A+C) |
| Intestinal & colorectal mucosa | 35 (18) | ◐ Mixed / Neutral | ↑ Increased #1 | Obligately anaerobic | +0.5396 | 66.7% (12/18) | 1/4 | 2/3 (A+C) |
| Intestinal & colorectal mucosa | 35 (18) | ◐ Mixed / Neutral | ↑ Increased #2 | Anaerobic | +0.4118 | 55.6% (10/18) | 6/4 | ★ (3/3) |
| Intestinal & colorectal mucosa | 35 (18) | ◐ Mixed / Neutral | ↓ Decreased #1 | Acetogenesis | -0.1428 | 40.0% (4/10) | 0/1 | ★ (3/3) |
| Intestinal & colorectal mucosa | 35 (18) | ◐ Mixed / Neutral | ↓ Decreased #2 | High temp. optimum | -0.1388 | 38.5% (5/13) | 0/1 | ★ (3/3) |
| Feces (stool) | 595 (355) | ○ Facultative ↑ / Anaerobe ↓ | ↑ Increased #1 | Facultative (aer./anaer.) | +0.3881 | 63.3% (216/341) | 62/30 | ★ (3/3) |
| Feces (stool) | 595 (355) | ○ Facultative ↑ / Anaerobe ↓ | ↑ Increased #2 | Arsenate reduction | +0.3849 | 64.3% (148/230) | 49/25 | ★ (3/3) |
| Feces (stool) | 595 (355) | ○ Facultative ↑ / Anaerobe ↓ | ↓ Decreased #1 | Xylan catabolism | -0.3701 | 34.8% (110/316) | 79/91 | ★ (3/3) |
| Feces (stool) | 595 (355) | ○ Facultative ↑ / Anaerobe ↓ | ↓ Decreased #2 | Cellulose catabolism | -0.3664 | 35.7% (111/311) | 67/91 | ★ (3/3) |
| Uterine cervix & uterus | 21 (15) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #1 | Lignin catabolism | +0.3443 | 80.0% (4/5) | 1/0 | ★ (3/3) |
| Uterine cervix & uterus | 21 (15) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #2 | Anaerobic | +0.2223 | 66.7% (10/15) | 5/0 | ★ (3/3) |
| Uterine cervix & uterus | 21 (15) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #1 | Mod. halophilic | -0.6378 | 46.7% (7/15) | 5/8 | ★ (3/3) |
| Uterine cervix & uterus | 21 (15) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #2 | Facultative (aer./anaer.) | -0.6086 | 40.0% (6/15) | 5/5 | 2/3 (A+C) |
| Urinary tract | 6 (5) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #1 | High temp. optimum | +1.0725 | 75.0% (3/4) | 0/0 | 2/3 (A+C) |
| Urinary tract | 6 (5) | ● Anaerobe ↑ / Facultative ↓ | ↑ Increased #2 | Coccus shaped | +0.2926 | 75.0% (3/4) | 1/0 | ★ (3/3) |
| Urinary tract | 6 (5) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #1 | Mod. halophilic | -0.7205 | 25.0% (1/4) | 1/2 | ★ (3/3) |
| Urinary tract | 6 (5) | ● Anaerobe ↑ / Facultative ↓ | ↓ Decreased #2 | Cellulose catabolism | -0.4133 | 25.0% (1/4) | 0/0 | 2/3 (A+C) |
| Vagina & reproductive tract | 32 (25) | ◐ Mixed / Neutral | ↑ Increased #1 | Obligately anaerobic | +0.5166 | 50.0% (11/22) | 9/2 | 2/3 (A+B; C tied) |
| Vagina & reproductive tract | 32 (25) | ◐ Mixed / Neutral | ↑ Increased #2 | Sphere shaped | +0.5011 | 60.9% (14/23) | 9/5 | ★ (3/3) |
| Vagina & reproductive tract | 32 (25) | ◐ Mixed / Neutral | ↓ Decreased #1 | High temp. optimum | -0.4312 | 26.3% (5/19) | 5/6 | ★ (3/3) |
| Vagina & reproductive tract | 32 (25) | ◐ Mixed / Neutral | ↓ Decreased #2 | Acetogenesis | -0.0845 | 41.7% (5/12) | 1/1 | 2/3 (A+C) |
| Blood, neonatal & multi-site | 14 (8) | ◐ Mixed / Neutral | ↑ Increased #1 | Thiosulfate oxid. | +0.4214 | 66.7% (2/3) | 0/0 | 2/3 (A+C) |
| Blood, neonatal & multi-site | 14 (8) | ◐ Mixed / Neutral | ↑ Increased #2 | Aerobic | +0.2853 | 85.7% (6/7) | 0/0 | 2/3 (A+C) |
| Blood, neonatal & multi-site | 14 (8) | ◐ Mixed / Neutral | ↓ Decreased #1 | Sphere shaped | -0.9964 | 42.9% (3/7) | 0/1 | ★ (3/3) |
| Blood, neonatal & multi-site | 14 (8) | ◐ Mixed / Neutral | ↓ Decreased #2 | Coccus shaped | -0.5315 | 28.6% (2/7) | 0/0 | 2/3 (A+C) |

<!-- table-s4:end -->
