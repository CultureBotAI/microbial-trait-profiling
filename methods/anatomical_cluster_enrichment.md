# Anatomical trait clusters and their associations with sampling site and clinical condition

The primary analysis estimates clusters from the corrected anatomical assignments. The sensitivity analyses preserve the original eight trait groups and test the inclusion of one within-patient comparison. The results describe organism-level trait annotations in reported taxon signatures. [Regional crosswalk and evidence](anatomical_15site_cooccurrence_and_supp.md) · [Biological interpretation](biological_interpretation.md)

## Methods

### Cluster selection

Across 15 anatomical regions, we recorded the two leading increased and two leading decreased directional trait calls in a binary matrix of 15 regions by 25 directional traits. For each pair of traits, Jaccard distance was one minus the number of regions containing both calls divided by the number containing either call. We clustered the traits by average linkage. The cophenetic correlation was 0.8405.

For the primary analysis we evaluated the distinct horizontal cuts of the tree between two and twelve clusters. A cut qualified when each cluster had at least two members and none contained both directions of the same trait. Six cuts qualified (3, 4, 5, 6, 8 and 9 clusters). We selected the cut with the highest mean Jaccard silhouette, using the within/between similarity ratio to break ties. This selected nine clusters (mean silhouette 0.3021, within/between similarity ratio 10.21). The corrected tree has no horizontal cut yielding seven clusters. [Cut metrics](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/cluster_validation_metrics.tsv)

The fixed-membership sensitivity uses the eight manually curated diagonal groups (`C1–C8`) specified in PR `#2705` to address partially overlapping co-occurrence structure that a single horizontal dendrogram cut cannot resolve. Because broad directional traits (e.g., `↑ Facultative (aer./anaer.)`, `↓ Mod. halophilic`, `↑ Coccus shaped`, `↑ Anaerobic`) co-occur across multiple anatomical regions and bridge adjacent blocks off the diagonal, any horizontal tree cut enforces strictly disjoint subtrees. Manual curation therefore refined the original seven-cluster ordering by grouping `↑ Anaerobic` with the obligate-anaerobe block (`C2` vs. `C3`) and splitting the `C5–C7` region—separating the five-trait `C5` block into `C5` (`↑ Aerobic`, `↓ Arsenate reduction`, `↓ Obligately anaerobic`) and `C6` (`↑ Coccus shaped`, `↑ High temp. optimum`), while retaining `C7` (`↓ Cellulose catabolism`, `↑ Arsenate reduction`, `↓ Xylan catabolism`) and `C8` (`↓ Aerobic`, `↓ Lignin catabolism`, `↑ Facultative (aer./anaer.)`, `↓ Thiosulfate oxid.`). All 25 directional traits are present after the site corrections; we kept the members and signs of each curated group and calculated its metrics from the corrected matrix (`mean silhouette = 0.2489`, `0` contradictions, `0` singletons). The sensitivity figure shows the traits in their curated `C1–C8` order (several groups span separate branches of the corrected tree), and cluster numbers apply within each partition. [Fixed groups](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/curated-k-8/cluster_definitions.tsv) · [Sensitivity metrics](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/curated-k-8/cluster_validation_metrics.tsv)

### Cohort and study scores

The primary cohort preserves the release classification of 935 increased/decreased pairs (1,870 profiles) in 548 studies, with 211 recorded condition labels, phenotype rollup, the facultative union and 342 retained traits. Six comparisons have corrected anatomical assignments. The release includes one comparison of colon tumor and normal tissue from the same 19 patients. We retained that comparison in the primary analysis and repeated both partitions after excluding it. The exclusion analysis contains 934 pairs, 1,868 profiles, 547 studies and 210 condition labels. We applied the exclusion before standardizing Arm A traits or calculating the global Arm B ORA family. [Sampling and comparator evidence](anatomical_15site_cooccurrence_and_supp.md)

For Arm A we transformed each profile to relative trait composition, applied `log1p(1000 × fraction)`, and standardized each trait across profiles in the analysis cohort. We subtracted the decreased profile from the increased profile and reversed the sign for contrasts whose group orientation was reversed. Within each study we averaged its eligible comparisons per trait, aligned the trait signs to the cluster definition, and averaged across members. A study met the binary activation criterion when its mean score was positive and at least half the members aligned. For Arm B we summed the oriented ORA hits across eligible pairs and cluster members and classified the study as aligned when that balance was positive. ORA hits used global upper-tail BH q ≤ 0.001 and fold ≥ 1.5 within the selected cohort.

Focal and reference groups comprise disjoint study IDs. For a study with focal contrasts, only those contrasts contribute to its score. A study without focal contrasts contributes its eligible nonfocal contrasts to the reference group. For individual conditions, both directions of each HIV pair require source-supported direct HIV-versus-control evidence. This leaves 547 eligible studies for individual conditions in the primary cohort and 546 in the exclusion cohort. Grouped clinical categories retain the release’s broader HIV contrast types. [Contrast rules](condition_harmonization.md)

### Comparisons, shared B/C framework, and multiplicity

**Panels B and C use the exact same primary statistical method.** In both panels, each `(cluster, group)` cell compares continuous study-level cluster alignment scores between focal studies and disjoint reference studies using a **one-sided Mann–Whitney U rank-sum test**, reports the **rank-biserial correlation** (`r_rb`, plotted as color and circle/square sign), scales symbol area by focal study count, and applies **Benjamini–Hochberg (BH) FDR adjustment separately within each family** (`BH q ≤ 0.05`, thick outline; nominal `p ≤ 0.05`, thin outline). The anatomical family (Panel B) includes six body systems and 15 regions; individual conditions and clinical categories (Panel C) qualify with at least five eligible studies.

Two features distinguish how Panels B and C are **interpreted and augmented**, not their primary test:
1. **Selection and curation provenance:** Anatomical comparisons (Panel B) re-evaluate the same 15 regional groupings used to build the `15 × 25` co-occurrence matrix in Panel A and are therefore labeled **post-selection descriptive**. In the primary nine-cluster analysis, cluster construction and silhouette selection use only that anatomical matrix and never read clinical condition or category labels, though clinical comparisons (Panel C) reuse the same discovery studies. For the fixed eight-cluster (`C1–C8`) sensitivity analysis, earlier clinical summaries were already available before manual curation, and the curation record does not establish which results informed those grouping choices.
2. **Stratified binary sensitivity marker (CMH diamond in Panel C only):** Whereas the primary cell color and outline test continuous study-level cluster scores across all eligible focal and reference studies, Panel C also overlays a **separate binary sensitivity marker** (white diamond, nominal one-sided `CMH p ≤ 0.05`). This Cochran–Mantel–Haenszel (CMH) test dichotomizes Arm A scores into binary cluster activation, restricts the study population to single-region studies within informative anatomical strata (strata containing both focal and reference studies and both active and inactive outcomes), and stratifies across those regions. Because it changes both the outcome scale (continuous score to binary activation) and the analyzed study subset, a nominal CMH diamond cannot by itself validate a continuous primary result or isolate stool (`Feces`) sampling as a confounder; it should be interpreted alongside the companion crude binary Fisher estimate on those exact same contributing studies. Panel B has no CMH layer because anatomical regions and systems are themselves the comparison groups. [Testing families](multiple_testing_families.yaml)

Across the full eligible study set, binary Arm A activation and Arm B alignment are also summarized with nominal one-sided Fisher exact tests. For the stratified single-region CMH sensitivity, tables report the common odds ratio, signed asymptotic score-test p-value without continuity correction, numbers of single-region studies, informative strata, and contributing focal/reference studies, and the companion crude Fisher odds ratio and p-value on those exact same contributing studies. Undefined estimates are blank.

## Results

### Nine empirical clusters

| Cluster | Directional traits |
| --- | --- |
| C1 | ↓ Coccus shaped, ↑ Acetogenesis, ↑ Cellulose catabolism |
| C2 | ↑ Aerobic, ↓ Arsenate reduction, ↓ Obligately anaerobic |
| C3 | ↑ Thiosulfate oxidation, ↓ Sphere shaped |
| C4 | ↑ Lignin catabolism, ↑ Anaerobic, ↓ Facultative (aerobic/anaerobic) |
| C5 | ↑ Sphere shaped, ↓ Acetogenesis, ↑ Obligately anaerobic, ↓ High temperature optimum |
| C6 | ↑ Arsenate reduction, ↓ Xylan catabolism |
| C7 | ↓ Thiosulfate oxidation, ↑ Facultative (aerobic/anaerobic), ↓ Lignin catabolism |
| C8 | ↑ High temperature optimum, ↓ Cellulose catabolism |
| C9 | ↓ Moderately halophilic, ↑ Coccus shaped, ↓ Aerobic |

### Manually curated eight-cluster sensitivity (`curated-k-8`)

| Curated cluster | Directional traits |
| --- | --- |
| C1 | ↓ Coccus shaped, ↑ Acetogenesis, ↑ Cellulose catabolism |
| C2 | ↑ Sphere shaped, ↓ Acetogenesis, ↑ Obligately anaerobic, ↓ High temperature optimum, ↑ Anaerobic |
| C3 | ↓ Facultative (aerobic/anaerobic), ↑ Lignin catabolism, ↓ Moderately halophilic |
| C4 | ↑ Thiosulfate oxidation, ↓ Sphere shaped |
| C5 | ↑ Aerobic, ↓ Arsenate reduction, ↓ Obligately anaerobic |
| C6 | ↑ Coccus shaped, ↑ High temperature optimum |
| C7 | ↓ Cellulose catabolism, ↑ Arsenate reduction, ↓ Xylan catabolism |
| C8 | ↓ Aerobic, ↓ Lignin catabolism, ↑ Facultative (aerobic/anaerobic), ↓ Thiosulfate oxidation |

### Anatomical and clinical associations

Three primary comparisons met BH q ≤ 0.05. The fecal region belongs to the gastrointestinal system, so these two C6 comparisons share studies. The rank-biserial correlation measures alignment of reported microbial trait annotations in focal versus reference studies. [Full anatomical results](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/cluster_anatomy_enrichment.tsv)

| Cluster | Region or system | Focal studies | Rank-biserial correlation | BH q |
| --- | --- | ---: | ---: | ---: |
| C6 | Feces | 355 | 0.3064 | 2.85 × 10⁻⁷ |
| C6 | Gastrointestinal | 374 | 0.2880 | 2.62 × 10⁻⁶ |
| C1 | Oral & dental | 80 | 0.2304 | 0.0310 |

No primary clinical comparison met BH q ≤ 0.05. The smallest q-values were 0.330 for individual conditions and 0.419 for categories. For the 19 directly eligible HIV studies, empirical C6 had a rank-biserial correlation of 0.2267 (q = 0.630). In six informative regions, 19 focal and 432 reference studies contributed to the binary comparison. The crude and stratified activation odds ratios were 1.67 and 1.83 (nominal CMH p = 0.131). For Parkinson’s disease and C6 the corresponding odds ratios were 1.56 and 1.40 (nominal CMH p = 0.189). [Individual conditions](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/cluster_condition_enrichment.tsv) · [Clinical categories](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/cluster_disease_category_enrichment.tsv)

### Sensitivity to cluster membership and comparator eligibility

The table reports comparisons meeting BH q ≤ 0.05 over all tests in each family. Removing the within-patient comparison preserved the selected nine-group partition and the identity of every anatomical comparison meeting the threshold in each partition. For example, empirical C6 fecal alignment changed from 0.3064 to 0.3117. The fixed eight groups gave six descriptive anatomical associations under both cohort definitions. These include the fixed C3 cervical and urogenital comparisons and fixed C8 oral comparison. [Fixed groups](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/curated-k-8/cluster_anatomy_enrichment.tsv) · [Exclusion, empirical](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/without-within-patient/cluster_anatomy_enrichment.tsv) · [Exclusion, fixed groups](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/without-within-patient/curated-k-8/cluster_anatomy_enrichment.tsv)

| Cohort and partition | Anatomy | Individual conditions | Clinical categories |
| --- | ---: | ---: | ---: |
| 548 studies, empirical nine | 3/189 | 0/252 | 0/126 |
| 548 studies, fixed eight | 6/168 | 0/224 | 0/112 |
| 547 studies, empirical nine | 3/189 | 0/252 | 0/126 |
| 547 studies, fixed eight | 6/168 | 0/224 | 0/112 |

The fixed three-trait C5 groups ↑ Aerobic, ↓ Arsenate reduction and ↓ Obligately anaerobic. Its continuous score and Arm B alignment give the following nominal estimates in the primary cohort. These comparisons fall above the anatomical BH threshold. [All fixed-group tests](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/curated-k-8/cluster_anatomy_enrichment.tsv)

| Fixed C5 comparison | Focal/reference studies | Rank-biserial correlation | Mann–Whitney p | BH q | Arm B odds ratio | Fisher p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Feces | 355/193 | 0.1256 | 0.007546 | 0.1310 | 1.6770 | 0.031315 |
| Gastrointestinal | 374/174 | 0.1232 | 0.010093 | 0.1413 | 2.0523 | 0.006719 |

## Figure captions

**Primary figure.** A shows average-linkage clustering of directional traits by Jaccard distance across 15 regions. Cells count regions in which each pair appears; boxes show the nine selected clusters. B shows all six systems and up to six regions selected by the smallest nominal Mann–Whitney p-value (≤ 0.05). C shows up to eight categories and six individual conditions ranked by their smallest nominal Mann–Whitney p-values. Color indicates rank-biserial correlation, with circles for nonnegative effects and squares for negative effects. Symbol area increases with focal study count, also shown in parentheses. A thick outline marks BH q ≤ 0.05 in the full family. A thin outline marks nominal p ≤ 0.05 when q exceeds 0.05. A white diamond in C marks nominal CMH p ≤ 0.05 regardless of the primary test. The markers use unrounded values. [Primary figure](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/anatomy_15site_cluster_enrichment.pdf)

**Fixed-membership figure.** The same encoding is applied after arranging the corrected matrix in historical C1–C8 membership order. Boxes identify those fixed trait groups. B and C rank rows using this partition’s scores. The exclusion figures repeat each analysis after removing the within-patient colon tissue comparison. [Fixed-membership figure](../trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence/curated-k-8/anatomy_15site_cluster_enrichment.pdf)
