# Manuscript Placement & Text Integration: Figure 8 (Formerly Figure 6) and Supplementary Figure S9

In the December 18 manuscript draft (*Head-to-Toe Map of Human Disease Microbiome Traits*, 548 case-control studies, 935 paired comparisons, 1,870 taxon lists, 342 `facultative_union_v1` traits), the directional trait-shift landscape previously referred to as **Figure 6** sits at **Figure 8** under **Results -> *Agreement among the three analyses*** (following the insertion of Figure 2 on taxon recurrence and Figure 4 on regional trait clusters earlier in *Results*), while the two-panel taxon-level ORA and cross-method comparison sits as **Supplementary Figure S9** after Figure S8.

All values summarize KG-Microbe/METPO trait annotations among reported BugSigDB differential-abundance taxon signatures rather than direct *in vivo* organism abundance or physiological activity.

---

## 1. Main Manuscript Placement: *Results -> Agreement among the three analyses* (**Figure 8**)

The standalone paired trait-shift landscape (`figures/fig6_paired_trait_shift_landscape.{png,pdf,svg}`) replaces the earlier two-panel `Figure 8A` + `Figure 8B` display as **Figure 8**:

### Updated *Results* Narrative

The three analyses call different numbers of traits on the same data: nine in Analysis A, 327 in ORA and two in the sign test (Figure 3A). ORA enriches every trait that Analysis A calls, even at the looser threshold of BH *q* <= 0.05, where 27 traits pass (Figure 3B). The reverse does not hold: 318 of the 327 ORA-enriched traits do not pass Analysis A. For eight of the nine convergent traits, the direction in Analysis A also matches the balance of enriched lists in ORA; the exception is a high temperature optimum, which is weaker in disease in Analysis A but enriched in slightly more increased (76) than decreased (72) lists. Across the 327 traits enriched in at least one list, however, the size of the paired shift is only weakly related to the number of enriched lists (Spearman *rho* = 0.14).

Across the 314 traits that shift in at least 50 studies, the mean paired shift (Delta-*z*, every study weighted equally) agrees with the share of non-tied studies shifting toward increased signatures (Pearson *r* = 0.78; **Figure 8**; *r* = 0.77 when comparisons are weighted equally, Figure S4A). Nine traits pass BY *q* <= 0.05 (27 pass BH *q* <= 0.05). In the sign test, which ignores the size of the shift (Analysis C), cellulose breakdown and lignin breakdown pass BY *q* <= 0.05 (both *q* = 0.026; 87 traits pass BH *q* <= 0.05). The paired shift also tracks the direction of ORA: across the 294 traits with at least ten enriched lists, it correlates with the share of enriched lists that are lists of taxa increased in disease (*r* = 0.49; **Figure S9B**), and 209 traits (including eight of the nine BY-significant traits) point the same way in both analyses.

![Figure 8 — Case-control paired trait-shift landscape](figures/fig6_paired_trait_shift_landscape.png)

**Figure 8.** Case-control paired trait-shift landscape across 314 active microbial traits (548 studies, 935 paired comparisons). Equal-weight study-mean paired shift (Delta-*z*, x-axis; Analysis A) plotted against the percentage of non-tied studies shifting toward increased signatures (y-axis; Pearson *r* = 0.78 across the 314 of 342 traits that shift in >=50 studies; nine traits pass BY *q* <= 0.05 and 27 pass BH *q* <= 0.05). Red upward and blue downward triangles mark the nine headline traits (four higher and five lower in disease); dark grey circles mark selected reference traits, and open symbols denote traits carried by <=10 reported carrier taxa. Companion taxon-level ORA directional and cross-method comparisons are shown in Figure S9.

Figure S6 summarizes ORA by trait, condition and body site. Standard ORA ignores the pairing of increased and decreased lists within studies. Across the 294 traits with at least ten enriched lists, the equal-weight study-mean difference in binary ORA calls (Delta-ORA, increased minus decreased lists) correlates with the percentage of non-tied studies favoring increased signatures (Pearson *r* = 0.72; **Figure S9A**), yet testing binary ORA hits (*q* <= 0.001, fold >= 1.5) for study-level directional sign asymmetry across the 548 studies yielded **zero traits** at BY *q* <= 0.05 and only two at BH *q* <= 0.05 (lignin breakdown, *q* = 0.009; cell length very small, *q* = 0.012; **Figure S9A**). Binary enrichment hits thus discard the within-study contrast magnitude that the continuous paired Delta-*z* contrasts preserve (**Figure 8**, **Figure S9B**).

---

## 2. Supplementary Placement: *Supplementary figures* (**Figure S9**)

Placed immediately after Figure S8 so all existing `Figures S1-S8` cross-references remain unchanged (`figures/figS_fig6_ora_and_cross_method_comparison.{png,pdf,svg}`):

![Figure S9 — Taxon-level ORA directional landscape and cross-method agreement](figures/figS_fig6_ora_and_cross_method_comparison.png)

**Figure S9. Taxon-level ORA directional landscape and cross-method agreement across 294 active microbial traits (548 case-control studies, 935 comparisons).** **(A)** Equal-weight study-mean binary ORA call difference across 548 studies (Delta-ORA, increased minus decreased lists at BH *q* <= 0.001 and fold enrichment >= 1.5; x-axis) plotted against the percentage of non-tied studies favoring increased signatures (y-axis; Pearson *r* = 0.72 across the 294 of 342 traits with >=10 enriched lists). Exact binomial sign testing across non-tied studies yields zero traits at BY *q* <= 0.05 and two traits at BH *q* <= 0.05: lignin breakdown (*q* = 0.009, open red upward triangle) and cell length very small (*q* = 0.012, orange diamond). **(B)** Direct cross-method bridge plotting equal-weight study-mean paired shift (Delta-*z*, Analysis A; x-axis) against the percentage of ORA-enriched lists in increased signatures (y-axis; Pearson *r* = 0.49 across the same 294 traits; 209 of 294 traits and eight of the nine BY-significant traits agree in sign). Red upward and blue downward triangles mark the nine headline traits (four higher and five lower in disease), dark grey circles mark selected reference traits, and open symbols denote traits carried by <=10 reported carrier taxa.

---

## 3. Updated *Table S-10* & *Data and Code Availability* Entries

| Result or display | Unit and sample | Test or statistic | Correction (family) |
| :--- | :--- | :--- | :--- |
| Agreement of shift and direction: Figure 8; Figure S9B; Results | Trait: 314 traits that shift in at least 50 studies (Figure 8); 294 traits with at least ten enriched lists (Figure S9B); 327 ORA-enriched traits | Pearson *r* (Figure 8, Figure S9B); Spearman *rho*; no test | None (descriptive) |
| Direction of ORA hits by study: Figure S9A; Results | Study: enriched increased lists minus enriched decreased lists over the study's eligible comparisons; 548 studies, ties left out (294 traits with >=10 enriched lists in Figure S9A) | Exact binomial sign test; Pearson *r* | BY across 342 traits; BH also given |

- **Data and Code Availability:** Updates `Figures 2, 5 and 8A` to `Figures 2, 5 and 8`, and records that **Figures 8 and S9** (`figures/fig6_paired_trait_shift_landscape.*` and `figures/figS_fig6_ora_and_cross_method_comparison.*`, backed by `tables/fig6_trait_shift_vs_ora_342_traits.tsv`) are rendered on `clustered-heatmap-generation` (`0108265b`).
