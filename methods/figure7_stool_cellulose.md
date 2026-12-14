# Figure 7 stool cellulose-annotation sensitivity

In the 548-study manuscript cohort, removing the contributions of both
Lachnospiraceae and Oscillospiraceae reduced the magnitude of the mean stool
cellulose-annotation fraction difference by **89.2%**. Separate removals
reduced it by 48.2% and 36.1%, respectively. The largest reduction among
the 12 tested genera was 17.8% for *Ruminococcus*. These are descriptive
changes in the alignment between reported taxon shifts and their annotations.
The full stool cellulose panel covers 12 individual families, one prespecified
joint removal (Lachnospiraceae and Oscillospiraceae), and 12 genera.
The manuscript extract includes those two families, their joint removal, and all
12 genera. [The 15 Figure 7 removals and their counts](../docs/manuscript-evidence/figure7-whole-family.tsv)

For each increased or decreased taxon list, the fraction is its cellulose
annotation count divided by its total annotation count over the 342 retained
traits. Each exclusion subtracts the lineage's contributions to **all** these
counts, including the denominator, and recalculates eligibility. The analysis
subtracts the decreased-list fraction from the increased-list fraction in each
pair, averages pairs within each study, then weights studies equally. The
attenuation is 100 × (1 − mean after removal / mean before removal).
[Analysis protocol](table1_influence_extension.md)

Before removal, 351 stool studies contributed 589 pairs with positive totals
on both sides (mean difference −0.00155025). The joint removal left 324 studies
and 525 eligible pairs (mean difference −0.00016689). Restricting both estimates
to those 525 pairs gave 89.1% attenuation. After removal, 102 study differences
were positive, 152 negative and 70 tied. The nominal exact two-sided sign test
on the 254 non-tied studies gave *p* = 0.002048. The extension is exploratory.

Two other analyses answer different questions. Partitioning the observed
fraction difference on the original 351 studies gave signed shares of 41.4%
and 51.5% for the two families (92.9% combined). On the standardized scale
across 355 stool studies, withdrawing only the families' cellulose counts
with the all-trait totals fixed gave 81.3% attenuation and a nominal
two-sided Wilcoxon signed-rank *p* of 0.00112. [Issue #2850](https://github.com/CultureBotAI/microbial-trait-profiling/issues/2850)

## Reproduce the whole-family estimate

Use the archived phenotype core from producer `358485dd62b804254babe4a9b6d27f0b371205df`.
Its manifest SHA-256 is `5a445c05f6614e7b4042e8aee407d10c2a7dee3b68f2a4752150c41aad921c98`.
The classifier version is `contrast-orientation-v6`. Its full module digest
changed in a later edit to the comparison report. Historical verification
reads the producer digest from the run's code inventory, reclassifies the
source records, and checks the projected studies and every recorded decision.
The extension records the executing classifier and population verification
code in its own provenance. The replay returned zero graph-to-core count
mismatches. Its entire
684-row `lineage_fraction_effects.tsv` matched the producer-version replay
byte for byte (SHA-256
`527748b1be69554e88471d959103c902b9551b55126813ea1da1c70bd0b2c34f`).
[Core release record](../docs/reviews/2026-11-27-final-rerun-record.md)

Set `RUNS` to the archive directory containing `P-358485d`, and `OUTPUT`
to a fresh durable output directory outside the core.

```bash
set -o pipefail
core="$RUNS/P-358485d/runs/tier12-phenotype/core/run-45e0c71a8fe14187b887a50644283250/run.json"
just table1-influence-extension --core-run "$core" --output-dir "$OUTPUT" &&
  uv run python scripts/adhoc/issue2850_fecal_withdrawals.py "$OUTPUT" \
    | diff - docs/manuscript-evidence/figure7-whole-family.tsv
```

The extract checks the core and protocol pins, the receipt and the published
digest of the entire effects table. It recomputes both the full-support and matched-support
attenuations from the deposited means and recomputes each residual sign test.
The producer takes the intersection of eligible experiment IDs before averaging
within studies. The extract checks that the matched counts agree on both sides
and that the common pair count reconciles with recorded losses and gains.
The full effects table also contains the six-trait adjusted values.
[Calculation of matched effects](../src/mtp/taxon_influence.py)
