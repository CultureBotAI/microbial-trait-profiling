# Reconciliation of the October counts and figure requests

This note records the scope of [issue 1047](https://github.com/CultureBotAI/microbial-trait-profiling/issues/1047)
and the ten requests in [issue 1046](https://github.com/CultureBotAI/microbial-trait-profiling/issues/1046)
as of 16 December 2026. The historical F rebuild and the December P analysis
both include 548 studies. They use different trait families. Keep their
receipts and figure editions separate.

## The study-mean t-test count in I-01

The surviving slide 39 record describes the ten displayed rows. Two pass both
study-level tests and six more pass the t-test alone. That gives eight of the
ten displayed traits. Multiple testing covered the full family of 344.

| Source | Scope | Passing the study-mean t-test at BY q ≤ 0.05 |
|---|---|---|
| `INVENTORY_phase3.md`, line 48 | October inventory entry I-01 | 9 of 344, unsupported by the archived full-family results |
| Historical slide 39, object `ncasm_dmt_s13` | Five highest and five lowest shifts displayed | 8 of 10 displayed |
| Verified F rebuild, Tier 1 and 2, phenotype rollup | Full historical family | 10 of 344 |
| F calibration, Tier 1 and 2, rollup off | Different feature set | 9 of 317 |
| December P, Tier 1 and 2, phenotype rollup | Current union policy | 9 of 342 |

The historical phenotype calibration and the independent [comparison row](october-comparison.tsv#L103)
agree on ten. The largest passing adjusted value was 0.03465 and the next
was 0.06513. Rounding at 0.05 cannot explain the discrepancy. The off run
also has a numerator of nine, but it uses 317 traits. There is no evidence
that the inventory author used that run. The cause of the inventory entry
remains unknown. Cite **10 of 344** for the historical phenotype result and
**9 of 342** for the December analysis. Preserve the inventory value only
when documenting the discrepancy.

The historical check uses the archived inputs below. The two calibration
files are under `mtp-runs/F-511c891/archives/` in
`data/0002/arms/jed/composition_calibration/composition_calibration_summary.json`
within each named cohort. Compare `observed_calls.BY_q_0.05` with `n_traits`.
The slide check uses the text and speaker notes in the saved JSON. The
[October replay](README.md#reproduce) checks the F ledger hashes and computes
the December count from `study_t_q_by`.

| Archived evidence | SHA-256 |
|---|---|
| `mtp-paper-rerun/INVENTORY_phase3.md` | `533558fc74cfb4660e9ca1e0caf465eeee04a1267d517ad1df454002e84ce24c` |
| `phenotype_update_2026-10-23/ncasm_dmt_s13_before_220145.json` | `9a7bc562c61d536a0f7c0712a2b213fa9c64484d76733c6b55d8e748da8d6844` |
| `tier12-phenotype` calibration | `1d96911a77489cf90ff70f20db1ad751d3ce73c7f988a8c1ab706692ac228195` |
| `tier12-off` calibration | `57210b43b26058322d6c583d2aaa10dc8f808d0b8e14e9ef7ef6e99eb1f97b27` |

## Figure checklist

The [original masters](../../trait-visualization/archive/manuscript-figs-3-5-s5/README.md)
preserve Figures 3, 5 and S5. The [publication figure methods](../../methods/publication_figures.md)
explain how the separate historical exports were selected and checked.

On 16 December 2026 the owner confirmed two scope decisions for #1046.
Keep the nine declared traits for the overlap panel. Label the scan panel
**Candidate-triple distribution**, as the [renderer](../../src/mtp/publication_figures/scan.py)
already does. It plots nominal U6 p-values across tested triples. A simulation
of null draws would be separate work.

| Requested figure | What the evidence covers | Remaining decision or verification |
|---|---|---|
| Top-five forest | F forest with ten selected rows and 20 marks. The design report passed. | A December export requires its own approved inputs. |
| Scatter with ≥50 non-tied studies | Figure 3, 314 of 342 traits, using study means and study votes. | Use the journal copy for final layout review. |
| Facultative and obligate-anaerobe quadrants | F quadrant with 1,530 marks and a passing report. | Confirm the December producer and input pins if required for submission. |
| Disease heatmap | Figure 5A, seven stool conditions by nine traits. | Check the journal layout with its caption. |
| Disease-group heatmap | Figure 5B, six groups by nine traits. | Check the journal layout with its caption. |
| Selection scan | The F export shows the distribution of nominal p-values across candidate triples. | Scope confirmed. Keep the explicit candidate label. |
| Family leave-out bars | [Figure 7 data](figure7-whole-family.tsv) contain 15 withdrawal scenarios including the two individual families and their joint removal. | The saved results establish the estimates. The standalone bars still need a disposition. |
| Taxa coverage by rank | Figure S5, all 3,221 taxa. The historical coverage definition used 344 traits. | Retain the historical scope in the caption. |
| Trait overlap | The dated F overlap bundle covers nine specified keys and all 36 unordered pairs. | Scope confirmed. Keep the nine keys and the original matrix policy label. |
| Three-test figure | F three-test table with all 344 rows on 50 pages. All 50 design reports passed. | A December version would need to use the 342-trait family. |

Historical design evidence is retained under `mtp-data/codex-1046/final-f3dd63f/`
in `F-all-design/visual-validated/audit.json` and under
`mtp-data/codex-1046-s2/` in `F-79b14e6-a05/figures.json` and its sibling
`F-79b14e6-a05-design/`. The second bundle's rank sensitivity, candidate
triples and overlap each have a passing design report. Passing a layout check
does not establish the scientific scope of a figure.

## Reproduce the journal copies

Use a fresh output directory for each figure. The renderer checks the raw
bytes against hashes of the five archived source tables, then writes a PDF,
a 600 dpi PNG and a receipt with source, producer and output checksums.
The original masters remain in the archive.

```sh
uv run --extra viz python scripts/adhoc/issue1046_print.py 5 "$PRINT/fig5"
design-check run --target journal-double-column --pdf "$PRINT/fig5/Figure_5.pdf" \
  --png "$PRINT/fig5/Figure_5.png" --out "$PRINT/fig5/design-check.yaml"
design-check validate "$PRINT/fig5/design-check.yaml"
```

For the manuscript selection of at least ten unique studies per disease,
use a different directory and the pinned [harmonized source table](../../trait-visualization/archive/figure5-ten-study-v1/).
Panel B retains its original groups and weights.

```sh
uv run --extra viz python scripts/adhoc/issue1046_print.py 5 "$PRINT/fig5-ten" --ten-studies
uv run --extra viz python scripts/adhoc/issue1046_print.py S4 "$PRINT/figS4-ten" --ten-studies
```

Use `3` and `S5` for the other panels. Inspect each exported page at the
journal's actual width. The double-column check uses 7.2 inches. A narrower
layout needs a fresh check at the intended width.

At 7.2 inches, Figures 3 and S5 each passed all 20 checks. Figure 5 passed
18 checks. Two palette checks did not score the continuous heatmaps.
All three reports had zero failures and zero warnings. Page inspection
confirmed the labels fit. The regression tests check the 314 and 3,221
plotted points and compare all 117 heatmap values and nominal significance
marks against the archived source tables.
