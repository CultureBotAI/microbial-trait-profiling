# Figures 5A and S4B with ten or more stool studies per condition

This table accompanies the 548-study manuscript (issues #1046 and #2962).
Count distinct studies after harmonizing conditions and restricting HIV to
comparisons with HIV-negative controls. The seven rows include HIV infection
(13 studies, 14 comparisons) and chronic constipation (10 studies, 14
comparisons). Figure 5B keeps the archived six broad clinical groups. The
historical 17-comparison tables and the default render remain reproducible.

Use the core directory ending in `run-45e0c71a8fe14187b887a50644283250`
and a fresh output directory. Run these commands from the repository root
after the generator changes from PR #2963.

```sh
uv run --locked --extra viz python scripts/adhoc/issue1046_generate_manuscript_ncasm_figures.py \
  --core-run "$CORE_RUN" --output-dir "$GENERATED" \
  --panel-a-rule min-studies:10 --panel-a-labels harmonized
uv run --locked --extra viz python scripts/adhoc/issue1046_print.py 5 "$PRINT" --ten-studies
uv run --locked --extra viz python scripts/adhoc/issue1046_print.py S4 "$SUPPLEMENT" --ten-studies
```

The first command regenerates the table and an unedited Figure S4. Its panel A
plots the same values as the print copy but marks the pinned nine traits. The
print copy marks the pooled nine and is the version for the paper (#3001).
The print commands read this copy of the table and each write a PDF, a PNG
and a receipt identifying each input. Use separate fresh directories.
Figure 5 weights studies equally. Figure S4 weights comparisons equally
and uses the archived 314-trait scatter in panel A (#2969).
Check the table against the SHA-256 below
before comparing renderings. Fonts and graphics libraries can affect
figure bytes. These are the digests of the December 29 print copies.
Panel A of Figure S4 marks the nine traits with study-mean BY q ≤ 0.05 in the
archived summary table (#2999), and the panel of six groups is titled "clinical
categories" (#2977). The heatmaps still show the pinned nine. The December 24
proofs, drawn at commit `fadac3bc`, differ in those marks, labels and titles only.

| File | SHA-256 |
| --- | --- |
| `stool_diseases_min10studies_harmonized_9traits_548.tsv` | `ce51d534413908ec75244fc2f2b5425747dfe804fec4c5ca91c7d22203cc6847` |
| `Figure_5.pdf` | `fac5e4a7c65ef22bd628208fec5e5d711b7b8ad5e8c27dc257955dbd22502967` |
| `Figure_5.png` | `33f39886dca00a8f49a8fc65df35b9f2255fa25594d70e29ff70769234cc40fb` |
| `Figure_S4.pdf` | `9c4948929bd3f8f35dae2ceac7ffe37f5c6ebc4e8711aeca8034aea440dad78a` |
| `Figure_S4.png` | `699e5f796b155306aacdca5e8c535d73795f24b04400bbf0dbc3f185c6c59c2b` |
