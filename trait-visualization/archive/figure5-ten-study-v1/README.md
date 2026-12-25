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

The first command regenerates the table and the matching Figure S4.
The print commands read this copy of the table and each write a PDF, a PNG
and a receipt identifying each input. Use separate fresh directories.
Figure 5 weights studies equally. Figure S4 weights comparisons equally
and uses the archived 314-trait scatter in panel A (#2969).
Check the table against the SHA-256 below
before comparing renderings. Fonts and graphics libraries can affect
figure bytes. These are the digests of the December 24 print proof.

| File | SHA-256 |
| --- | --- |
| `stool_diseases_min10studies_harmonized_9traits_548.tsv` | `ce51d534413908ec75244fc2f2b5425747dfe804fec4c5ca91c7d22203cc6847` |
| `Figure_5.pdf` | `3d34c26896e6cb7db2705e4e5bc5b962ced596213cc56d30434c41325a820cab` |
| `Figure_5.png` | `4eaa1b6a486c2112a8f0462d75870c3d73be62e7cdb9eb28c5d57cd749350059` |
| `Figure_S4.pdf` | `a8cc6a7e0493d07669c85160ede0438641200bc2082a302fadf26dbffc0ede9c` |
| `Figure_S4.png` | `c2240d336e41738f07f9ea90da465302823c1c73136505a60e64d0a55c88f75c` |
