# HCC liver-trait evidence

Code and derived data for studying recurrent liver-trait gene evidence and regional variant inputs in hepatocellular carcinoma.

## v1.0.3 Resubmission materials

The standalone reproducibility workflow for the revised workbook and figures is in `resubmission/`, using its own locked Pixi environment. The original analyses and historical figure sources remain preserved in GitHub release `v1.0.2` (`https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.2`, commit `ff885409f135137543bda1b6e2aae334a24f7d31`).

```sh
cd resubmission
sha256sum -c SHA256SUMS
pixi run --locked python derive.py
pixi run --locked python figures.py
sha256sum -c expected_outputs.sha256
```

This workflow generates `Additional file 2.xlsx`, the three main figures, and Supplementary Figure S1. Tables S1-S18 are copied unchanged from the frozen input workbook, and Tables S19-S24 are derived from those records. Source mappings, denominator definitions, and font considerations are documented in [resubmission/docs/REPRODUCIBILITY.md](resubmission/docs/REPRODUCIBILITY.md). The root-level commands below reproduce the original v1.0.2 analyses and historical figures.

## Run

```sh
pixi run check
pixi run replay-models
pixi run python code/render_figures.py
```

The first two commands validate the archived model inputs and reproduce existing unmasked model estimates. The plotting command renders three figures from frozen source tables.

## Files

- `code/`, `config/`: analysis code and settings.
- `derived/`, `supplementary_source_tsv/`, `figure_source_data/`: derived inputs and results.
- `metadata/`, `source_snapshot/`, `revision_source/`, `nomenclature/`: source records and validation files.

See [reproducibility notes](docs/REPRODUCIBILITY.md) for scope and source details. Raw GWAS data remain subject to their original access terms.
