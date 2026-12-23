# HCC liver-trait evidence

This repository provides code and derived data for tracing minimum-P variants across liver traits and genes prioritized for hepatocellular carcinoma.

## Reproduce the manuscript tables and figures

Download or clone the full repository. From the repository root on Linux x86-64, run

```sh
cd resubmission
pixi run --locked python reproduce.py
```

The workflow builds the 24-sheet `Supplementary File S2.xlsx` and writes Figures 1–3 and S1 to `Figures/` in PDF, SVG and PNG formats. It verifies the inputs, derived tables, workbook and artwork against SHA-256 checksums. The workbook uses two model input tables in the repository's `derived/` directory. No manuscript, reviewer correspondence or raw genotypes are needed.

The first run needs a populated Pixi cache or network access. The manuscript embeds the 600 dpi PNG files rendered with Arial. The workflow also checks a DejaVu Sans rendering for systems without Arial. See the [reproduction instructions](resubmission/docs/REPRODUCIBILITY.md) for font selection, the [field guide](resubmission/docs/FIELDS.md) for definitions and the [panel map](resubmission/figure_sources.tsv) for data sources.

## Original scoring and regression analyses

Run these commands at the repository root to check the archived model inputs, replay the original unmasked models and render the historical figures.

```sh
pixi run check
pixi run replay-models
pixi run python code/render_figures.py
```

## Files

- `code/`, `config/`: analysis code and settings.
- `derived/`, `supplementary_source_tsv/`, `figure_source_data/`: derived inputs and results.
- `metadata/`, `revision_source/`, `nomenclature/`: archived metadata and validation records from earlier stages.

The `resubmission/` directory is the active reproduction entry point for the current manuscript (`Supplementary File S2.xlsx` and Figures 1–3 and S1). Root directories (`derived/`, `config/`, `metadata/`, `revision_source/` and `supplementary_source_tsv/`) preserve historical stage archives and scoring inputs, including fields from earlier exploratory analyses that are not used for inference in the current manuscript.

See [reproducibility notes](docs/REPRODUCIBILITY.md) for scope and source details. Raw GWAS data remain subject to their original access terms.
