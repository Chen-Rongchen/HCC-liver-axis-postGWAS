# HCC liver-trait evidence

Code and derived data for studying recurrent liver-trait gene evidence and regional variant inputs in hepatocellular carcinoma.

## Revised tables and figures at tag v1.0.6

The [resubmission directory](resubmission/) contains the scripts and aggregate inputs for the manuscript. The workflow reconstructs the 24-sheet journal workbook and four figures from the original workbook and compact audit records. Only ten bibliography cells in S1 change in the first 18 sheets. See the [workflow and external input requirements](resubmission/docs/REPRODUCIBILITY.md) and [field guide](resubmission/docs/FIELDS.md).

```sh
cd resubmission
pixi run --locked python reproduce.py
```

The first run requires a populated cache or network access to install the locked Linux environment. The script checks input hashes, regenerated TSVs, the workbook and a complete set of figure hashes for Arial or DejaVu Sans. The standalone workflow also reproduces pairwise reference LD, random priorities under fixed mapping, nested list thresholds, block omissions and ancestry comparisons. External scans require the original files.

Version [v1.0.6](https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.6/resubmission) updates documentation, citation metadata and checksums. The scripts, data and expected output hashes are identical to v1.0.5.

The original [v1.0.2 analyses](https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.2), [v1.0.3 summaries](https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.3/resubmission) and [v1.0.4 audit](https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.4/resubmission) remain available. The commands below run from the repository root and refer to the original analyses and historical figures.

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
