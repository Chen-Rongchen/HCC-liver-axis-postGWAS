# Resubmission Descriptive Summaries and Figures

Unpack this archive into a standalone directory on Linux x86-64 and run the following commands from the directory containing `pixi.toml`. On first run, Pixi installs Python, `openpyxl`, `matplotlib`, and `pillow` from `pixi.lock`. Verify the input checksums before rebuilding so regenerated outputs are not mistaken for original archive files.

```sh
sha256sum -c SHA256SUMS
pixi run --locked python derive.py
pixi run --locked python figures.py
sha256sum -c expected_outputs.sha256
```

`frozen.xlsx` is the original submission workbook containing Tables S1-S18. `derive.py` verifies the input SHA-256 hash, allele-verified minimum-P identities, unordered within-gene pairs, numerical-floor stratification, and sample membership, then generates `Additional file 2.xlsx` (S1-S24) and the tab-delimited files under `resubmission_derived/`. Tables S19-S24 use the revised journal workbook numbering; identically numbered historical files in the v1.0.2 archive serve different roles. Table S20 contains all 56 events for the post hoc exact four-trait combination. In Table S21, events deleted at the numerical floor have blank entries in the rebuilt sharing column. In Table S22, the reference-gene-body overlap flag is defined at the gene level. Figure-to-source mappings are recorded in `figure_sources.tsv` (historical v1.0.2 sources reside under `figure_source_data/`).

Table S23 groups genes by their final EUR transcription start site (TSS) block assignment from Table S9. The first row gives the total across all 283 selected genes, the next three rows partition the list into `chr6`, `other_assigned`, and `unassigned`, and the remaining 22 rows list each assigned block. Denominators are tracked separately for genes, within-gene trait pairs, and gene-trait events. Cross-gene sharing partners are always searched across all 283 selected genes rather than restricted within a block. Do not sum the total, stratum, and block rows together.

Table S24 records post hoc input-overlap strata. The S11 rows split within-gene pairs directly by their per-gene actual mapped-input Jaccard index (`>=0.90` vs `<0.90`) overall and within each regional stratum. The S15 rows instead group the 39 trait combinations by median input Jaccard index and aggregate constituent pairs. The `0.90` threshold and regional groupings are post hoc descriptive summaries. The two identical-input criteria separately evaluate all available mapped inputs (`identical_actual_sets`) and allele-verified inputs alone (`identical_verified_sets`).

`trait_variant_counts.tsv` deduplicates verified minimum-P records jointly by `(trait, variant_key)` and summarizes non-floor, floor-only, and all events separately; the ALP and ALT sub-rows cover floor events only. Proportion columns in Tables S23 and S24 are formatted as percentages in the Excel workbook and stored as decimals in the TSV files.

The first two rows of `Fig3_overlap.tsv` give the gene and event denominators for Figure 3a. The third row divides distinct `rs58542926` events in Table S22 by the sum of `n_min_events` in Table S18 (`154/607`), and the fourth row divides distinct genes in the local chromosome 6 interval in Table S22 by the number of Rule A retained genes in Table S18 (`62/111`). Both regional examples are post hoc descriptive summaries.

`figures.py` lays out canvases in millimetres and exports PDF, SVG, and 600 dpi PNG files for Figures 1-3 and Supplementary Figure S1. Figure 1a is a conceptual schematic. Production rendering uses Arial; if Arial is unavailable, Matplotlib falls back to DejaVu Sans, which can slightly alter text widths and output hashes (inspect rendered figures at 170 mm width). `expected_outputs.sha256` records reference checksums for the generated workbook and all 12 figure files. These scripts operate exclusively on frozen records and do not rerun GWAS processing, gene scoring, or regression models. Full methodological details and field definitions are provided in `Additional file 1.pdf`.

The original v1.0.2 analysis archive is available on GitHub (`https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.2`, commit `ff885409f135137543bda1b6e2aae334a24f7d31`). This reproducibility bundle is supplied with the manuscript as `Additional file 3.zip` and is also mirrored under `resubmission/` in GitHub release `v1.0.3` (`https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.3/resubmission`).
