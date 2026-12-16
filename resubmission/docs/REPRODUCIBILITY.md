# Reproducing the revised tables and figures

## Standalone workflow

Use Linux x86-64. Extract Additional file 3 into a fresh directory or use the resubmission directory at [GitHub tag v1.0.5](https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.5/resubmission). Run from the directory containing pixi.toml. The initial environment installation needs network access or a populated Pixi cache.

```sh
pixi install --locked
pixi run --locked python reproduce.py
```

Once the locked environment is available, the second command works offline. It verifies SHA256SUMS before rebuilding, runs derive.py, rechecks the included TSV files and checks the workbook against expected_outputs.sha256. It then runs figures.py and verifies all twelve artwork files against one complete reference profile. Arial is used if installed or present as Arial*.ttf in ~/.fonts. Otherwise Matplotlib uses DejaVu Sans. Reference hashes for the latter are in fallback_figures.sha256. Other font builds can change glyph metrics and hashes. A rendering mismatch is reported separately after the numerical checks. No proprietary font files are distributed.

The frozen workbook remains unchanged. Only ten S1 bibliography links change in the generated workbook, with references 6–12 mapped to 8–14. All other S1–S18 values are checked cell by cell. The scripts build S19–S24, compact audit summaries, Figures 1–3 and Figure S1 (PDF, SVG and 600 dpi PNG at 170 mm). See [field definitions](FIELDS.md) and the panel map in ../figure_sources.tsv. These scripts do not recompute scores or refit models.

Table S23 groups genes by their final EUR transcription start site (TSS) block assignment from Table S9. The first row gives the total across all 283 selected genes, the next three rows partition the list into `chr6`, `other_assigned`, and `unassigned`, and the remaining 22 rows list each assigned block. Denominators are tracked separately for genes, within-gene trait pairs, and gene-trait events. Cross-gene sharing partners are always searched across all 283 selected genes rather than restricted within a block. Do not sum the total, stratum, and block rows together.

Table S24 records post hoc input-overlap strata. The S11 rows split within-gene pairs directly by their per-gene actual mapped-input Jaccard index (`>=0.90` vs `<0.90`) overall and within each regional stratum. The S15 rows instead group the 39 trait combinations by median input Jaccard index and aggregate constituent pairs. The `0.90` threshold and regional groupings are post hoc descriptive summaries. The two identical-input criteria separately evaluate all available mapped inputs (`identical_actual_sets`) and allele-verified inputs alone (`identical_verified_sets`).

`trait_variant_counts.tsv` deduplicates verified minimum-P records jointly by `(trait, variant_key)` and summarizes non-floor, floor-only, and all events separately; the ALP and ALT sub-rows cover floor events only. Proportion columns in Tables S23 and S24 are formatted as percentages in the Excel workbook and stored as decimals in the TSV files.

The first two rows of `Fig3_overlap.tsv` give the gene and event denominators for Figure 3a. The third row divides distinct `rs58542926` events in Table S22 by the sum of `n_min_events` in Table S18 (`154/607`), and the fourth row divides distinct genes in the local chromosome 6 interval in Table S22 by the number of Rule A retained genes in Table S18 (`62/111`). Both regional examples are post hoc descriptive summaries.

Figure 3d compares chromosome 6 minimum counts in the full list and among retained genes. The chromosome 6 TSS group and the narrower interval in Figure 3c have different definitions.

The current version also reconstructs the reference LD results, the 5,000 random-priority draws, two ancestry-specific lists, five nested EUR selections and 22 single-block omissions. The reference experiment holds support and input membership fixed. It does not model LD or repeat the original selection. The dosage moments, assignment counts, derived results and random seed are sufficient for offline reproduction. All outputs are described in [the field guide](FIELDS.md).

## Optional scans requiring external files

These commands document the provenance of the supplied audit TSV files. They are separate from reproduce.py. They require the original mapping files and archived intermediate files, which are not all distributed here. Use the exact files identified in audit/mapping_chromosomes.tsv (22 raw files) and audit/input_hashes.tsv (18 additional inputs, hashes of file bytes including gzip containers). Run all three scans into the same fresh output directory and compare against the archived records.

```sh
pixi run --locked python scan_mapping.py /path/to/Marginal_byChr rebuilt_audit
pixi run --locked python scan_inputs.py /path/to/30_support_event_audit /path/to/seed_registry_coordinates.tsv /path/to/v1.0.2/derived rebuilt_audit
pixi run --locked python scan_reference.py /path/to/1kg_v3_extracted/EUR rebuilt_audit
diff -r audit rebuilt_audit
```

The first command reads 96,571,536 rows in Liver_eQTL_Meta_Analysis_20240305_CHR1.tsv through CHR22.tsv. It produces mapping_chromosomes, mapping_totals, duplicate_keys and affected_genes. The second needs variant_dictionary.tsv.gz, frozen_candidate_mapping_edges.tsv.gz and eleven inputs_TRAIT.tsv.gz files in the first directory, a reference registry and four files in the public derived directory. It generates eight tables including rank membership and priority groups. The third command reads the EUR.bed, EUR.bim and EUR.fam files identified by audit/reference_hashes.tsv. The prefix is supplied without an extension. It exports allele-count moments and pairwise products from the 503-person Phase 3 European reference panel. No individual-level genotypes are bundled. The bundled projections support the reported counts but cannot reconstruct arbitrary raw inputs or independently repeat these source scans.

The original [v1.0.2 analysis](https://github.com/Chen-Rongchen/HCC-liver-axis-postGWAS/tree/v1.0.2) preserves scoring and regression outputs. Its file numbers differ from journal table numbers. The v1.0.3 and v1.0.4 workflows remain at their original tags. Software licensing and citation details are in LICENSE and CITATION.cff. Original data access terms still apply.
