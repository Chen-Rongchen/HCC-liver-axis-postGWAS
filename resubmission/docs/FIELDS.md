# Field guide for the journal workbook and audit records

All positions are 1-based GRCh37. Keep the frozen gene symbol as a join key even if the reporting symbol has changed. Reference gene bodies (R) are the union of 56 inclusive start-to-end intervals in `audit/reference_bodies.tsv`. See Additional file 1 for the scoring, ranking, masking, nomenclature and regression methods.

| Records | Unit and interpretation |
| --- | --- |
| S1 | One source per liver trait. `main_reference_number` points to the current article bibliography. |
| S9 | One selected gene. `audit_final_EUR_block` is the final European transcription start site (TSS) block. Six genes lack this assignment. |
| S10 | One supported gene–trait event, joined by `event_id`. B counts supporting liver traits. S equals one minus the smallest liver-trait rank fraction. Fixed inputs are mapped positions, actual inputs are available for this trait, and verified inputs also pass allele checks. Ties can produce several minimum records per event. |
| S11 | One unordered pair of supporting traits within one gene. Jaccard is the intersection size divided by the union size. Actual and verified input equality use their respective sets. Sharing requires at least one common allele-verified minimum. |
| S16 | One minimum record. `variant_index` is the frozen dictionary index. `variant_key` identifies build, chromosome, position and unordered allele pair. Coordinate equality alone does not verify identity. The EUR block here refers to the variant. |
| S18 | One gene. `n_min_events` counts events with minima in R. `any_min_in_R`, `tss_in_R` and `input_in_R` describe minimum, original TSS and any fixed input overlap. Rule A excludes a gene if its original TSS or any mapped position overlaps R. The later TSS audit does not redefine membership. |
| S19–S20 | Gene counts and all events for a selected four-trait profile. All, some and none refer to the fraction of within-gene trait pairs sharing a minimum. The S20 overlap and retention flags are gene-level. |
| S21 | A shared event has a verified minimum in common with another gene for the same trait. Rebuilt sharing omits numerical-floor events and searches again. Blank rebuilt flags mark omitted events. |
| S22 | One regional event–variant record. Count distinct genes or events as indicated. `any_min_in_R` pertains to the whole gene. |
| S23 | The three fractions divide genes with any shared pair, shared pairs and shared events by their respective totals. Partners for shared events can be anywhere in the selected list. Support profiles are distinct complete sets of supporting traits within the row. |
| S24 | Pair counts by input overlap. `distinct_pairs` counts pairs without a shared verified minimum. Floor pairs include at least one floor event. S15 assigns one stratum to an entire trait combination, S11 to individual pairs. |

## Compact audit records

- `input_membership.tsv` lists only the indices of verified minima observed for the same trait that occur among each event's actual inputs. The full actual set size is reported separately. Use this projection to reconstruct the two binary flags in `minimum_input_overlap.tsv`. The first searches another gene's inputs and the second searches its minima. Neither estimates chance sharing.
- `selected_mapping.tsv` records the extrema and counts of all fixed inputs per selected gene. Empty hit lists mean no mapped position fell in R. `chr6_coverage.tsv` gives the distance from the last observed position to the first chromosome 6 reference start by subtraction. These extrema do not imply continuous coverage.
- `mapping_chromosomes.tsv` hashes each raw file. Within each chromosome the scan checks for a single unordered allele pair at each position. `duplicate_keys.tsv` reports repeated gene–position keys with source alleles and extra rows beyond the first. The same variant in different genes is counted separately.
- `model_membership.tsv` holds one row per regression gene and ancestry. High means at least four supporting traits, low means one to three. The retained flag applies the original exclusion mask. The selected-list chromosome 6 count instead uses verified minimum positions. `top1_eur.tsv` lists non-reference genes at or below rank fraction 0.01.
- `support_profiles.tsv` counts genes by complete trait set. `common_pairs.tsv` compares only the eight trait-pair types present in both assigned regional groups. The two groups have no complete profile in common.
