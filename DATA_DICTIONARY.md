# DORASboard — data dictionary

Every figure and statistic in this package is drawn from the pins board `DORASboard/`
(downloaded from Zenodo, https://doi.org/10.5281/zenodo.24648518; see the README). A *pin*
is one analysis-ready dataframe.

- **How to read a pin.** R: `pins::pin_read(myboard, "<pin>")`. Python: `from board import
  read_pin; read_pin("<pin>")` (`stats/board.py`). Both loaders read the **latest version**
  of each pin. `RDS` pins are read with R.
- **Where each pin is used.** The qmd names the
  pin(s) at the top of every figure section; the README's *Figure coverage* and *Statistics and
  tables* tables give the full mapping.

## Summary

| pin | type | shape | used by | latest version | versions |
|---|---|---|---|---|---|
| `asmlst_full_dataset` | rds | 7413 x 30 | Fig 2C | 2024-05-23 | 1 |
| `ciph_per_barcode_locus_depth` | parquet | 280 x 8 | stats | 2026-11-22 | 2 |
| `ciph_per_barcode_reads` | parquet | 40 x 5 | stats | 2026-10-26 | 1 |
| `ciph_per_barcode_time` | parquet | 40 x 7 | stats | 2026-11-22 | 2 |
| `ciph_per_locus_time` | parquet | 277 x 5 | stats | 2026-11-22 | 2 |
| `dipht_wgs_doras` | parquet | 44659 x 34 | Fig 5A, stats | 2026-09-03 | 1 |
| `doras_optimal_extension` | parquet | 92 x 22 | Fig S8 | 2026-11-28 | 1 |
| `ecoli_per_barcode` | parquet | 118 x 6 | stats | 2026-10-26 | 1 |
| `ecoli_timepoints_per_bc_summary` | parquet | 118 x 4 | stats (Fig 6) | 2026-10-26 | 1 |
| `exp10_all` | rds | 3586 x 28 | Fig S3 | 2024-07-16 | 1 |
| `exp12_all` | rds | 6458394 x 29 | Fig 4 | 2025-03-07 | 1 |
| `exp15_as_gsize_ecoli` | parquet | 71115 x 29 | Fig 4B | 2026-08-28 | 1 |
| `exp17_vres_doras_wgs` | parquet | 81692 x 30 | Fig 5B, stats | 2026-09-03 | 1 |
| `exp24_enrich_6h` | parquet | 140 x 12 | Fig 6B/C | 2026-11-26 | 1 |
| `exp24_full` | rds | 108790 x 30 | Fig 6A | 2026-02-11 | 1 |
| `exp25_enrichment_stats` | parquet | 16 x 6 | stats | 2026-10-26 | 1 |
| `exp25_generated_bp_table` | parquet | 54 x 17 | stats | 2026-11-22 | 1 |
| `exp25_model_calibration` | parquet | 16 x 6 | stats | 2026-11-05 | 2 |
| `exp25_model_conc_fit` | parquet | 4 x 8 | stats | 2026-11-22 | 2 |
| `exp25_model_curves` | parquet | 96 x 8 | Fig S6 | 2026-11-22 | 6 |
| `exp25_model_depth_draws` | parquet | 336000 x 6 | stats | 2026-11-03 | 1 |
| `exp25_model_depth_hist` | parquet | 640 x 5 | stats | 2026-11-22 | 2 |
| `exp25_model_hdi` | parquet | 16 x 6 | Fig S7 | 2026-11-22 | 5 |
| `exp25_model_optima` | parquet | 12 x 4 | stats | 2026-10-30 | 3 |
| `exp25_model_ppc` | parquet | 16 x 11 | stats | 2026-11-22 | 3 |
| `exp25_model_size_quantiles` | parquet | 16 x 5 | stats | 2026-11-22 | 2 |
| `exp25_model_uncertainty` | parquet | 16 x 16 | stats | 2026-11-22 | 5 |
| `exp25_model_vs_exp` | parquet | 6 x 7 | stats | 2026-11-22 | 4 |
| `exp25_reference_sweep` | parquet | 54 x 20 | Fig 3, S6 | 2026-11-22 | 3 |
| `exp25_roi_reads_per_gene` | parquet | 378 x 4 | stats | 2026-10-26 | 1 |
| `fig7_multiplexing` | parquet | 40 x 6 | Fig 7 | 2026-11-21 | 2 |
| `readfish_per_locus_time` | parquet | 126 x 6 | stats | 2026-10-26 | 1 |
| `synteny_flank_identity` | parquet | 16680 x 6 | (Fig 8 raw) | 2026-11-21 | 1 |
| `synteny_per_locus_minima` | parquet | 42 x 17 | Fig 8 | 2026-11-21 | 1 |
| `synteny_st_assignment` | parquet | 60 x 23 | (Fig 8 raw) | 2026-11-21 | 1 |
| `table2_clinical_samples` | parquet | 12 x 6 | Table 2 | 2026-11-22 | 2 |

## Pins

### `asmlst_full_dataset` (rds, 7413 x 30)

full data set containing exp06 ct as + exp07 as 5k

Columns: RDS (read with R via `pins::pin_read`).

### `ciph_per_barcode_locus_depth` (parquet, 280 x 8)

C. diphtheriae per-barcode per-locus final depth

Columns: `exp_name`, `barcode`, `sample`, `Ref`, `aligned_bases`, `reads`, `reflen`, `mean_depth`

### `ciph_per_barcode_reads` (parquet, 40 x 5)

C. diphtheriae per-barcode accepted reads

Columns: `exp_name`, `barcode`, `sample`, `reads`, `aligned_bases`

### `ciph_per_barcode_time` (parquet, 40 x 7)

C. diphtheriae per-barcode time to each coverage milestone

Columns: `exp_name`, `barcode`, `sample`, `X10X`, `X20X`, `X30X`, `X40X`

### `ciph_per_locus_time` (parquet, 277 x 5)

C. diphtheriae per-barcode per-locus time to 20X

Columns: `exp_name`, `barcode`, `sample`, `locus`, `time`

### `dipht_wgs_doras` (parquet, 44659 x 34)

dipht_wgs_doras: a pinned 44659 x 34 data frame

Columns: `Read`, `Ref`, `Pos`, `EndPos`, `MapQual`, `Acc`, `ReadLen`, `RefLen`, `RefAln`, `RefCov`, `ReadAln`, `ReadCov`, `Strand`, `MeanQual`, `LeftClip`, `RightClip`, `Flags`, `IsSec`, `IsSup`, `time`, `barcode`, `ref_mapped`, `hours_elapsed`, `exp_name`, `sup_expname`, `total_bases`, `cumsum_read_len`, `cumsum_read_aln`, `max_cov`, `mean_cov`, `time_to_x`, `time_to_x_val`, `ref_bc`, `bc_count`

### `doras_optimal_extension` (parquet, 92 x 22)

Model-selected per-side extension per sample (extension phase) + read-length   stats (N50, q90, q99)

Columns: `sra_sample_name`, `biosample_accession`, `experiment`, `species`, `barcode`, `genome_size_bp`, `read_length_source`, `n_reads_used`, `median_bp`, `mean_bp`, `n50_bp`, `q90_bp`, `q99_bp`, `model_commit`, `engine`, `doras_quantile_optimal_extension_kb`, `doras_quantile_full_ref_bp`, `optimal_extension_kb`, `optimal_full_ref_bp`, `status`, `low_reads`, `notes`

### `ecoli_per_barcode` (parquet, 118 x 6)

E. coli per-barcode time to coverage milestone

Columns: `time_to_milestone_h`, `barcode`, `exp_name`, `time_to_x`, `cond`, `x`

### `ecoli_timepoints_per_bc_summary` (parquet, 118 x 4)

E. coli per-barcode time-to-coverage milestones (Fig 6 / Table 2)

Columns: `time_complete_per_bc`, `barcode`, `exp_name`, `time_to_x`

### `exp10_all` (rds, 3586 x 28)

Exp10 were done the 10.7.24 with a ref of 50kb and also a ctl

Columns: RDS (read with R via `pins::pin_read`).

### `exp12_all` (rds, 6458394 x 29)

exp12_all: a pinned 6458394 x 29 data frame

Columns: RDS (read with R via `pins::pin_read`).

### `exp15_as_gsize_ecoli` (parquet, 71115 x 29)

experiment no shearing and qk ecoli with optimized reference for figure   comparison with sheared and 50k ref

Columns: `Read`, `Ref`, `Pos`, `EndPos`, `MapQual`, `Acc`, `ReadLen`, `RefLen`, `RefAln`, `RefCov`, `ReadAln`, `ReadCov`, `Strand`, `MeanQual`, `LeftClip`, `RightClip`, `Flags`, `IsSec`, `IsSup`, `time`, `barcode`, `ref_mapped`, `hours_elapsed`, `exp_name`, `total_bases`, `cumsum_read_len`, `cumsum_read_aln`, `max_cov`, `mean_cov`

### `exp17_vres_doras_wgs` (parquet, 81692 x 30)

The full data set of WGS and DORAS full run in one single df

Columns: `Read`, `Ref`, `Pos`, `EndPos`, `MapQual`, `Acc`, `ReadLen`, `RefLen`, `RefAln`, `RefCov`, `ReadAln`, `ReadCov`, `Strand`, `MeanQual`, `LeftClip`, `RightClip`, `Flags`, `IsSec`, `IsSup`, `time`, `barcode`, `ref_mapped`, `hours_elapsed`, `exp_name`, `sup_expname`, `total_bases`, `cumsum_read_len`, `cumsum_read_aln`, `max_cov`, `mean_cov`

### `exp24_enrich_6h` (parquet, 140 x 12)

Exp24 enrichment phase1 (ext) vs phase2 (query) per barcode and Ref:   max mean_cov in the first 6h per barcode, total raw fastq yield in the same 6h window   (Gb), raw enrichment ratio and yield-normalized enrichment (per Gb).

Columns: `barcode`, `Ref`, `max_cov_ext`, `max_cov_qry`, `n_reads_ext`, `n_reads_query`, `yield_ext_Gb_6h`, `yield_qry_Gb_6h`, `t0_ext`, `ratio_enrich`, `enrich_norm`, `yield_ratio`

### `exp24_full` (rds, 108790 x 30)

Updated version of teh full experiment 24 with 20 bc and both the wgs   and teh run with AS

Columns: RDS (read with R via `pins::pin_read`).

### `exp25_enrichment_stats` (parquet, 16 x 6)

EXP25 enrichment-vs-reference-size statistics (Friedman + best-vs-others)

Columns: `condition`, `ext_kb`, `mean_fold`, `is_best`, `p_vs_best_holm`, `fold_ratio_vs_best`

### `exp25_generated_bp_table` (parquet, 54 x 17)

EXP25 per-barcode generated bp (accepted + AS-rejected passed reads),   ROI reads, fold_generated

Columns: `condition`, `run`, `extension_kb`, `barcode`, `roi_reads`, `accepted_bp`, `rejected_bp`, `rejected_unclassified_bp`, `generated_bp`, `rate_vs_generated`, `fold_generated`, `run_estimated_bases`, `fold_totalbp`, `roi_reads_per_Mbp`, `accepted_Mb`, `rejected_Mb`, `generated_Mb`

### `exp25_model_calibration` (parquet, 16 x 6)

EXP25 calibrated model fold (read_scale, scale, sigma)

Columns: `condition`, `read_scale`, `ext_kb`, `model_fold`, `scale`, `sigma`

### `exp25_model_conc_fit` (parquet, 4 x 8)

EXP25 Bayesian Dirichlet barcode-concentration posterior

Columns: `condition`, `count_type`, `conc_mean`, `conc_sd`, `conc_lo`, `conc_hi`, `r_hat`, `ess_bulk`

### `exp25_model_curves` (parquet, 96 x 8)

EXP25 DORAS model enrichment curves (pore + pymc) over the extension   grid

Columns: `ref_bp`, `extension_bp`, `engine`, `enrichment`, `fold`, `condition`, `barcode`, `ext_kb`

### `exp25_model_depth_draws` (parquet, 336000 x 6)

EXP25 full model depth distribution (draw x barcode x locus)

Columns: `condition`, `ext_kb`, `draw`, `barcode`, `locus`, `depth`

### `exp25_model_depth_hist` (parquet, 640 x 5)

EXP25 full model depth distribution (40-bin histogram per condition x   extension)

Columns: `condition`, `ext_kb`, `bin_left`, `bin_right`, `count`

### `exp25_model_hdi` (parquet, 16 x 6)

EXP25 model ROI depth, mean + 95% HDI (ArviZ, read-size propagated)

Columns: `condition`, `ext_kb`, `mean`, `sd`, `hdi_low`, `hdi_high`

### `exp25_model_optima` (parquet, 12 x 4)

EXP25 model optimal extension per sample/engine

Columns: `condition`, `barcode`, `engine`, `model_opt_ext_kb`

### `exp25_model_ppc` (parquet, 16 x 11)

EXP25 predictive check: model fold 95% HDI vs experimental folds

Columns: `condition`, `ext_kb`, `model_mean`, `model_lo`, `model_hi`, `obs_mean`, `obs_min`, `obs_max`, `covered_mean`, `covered_all`, `p_value`

### `exp25_model_size_quantiles` (parquet, 16 x 5)

EXP25 extension -> read-length quantile

Columns: `condition`, `ext_kb`, `ref_bp`, `read_bp`, `quantile`

### `exp25_model_uncertainty` (parquet, 16 x 16)

EXP25 model per-cell spread + pass probability (prior-predictive)

Columns: `condition`, `ext_kb`, `mean`, `sd`, `p10`, `p50`, `p90`, `min`, `p_all_ge_1x`, `frac_cells_below_1x`, `p_all_ge_2x`, `frac_cells_below_2x`, `p_all_ge_3x`, `frac_cells_below_3x`, `p_all_ge_5x`, `frac_cells_below_5x`

### `exp25_model_vs_exp` (parquet, 6 x 7)

EXP25 experimental vs model optimal extension per sample

Columns: `condition`, `barcode`, `exp_opt_generated_kb`, `exp_opt_totalbp_kb`, `model_pore_kb`, `model_pymc_enrich_kb`, `model_fold_opt_kb`

### `exp25_reference_sweep` (parquet, 54 x 20)

EXP25 reference-size sweep: per condition x extension x barcode metrics   (incl. per-barcode generated bp)

Columns: `condition`, `run`, `extension_kb`, `barcode`, `total_reads`, `total_bases`, `n50`, `run_estimated_bases`, `roi_reads`, `rate_per_bp`, `rate_vs_estimated`, `fold_vs_wgs`, `fold_totalbp`, `duration_h`, `generated_bp`, `orig_bp`, `skip_bp`, `skip_unclassified_bp`, `rate_vs_generated`, `fold_generated`

### `exp25_roi_reads_per_gene` (parquet, 378 x 4)

EXP25 ROI reads per MLST gene (X1 sheared + X2 non-sheared)

Columns: `run`, `barcode`, `gene`, `roi_reads`

### `fig7_multiplexing` (parquet, 40 x 6)

Fig 7 multiplexing: DORAS vs WGS depth vs barcode count (mean +/- SD   across barcode x gene cells; min as up/down triangles vs 20x)

Columns: `n_bc`, `arm`, `mean`, `mean_sd`, `min`, `min_sd`

### `readfish_per_locus_time` (parquet, 126 x 6)

Readfish benchmark per-locus time to 10/20/30X

Columns: `condition`, `barcode`, `locus`, `time_to_10X_h`, `time_to_20X_h`, `time_to_30X_h`

### `synteny_flank_identity` (parquet, 16680 x 6)

synteny_flank_identity: pairwise flank identity, long format (3 species x
  7 loci x 2 flanks)

Columns: `species`, `locus`, `flank`, `seq1`, `seq2`, `identity`

### `synteny_per_locus_minima` (parquet, 42 x 17)

synteny_per_locus_minima: per-locus flank identity median/min (3 species)

Columns: `locus`, `side`, `n_pairs`, `min_pct`, `gap_to_2nd_pct`, `n_within_5pt`, `n_within_10pt`, `p10_pct`, `p25_pct`, `median_pct`, `p75_pct`, `pct_lt95`, `pct_at100`, `n_same_ST_pairs`, `same_ST_min_pct`, `same_ST_median_pct`, `species`

### `synteny_st_assignment` (parquet, 60 x 23)

synteny_st_assignment: MLST allele profiles + ST per isolate (3 species)

Columns: `isolate`, `adk`, `purA`, `icd`, `mdh`, `fumC`, `gyrB`, `recA`, `ST`, `clonal_complex`, `species`, `atpA`, `dnaE`, `dnaK`, `fusA`, `leuA`, `odhA`, `rpoB`, `ddl`, `gdh`, `gyd`, `pstS`, `purK`

### `table2_clinical_samples` (parquet, 12 x 6)

Manuscript Table 2: clinical isolates, DORAS vs WGS turnaround

Columns: `time_to_x`, `species`, `time_complete_DORAS`, `time_complete_WGS`, `mean_time_to_x_DORAS`, `mean_time_to_x_WGS`

## Notes on key columns

### `synteny_per_locus_minima` (Figure 8)

One row per (species, locus, flank): 3 species x 7 loci x 2 flanks = 42 rows. `min_pct` is the
reviewer-relevant statistic (minimum pairwise identity across all 190 isolate pairs; one
divergent isolate sets the primer floor). `same_ST_min_pct` / `same_ST_median_pct` restrict to
pairs sharing an ST; `pct_lt95` / `pct_at100` are the share of pairs below 95% / exactly 100%.

### `exp25_reference_sweep` / `exp25_generated_bp_table` (Figure 3)

Per condition x extension x barcode. `fold_generated` is the primary enrichment metric: ROI
reads divided by the barcode's own generated bp, normalised to the WGS baseline.

### `exp24_enrich_6h` (Figure 6B/C)

Per barcode x locus: `max_cov_ext` / `max_cov_qry` are the maximum mean depth in the first 6 h
of the extension and query phases; `enrich_norm` is the yield-normalised enrichment fold.

### `doras_optimal_extension` (Figure S8)

Per sample: `optimal_extension_kb` is the model-selected per-side extension; `n50_bp` /
`q90_bp` / `q99_bp` are read-length statistics; `read_length_source` names the WGS input.
