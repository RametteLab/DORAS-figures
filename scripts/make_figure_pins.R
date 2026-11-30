#!/usr/bin/env Rscript
# make_figure_pins.R — add the derived figure tables to the figures_repro board
# as parquet pins, so every figure can be redrawn from the board alone (no raw
# reads, no recompute). Run from round1/figures_repro/ (renv active):
#
#     Rscript scripts/make_figure_pins.R
#
# The board is the "main" analysis-ready store: R reads it with pins::pin_read,
# Python reads the same parquet directly.
#
# NOTE: `exp24_enrich_6h` (Figure 6B/C) is a precomputed pin and is NOT written
# here; see README.md ("Reproducing the simulations" and the pin note in §2).

suppressMessages({
  library(pins)
  library(nanoparquet)
})

board <- pins::board_folder("DORASboard")
RESULTS <- "../../analysis/results"

add <- function(name, df, desc) {
  df <- as.data.frame(df)
  pins::pin_write(board, df, name = name, type = "parquet",
                  description = desc, versioned = TRUE)
  cat(sprintf("pin '%-28s' %6d x %2d\n", name, nrow(df), ncol(df)))
}

rd <- function(f) read.csv(file.path(RESULTS, f))

# --- EXP25 reference-size sweep (R1 MAJOR 3 / R2 MAJOR 5) --------------------
add("exp25_reference_sweep", rd("exp25_final_table_v2.csv"),
    "EXP25 reference-size sweep: per condition x extension x barcode metrics (incl. per-barcode generated bp)")
add("exp25_roi_reads_per_gene",
    rbind(rd("exp25_roi_reads_per_gene_X1.csv"), rd("exp25_roi_reads_per_gene_X2.csv")),
    "EXP25 ROI reads per MLST gene (X1 sheared + X2 non-sheared)")
add("exp25_model_curves", rd("exp25_model_curves.csv"),
    "EXP25 DORAS model enrichment curves (pore + pymc) over the extension grid")
add("exp25_model_hdi", rd("exp25_model_hdi.csv"),
    "EXP25 model ROI depth, mean + 95% HDI (ArviZ, read-size propagated)")
add("exp25_model_optima", rd("exp25_model_optima.csv"),
    "EXP25 model optimal extension per sample/engine")
add("exp25_model_vs_exp", rd("exp25_model_vs_exp.csv"),
    "EXP25 experimental vs model optimal extension per sample")
add("exp25_generated_bp_table", rd("exp25_generated_bp_table.csv"),
    "EXP25 per-barcode generated bp (accepted + AS-rejected passed reads), ROI reads, fold_generated")
add("exp25_model_uncertainty", rd("exp25_model_uncertainty.csv"),
    "EXP25 model per-cell spread + pass probability (prior-predictive)")
add("exp25_model_depth_hist", rd("exp25_model_depth_hist.csv"),
    "EXP25 full model depth distribution (40-bin histogram per condition x extension)")
add("exp25_model_depth_draws",
    read_parquet(file.path(RESULTS, "exp25_model_depth_draws.parquet")),
    "EXP25 full model depth distribution (draw x barcode x locus)")
add("exp25_model_ppc", rd("exp25_model_ppc.csv"),
    "EXP25 predictive check: model fold 95% HDI vs experimental folds")
add("exp25_model_calibration", rd("exp25_model_calibration.csv"),
    "EXP25 calibrated model fold (read_scale, scale, sigma)")
add("exp25_model_size_quantiles", rd("exp25_model_size_quantiles.csv"),
    "EXP25 extension -> read-length quantile")
add("exp25_model_conc_fit", rd("exp25_model_conc_fit.csv"),
    "EXP25 Bayesian Dirichlet barcode-concentration posterior")
add("exp25_enrichment_stats", rd("exp25_enrichment_stats.csv"),
    "EXP25 enrichment-vs-reference-size statistics (Friedman + best-vs-others)")

# --- figures 01-04 -----------------------------------------------------------
add("doras_optimal_extension", rd("doras_optimal_extension_extension_phase.csv"),
    "Model-selected per-side extension per sample (extension phase) + read-length stats (N50, q90, q99)")
add("ciph_per_locus_time", rd("ciph_tail_time_per_barcode_per_locus_20X.csv"),
    "C. diphtheriae per-barcode per-locus time to 20X")
add("ciph_per_barcode_time", rd("ciph_tail_time_per_barcode.csv"),
    "C. diphtheriae per-barcode time to each coverage milestone")
add("ciph_per_barcode_reads", rd("ciph_tail_reads_per_barcode.csv"),
    "C. diphtheriae per-barcode accepted reads")
add("ciph_per_barcode_locus_depth", rd("ciph_tail_depth_per_barcode_per_locus.csv"),
    "C. diphtheriae per-barcode per-locus final depth")
add("ecoli_per_barcode", rd("ecoli_time_per_barcode.csv"),
    "E. coli per-barcode time to coverage milestone")
add("readfish_per_locus_time", rd("readfish_per_locus_time.csv"),
    "Readfish benchmark per-locus time to 10/20/30X")

# --- small auxiliary inputs (Table 2, per-barcode timepoints) ----------------
# These two pins are small published tables supplied with the board. Their
# source CSVs are no longer shipped in the package (see CHANGELOG); if a local
# copy is present under data/, re-add the pins, otherwise keep the existing ones.
if (file.exists("data/table2_clinical_samples.csv")) {
  add("table2_clinical_samples", read.csv("data/table2_clinical_samples.csv"),
      "Manuscript Table 2: clinical isolates, DORAS vs WGS turnaround")
  add("ecoli_timepoints_per_bc_summary", read.csv("data/ecoli_timepoints_per_bc_summary.csv"),
      "E. coli per-barcode time-to-coverage milestones (Fig 6 / Table 2)")
} else {
  cat("note: data/ absent; keeping existing pins 'table2_clinical_samples' and 'ecoli_timepoints_per_bc_summary'\n")
}

cat("done: figure tables written to DORASboard/\n")
