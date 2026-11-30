# DORAS — Manuscript & Supplementary Figure Reproduction

Self-contained package to reproduce the manuscript and supplementary figures of the
DORAS paper (**NCOMMS-26-054299-T** — *PCR-free, targeted genomic sequencing using
Dynamically optimized reference Adaptive Sampling (DORAS)*) from the analysis data,
in a plain R environment. Intended so a reviewer (or anyone with the data) can run it
end-to-end and regenerate every figure.

The package is the code; the **analysis data lives on the pins board**, which is too
large for git and is distributed as a separate archive on **Zenodo** (see *Data* below).

---

## Contents

```
figures_repro/
├── README.md                  ← this file
├── DATA_DICTIONARY.md         ← what every board pin contains (columns + meaning)
├── reproduce_figures.qmd      ← the document that regenerates all figures
├── pixi.toml, pixi.lock       ← the environment (R 4.5 + Python 3.12, all binaries)
├── .Rprofile.renv-disabled    ← renv activation (disabled; pixi provides the packages)
├── renv.lock, renv/           ← legacy renv environment, kept for reference
├── scripts/
│   ├── scripts_AS_study.R     ← helper functions (CovToTimetoX, timeline_to_x_plot, ...).
│   │                            Sourced by the qmd.
│   └── make_figure_pins.R     ← rebuilds the derived-table pins (see note: needs the
│                                parent repo's analysis/results/; optional)
├── python/                    ← simulation + model code (Fig 7, Fig S6, Fig S7)
│   ├── doras_pymc_model.py    ← marimo notebook: PyMC model behind Fig S6/S7
│   ├── src/                   ← importable model + Fig 7 simulation scripts
│   ├── results/               ← model outputs (exp25_model_*.csv)
│   └── figures/               ← simulation outputs (fig7_multiplexing.*)
├── stats/                     ← recompute the reported statistics
│   ├── 01_ciph_tail.py … 08_exp25_model_calibration.py
│   ├── board.py, common.py    ← board reader + shared constants
│   ├── inputs/                ← stat inputs (exp25 tables + read lengths)
│   └── results/               ← stat outputs (written on run)
├── figure_comparison/         ← manuscript figure beside the reproduction (index.html)
├── DORASboard/              ← pins board (from Zenodo; NOT in git, ~450 MB;
│                                36 pins = 7 raw/data + 27 derived figure tables + 2 small tables)
└── figures/                   ← output (generated on render)
```

---

## Prerequisites

- **pixi** (https://pixi.sh) — provides R **and** Python in one environment.
- **Quarto ≥ 1.5** — to render the document (installed via pixi or system).

The environment is defined in `pixi.toml`: R 4.5 + tidyverse / data.table / ggpubr / pins /
nanoparquet / RColorBrewer / scales, and Python 3.12 + pandas / numpy / scipy / matplotlib /
pymc / arviz / altair. All packages are binaries — **no compiler required**.

## 1. Set up the environment (pixi)

From this folder:

```bash
pixi install
```

This creates `.pixi/` with R and Python. Run everything through pixi:

```bash
pixi run pins     # rebuild the derived figure-table pins from analysis/results/
pixi run render   # quarto render reproduce_figures.qmd  (writes figures/)
pixi run fig7     # re-run the Figure 7 multiplexing simulation
pixi run model    # open the Figure S6/S7 PyMC model notebook (marimo)
```

> The statistics tasks (`pixi run stats-ciph`, `stats-ecoli`, `stats-readfish`,
> `stats-exp25`, `stats-calibration`) recompute the reported statistics; see
> **Statistics and tables** below.

> The legacy `renv/` scaffolding is kept for reference but **disabled** (`.Rprofile` renamed to
> `.Rprofile.renv-disabled`); pixi now provides the packages.


## 2. Get the data (pins board)

Every figure and statistic is drawn from a **pins board** called `DORASboard/`
(**36 pins**: RDS/parquet data frames). It is ~450 MB and is **not** in git; it
ships as a separate archive on **Zenodo**.

### Where the board goes

The package expects the board at `DORASboard/` **inside this folder**, i.e.
`figures_repro/DORASboard/`. The loaders (`scripts/scripts_AS_study.R`,
`scripts/make_figure_pins.R`, `stats/board.py`, `reproduce_figures.qmd`) resolve
it in this order:

1. the `DORAS_BOARD` environment variable, if set;
2. `DORASboard/` inside this folder (the default);
3. `DORASboard/` in a parent directory.

### Download and place it

```bash
# 1. download DORASboard.zip from Zenodo (DOI below)
# 2. extract it here, so that this exists:  figures_repro/DORASboard/<pin>/...
unzip DORASboard.zip -d .
```

- **Already have it?** If `DORASboard/` is already inside this folder, skip this.
- **Keep it somewhere else?** Extract it anywhere and point the package at it:
  ```bash
  export DORAS_BOARD=/absolute/path/to/DORASboard
  ```

**Zenodo DOI (board):** https://doi.org/10.5281/zenodo.24648518

### The 36 pins

See **`DATA_DICTIONARY.md`** for the columns and meaning of every pin.

- **Raw / read-level pins** (7): one per experiment (`asmlst_full_dataset`,
  `dipht_wgs_doras`, `exp10_all`, `exp12_all`, `exp15_as_gsize_ecoli`,
  `exp17_vres_doras_wgs`, `exp24_full`).
- **Derived figure tables** (27, parquet): every table the figures and statistics
  are drawn from, so they can be rebuilt **without** recomputing from raw reads. R
  reads them with `pins::pin_read`; Python reads the same parquet with
  `stats/board.py`.
  - EXP25 (R1 MAJOR 3 / R2 MAJOR 5): `exp25_reference_sweep`,
    `exp25_roi_reads_per_gene`, `exp25_generated_bp_table`, `exp25_enrichment_stats`,
    `exp25_model_curves`, `exp25_model_hdi`, `exp25_model_optima`, `exp25_model_vs_exp`,
    `exp25_model_calibration`, `exp25_model_conc_fit`, `exp25_model_depth_draws`,
    `exp25_model_depth_hist`, `exp25_model_ppc`, `exp25_model_size_quantiles`,
    `exp25_model_uncertainty`
  - Figures 01–04: `ciph_per_locus_time`, `ciph_per_barcode_time`,
    `ciph_per_barcode_reads`, `ciph_per_barcode_locus_depth`, `ecoli_per_barcode`,
    `readfish_per_locus_time`
  - Figure 6B/C: `exp24_enrich_6h`; Figure 7: `fig7_multiplexing`; Figure 8:
    `synteny_per_locus_minima`, `synteny_flank_identity`, `synteny_st_assignment`;
    Figure S8: `doras_optimal_extension`
- **Small tables** (2): `table2_clinical_samples` (**Manuscript Table 2**) and
  `ecoli_timepoints_per_bc_summary` (per-barcode timepoints, Fig 6). These are supplied
  with the board; there is no local copy in the package.

Rebuild the derived-table pins with:

```bash
pixi run pins     # from this folder
```

> **Note.** `scripts/make_figure_pins.R` reads its inputs from the parent project's
> `analysis/results/` folder (outside this package). You do **not** need it to reproduce
> the figures, because the board already ships every derived table; it is only for
> regenerating the board from scratch.

> **Note.** `exp24_enrich_6h` (Figure 6B/C) is currently a **precomputed** pin and is
> *not* regenerated by `scripts/make_figure_pins.R`; all other derived tables are.

Only the latest version of each pin is needed; the board already ships that way.

## 3. Run

```bash
pixi run render        # = quarto render reproduce_figures.qmd, using the bundled R
```

All figures are written to `figures/` and the document to `reproduce_figures.html`.

> **Run through pixi.** `pixi run render` puts the bundled R (with `pins`, `tidyverse`,
> `ggpubr`, ...) on the PATH, which is what the document needs. If you call `quarto render`
> directly (or Knit in Positron/RStudio), make sure the R on your PATH is the one in
> `.pixi/envs/default/bin` (or that those packages are installed), otherwise every chunk
> fails with "there is no package called 'pins'".

### Reproduce one figure at a time

Set `active_figures` at the top of the `globals` cell to the figure(s) you want, then render.
Only those chunks run; everything else is skipped.

```r
active_figures <- c("Fig5")        # or c("Fig3", "FigS"), etc.
```

The selector tags are the manuscript figure numbers: `Fig2C`, `Fig3`, `Fig4`, `Fig5`,
`Fig6`, `Fig7`, `Fig8`. For the supplementary figures use `FigS` (all of them) or pick one:
`FigS3`, `FigS6`, `FigS7`, `FigS8`. For example, `active_figures <- c("Fig8")` writes only
`figures/Fig8_synteny_A.*` and `figures/Fig8_synteny_B.*`, and `active_figures <- c("FigS8")`
writes only the extension-distribution figure.

> **Caching.** Cell output is cached in `r_cache/`. Delete that folder to force a full
> recompute after changing `active_figures` or the board.

> **Runtime.** A full render is ~10–20 min on a laptop, dominated by the large `exp12_all`
> pin (~6.5 M rows) for Figure 4. Single-figure renders are much faster.

---

## Figure coverage

The qmd reproduces every **data** figure. The only figures it does not reproduce are the
schematic/screenshot panels drawn in Illustrator or captured from IGV (listed at the
bottom). Figure numbers follow the **manuscript** (NCOMMS-26-054299-T); the qmd section
heading and the `active_figures` selector tag are given for each.

| Manuscript figure | qmd section (selector) | Source | Status |
|-------------------|------------------------|--------|--------|
| **Fig 2C** — WGS vs standard-AS depth | `Figure 2C` (`Fig2C`) | `asmlst_full_dataset` | ✅ |
| **Fig 3** — fold vs extension (EXP25) | `Figure 3` (`Fig3`) | `exp25_reference_sweep` | ✅ |
| **Fig 4A** — read length + q99 | `Figure 4` (`Fig4`) | `exp12_all` | ✅ |
| **Fig 4B** — per-barcode completion | `Figure 4` (`Fig4`) | `exp12_all`, `exp15_as_gsize_ecoli` | ✅ |
| **Fig 5A/B** — clinical isolates (*C. diphtheriae*, VRE) | `Figure 5` (`Fig5`) | `dipht_wgs_doras`, `exp17_vres_doras_wgs` | ✅ (incl. Table 2) |
| **Fig 6A** — *E. coli* DORAS vs WGS timeline | `Figure 6` (`Fig6`) | `exp24_full` | ✅ |
| **Fig 6B/C** — depth at 6 h + enrichment fold | `Figure 6B/6C` (`Fig6`) | `exp24_enrich_6h` | ✅ |
| **Fig 7** — multiplexing (DORAS vs WGS) | `Figure 7` (`Fig7`) | `fig7_multiplexing` (simulation) | ✅ |
| **Fig 8A/B** — flank conservation / synteny | `Figure 8` (`Fig8`) | `synteny_per_locus_minima` | ✅ |
| **Fig S3** — readfish vs MinKNOW | `Figure S3` (`FigS3`) | `exp10_all` | ✅ |
| **Fig S6** — model vs experiment (EXP25) | `Fig S6` (`FigS6`) | `exp25_model_curves`, `exp25_reference_sweep` | ✅ |
| **Fig S7** — model ROI depth 95% HDI | `Fig S7` (`FigS7`) | `exp25_model_hdi` | ✅ |
| **Fig S8** — distribution of the selected extension | `Fig S8` (`FigS8`) | `doras_optimal_extension` | ✅ |

**Not reproduced (schematics / screenshots, by design):** main Fig 1, Fig 2A, Fig 2B;
supplementary Fig S1, S2, S4, S5. No data figure is omitted.

**Styling.** These are **data reproductions**: the plotted values and the qualitative
patterns match the manuscript. Most panels keep the original working notebook's styling,
which can differ from the final published artwork (assembled in Illustrator); **Figure 8**
has been restyled to match the manuscript (species colours, panel order, full species
names, the minimum as an open bar). When you cite a reproduced panel, check its axes and
legends against the manuscript.

**Tables.** Only manuscript **Table 2** is regenerated
(`figures/table2_clinical_samples_revised.csv`). Manuscript Table 1 and supplementary
Tables S1–S6 are not part of this package.

## Statistics and tables

Every statistic quoted in the manuscript and the point-by-point response is recomputed by
a script under `stats/`, from the board pins alone (no local data files):

```bash
pixi run stats-ciph          # C. diphtheriae tail + per-barcode imbalance (R1 M7, R2 M4)
pixi run stats-ecoli         # E. coli per-barcode distributions (R3)
pixi run stats-readfish      # readfish vs MinKNOW-AS benchmark (R3 M4, editor)
pixi run stats-exp25         # EXP25 enrichment statistics (R1 M3 / R2 M5)
pixi run stats-calibration   # EXP25 model calibration
```

Each writes to `stats/results/` (the per-barcode diagnostic panels go to
`stats/results/figures/`; they are not manuscript figures).
`stats/04_readfish_benchmark.py` needs `Rscript` on the PATH (it reads the `exp10_all`
RDS pin); run it through pixi so the bundled R is found.

### How each item is created

| Item | Created by | Input | SRA dataset |
|---|---|---|---|
| Fig 2C | qmd `Figure 2C` | pin `asmlst_full_dataset` | PRJNA1440396 |
| Fig 3 | qmd `Figure 3` | pin `exp25_reference_sweep` | PRJNA1440396 (EXP06_sweep, SAMN65428955-966) |
| Fig 4 | qmd `Figure 4` | pins `exp12_all`, `exp15_as_gsize_ecoli` | PRJNA1440396 |
| Fig 5 | qmd `Figure 5` | pins `dipht_wgs_doras`, `exp17_vres_doras_wgs` | PRJNA1440396 |
| Fig 6 | qmd `Figure 6` | pins `exp24_full`, `exp24_enrich_6h` | PRJNA1440396 |
| Fig 7 | `python/src/11_fig7_multiplexing.py` | simulation | none |
| Fig 8 | qmd `Figure 8` | pin `synteny_per_locus_minima` | PRJNA1440396 (derived) |
| Fig S3 | qmd `Figure S3` | pin `exp10_all` | PRJNA1440396 (EXP07_readfish, SAMN65430190-195) |
| Fig S6 / S7 | `python/doras_pymc_model.py` | simulation | none |
| Fig S8 | qmd `Fig S8` | pin `doras_optimal_extension` | PRJNA1440396 |
| C. dip tail + imbalance (R1 M7, R2 M4) | `stats/01_ciph_tail.py` | pins `dipht_wgs_doras`, `table2_clinical_samples` | PRJNA1440396 |
| E. coli per-barcode (R3) | `stats/02_ecoli_perbc.py` | pin `ecoli_timepoints_per_bc_summary` | PRJNA1440396 |
| readfish benchmark (R3 M4) | `stats/04_readfish_benchmark.py` | pin `exp10_all` | PRJNA1440396 (EXP07_readfish) |
| EXP25 enrichment stats (R1 M3 / R2 M5) | `stats/06_exp25_stats.py` | `stats/inputs/exp25_generated_bp_table.csv`, `stats/inputs/exp25_roi_reads_per_gene_X*.csv` | PRJNA1440396 (EXP06_sweep) |
| EXP25 model calibration | `stats/08_exp25_model_calibration.py` | `stats/inputs/exp25_final_table.csv`, `stats/inputs/exp25_read_lengths/` | PRJNA1440396 (EXP06_sweep) |
| Table 2 (clinical samples) | qmd `Figure 5` chunk | pin `table2_clinical_samples` | PRJNA1440396 |

### Upstream pipeline (FASTQ to dataframe)

The board pins are the analysis-ready dataframes. The raw FASTQ files were first processed
with an **internal nf-core pipeline** (a Nextflow workflow): it maps the reads (minimap2)
and matches each read to its barcode and to the run timepoint from the run's time
information, producing per-run mapping-info and time-info files. Those are then assembled
into a read-level dataframe by `LoadDataFromNascard()` (in `scripts/scripts_AS_study.R`,
which calls `make_df()`): one row per read x reference, with barcode, reference, alignment
and time. That dataframe is what every analysis and figure consumes. The full
FASTQ-to-dataframe pipeline will be made available (TODO).

## Reproducing the simulations

Fig 7 and Fig S6/S7 come from simulations, not from the R analysis board. The code is
shipped under `python/`; the qmd only *reads* the resulting pins, so re-run a simulation
and rebuild its pin if you want to regenerate the underlying numbers.

**Fig 7 — multiplexing simulation** (`python/src/11_fig7_multiplexing.py`)

```bash
pixi run fig7        # or: python python/src/11_fig7_multiplexing.py
```

Writes `python/figures/07_multiplexing/fig7_multiplexing.{csv,png,pdf}`. The model is
`presentation_model.simulate_two_phase`: a WGS arm vs a DORAS arm (a 3.0-Gb extension
phase + a 1.32-Gb adaptive-sampling query, on the same 4.32-Gb budget), swept over 1–20
barcodes with five draws each. Read lengths come from a Gamma distribution (mean 4 kb,
sd 1.5 kb) and the barcode and gene Dirichlet concentrations are both 5 (the manuscript
Figure 7 settings). The limiting metric is the **minimum** depth across samples x loci
(the triangles): it decides whether every locus reaches the 20x threshold. The draws use
a fixed seed; the seed of the published run was not recorded, so absolute values can
differ slightly (the minimum trend matches). Copy the CSV
into `DORASboard/fig7_multiplexing/` (or rebuild the pin) to refresh the qmd.

**Fig S6 / S7 — PyMC model** (`python/doras_pymc_model.py`, a marimo notebook)

```bash
pixi run model                        # opens the notebook in marimo
# or manually:  cd python && marimo edit doras_pymc_model.py
```

Writes `python/results/exp25_model_*.csv` (curves, HDI, optima, …), which back the
`exp25_model_curves` / `exp25_model_hdi` pins used by the S6/S7 cells.

## Changes made to make it portable

The original working notebook (`ms_asmlst/figures/Figures_ms.qmd`) ran only on the
author's machine. To make it runnable anywhere, this package:

- Replaced **all absolute paths** (`/home/lb21z855/...`, `~/data/KM/...`, `~/projects/...`)
  with **paths relative to this folder**.
- **Reconstructed** two variables that were defined only in a separate working notebook:
  `exp12 <- pin_read(myboard, "exp12_all")` and
  `exp12_wgs_opti_ref_df_cov` (the optimal-ref subset of `exp12`).
- **Updated two `summarize()` calls** for dplyr ≥ 1.1: the original relied on bare
  columns inside `summarize()` (e.g. `summarize(..., ReadLen)` and
  `summarize(..., hours_elapsed, .by = ...)`), which older dplyr implicitly reduced and
  modern dplyr rejects. The coverage-over-time panels now use `reframe()` for the
  per-read series and an explicit `mean(hours_elapsed)` for the time axis; the
  read-length panel aggregates `ReadLen` explicitly. Output is equivalent.
- Switched the output format from **beamer (PDF, needs LaTeX)** to **HTML** so the
  document renders without a TeX installation.
- Removed `eval = FALSE` "deprecated"/"for-reviews" scratch blocks and dead references
  (`bench::`, `microbenchmark`, `view()`, an undefined `data_frame()` call).

## Provenance

- Helper functions: `scripts/scripts_AS_study.R` (working copy of the analysis script that
  defines `CovToTimetoX`, `timeline_to_x_plot`, `time_to_x_plot`).
- Data: pins board `DORASboard` (36 pins = 7 raw/data + 27 derived figure tables + 2 small tables), latest version per pin.
- Generated on R 4.5.3; the environment (R + Python) is pinned in `pixi.lock`. A legacy
  `renv.lock` is kept for reference.
