"""Shared helpers + input provenance for the DORAS round-1 statistics.

Every number quoted in the point-by-point response is produced by the
stats/*.py scripts from the board pins (`DORASboard`, from Zenodo) alone.
There are no local data files.
"""
import os
import numpy as np
import pandas as pd

import board as _board

HERE = os.path.dirname(os.path.abspath(__file__))

# --- inputs (all board pins, read with board.read_pin) -----------------------
# C. diphtheriae per-read table  -> `dipht_wgs_doras`        (load_dipht)
# Manuscript Table 2             -> `table2_clinical_samples`        (table2)
# E. coli per-barcode timepoints -> `ecoli_timepoints_per_bc_summary` (ecoli_perbc)


def table2():
    """Manuscript Table 2: clinical isolates, DORAS vs WGS turnaround."""
    return _board.read_pin("table2_clinical_samples")


def ecoli_perbc():
    """E. coli per-barcode time to coverage milestones (Fig 6 / Table 2)."""
    return _board.read_pin("ecoli_timepoints_per_bc_summary")


LOCI = ["atpA", "dnaE", "dnaK", "fusA", "leuA", "odhA", "rpoB"]  # C. diphtheriae MLST
LOCI_ORDER = LOCI  # fixed order for plots
FIXED5KB_LOCI = ["adk", "purA", "icd", "mdh", "fumC", "gyrB", "recA"]  # E. coli MLST

# --- colour-vision-safe palette (Okabe-Ito) ---------------------------------
PAL_DORAS = "#0072B2"   # blue
PAL_WGS = "#D55E00"     # vermillion
PAL_BG = "#FFFFFF"
MILESTONE_COLORS = {
    "10X": "#0072B2",
    "20X": "#009E73",
    "30X": "#E69F00",
    "40X": "#CC79A7",
}

MILESTONES = ["10X", "20X", "30X", "40X"]


def load_dipht():
    df = _board.read_pin("dipht_wgs_doras")
    df = df[df["Ref"].isin(LOCI)].copy()
    df["bc_num"] = df["barcode"].str.extract(r"(\d+)").astype(int)
    # DORAS uses barcode01-20, WGS uses barcode73-94 (20 samples each)
    doras = df[df["exp_name"] == "DORAS"]
    wgs = df[df["exp_name"] == "WGS"]
    # assign a stable sample index per experiment (sorted barcode -> 1..20)
    doras_bcs = sorted(doras["barcode"].unique())
    wgs_bcs = sorted(wgs["barcode"].unique())
    doras = doras.copy()
    wgs = wgs.copy()
    doras["sample"] = doras["barcode"].map({b: i + 1 for i, b in enumerate(doras_bcs)})
    wgs["sample"] = wgs["barcode"].map({b: i + 1 for i, b in enumerate(wgs_bcs)})
    out = pd.concat([doras, wgs], ignore_index=True)
    return out


def time_to_x_per_barcode(df, x):
    """Per-barcode time to X-fold coverage = the SLOWEST of the 7 loci to reach X.

    A barcode counts as 'complete' only if all 7 distinct MLST loci reached X.
    (Some reads map to duplicate reference entries, e.g. Ref 'atpA' vs
    'atpA_1'; we dedupe by (barcode, Ref) keeping the first time the locus
    reached the milestone, then count distinct loci.)

    Returns a DataFrame: exp_name, barcode, sample, time (h), n_loci_reached,
    complete (bool).
    """
    sub = df[df["time_to_x"] == x].copy()
    # dedupe: within a barcode, the milestone is reached once per locus
    sub = (
        sub.groupby(["exp_name", "barcode", "sample", "Ref"], as_index=False)
        .agg(time=("time_to_x_val", "min"))
    )
    g = (
        sub.groupby(["exp_name", "barcode", "sample"])
        .agg(time=("time", "max"), n_loci_reached=("Ref", "nunique"))
        .reset_index()
    )
    g["complete"] = g["n_loci_reached"] == len(LOCI)
    return g


def per_barcode_per_locus(df, x):
    """Per (exp, barcode, sample, locus) time to reach X. Long form.

    Dedupes duplicate reference entries per (barcode, locus), keeping the
    first (min) time the locus reached the milestone.
    """
    sub = df[df["time_to_x"] == x].copy()
    g = (
        sub.groupby(["exp_name", "barcode", "sample", "Ref"], as_index=False)
        .agg(time=("time_to_x_val", "min"))
    )
    g = g.rename(columns={"Ref": "locus"})
    return g


def final_locus_depth(df):
    """Final per-locus mean depth per barcode = total aligned bases / locus length.

    RefAln is the aligned portion of each accepted read; summing over all reads
    of a (barcode, locus) gives total aligned bases; / RefLen = mean depth.
    """
    g = (
        df.groupby(["exp_name", "barcode", "sample", "Ref"])
        .agg(aligned_bases=("RefAln", "sum"), reads=("Read", "count"))
        .reset_index()
    )
    # RefLen is constant per locus here; take the first
    reflen = (
        df.groupby("Ref")["RefLen"].first().rename("reflen").reset_index()
    )
    g = g.merge(reflen, on="Ref", how="left")
    g["mean_depth"] = g["aligned_bases"] / g["reflen"]
    return g


def per_barcode_reads(df):
    """Per-barcode total accepted MLST-mapped reads + total aligned bases."""
    g = (
        df.groupby(["exp_name", "barcode", "sample"])
        .agg(reads=("Read", "count"), aligned_bases=("RefAln", "sum"))
        .reset_index()
    )
    return g


def cv(x):
    x = np.asarray(x, dtype=float)
    m = x.mean()
    return x.std(ddof=1) / m if m else np.nan
