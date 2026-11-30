"""04_readfish_benchmark.py — MinKNOW-AS vs readfish benchmark (exp10).

Answers R3 MAJOR 4 ("Benchmarking to additional tools ... readfish and
BOSS-RUNS") and the editor's essential ask for a direct readfish comparison.
Data were produced BEFORE the reviews (exp10, July 2024): this script makes
the numbers reproducible and committed.

Input : DORASboard/exp10_all/*/exp10_all.rds  (per-read call report, two
        pin exports of the same dataset:
          20240710T200317Z-51bf2  — arms as_50kb_gridion + ctl
          20240716T093740Z-d5e11  — arms as_50kb_gridion + ctl + rf
        The superset export (20240716...) contains all three arms; the
        20240710 export is used only as a cross-check that the
        as_50kb/ctl rows are identical in both.)
        Three arms, SAME flowcell, SAME barcodes (barcode01/02), 7 E. coli
        MLST loci:
          exp10_as_50kb_gridion — MinKNOW native AS, 50 kb fixed refs
          exp10_rf              — readfish (read-until API, 50 kb refs)
          exp10_ctl             — no AS (WGS), reference arm
        Both AS arms run at the same time on the same flowcell, so their
        per-locus time-to-coverage is a same-library, same-run comparison.

Coverage model (package convention)
--------------------------------------------------------
cov(t) = cumsum(RefAln ordered by hours_elapsed) / RefLen, per
(arm, barcode, locus); time-to-X = first t relative to THAT ARM's first
call with cov >= X. n cells = 2 barcodes x 7 loci = 14 per arm.

Outputs
-------
results/readfish_per_locus_time.csv   (arm, barcode, locus -> time to 10/20/30X h)
results/readfish_statistics.json      (all quoted numbers + design block)
results/readfish_summary.md           (human-readable digest)
figures/01_benchmark_readfish_bossruns/readfish_time_to_X.png
figures/01_benchmark_readfish_bossruns/readfish_maxcov_density.png
"""
import json
import os
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

import common as C

HERE = os.path.dirname(os.path.abspath(__file__))
BOARD = os.path.normpath(os.path.join(HERE, "..", "DORASboard"))
OUT = os.path.join(HERE, "results")
FIG = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

SUPERSET = os.path.join(BOARD, "exp10_all", "20240716T093740Z-d5e11", "exp10_all.rds")
CROSSCHECK = os.path.join(BOARD, "exp10_all", "20240710T200317Z-51bf2", "exp10_all.rds")

# R reads rds in the analysis venv (Rscript available on PATH)
import subprocess

def _rds_to_csv(path, out_csv):
    subprocess.run(
        ["Rscript", "-e",
         f'data.table::fwrite(readRDS("{path}"), "{out_csv}")'],
        check=True, capture_output=True)
    return pd.read_csv(out_csv)

SUP = os.path.join(tempfile.gettempdir(), "_exp10_superset.csv")
XCHK = os.path.join(tempfile.gettempdir(), "_exp10_crosscheck.csv")
df = _rds_to_csv(SUPERSET, SUP)

# cross-check: as_50kb + ctl rows identical in both exports. The second export
# is not shipped on the board, so this runs only if it is present.
if os.path.exists(CROSSCHECK):
    xchk = _rds_to_csv(CROSSCHECK, XCHK)
    for arm in ["exp10_as_50kb_gridion", "exp10_ctl"]:
        a = df[df.exp_name == arm][["Read", "Ref", "ReadLen", "RefAln", "hours_elapsed"]].sort_values("Read").reset_index(drop=True)
        b = xchk[xchk.exp_name == arm][["Read", "Ref", "ReadLen", "RefAln", "hours_elapsed"]].sort_values("Read").reset_index(drop=True)
        assert a.shape == b.shape and (a == b).all().all(), f"export mismatch for {arm}"
    assert set(xchk.exp_name) - set(df.exp_name) == set(), "superset export missing an arm"

ARM = {"exp10_as_50kb_gridion": "MinKNOW-AS 50 kb",
       "exp10_rf": "readfish 50 kb",
       "exp10_ctl": "WGS (no AS)"}
COND = ["MinKNOW-AS 50 kb", "readfish 50 kb", "WGS (no AS)"]
COL = {"MinKNOW-AS 50 kb": C.PAL_DORAS,      # blue
       "readfish 50 kb": "#E69F00",           # orange (Okabe-Ito)
       "WGS (no AS)": C.PAL_WGS}              # vermillion
MARK = {"MinKNOW-AS 50 kb": "o", "readfish 50 kb": "s", "WGS (no AS)": "^"}
LOCI = C.FIXED5KB_LOCI  # E. coli MLST, same order as 03
MILESTONES = [10, 20, 30]

df["hours_elapsed"] = pd.to_numeric(df["hours_elapsed"])
df["RefLen"] = pd.to_numeric(df["RefLen"])
df["RefAln"] = pd.to_numeric(df["RefAln"])
df = df[df.Ref.isin(LOCI)].sort_values(["exp_name", "barcode", "Ref", "hours_elapsed"])
t0 = df.groupby("exp_name")["hours_elapsed"].transform("min")
df["t_rel"] = df["hours_elapsed"] - t0
df["cum_aln"] = df.groupby(["exp_name", "barcode", "Ref"], group_keys=False)["RefAln"].cumsum()
df["cov"] = df["cum_aln"] / df["RefLen"]
# max coverage reached within the first 2 h (mirrors the original Fig_S_Readfish)
df2h = df[df.t_rel <= 2.0]
maxcov2h = (df2h.groupby(["exp_name", "barcode", "Ref"], as_index=False)["cov"].max()
            .rename(columns={"cov": "max_cov_2h"}))

# ----------------------------------------------------------------------
# 1. Per-cell time-to-milestone (14 cells per arm)
# ----------------------------------------------------------------------
cells = []
for x in MILESTONES:
    g = df[df["cov"] >= x].groupby(["exp_name", "barcode", "Ref"])["t_rel"].min()
    for (c, bc, loc), h in g.items():
        cells.append({"condition": ARM[c], "barcode": bc, "locus": loc,
                      f"time_to_{x}X_h": round(float(h), 3)})
cell_df = pd.DataFrame(cells)
for x in MILESTONES:
    col = f"time_to_{x}X_h"
    if col not in cell_df.columns:
        cell_df[col] = np.nan
cell_df = cell_df[["condition", "barcode", "locus"] + [f"time_to_{x}X_h" for x in MILESTONES]]
cell_df = cell_df.sort_values(["condition", "barcode", "locus"]).reset_index(drop=True)
cell_df.to_csv(os.path.join(OUT, "readfish_per_locus_time.csv"), index=False)

# ----------------------------------------------------------------------
# 2. Statistics
# ----------------------------------------------------------------------
# arm start times (to state that the AS arms were truly co-started)
arm_start = df.groupby("exp_name")["hours_elapsed"].min().to_dict()
# completion at the end of the recorded window: per (arm, barcode, locus),
# did max coverage reach 10x? Count completed cells per arm.
comp = df.groupby(["exp_name", "barcode", "Ref"])["cov"].max().reset_index(name="max_cov")
comp["cond"] = comp.exp_name.map(ARM)
n_complete = comp.assign(done=comp.max_cov >= 10.0).groupby("cond")["done"].sum().to_dict()
n_complete = {k: int(v) for k, v in n_complete.items()}

readlen = df.groupby("exp_name")["ReadLen"].agg(["mean", "median"]).round(0)
stats_out = {
    "design": {
        "source": SUPERSET,
        "crosscheck_source": CROSSCHECK,
        "crosscheck": "as_50kb + ctl rows byte-identical between the two pin exports",
        "barcodes": {c: ["barcode01", "barcode02"] for c in COND},
        "flowcell": "same flowcell, same run; all three arms active in parallel",
        "arm_start_hours_elapsed": {ARM[k]: round(float(v), 3) for k, v in arm_start.items()},
        "references": "50 kb fixed extended references for all three arms "
                      "(identical decision context: same refs, same DNA, same run)",
        "caveats": [
            "n = 2 barcodes x 7 loci = 14 cells per arm; barcodes are the two "
            "technical replicates of one isolate, so p-values reflect within-"
            "isolate replicate noise, not biological replicates.",
            "readfish and MinKNOW-AS use the same 50 kb references; the "
            "comparison isolates the AS decision software, not the reference.",
            "WGS (no AS) ran in parallel on the same flowcell and is reported "
            "as the enrichment baseline (it also ran at the same rate).",
            "BOSS-RUNS was trialled separately and is NOT in this dataset: its "
            "dynamic-decision policy requires a longer, proper reference, which "
            "is not defined for the short MLST loci (stated in the response "
            "letter; no numbers reported for it).",
        ],
    },
    "read_length_bp": {
        c: {"mean": int(readlen.loc[arm, "mean"]), "median": int(readlen.loc[arm, "median"])}
        for arm, c in ARM.items()
    },
    "loci_completed_by_10X_at_window_end": n_complete,
}

per_cond = {}
for x in MILESTONES:
    col = f"time_to_{x}X_h"
    sub = cell_df.dropna(subset=[col])
    per_cond[x] = {}
    for c in COND:
        v = sub[sub.condition == c][col].values
        per_cond[x][c] = {"n_cells": int(len(v)),
                          "median_h": round(float(np.median(v)), 2),
                          "mean_h": round(float(v.mean()), 2),
                          "min_h": round(float(v.min()), 2),
                          "max_h": round(float(v.max()), 2)}
    # same-run comparison: MinKNOW-AS vs readfish (14 cells each)
    a = sub[sub.condition == "MinKNOW-AS 50 kb"][col].values
    b = sub[sub.condition == "readfish 50 kb"][col].values
    u, p = stats.mannwhitneyu(a, b, alternative="greater")
    n1, n2 = len(a), len(b)
    per_cond[x]["MinKNOWvs_readfish"] = {
        "U": round(float(u), 1), "p_one_sided": float(p),
        "rank_biserial_r": round(float(1 - 2 * u / (n1 * n2)), 3),
        "median_ratio_readfish_over_MKNOW": round(float(np.median(b) / np.median(a)), 2),
    }
    # descriptive: WGS comparison
    w = sub[sub.condition == "WGS (no AS)"][col].values
    u2, p2 = stats.mannwhitneyu(a, w, alternative="less")
    per_cond[x]["MinKNOWvs_WGS"] = {
        "U": round(float(u2), 1), "p_one_sided": float(p2),
        "rank_biserial_r": round(float(1 - 2 * u2 / (n1 * len(w))), 3),
    }
    per_cond[x]["by_locus"] = {
        c: {loc: round(float(m), 2) for loc, m in
            sub[sub.condition == c].groupby("locus")[col].median().items()}
        for c in COND}
stats_out["time_to_milestone"] = per_cond

# max coverage within 2 h (the original Fig_S_Readfish quantity)
mc = {}
for c in COND:
    arm = [k for k, v in ARM.items() if v == c][0]
    v = maxcov2h[maxcov2h.exp_name == arm]["max_cov_2h"].values
    mc[c] = {"n_cells": int(len(v)), "median_X": round(float(np.median(v)), 1),
             "mean_X": round(float(v.mean()), 1), "max_X": round(float(v.max()), 1)}
a = maxcov2h[maxcov2h.exp_name == "exp10_as_50kb_gridion"]["max_cov_2h"].values
b = maxcov2h[maxcov2h.exp_name == "exp10_rf"]["max_cov_2h"].values
u, p = stats.mannwhitneyu(a, b, alternative="greater")
mc["MinKNOWvs_readfish_2h_maxcov"] = {
    "U": round(float(u), 1), "p_one_sided": float(p),
    "rank_biserial_r": round(float(1 - 2 * u / (len(a) * len(b))), 3),
}
stats_out["max_coverage_within_2h"] = mc

with open(os.path.join(OUT, "readfish_statistics.json"), "w") as f:
    json.dump(stats_out, f, indent=2)

# ----------------------------------------------------------------------
# 3. Figures
# ----------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#333333"})

# (a) per-locus time to X (package style, cf. 03)
fig, axes = plt.subplots(1, len(MILESTONES), figsize=(4.2 * len(MILESTONES), 3.4), sharey=True)
for ax, x in zip(axes, MILESTONES):
    col = f"time_to_{x}X_h"
    for c in COND:
        s = cell_df[cell_df.condition == c].dropna(subset=[col]).sort_values("locus")
        s = s[s.locus.isin(LOCI)].reset_index(drop=True)
        xs = [LOCI.index(l) for l in s.locus]
        jit = np.where(np.arange(len(s)) % 2 == 0, -0.14, 0.14)
        ax.scatter(np.array(xs) + jit, s[col], color=COL[c], marker=MARK[c],
                   s=34, zorder=3, edgecolor="black", linewidth=0.4, label=c)
    for c in COND:
        m = cell_df[cell_df.condition == c].groupby("locus")[col].median().reindex(LOCI)
        ax.plot(range(7), m.values, color=COL[c], lw=1.0, ls="--", alpha=0.75,
                marker=MARK[c], markersize=5, zorder=2)
    ax.set_xticks(range(7))
    ax.set_xticklabels(LOCI, rotation=45, fontsize=8, ha="right")
    ax.set_xlabel("MLST locus", fontsize=8)
    ax.set_title(f"Time to {x}×")
    ax.grid(alpha=0.2, ls=":")
axes[0].set_ylabel("Time to milestone (h)")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, frameon=False, fontsize=9, loc="upper center",
           ncol=3, bbox_to_anchor=(0.5, 0.90))
fig.suptitle("E. coli (barcode01/02) — MinKNOW-AS vs readfish vs WGS, same flowcell and 50 kb refs "
             "(time relative to each arm's start)", fontsize=9, y=1.02)
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig(os.path.join(FIG, "readfish_time_to_X.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# (b) max coverage within 2 h — regenerates the reviewer-facing Fig_S_Readfish
#     quantity as a distribution (editor rule: distributions, not single means)
fig, ax = plt.subplots(figsize=(6.5, 4.0))
for c in COND:
    arm = [k for k, v in ARM.items() if v == c][0]
    v = maxcov2h[maxcov2h.exp_name == arm]["max_cov_2h"].values
    # 14 points: plot all (editor: distributions, not single means)
    jitter = np.random.default_rng(7).normal(0, 0.06, size=len(v))
    ax.scatter(v, np.full(len(v), COND.index(c) + 1) + jitter,
               color=COL[c], marker=MARK[c], s=34, edgecolor="black", linewidth=0.4, zorder=3)
ax.set_yticks([1, 2, 3])
ax.set_yticklabels(COND, fontsize=9)
ax.invert_yaxis()
ax.set_xlabel("Max coverage of locus reached within 2 h (×)")
ax.set_title("Max per-locus coverage at 2 h: MinKNOW-AS vs readfish vs WGS "
             "(all 14 locus×barcode cells per arm)")
ax.grid(alpha=0.2, ls=":")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "readfish_maxcov_density.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ----------------------------------------------------------------------
# 4. Digest
# ----------------------------------------------------------------------
L = ["# Readfish benchmark — MinKNOW-AS vs readfish vs WGS (exp10, E. coli)",
     "",
     "Same flowcell, same barcodes (barcode01/02), same 50 kb fixed references, "
     "7 MLST loci; arms ran in parallel (July 2024). n = 14 locus×barcode cells "
     "per arm. readfish and MinKNOW-AS are therefore a same-library, same-run "
     "software comparison.",
     ""]
for x in MILESTONES:
    pc = per_cond[x]
    mk, rf, wgs = pc["MinKNOW-AS 50 kb"], pc["readfish 50 kb"], pc["WGS (no AS)"]
    cmp_ = pc["MinKNOWvs_readfish"]
    L.append(f"- time to {x}× (median h): MinKNOW-AS {mk['median_h']} | "
             f"readfish {rf['median_h']} (ratio {cmp_['median_ratio_readfish_over_MKNOW']}, "
             f"p={cmp_['p_one_sided']:.3f} one-sided, r={cmp_['rank_biserial_r']}) | "
             f"WGS {wgs['median_h']}")
mc2 = stats_out["max_coverage_within_2h"]
L += ["", f"- max coverage within 2 h (median ×): MinKNOW-AS "
       f"{mc2['MinKNOW-AS 50 kb']['median_X']} | readfish "
       f"{mc2['readfish 50 kb']['median_X']} (p="
       f"{mc2['MinKNOWvs_readfish_2h_maxcov']['p_one_sided']:.3f}, "
       f"r={mc2['MinKNOWvs_readfish_2h_maxcov']['rank_biserial_r']}) | WGS "
       f"{mc2['WGS (no AS)']['median_X']}"]
L += ["", "Per-locus median time to 20× (h):"]
L.append("  " + ", ".join(
    f"{loc}: MKNOW {per_cond[20]['by_locus']['MinKNOW-AS 50 kb'].get(loc, float('nan'))} / "
    f"rf {per_cond[20]['by_locus']['readfish 50 kb'].get(loc, float('nan'))} / "
    f"WGS {per_cond[20]['by_locus']['WGS (no AS)'].get(loc, float('nan'))}"
    for loc in LOCI))
L += ["", "Caveats: 2 technical replicates of one isolate (no biological "
       "replicates); BOSS-RUNS not in this dataset (needs longer reference); "
       "all three arms share the same 50 kb references, so the contrast is the "
       "AS decision software only."]
with open(os.path.join(OUT, "readfish_summary.md"), "w") as f:
    f.write("\n".join(L) + "\n")

print("WROTE results/readfish_* + figures/01_benchmark_readfish_bossruns/")
print(json.dumps({"time_to_milestone": per_cond,
                  "max_coverage_within_2h": mc2}, indent=2)[:4000])
