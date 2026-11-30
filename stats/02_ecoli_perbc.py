"""02_ecoli_perbc.py — E. coli clinical panel per-barcode distributions
(R3 MINOR Fig 6A; editor distribution/statistics rule) + barcode-count vs
time-to-20X trade-off (R3 MINOR L249-251: ~1 h with 4 barcodes vs 13.1 h with
20 barcodes).

Input : DORASboard/ecoli_timepoints_per_bc_summary (pin, latest version)
        (per-barcode time-to-complete, DORAS 'doras' vs WGS 'exp24_wgs',
         milestones 10/20/30/40X; WGS 40X absent)
Outputs: results/ecoli_perbc_*.csv, results/ecoli_perbc_stats.json
         results/figures/ecoli_*.png   (diagnostic panels, not manuscript figures)
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(__file__))
import common as C

OUT = os.path.join(os.path.dirname(__file__), "results")
FIG = os.path.join(OUT, "figures")   # diagnostic panels (not manuscript figures)
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

e = C.ecoli_perbc()
e["cond"] = e["exp_name"].map({"doras": "DORAS", "exp24_wgs": "WGS"})
e["x"] = e["time_to_x"].str.rstrip("X").astype(int)
stats_out = {}

# ----------------------------------------------------------------------
# 1. Per-milestone statistics (DORAS vs WGS)
# ----------------------------------------------------------------------
stat_rows = []
for x in [10, 20, 30, 40]:
    a = e[(e.cond == "DORAS") & (e.x == x)]["time_complete_per_bc"].dropna().values
    b = e[(e.cond == "WGS") & (e.x == x)]["time_complete_per_bc"].dropna().values
    if len(a) == 0 or len(b) == 0:
        stat_rows.append({"milestone": f"{x}X", "n_DORAS": len(a), "n_WGS": len(b),
                          "note": "no data for one condition"})
        continue
    u, p = stats.mannwhitneyu(a, b, alternative="less")
    n1, n2 = len(a), len(b)
    r_rb = 1 - 2 * u / (n1 * n2) if n1 and n2 else np.nan
    stat_rows.append(
        {
            "milestone": f"{x}X",
            "n_DORAS": n1,
            "n_WGS": n2,
            "median_DORAS_h": round(float(np.median(a)), 3),
            "median_WGS_h": round(float(np.median(b)), 3),
            "mean_DORAS_h": round(float(a.mean()), 3),
            "mean_WGS_h": round(float(b.mean()), 3),
            "U": round(float(u), 1),
            "p_mannwhitney_one_sided": float(p),
            "rank_biserial_r": round(float(r_rb), 3),
            "time_reduction_median": round(float(np.median(b) / np.median(a)), 2),
        }
    )
pd.DataFrame(stat_rows).to_csv(os.path.join(OUT, "ecoli_perbc_statistics.csv"), index=False)
stats_out["statistics_DORAS_vs_WGS_time_to_milestone"] = stat_rows

# ----------------------------------------------------------------------
# 2. Per-barcode CSV (long) for supplement
# ----------------------------------------------------------------------
e.rename(columns={"time_complete_per_bc": "time_to_milestone_h"}).to_csv(
    os.path.join(OUT, "ecoli_time_per_barcode.csv"), index=False
)

# ----------------------------------------------------------------------
# 3. Figures
# ----------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#333333"})
COL = {"DORAS": C.PAL_DORAS, "WGS": C.PAL_WGS}

# (a) per-barcode time to 20X (the milestone in Table 2 / Fig 6A)
fig, ax = plt.subplots(figsize=(8.5, 3.6))
band = {"DORAS": (1, 20), "WGS": (21, 40)}
s20 = e[e.x == 20].sort_values(["cond", "barcode"])
for cond in ["DORAS", "WGS"]:
    s = s20[s20.cond == cond].reset_index(drop=True)
    lo, hi = band[cond]
    xs = np.array(range(lo, lo + len(s)))
    jitter = (np.random.default_rng(3).random(len(xs)) - 0.5) * 0.6
    ax.scatter(xs + jitter, s["time_complete_per_bc"], color=COL[cond], s=28, zorder=3,
               edgecolor="black", linewidth=0.4, label=cond)
    ax.axhline(np.median(s["time_complete_per_bc"]), xmin=(lo - 1) / 40, xmax=hi / 40,
               color=COL[cond], lw=1.4, ls="--", alpha=0.9)
ax.set_xticks(range(1, 41, 4))
ax.set_xticklabels([str(i) if 1 <= i <= 20 else str(i - 20) for i in range(1, 41, 4)], fontsize=8)
ax.set_xlabel("Barcode within condition (1–20, sorted by barcode ID)")
ax.set_ylabel("Time to 20× depth (h)")
ax.set_title("E. coli clinical panel (n = 20) — time per barcode to reach 20× MLST depth\n"
             "(DORAS left, WGS right; dashed = median)")
ax.axvline(20.5, color="#888888", lw=0.8, ls=":")
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "ecoli_time20X_per_barcode.png"), dpi=300)
plt.close(fig)

# (b) all milestones, both conditions (small multiples)
fig, axes = plt.subplots(1, 4, figsize=(13, 3.2), sharey=True)
for ax, x in zip(axes, [10, 20, 30, 40]):
    for cond in ["DORAS", "WGS"]:
        s = e[(e.cond == cond) & (e.x == x)].sort_values("barcode").reset_index(drop=True)
        lo, hi = band[cond]
        xs = np.array(range(lo, lo + len(s)))
        jitter = (np.random.default_rng(3 + x).random(len(xs)) - 0.5) * 0.5
        ax.scatter(xs + jitter, s["time_complete_per_bc"], color=COL[cond], s=18, zorder=3,
                   edgecolor="black", linewidth=0.3)
    ax.set_title(f"{x}×")
    ax.set_xticks([1, 10, 20, 21, 30, 40])
    ax.set_xticklabels(["1", "10", "20", "1", "10", "20"], fontsize=8)
    ax.tick_params(axis="y", labelsize=8)
    if x == 40:
        ax.text(0.02, 0.02, "WGS: 3 barcodes\nincomplete at 40×", transform=ax.transAxes, fontsize=7)
axes[0].set_ylabel("Time to milestone (h)")
axes[0].legend(handles=[plt.Line2D([0], [0], marker="o", color="w",
                                    markerfacecolor=C.PAL_DORAS, markersize=6, label="DORAS"),
                        plt.Line2D([0], [0], marker="o", color="w",
                                    markerfacecolor=C.PAL_WGS, markersize=6, label="WGS")],
               frameon=False, fontsize=8, loc="upper left")
fig.suptitle("E. coli clinical panel — per-barcode time to milestone depth (n = 20 per condition)")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "ecoli_time_per_barcode_all_milestones.png"), dpi=300,
            bbox_inches="tight")
plt.close(fig)

# (c) barcode-count vs time-to-20X trade-off (R3 L249-251).
#     Empirical per-barcode completion times at 20X: the k-th fastest barcode
#     'completes' at its own time, so with k barcodes the run finishes at the
#     k-th order statistic. Both DORAS and WGS shown.
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for cond in ["DORAS", "WGS"]:
    s = np.sort(e[(e.cond == cond) & (e.x == 20)]["time_complete_per_bc"].dropna().values)
    ks = np.arange(1, len(s) + 1)
    ax.plot(ks, s, "-o", color=COL[cond], ms=4, lw=1.2,
            label=f"{cond} (n = {len(s)})")
    # annotate the 4-barcode and 20-barcode points
    for k in [4, len(s)]:
        ax.annotate(f"{s[k - 1]:.1f} h", (k, s[k - 1]),
                    textcoords="offset points", xytext=(0, 9),
                    ha="center", fontsize=8, color=COL[cond])
ax.set_xlabel("Number of barcoded samples in the run (k)")
ax.set_ylabel("Time to 20× depth (h)")
ax.set_title("Trade-off: time to 20× vs barcode count (empirical completion times,\n"
             "k-th order statistic of per-barcode times)")
ax.set_xticks(range(1, 21, 2))
ax.grid(alpha=0.25, ls=":")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "ecoli_barcodecount_tradeoff_20X.png"), dpi=300)
plt.close(fig)

# ----------------------------------------------------------------------
# 4. barcode-count summary numbers for the response text
# ----------------------------------------------------------------------
bc_summary = {}
for cond in ["DORAS", "WGS"]:
    s = np.sort(e[(e.cond == cond) & (e.x == 20)]["time_complete_per_bc"].dropna().values)
    bc_summary[cond] = {
        "k4_h": round(float(s[3]), 2),
        "k10_h": round(float(s[9]), 2),
        "k15_h": round(float(s[14]), 2),
        "k20_h": round(float(s[-1]), 2),
    }
stats_out["barcode_count_vs_time_20X"] = bc_summary

with open(os.path.join(OUT, "ecoli_perbc_stats.json"), "w") as f:
    json.dump(stats_out, f, indent=2)

print("WROTE results + figures")
print(json.dumps(stats_out, indent=2))
