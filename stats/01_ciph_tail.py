"""01_ciph_tail.py — C. diphtheriae slow-tail attribution (R1 MAJOR 7) +
per-barcode imbalance (R2 MAJOR 4) + distribution/statistics (R3 MINOR Fig 5).

Input : DORASboard/dipht_wgs_doras (pin, latest version)
Outputs: results/ciph_tail_*.csv, results/ciph_tail_stats.json
         results/figures/ciph_*.png   (diagnostic panels, not manuscript figures)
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

df = C.load_dipht()
stats_out = {}

# ----------------------------------------------------------------------
# 1. Per-barcode time to each milestone (slowest-locus = 'complete')
# ----------------------------------------------------------------------
wide = None
for x in C.MILESTONES:
    d = C.time_to_x_per_barcode(df, x)[
        ["exp_name", "barcode", "sample"]
    ].copy()
    d[x] = C.time_to_x_per_barcode(df, x)["time"].values
    wide = d if wide is None else wide.merge(d, on=["exp_name", "barcode", "sample"], how="outer")
wide.to_csv(os.path.join(OUT, "ciph_tail_time_per_barcode.csv"), index=False)

# ----------------------------------------------------------------------
# 2. Reproduce Table 2 (dipht) + per-barcode 20X detail
# ----------------------------------------------------------------------
t20 = C.time_to_x_per_barcode(df, "20X")
repro = {}
for exp in ["DORAS", "WGS"]:
    s = t20[t20["exp_name"] == exp]["time"]
    repro[exp] = {
        "complete_max_h": round(float(s.max()), 3),
        "complete_mean_h": round(float(s.mean()), 3),
        "complete_median_h": round(float(s.median()), 3),
        "n_barcodes_complete": int(t20[(t20.exp_name == exp) & (t20.n_loci_reached == 7)].shape[0]),
        "min_h": round(float(s.min()), 3),
        "p90_h": round(float(np.percentile(s, 90)), 3),
    }
# Table 2 published values (board pin table2_clinical_samples)
t2 = C.table2()
t2d = t2[(t2.species == "dipht") & (t2.time_to_x == "20X")].iloc[0]
repro["table2_published"] = {
    "DORAS_complete_max_h": round(float(t2d.time_complete_DORAS), 3),
    "WGS_complete_max_h": round(float(t2d.time_complete_WGS), 3),
    "DORAS_mean_h": round(float(t2d.mean_time_to_x_DORAS), 3),
    "WGS_mean_h": round(float(t2d.mean_time_to_x_WGS), 3),
}
stats_out["reproduce_table2_20X"] = repro

# which barcodes drive the tail
t20s = t20.sort_values("time", ascending=False)
stats_out["tail_barcodes_20X"] = (
    t20s.head(5)[["exp_name", "barcode", "sample", "time", "n_loci_reached"]]
    .round(3)
    .to_dict("records")
)

# ----------------------------------------------------------------------
# 3. Per-barcode, per-locus time to 20X  (who is slow, and where)
# ----------------------------------------------------------------------
pl = C.per_barcode_per_locus(df, "20X")
pl.to_csv(os.path.join(OUT, "ciph_tail_time_per_barcode_per_locus_20X.csv"), index=False)

# slowest locus per barcode for the tail barcodes
for exp in ["DORAS", "WGS"]:
    sub = pl[pl.exp_name == exp]
    slow = sub.loc[sub.groupby("barcode")["time"].idxmax()]
    slow = slow.sort_values("time", ascending=False)
    stats_out[f"slowest_locus_per_barcode_20X_{exp}"] = (
        slow.head(5)[["barcode", "sample", "locus", "time"]].round(3).to_dict("records")
    )

# ----------------------------------------------------------------------
# 4. Per-barcode final locus depth (per-locus coverage not masked by mean)
# ----------------------------------------------------------------------
depth = C.final_locus_depth(df)
depth.to_csv(os.path.join(OUT, "ciph_tail_depth_per_barcode_per_locus.csv"), index=False)

# barcodes with a locus badly under-covered (min locus < 0.5x of the barcode median)
under = []
for (exp, bc, sm), g in depth.groupby(["exp_name", "barcode", "sample"]):
    med = g["mean_depth"].median()
    if med > 0 and g["mean_depth"].min() < 0.5 * med:
        worst = g.nsmallest(1, "mean_depth")
        under.append(
            {
                "exp_name": exp,
                "barcode": bc,
                "sample": sm,
                "worst_locus": worst["locus"].iloc[0],
                "worst_depth": round(float(worst["mean_depth"].iloc[0]), 1),
                "median_depth": round(float(med), 1),
            }
        )
stats_out["barcodes_with_undercovered_locus_20X"] = under

# ----------------------------------------------------------------------
# 5. Per-barcode read counts / sequencing-rate imbalance (R2 MAJOR 4)
# ----------------------------------------------------------------------
reads = C.per_barcode_reads(df)
reads.to_csv(os.path.join(OUT, "ciph_tail_reads_per_barcode.csv"), index=False)
imb = {}
for exp in ["DORAS", "WGS"]:
    s = reads[reads.exp_name == exp]["reads"]
    imb[exp] = {
        "n_barcode": int(s.count()),
        "median_reads": int(s.median()),
        "mean_reads": round(float(s.mean()), 1),
        "min_reads": int(s.min()),
        "max_reads": int(s.max()),
        "min_over_max_ratio": round(float(s.min() / s.max()), 3),
        "coefficient_of_variation": round(float(C.cv(s)), 3),
        "p10_reads": int(np.percentile(s, 10)),
        "p90_reads": int(np.percentile(s, 90)),
    }
stats_out["per_barcode_read_imbalance"] = imb

# ----------------------------------------------------------------------
# 6. Statistics: DORAS vs WGS per-barcode time to milestone (R3 MINOR Fig5)
#    Independent two-sample Mann-Whitney (robust; distributions skewed).
# ----------------------------------------------------------------------
stat_rows = []
for x in C.MILESTONES:
    d = C.time_to_x_per_barcode(df, x)
    # Use only barcodes where all 7 loci reached the milestone (Table 2 definition),
    # so the distribution matches the published 'time_complete' semantics.
    da = d[(d.exp_name == "DORAS") & (d.complete)]
    db = d[(d.exp_name == "WGS") & (d.complete)]
    a = da["time"].dropna().values
    b = db["time"].dropna().values
    try:
        u, p = stats.mannwhitneyu(a, b, alternative="less")
        # effect size: rank-biserial r = 1 - 2*U/(n1*n2)
        n1, n2 = len(a), len(b)
        r_rb = 1 - 2 * u / (n1 * n2) if n1 and n2 else np.nan
        stat_rows.append(
            {
                "milestone": x,
                "n_DORAS": n1,
                "n_WGS": n2,
                "n_DORAS_total": int((d.exp_name == "DORAS").sum()),
                "n_WGS_total": int((d.exp_name == "WGS").sum()),
                "complete_frac_DORAS": round(n1 / max(1, int((d.exp_name == "DORAS").sum())), 3),
                "complete_frac_WGS": round(n2 / max(1, int((d.exp_name == "WGS").sum())), 3),
                "median_DORAS_h": round(float(np.median(a)), 3),
                "median_WGS_h": round(float(np.median(b)), 3),
                "U": round(float(u), 1),
                "p_mannwhitney_one_sided": float(p),
                "rank_biserial_r": round(float(r_rb), 3),
            }
        )
    except Exception as e:
        stat_rows.append({"milestone": x, "error": str(e)})
pd.DataFrame(stat_rows).to_csv(os.path.join(OUT, "ciph_tail_statistics.csv"), index=False)
stats_out["statistics_DORAS_vs_WGS_time_to_milestone"] = stat_rows

with open(os.path.join(OUT, "ciph_tail_stats.json"), "w") as f:
    json.dump(stats_out, f, indent=2)

# ----------------------------------------------------------------------
# 7. Figures (colour-safe, all points, n=20)
# ----------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#333333"})
COL = {"DORAS": C.PAL_DORAS, "WGS": C.PAL_WGS}

# (a) per-barcode time to 20X, both conditions (jittered points + median line)
#     Separate x-bands so DORAS barcodes are not visually paired with WGS ones
#     (they are distinct physical barcodes; sample indices are sorted positions).
fig, ax = plt.subplots(figsize=(8.5, 3.6))
band = {"DORAS": (1, 20), "WGS": (21, 40)}
for exp in ["DORAS", "WGS"]:
    s = t20[t20.exp_name == exp].sort_values("sample")
    lo, hi = band[exp]
    xs = np.array(range(lo, lo + len(s)))
    jitter = (np.random.default_rng(42).random(len(xs)) - 0.5) * 0.6
    ax.scatter(xs + jitter, s["time"], color=COL[exp], s=28, zorder=3,
               edgecolor="black", linewidth=0.4, label=exp)
    ax.axhline(np.median(s["time"]), xmin=(lo - 1) / 40, xmax=(hi) / 40,
               color=COL[exp], lw=1.4, ls="--", alpha=0.9)
ax.set_xticks(range(1, 41, 4))
ax.set_xticklabels(
    [str(i) if 1 <= i <= 20 else str(i - 20) for i in range(1, 41, 4)], fontsize=8
)
ax.set_xlabel("Barcode within condition (1–20, sorted by barcode ID)")
ax.set_ylabel("Time to 20× depth (h)")
ax.set_title("C. diphtheriae — time per barcode to reach 20× MLST depth\n"
             "(DORAS left, WGS right; dashed = median; n = 20 barcodes each)")
ax.axvline(20.5, color="#888888", lw=0.8, ls=":")
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "ciph_time20X_per_barcode.png"), dpi=300)
plt.close(fig)

# (b) per-locus time to 20X heatmap per condition
from mpl_toolkits.axes_grid1 import make_axes_locatable

fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
vmax_all = np.nanmax(pl["time"].values)
for ax, exp in zip(axes, ["DORAS", "WGS"]):
    sub = pl[pl.exp_name == exp]
    piv = sub.pivot(index="sample", columns="locus", values="time").reindex(
        columns=C.LOCI_ORDER
    )
    im = ax.imshow(piv.values, aspect="auto", cmap="viridis",
                   vmin=0, vmax=max(15, vmax_all))
    ax.set_title(exp)
    ax.set_xticks(range(len(C.LOCI_ORDER)))
    ax.set_xticklabels(C.LOCI_ORDER, rotation=45, ha="right")
    ax.set_yticks(range(1, 21))
    ax.tick_params(axis="y", labelsize=8)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            if not np.isnan(v):
                ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6,
                        color="white" if v > vmax_all * 0.55 else "black")
divider = make_axes_locatable(axes[1])
cax = divider.append_axes("right", size="3.5%", pad=0.25)
im2 = fig.colorbar(im, cax=cax)
im2.set_label("Time to 20× (h)")
fig.suptitle("C. diphtheriae — time per barcode × locus to reach 20× (WGS right; "
             "slowest locus sets the run time)", y=1.02)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "ciph_time20X_heatmap.png"), dpi=300,
            bbox_inches="tight")
plt.close(fig)

# (c) per-barcode accepted-read counts (imbalance). Same band split as (a):
#     DORAS and WGS use distinct physical barcodes, so they are not paired.
fig, ax = plt.subplots(figsize=(8.5, 3.2))
band = {"DORAS": (1, 20), "WGS": (21, 40)}
for exp in ["DORAS", "WGS"]:
    s = reads[reads.exp_name == exp].sort_values("sample")
    lo, hi = band[exp]
    xs = np.array(range(lo, lo + len(s)))
    jitter = (np.random.default_rng(7).random(len(xs)) - 0.5) * 0.6
    ax.scatter(xs + jitter, s["reads"], color=COL[exp], s=28, zorder=3,
               edgecolor="black", linewidth=0.4, label=exp)
    ax.axhline(np.median(s["reads"]), xmin=(lo - 1) / 40, xmax=(hi) / 40,
               color=COL[exp], lw=1.4, ls="--", alpha=0.9)
ax.set_xticks(range(1, 41, 4))
ax.set_xticklabels(
    [str(i) if 1 <= i <= 20 else str(i - 20) for i in range(1, 41, 4)], fontsize=8
)
ax.set_xlabel("Barcode within condition (1–20, sorted by barcode ID)")
ax.set_ylabel("Accepted MLST-mapped reads (total run)")
ax.set_title("Per-barcode read counts — sequencing-rate heterogeneity across barcodes\n"
             "(DORAS left, WGS right; dashed = median)")
ax.axvline(20.5, color="#888888", lw=0.8, ls=":")
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "ciph_reads_per_barcode.png"), dpi=300)
plt.close(fig)

print("WROTE results + figures under stats/results (and stats/results/figures)")
print(json.dumps(stats_out["reproduce_table2_20X"], indent=2))
print(json.dumps(stats_out["statistics_DORAS_vs_WGS_time_to_milestone"], indent=2))
print(json.dumps(stats_out["per_barcode_read_imbalance"], indent=2))
