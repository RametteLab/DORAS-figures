"""Statistics: does ROI enrichment depend on the reference size? (EXP25)

Reviewer-facing evidence that optimizing the reference length matters. Unit of
analysis = one locus x one barcode cell (7 genes x 3 barcodes = 21 per
condition), which gives power beyond the 3 barcodes alone.

Enrichment per cell uses the per-barcode generated-bp denominator (accepted +
AS-rejected passed reads; rejected barcodes recovered by re-basecalling the
pod5_skip; unclassified rejected reads excluded):
    fold(cell) = (gene_ROI_reads / generated_bp_bc) / (WGS same, per cell)

Tests per condition:
  * Friedman test across the 8 extensions (repeated measures per cell).
  * best extension vs every other (Wilcoxon signed-rank, Holm-corrected).
  * quadratic (inverted-U) fit: coefficient + R^2.

Outputs: results/exp25_enrichment_stats.json, results/exp25_enrichment_stats.csv
"""

import json
import os

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "inputs")
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)
GENES = ["adk", "fumC", "gyrB", "icd", "mdh", "purA", "recA"]


def load_cells():
    """Per (condition, barcode, gene, extension) fold enrichment (generated bp)."""
    tab = pd.read_csv(os.path.join(RESULTS, "exp25_generated_bp_table.csv"))
    genes = pd.concat(
        [
            pd.read_csv(os.path.join(RESULTS, "exp25_roi_reads_per_gene_X1.csv")),
            pd.read_csv(os.path.join(RESULTS, "exp25_roi_reads_per_gene_X2.csv")),
        ],
        ignore_index=True,
    )
    m = genes.merge(
        tab[["condition", "run", "barcode", "extension_kb", "generated_bp"]],
        on=["run", "barcode"],
        how="left",
    )
    m = m[m["run"].notna()]
    # per-cell rate = gene ROI reads / barcode total generated bp
    m["rate"] = m["roi_reads"] / m["generated_bp"]
    wgs = m[m["run"] == "wgs"].set_index(["condition", "barcode", "gene"])["rate"]
    m = m[m["run"] != "wgs"].copy()
    m["wgs_rate"] = [wgs.get((r.condition, r.barcode, r.gene)) for r in m.itertuples()]
    m["fold"] = m["rate"] / m["wgs_rate"]
    return m


def holm(pvals):
    order = np.argsort(pvals)
    n = len(pvals)
    adj = np.empty(n)
    running = 0.0
    for rank, idx in enumerate(order):
        val = (n - rank) * pvals[idx]
        running = max(running, val)
        adj[idx] = min(running, 1.0)
    return adj


def analyse(m, condition):
    d = m[m.condition == condition]
    mat = d.pivot_table(index=["barcode", "gene"], columns="extension_kb", values="fold")
    mat = mat.dropna()
    exts = list(mat.columns)
    cols = [mat[e].values for e in exts]

    fried = stats.friedmanchisquare(*cols)
    mean_by_ext = {int(e): float(mat[e].mean()) for e in exts}
    best = max(mean_by_ext, key=mean_by_ext.get)

    pairwise = []
    for e in exts:
        if int(e) == best:
            continue
        w = stats.wilcoxon(mat[best].values, mat[e].values)
        pairwise.append({"ext_kb": int(e), "median_fold": float(mat[e].median()),
                         "p": float(w.pvalue)})
    padj = holm([p["p"] for p in pairwise]) if pairwise else []
    for p, a in zip(pairwise, padj):
        p["p_holm"] = float(a)
        p["fold_ratio_vs_best"] = float(mat[best].mean() / mat[p["ext_kb"]].mean())

    # quadratic fit of the mean curve (inverted-U)
    x = np.array(exts, float)
    y = np.array([mean_by_ext[int(e)] for e in exts])
    coef = np.polyfit(x, y, 2)
    yhat = np.polyval(coef, x)
    ss_res = float(((y - yhat) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1 - ss_res / ss_tot if ss_tot else float("nan")

    return {
        "condition": condition,
        "n_cells": int(mat.shape[0]),
        "extensions_kb": [int(e) for e in exts],
        "mean_fold_by_ext": mean_by_ext,
        "friedman_chi2": float(fried.statistic),
        "friedman_p": float(fried.pvalue),
        "best_ext_kb": best,
        "best_mean_fold": mean_by_ext[best],
        "quad_coef": float(coef[0]),
        "quad_r2": r2,
        "pairwise_vs_best": sorted(pairwise, key=lambda r: r["ext_kb"]),
    }


def main():
    m = load_cells()
    out = {c: analyse(m, c) for c in sorted(m.condition.unique())}
    with open(os.path.join(OUT, "exp25_enrichment_stats.json"), "w") as fh:
        json.dump(out, fh, indent=2)

    rows = []
    for cond, r in out.items():
        for e in r["extensions_kb"]:
            pw = next((p for p in r["pairwise_vs_best"] if p["ext_kb"] == e), None)
            rows.append({
                "condition": cond, "ext_kb": e,
                "mean_fold": round(r["mean_fold_by_ext"][str(e)] if str(e) in r["mean_fold_by_ext"] else r["mean_fold_by_ext"][e], 3),
                "is_best": e == r["best_ext_kb"],
                "p_vs_best_holm": round(pw["p_holm"], 4) if pw else None,
                "fold_ratio_vs_best": round(pw["fold_ratio_vs_best"], 3) if pw else None,
            })
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "exp25_enrichment_stats.csv"), index=False)

    for cond, r in out.items():
        print(f"\n=== {cond} (n={r['n_cells']} locus x barcode cells) ===")
        print(f"  Friedman across {len(r['extensions_kb'])} extensions: "
              f"chi2={r['friedman_chi2']:.1f}, p={r['friedman_p']:.2e}")
        print(f"  best extension: {r['best_ext_kb']} kb (mean fold {r['best_mean_fold']:.2f}); "
              f"quadratic R2={r['quad_r2']:.2f}")
        for p in r["pairwise_vs_best"]:
            print(f"    {r['best_ext_kb']:>2} vs {p['ext_kb']:>2} kb: "
                  f"ratio {p['fold_ratio_vs_best']:.2f}x, p_holm={p['p_holm']:.3g}")


if __name__ == "__main__":
    main()
