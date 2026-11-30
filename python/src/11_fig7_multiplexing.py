"""11_fig7_multiplexing.py — reproduce Figure 7 (multiplexing: DORAS vs WGS vs batch size).

The model compares a full WGS run with a DORAS run (a WGS "extension" phase plus
an adaptive-sampling query) on the *same total sequencing budget*, across batch
sizes of 1-20 barcodes, using ``presentation_model.simulate_two_phase``.

The manuscript Figure 7 is the ``conc5`` variant with five simulations: both the
barcode and the gene Dirichlet concentrations are 5, and the read lengths come
from a Gamma distribution with mean 4 kb and sd 1.5 kb.
  * circles   = mean depth across barcode x gene cells (mean over the draws)
  * error bars = SD across barcode x gene cells
  * triangles = the minimum depth among all barcode x gene cells, pointing up
                when it is >= 20x and down when it is < 20x
"""

import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import presentation_model as pm  # noqa: E402

# --------------------------------------------------------------------------- #
# PARAMETERS — the manuscript Figure 7 settings
# --------------------------------------------------------------------------- #
CONC_BC = 5.0            # barcode Dirichlet concentration ("conc5")
CONC_GENE = 5.0          # gene Dirichlet concentration (same value as barcodes)
N_DRAWS = 5              # "five simulations"
TOTAL_GB = 4.32          # constant total budget for both arms
EXT_GB = 3.0             # DORAS extension phase
AS_GB = TOTAL_GB - EXT_GB  # DORAS adaptive-sampling query
THRESHOLD = 20.0
N_GENES = 7
GENE_LEN = 500
GENOME_SIZE = 4_600_000
READ_MU = 4000           # read-length Gamma mean (bp)
READ_SIGMA = 1500        # read-length Gamma sd (bp)
READ_Q = 0.9             # read-length quantile that sets the reference size
SEED = 1234
OUTDIR = os.path.join(HERE, "..", "figures", "07_multiplexing")
# --------------------------------------------------------------------------- #


def load_defaults():
    # Read lengths from the Gamma distribution used for the manuscript Figure 7.
    # The optimal reference extension is 2 * quantile(size, READ_Q) - gene length.
    size = pm.gamma_reads(mu=READ_MU, sigma=READ_SIGMA, n=200, seed=34)
    ref = int(2 * np.quantile(size, READ_Q) - GENE_LEN)
    return size, ref


def figure7_table(size, ref):
    rows = []
    for n_bc in range(1, 21):
        counts = pm.simulate_two_phase(
            size,
            ref_size=ref,
            n_genes=N_GENES,
            gene_len=GENE_LEN,
            genome_size=GENOME_SIZE,
            n_bc=n_bc,
            n_draws=N_DRAWS,
            ext_budget_bp=EXT_GB * 1e9,
            as_budget_bp=AS_GB * 1e9,
            wgs_budget_bp=TOTAL_GB * 1e9,
            conc_bc=CONC_BC,
            conc_gene=CONC_GENE,
            seed=SEED + n_bc,
        )
        for arm in ("doras", "wgs"):
            arr = np.asarray(counts[arm], dtype=float)  # (draws, barcodes, genes)
            mean_d = arr.mean(axis=(1, 2))
            min_d = arr.min(axis=(1, 2))
            rows.append(
                {
                    "n_bc": n_bc,
                    "arm": arm,
                    "mean": float(mean_d.mean()),
                    "mean_sd": float(arr.std()),  # spread across barcode x gene cells
                    "min": float(min_d.mean()),
                    "min_sd": float(min_d.std()),
                }
            )
    return pd.DataFrame(rows)


def plot_figure7(df):
    colors = {"doras": "#009E73", "wgs": "#E69F00"}
    labels = {"doras": "DORAS", "wgs": "WGS"}
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    for arm in ("doras", "wgs"):
        d = df[df["arm"] == arm]
        ax.errorbar(
            d["n_bc"], d["mean"], yerr=d["mean_sd"],
            fmt="o-", color=colors[arm], lw=1.8, ms=5, capsize=3,
            label=f"{labels[arm]} (mean ± SD)",
        )
        up = d[d["min"] >= THRESHOLD]
        down = d[d["min"] < THRESHOLD]
        ax.scatter(up["n_bc"], up["min"], marker="^", s=46,
                   facecolor=colors[arm], edgecolor="black", zorder=3)
        ax.scatter(down["n_bc"], down["min"], marker="v", s=46,
                   facecolor=colors[arm], edgecolor="black", zorder=3)
    ax.axhline(THRESHOLD, color="#222222", ls="--", lw=1.2)
    ax.set_xlabel("number of samples / barcodes")
    ax.set_ylabel("depth (reads per ROI)")
    ax.set_yscale("log")
    ax.set_title(
        f"Multiplexing: DORAS vs WGS, constant {TOTAL_GB:g} Gb budget "
        f"(conc {CONC_BC:g}, {N_DRAWS} sims)",
        fontsize=11,
    )
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    return fig


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    size, ref = load_defaults()
    print(f"default reads: {size.size}  reference: {ref} bp")
    df = figure7_table(size, ref)
    df.to_csv(os.path.join(OUTDIR, "fig7_multiplexing.csv"), index=False)
    fig = plot_figure7(df)
    fig.savefig(os.path.join(OUTDIR, "fig7_multiplexing.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUTDIR, "fig7_multiplexing.pdf"), bbox_inches="tight")
    print("wrote", os.path.join(OUTDIR, "fig7_multiplexing.{csv,png,pdf}"))
    print(df.tail(6).to_string(index=False))


if __name__ == "__main__":
    main()
