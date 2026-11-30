"""Grid-Bayesian calibration + held-out evaluation of the EXP25 model fold.

The prior-predictive check shows the model fold is systematically low and its
95% HDI is far too narrow (it averages over barcode x locus cells, so it captures
within-run noise, not run-to-run/barcode variability). This script fits the model
to the experimental folds with two nuisance parameters per condition:

* ``read_scale``  — effective read-size multiplier (shifts the curve/optimum);
* ``scale``       — multiplicative level (effective throughput/acceptance);
* ``sigma``       — log-scale observation noise (barcode/run variability).

For a 1-D grid over ``read_scale`` the level and sigma are profiled analytically
(closed-form MLE on log folds), giving a grid posterior. We then report the
posterior over the optimal extension and a leave-one-barcode-out predictive
score (log score + CRPS).

Writes results/exp25_model_calibration.csv and prints a summary.
"""

import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import lognorm, norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "python", "src")))
import doras_model as dm  # noqa: E402

RESULTS = os.path.join(HERE, "inputs")
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)
EXTS = [2000, 5000, 8000, 11000, 14000, 17000, 26000, 30000]
COND = {
    "sheared": ["barcode04", "barcode05", "barcode06"],
    "genomic": ["barcode01", "barcode02", "barcode03"],
}
READ_SCALES = np.linspace(0.25, 2.50, 46)
PRIOR_S = lognorm(s=0.5)  # prior on read_scale, median 1


def _model_curve(sim, ext):
    """Expected AS/WGS fold (total cancels); same floors as data_gen_wgs_as."""
    r0, r1, p, _opt, r4 = dm.read_length_tuple(
        sim, q_end=0.99, ref_size=dm.ref_size_from_extension(ext)
    )
    r0 = np.minimum(np.asarray(r0, float), 1.0)
    r1 = np.maximum(np.asarray(r1, float), 800.0)
    p = np.asarray(p, float)
    r4 = np.minimum(np.asarray(r4, float), 1.0)
    as_size = (1.0 - r0) * dm.REJECTION_BP + r0 * r1
    roi_as = (1.0 / as_size) * r0 * p
    wgs = (1.0 / r1) * r4
    return float(np.sum(roi_as) / np.sum(wgs))


def _profile(log_obs, log_model):
    """Closed-form log_scale and sigma MLE; returns (log_scale, sigma, loglik)."""
    d = log_obs - log_model
    log_scale = float(np.mean(d))
    resid = d - log_scale
    sigma = float(np.sqrt(np.mean(resid**2)))
    n = d.size
    loglik = -0.5 * n * (np.log(2 * np.pi) + 2 * np.log(sigma) + 1.0)
    return log_scale, sigma, loglik


def main():
    exp_all = pd.read_csv(os.path.join(RESULTS, "exp25_final_table.csv"))
    exp = exp_all[exp_all["run"] != "wgs"]
    rows = []
    for cond, bcs in COND.items():
        lens = np.concatenate(
            [
                np.loadtxt(
                    os.path.join(RESULTS, "exp25_read_lengths", f"{cond}_{b}.txt")
                ).astype(int)
                for b in bcs
            ]
        )
        lens = lens[(lens > 0) & (lens <= 50000)]
        sub = exp[exp["condition"] == cond]
        wgs_bp = float(
            exp_all[(exp_all["condition"] == cond) & (exp_all["run"] == "wgs")][
                "run_estimated_bases"
            ].iloc[0]
        )
        bp_ratio = {
            e: wgs_bp
            / float(sub[sub["extension_kb"] == e // 1000]["run_estimated_bases"].iloc[0])
            for e in EXTS
        }
        obs = np.array(
            [
                sub[sub["extension_kb"] == e]["fold_totalbp"].to_numpy()
                for e in [x // 1000 for x in EXTS]
            ]
        )  # (8, 3)
        log_obs = np.log(obs).ravel()
        curves, logliks, params = [], [], []
        for s in READ_SCALES:
            sim = dm.regenerate_reads(lens * s, q_end=0.99, n_reads=2000, seed=1234)
            curve = np.array([_model_curve(sim, e) * bp_ratio[e] for e in EXTS])
            log_model = np.tile(np.log(curve), 3)  # same curve for each barcode
            log_scale, sigma, ll = _profile(log_obs, log_model)
            curves.append(curve)
            params.append((log_scale, sigma))
            logliks.append(ll + np.log(PRIOR_S.pdf(s)))
        logliks = np.asarray(logliks)
        post = np.exp(logliks - logliks.max())
        post /= post.sum()
        curves = np.asarray(curves)
        opt = np.array(EXTS)[curves.argmax(axis=1)] // 1000
        s_mean = float(np.sum(post * READ_SCALES))
        s_map = float(READ_SCALES[np.argmax(post)])
        opt_mean = float(np.sum(post * opt))
        opt_lo, opt_hi = np.percentile(opt, [2.5, 97.5], method="inverted_cdf")
        log_scale = float(np.sum(post * np.array([p[0] for p in params])))
        sigma = float(np.sum(post * np.array([p[1] for p in params])))
        print(
            f"\n{cond}: read_scale mean={s_mean:.2f} (MAP {s_map:.2f}), "
            f"scale={np.exp(log_scale):.2f}, sigma={sigma:.3f}; "
            f"posterior optimum {opt_mean:.1f} kb [{opt_lo:.0f}, {opt_hi:.0f}]"
        )
        best_s = int(np.argmax(post))
        best_log_scale, best_sigma = params[best_s]
        for e, c in zip(EXTS, curves[best_s]):
            rows.append(
                {
                    "condition": cond,
                    "read_scale": s_map,
                    "ext_kb": e // 1000,
                    "model_fold": float(c),
                    "scale": float(np.exp(best_log_scale)),
                    "sigma": float(best_sigma),
                }
            )

        # leave-one-barcode-out: fit on 2, predict the third
        for held in range(3):
            train = np.delete(log_obs.reshape(8, 3), held, axis=1).ravel()
            best, best_ll = None, -np.inf
            for s in READ_SCALES:
                sim = dm.regenerate_reads(
                    lens * s, q_end=0.99, n_reads=2000, seed=1234
                )
                curve = np.array([_model_curve(sim, e) * bp_ratio[e] for e in EXTS])
                log_model = np.tile(np.log(curve), 2)
                ls, sg, ll = _profile(train, log_model)
                ll += np.log(PRIOR_S.pdf(s))
                if ll > best_ll:
                    best_ll, best = ll, (s, curve, ls, sg)
            s, curve, ls, sg = best
            y = np.log(obs[:, held])
            mu = np.log(curve) + ls
            log_score = float(np.sum(norm.logpdf(y, mu, sg)))
            z = (y - mu) / sg
            crps = float(
                np.mean(
                    sg * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi))
                )
            )
            print(
                f"  LOO {bcs[held]}: read_scale={s:.2f} sigma={sg:.3f} "
                f"log_score={log_score:.2f} CRPS={crps:.3f}"
            )

    pd.DataFrame(rows).to_csv(
        os.path.join(OUT, "exp25_model_calibration.csv"), index=False
    )
    print("\nwrote results/exp25_model_calibration.csv")


if __name__ == "__main__":
    main()
