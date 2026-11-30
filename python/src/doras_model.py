"""Canonical DORAS model wrapper: the single entry point for model-based analyses.

Underlying model: vendored verbatim from RametteLab/DORAS @4147f39
(``src/models/models_pymc.py`` <- ``src/pymc_doras_model.py``;
``src/models/models_simulation.py`` <- ``src/simulation_model.py``).

Canonical parameters (the BayesReadSize notebook, where the prior-predictive
model was introduced and used for the reference-size sweep):

    pores=500, percent_pores=0.8   -> 400 active pores
    conc_bc=10, conc_roi=10        -> Dirichlet recruitment
    hours=400/3600                 -> 400 s sequencing window
    rejection_bp=800               -> 2 s rejection at 400 bp/s (ONT)

Why this module exists: the DORAS extraction left ``conc_bc=20`` as a function
default while the notebook (and its reference-size sweep) uses 10, and ad-hoc
copies of the model (e.g. the old EXP25 HDI script) additionally used 320
effective pores instead of 400. The mean enrichment is independent of the
Dirichlet concentration (E[q] = 1/(bc*roi)), so the concentration only sets the
between-cell variance (HDI width); the pore count scales the mean. Fixing both
in one place keeps every model-based number on the same model.

The pore engine is the original simulator; ``sweep_enrichment`` can run either
or both, and both use the same canonical constants.
"""
from __future__ import annotations

import random

import numpy as np
import pandas as pd

try:  # imported as ``src.doras_model`` / ``analysis.src.doras_model``
    from .models.models_pymc import data_gen_wgs_as
    from .models.models_simulation import (
        gamma_mle_q,
        simulate_pores_decay,
        size_dist_ratio_from_array,
    )
except ImportError:  # run as ``python src/07_....py`` (src/ on sys.path)
    from models.models_pymc import data_gen_wgs_as
    from models.models_simulation import (
        gamma_mle_q,
        simulate_pores_decay,
        size_dist_ratio_from_array,
    )

# --- canonical model constants ----------------------------------------------
PORES = 500
PERCENT_PORES = 0.8
ACTIVE_PORES = int(PORES * PERCENT_PORES)  # 400
CONC_BC = 10.0
CONC_ROI = 10.0
REJECTION_BP = 800.0  # 2 s x 400 bp/s (pore simulator's fixed rejection)
HOURS = 400 / 3600  # 400 s
NUMBER_BC = 20
ROI = 7
ROI_LENGTH = 500
GENOME_SIZE = 4_600_000

__all__ = [
    "ACTIVE_PORES", "CONC_BC", "CONC_ROI", "GENOME_SIZE", "HOURS", "NUMBER_BC",
    "PORES", "PERCENT_PORES", "REJECTION_BP", "ROI", "ROI_LENGTH", "coverage_stats",
    "data_gen_wgs_as", "gamma_mle_q", "hdi", "model_cell_means", "model_draws",
    "model_fold_draws",
    "model_sample", "read_length_tuple", "ref_size_from_extension",
    "regenerate_reads", "size_dist_ratio_from_array", "sweep_enrichment",
]


def ref_size_from_extension(extension: int, roi_length: int = ROI_LENGTH) -> int:
    """Full reference size for a per-side extension: ``roi_length + 2 * ext``."""
    return int(roi_length) + 2 * int(extension)


def read_length_tuple(size, *, q_end=0.99, ref_size=0, roi_count=ROI,
                      roi_length=ROI_LENGTH, genome_size=GENOME_SIZE):
    """``size_dist_ratio_from_array`` with the repo defaults made explicit."""
    return size_dist_ratio_from_array(
        size=np.asarray(size),
        q=q_end,
        roi_count=roi_count,
        roi_length=roi_length,
        ref_size=ref_size,
        genome_size=genome_size,
    )


def model_sample(read_length, *, n_draws, seed, number_bc=NUMBER_BC, roi=ROI,
                 conc_bc=CONC_BC, conc_roi=CONC_ROI, pores=PORES,
                 percent_pores=PERCENT_PORES, hours=HOURS,
                 rejection_bp=REJECTION_BP):
    """Full prior-predictive AS sample: ``(n_draws, k, number_bc, roi)``.

    This is the distribution the PyMC replacement exists for: every draw is one
    possible run, with its own barcode x locus coverage. ``n_draws``
    realizations are sampled in **one** ``data_gen_wgs_as`` call (batched); k is
    the number of read-length positions, not the draw count.
    """
    return data_gen_wgs_as(
        read_length=read_length,
        number_roi=roi,
        number_bc=number_bc,
        rng=np.random.default_rng(seed),
        _hours=hours,
        pores=pores,
        percent_pores=percent_pores,
        _bases=0,
        conc_bc=conc_bc,
        conc_roi=conc_roi,
        bad_ref=False,
        setting="as",
        draws=int(n_draws),
        as_array=True,
        rejection_bp=rejection_bp,
    )


def model_cell_means(read_length, *, n_draws, seed, **kwargs):
    """Per-cell mean depth, averaged over read-length positions.

    Returns ``(n_draws, number_bc * roi)`` — the barcode x locus coverage of
    each possible run, i.e. the input for uncertainty summaries.
    """
    s = model_sample(read_length, n_draws=n_draws, seed=seed, **kwargs)
    return s.mean(axis=1).reshape(s.shape[0], -1)


def model_draws(read_length, *, n_draws, seed, **kwargs):
    """Prior-predictive mean ROI depth, one value per draw (``(n_draws,)``)."""
    return model_cell_means(read_length, n_draws=n_draws, seed=seed,
                            **kwargs).mean(axis=1)


def model_fold_draws(read_length, *, n_draws, seed, number_bc=NUMBER_BC, roi=ROI,
                     conc_bc=CONC_BC, conc_roi=CONC_ROI, pores=PORES,
                     percent_pores=PERCENT_PORES, hours=HOURS,
                     rejection_bp=REJECTION_BP):
    """Model AS-vs-WGS fold per draw: ``(n_draws,)``.

    Fold = sum of AS ROI reads / sum of WGS ROI reads, both summed over the
    barcode x locus cells — the same ratio as the experimental ``fold_totalbp``.
    """
    arr = data_gen_wgs_as(
        read_length=read_length,
        number_roi=roi,
        number_bc=number_bc,
        rng=np.random.default_rng(seed),
        _hours=hours,
        pores=pores,
        percent_pores=percent_pores,
        _bases=0,
        conc_bc=conc_bc,
        conc_roi=conc_roi,
        bad_ref=False,
        setting="both",
        draws=int(n_draws),
        as_array="both",
        rejection_bp=rejection_bp,
    )
    as_ = arr["as"].mean(axis=1).reshape(int(n_draws), -1).sum(axis=1)
    wgs = arr["wgs"].mean(axis=1).reshape(int(n_draws), -1).sum(axis=1)
    return as_ / wgs


def coverage_stats(cell_means, thresholds=(10, 20, 30)):
    """Uncertainty summary of a ``(n_draws, cells)`` per-cell sample.

    ``p_all_ge_<t>x`` is the probability that **every** barcode x locus cell
    reaches ``t``x in a run (the pass probability); ``frac_cells_below_<t>x``
    is the expected fraction of cells below ``t``x.
    """
    cm = np.asarray(cell_means, dtype=float)
    out = {
        "mean": float(cm.mean()),
        "sd": float(cm.std()),
        "p10": float(np.percentile(cm, 10)),
        "p50": float(np.percentile(cm, 50)),
        "p90": float(np.percentile(cm, 90)),
        "min": float(cm.min()),
    }
    for t in thresholds:
        out[f"p_all_ge_{t}x"] = float((cm.min(axis=1) >= t).mean())
        out[f"frac_cells_below_{t}x"] = float((cm < t).mean())
    return out


def sweep_enrichment(read_length, ref_sizes, *, n_sim=3, seed=1234,
                     number_bc=NUMBER_BC, roi=ROI, conc_bc=CONC_BC,
                     conc_roi=CONC_ROI, pores=PORES,
                     percent_pores=PERCENT_PORES, hours=HOURS,
                     engine="pymc", q_end=0.99, wgs=False):
    """Enrichment for each full reference size, one row per size/engine.

    ``engine``: ``"pymc"`` (prior-predictive depth), ``"pore"`` (original
    simulator: accepted reads x ROI fraction) or ``"both"``.

    The original simulator draws from the global ``random`` module; it is seeded
    here so the pore engine is reproducible (the DORAS original is not).
    """
    random.seed(int(seed))
    rows = []
    for ref in ref_sizes:
        ref = int(ref)
        r0, r1, r2, opt, r4 = read_length_tuple(
            read_length, q_end=q_end, ref_size=ref, roi_count=roi,
            roi_length=ROI_LENGTH, genome_size=GENOME_SIZE,
        )
        ext = (ref - ROI_LENGTH) // 2
        if engine in ("pore", "both"):
            sims = [
                simulate_pores_decay(
                    ratio_roi=tuple(r0),
                    ratio_roi_alone=tuple(r4),
                    size_dist=tuple(r1),
                    simulation_time=int(round(hours * 3600)),
                    initial_pores=ACTIVE_PORES,
                    max_pores=PORES,
                    decay=False,
                    WGS=wgs,
                )
                for _ in range(int(n_sim))
            ]
            metric = float(np.mean([len(s["accepted_molecules"]) * r2 for s in sims]))
            rows.append({"ref_bp": ref, "extension_bp": ext,
                         "engine": "pore", "enrichment": metric})
        if engine in ("pymc", "both"):
            rl = (np.asarray(r0), np.asarray(r1), np.asarray(r2),
                  np.asarray(opt), np.asarray(r4))
            vals = model_draws(rl, n_draws=n_sim, seed=seed, number_bc=number_bc,
                               roi=roi, conc_bc=conc_bc, conc_roi=conc_roi,
                               pores=pores, percent_pores=percent_pores,
                               hours=hours)
            rows.append({"ref_bp": ref, "extension_bp": ext,
                         "engine": "pymc", "enrichment": float(vals.mean())})
    return pd.DataFrame(rows)


def regenerate_reads(size, *, q_end=0.99, n_reads=2000, seed=1234,
                     refit_gamma=True):
    """Fit a Gamma to ``size`` and draw ``n_reads`` (or subsample)."""
    fit = gamma_mle_q(size, q=q_end)
    rng = np.random.default_rng(seed)
    if refit_gamma:
        return np.int64(rng.gamma(shape=fit["shape"], scale=fit["scale"],
                                  size=n_reads))
    arr = np.asarray(size, dtype=np.int64)
    if arr.size > n_reads:
        return rng.choice(arr, size=n_reads, replace=False)
    if arr.size == 0:
        return np.int64(rng.gamma(shape=fit["shape"], scale=fit["scale"],
                                  size=n_reads))
    return arr


def hdi(draws, prob=0.95):
    """ArviZ HDI + mean/sd summary of a 1-D draw array."""
    import arviz as az
    v = np.asarray(draws, dtype=float)
    lo, hi = np.asarray(az.hdi(v, prob=prob)).ravel()
    return {"mean": float(v.mean()), "sd": float(v.std()),
            "hdi_low": float(lo), "hdi_high": float(hi)}
