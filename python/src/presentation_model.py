"""Fast NumPy companion to the canonical DORAS PyMC model.

The presentation notebook needs sub-second updates while the audience moves
sliders. The canonical model in :mod:`doras_model` is a PyMC prior-predictive
model: it is the reference, but compiling and sampling it on every UI event is
too slow. This module re-expresses the *same* generative stages in NumPy so the
notebook stays interactive, and keeps a validation function that compares the
fast path with the canonical PyMC path.

The model in plain language
---------------------------
A sequencing run produces a budget of bases ``B`` (pores x active fraction x
time x 400 bp/s). Each read has a length ``L``. A read is kept by adaptive
sampling with probability ``r0`` (it overlaps the extended reference), and it
contains the full target gene with probability ``r2``; in a WGS run the same
read maps to the gene with probability ``r4``. The reads that reach the target
are split over samples (barcodes) by a Dirichlet distribution, and over genes
within each sample by a second Dirichlet. The integer counts are then a
multinomial draw with cell probabilities ``q = pi_barcode * pi_gene``.

The Dirichlet is the "we do not know the exact split" distribution; the
multinomial is the counting noise once the split is fixed. The combination is
overdispersed relative to a plain multinomial, which is why real runs have a
heavier tail than a simple Poisson/multinomial model predicts.

Everything here is pure, seeded and unfitted.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

try:
    from . import doras_model as dm
except ImportError:
    import doras_model as dm

__all__ = [
    "gamma_reads",
    "geometry",
    "draw_components",
    "draw_shares",
    "simulate_counts",
    "simulate_two_phase",
    "summarize",
    "scaling_curve",
    "compare_with_pymc",
]


def gamma_reads(mu: float, sigma: float, n: int = 2000, seed: int = 1234) -> np.ndarray:
    """Draw ``n`` read lengths from a Gamma with the requested mean and sd."""
    mu = float(mu)
    sigma = float(max(sigma, 1.0))
    shape = (mu / sigma) ** 2
    scale = sigma**2 / mu
    rng = np.random.default_rng(int(seed))
    return np.maximum(np.int64(rng.gamma(shape=shape, scale=scale, size=int(n))), 1)


def geometry(
    size,
    *,
    ref_size: int,
    n_genes: int,
    gene_len: int,
    genome_size: int,
    q_end: float = 0.99,
):
    """Per-read acceptance / ROI fractions for a given reference size.

    Returns a dict with the four quantities the model consumes:

    ``r0``
        probability that a read is accepted into the extended reference (AS).
    ``r2``
        probability that an accepted read contains the full target gene.
    ``r4``
        probability that a read maps to the gene in a WGS run.
    ``L``
        read length, clipped to at least 800 bp (the rejection cost).
    """
    r0, L, r2, _, r4 = dm.read_length_tuple(
        size,
        q_end=q_end,
        ref_size=int(ref_size),
        roi_count=int(n_genes),
        roi_length=int(gene_len),
        genome_size=int(genome_size),
    )
    return {
        "r0": np.minimum(np.asarray(r0, dtype=float), 1.0),
        "r2": np.asarray(r2, dtype=float),
        "r4": np.minimum(np.asarray(r4, dtype=float), 1.0),
        "L": np.maximum(np.asarray(L, dtype=float), 800.0),
    }


def _shares(rng, n_draws, n_bc, n_genes, conc_bc, conc_gene, bad_gene, bad_scale):
    bc = rng.dirichlet(np.full(int(n_bc), float(conc_bc)), size=int(n_draws))
    alpha = np.full(int(n_genes), float(conc_gene))
    if bad_gene is not None and 0 <= int(bad_gene) < int(n_genes):
        alpha[int(bad_gene)] *= float(bad_scale)
    loci = rng.dirichlet(alpha, size=(int(n_draws), int(n_bc)))
    return (bc[:, :, None] * loci).reshape(int(n_draws), int(n_bc) * int(n_genes))


def draw_components(
    n_draws: int,
    n_bc: int,
    n_genes: int,
    *,
    conc_bc: float = 10.0,
    conc_gene: float = 10.0,
    bad_gene: int | None = None,
    bad_scale: float = 0.6,
    seed: int = 1234,
):
    """Draw the two Dirichlet components separately.

    Returns ``(barcode_shares, gene_shares)``:

    * ``barcode_shares`` has shape ``(n_draws, n_bc)`` and sums to one per draw;
    * ``gene_shares`` has shape ``(n_draws, n_bc, n_genes)`` and sums to one
      per barcode, because the gene Dirichlet is drawn **within** each barcode.

    This is the allocation hierarchy: the first Dirichlet sets each barcode's
    total, the second splits that barcode's reads across genes.
    """
    rng = np.random.default_rng(int(seed))
    bc = rng.dirichlet(np.full(int(n_bc), float(conc_bc)), size=int(n_draws))
    alpha = np.full(int(n_genes), float(conc_gene))
    if bad_gene is not None and 0 <= int(bad_gene) < int(n_genes):
        alpha[int(bad_gene)] *= float(bad_scale)
    loci = rng.dirichlet(alpha, size=(int(n_draws), int(n_bc)))
    return bc, loci


def draw_shares(
    n_draws: int,
    n_bc: int,
    n_genes: int,
    *,
    conc_bc: float = 10.0,
    conc_gene: float = 10.0,
    bad_gene: int | None = None,
    bad_scale: float = 0.6,
    seed: int = 1234,
):
    """Draw the barcode x gene cell probabilities ``q``.

    Shape ``(n_draws, n_bc * n_genes)``; each row sums to one. This is the
    Dirichlet part of the model, isolated from the read counts.
    """
    rng = np.random.default_rng(int(seed))
    return _shares(
        rng,
        n_draws,
        n_bc,
        n_genes,
        conc_bc,
        conc_gene,
        bad_gene,
        bad_scale,
    )


def simulate_counts(
    size,
    *,
    ref_size: int,
    n_genes: int,
    gene_len: int,
    genome_size: int,
    n_bc: int,
    n_draws: int = 300,
    mode: str = "both",
    budget_bp: float | None = None,
    hours: float = 1.0,
    pores: int = 500,
    active: float = 0.8,
    conc_bc: float = 10.0,
    conc_gene: float = 10.0,
    bad_gene: int | None = None,
    bad_scale: float = 0.6,
    rejection_bp: float = 800.0,
    k: int = 120,
    seed: int = 1234,
    positions=None,
):
    """Draw prior-predictive AS and/or WGS read counts.

    Returns ``(counts, meta)`` where ``counts`` has shape
    ``(n_draws, n_bc, n_genes)`` for a single mode, or
    ``{"as": array, "wgs": array}`` when ``mode="both"``.
    """
    size = np.asarray(size, dtype=float)
    size = size[np.isfinite(size) & (size > 0)]
    rng = np.random.default_rng(int(seed))
    if positions is not None:
        size_k = np.asarray(positions, dtype=float)
        size_k = size_k[np.isfinite(size_k) & (size_k > 0)]
        k = int(size_k.size)
    else:
        k = int(min(max(k, 2), size.size))
        size_k = rng.choice(size, size=k, replace=False)

    g = geometry(
        size_k,
        ref_size=ref_size,
        n_genes=n_genes,
        gene_len=gene_len,
        genome_size=genome_size,
    )
    r0, r2, r4, L = g["r0"], g["r2"], g["r4"], g["L"]

    if budget_bp is None:
        budget_bp = float(hours) * 3600.0 * 400.0 * int(pores) * float(active)
    budget_bp = float(budget_bp)

    mode = str(mode).lower()
    if mode not in ("as", "wgs", "both"):
        raise ValueError(f"mode must be 'as', 'wgs' or 'both', got {mode!r}")

    def _as_counts():
        q = _shares(rng, n_draws, n_bc, n_genes, conc_bc, conc_gene, bad_gene, bad_scale)
        acc = rng.poisson(10000.0 * r0, size=(int(n_draws), k))
        as_size = ((10000.0 - acc) * float(rejection_bp) + acc * L) / 10000.0
        t_as = rng.poisson((budget_bp / as_size) * r0)
        roi = rng.binomial(t_as, r2)
        out = np.zeros((int(n_draws), int(n_bc), int(n_genes)), dtype=float)
        for i in range(k):
            out += rng.multinomial(roi[:, i], q).reshape(
                int(n_draws), int(n_bc), int(n_genes)
            )
        return out / float(k)

    def _wgs_counts():
        q = _shares(rng, n_draws, n_bc, n_genes, conc_bc, conc_gene, bad_gene, bad_scale)
        t_wgs = rng.poisson((budget_bp / L) * r4, size=(int(n_draws), k))
        out = np.zeros((int(n_draws), int(n_bc), int(n_genes)), dtype=float)
        for i in range(k):
            out += rng.multinomial(t_wgs[:, i], q).reshape(
                int(n_draws), int(n_bc), int(n_genes)
            )
        return out / float(k)

    meta = {
        "budget_bp": budget_bp,
        "k": k,
        "n_draws": int(n_draws),
        "n_bc": int(n_bc),
        "n_genes": int(n_genes),
        "r0_mean": float(r0.mean()),
        "r2_mean": float(r2.mean()),
        "r4_mean": float(r4.mean()),
        "read_mean": float(L.mean()),
    }
    if mode == "as":
        return _as_counts(), meta
    if mode == "wgs":
        return _wgs_counts(), meta
    return {"as": _as_counts(), "wgs": _wgs_counts()}, meta


def simulate_two_phase(
    size,
    *,
    ref_size: int,
    n_genes: int,
    gene_len: int,
    genome_size: int,
    n_bc: int,
    n_draws: int = 100,
    ext_budget_bp: float = 3.0e9,
    as_budget_bp: float = 1.32e9,
    wgs_budget_bp: float = 4.32e9,
    conc_bc: float = 10.0,
    conc_gene: float = 10.0,
    bad_gene: int | None = None,
    bad_scale: float = 0.6,
    rejection_bp: float = 800.0,
    k: int = 100,
    seed: int = 1234,
):
    """The paper's Figure 7 arms: DORAS vs a full WGS run.

    DORAS = a 3 Gb WGS "extension" phase plus a 1.32 Gb adaptive-sampling
    query, i.e. the same 4.32 Gb total budget as the WGS-only control.
    Both arms use the same barcode count and the same Dirichlet machinery.
    """
    ext, _ = simulate_counts(
        size,
        ref_size=ref_size,
        n_genes=n_genes,
        gene_len=gene_len,
        genome_size=genome_size,
        n_bc=n_bc,
        n_draws=n_draws,
        mode="wgs",
        budget_bp=ext_budget_bp,
        conc_bc=conc_bc,
        conc_gene=conc_gene,
        bad_gene=bad_gene,
        bad_scale=bad_scale,
        rejection_bp=rejection_bp,
        k=k,
        seed=seed,
    )
    query, _ = simulate_counts(
        size,
        ref_size=ref_size,
        n_genes=n_genes,
        gene_len=gene_len,
        genome_size=genome_size,
        n_bc=n_bc,
        n_draws=n_draws,
        mode="as",
        budget_bp=as_budget_bp,
        conc_bc=conc_bc,
        conc_gene=conc_gene,
        bad_gene=bad_gene,
        bad_scale=bad_scale,
        rejection_bp=rejection_bp,
        k=k,
        seed=seed + 1,
    )
    wgs, _ = simulate_counts(
        size,
        ref_size=ref_size,
        n_genes=n_genes,
        gene_len=gene_len,
        genome_size=genome_size,
        n_bc=n_bc,
        n_draws=n_draws,
        mode="wgs",
        budget_bp=wgs_budget_bp,
        conc_bc=conc_bc,
        conc_gene=conc_gene,
        bad_gene=None,
        bad_scale=bad_scale,
        rejection_bp=rejection_bp,
        k=k,
        seed=seed + 2,
    )
    return {"doras": ext + query, "wgs": wgs}


def summarize(counts, *, threshold: float = 20.0):
    """Turn a ``(draws, barcodes, genes)`` count array into coverage summaries."""
    counts = np.asarray(counts, dtype=float)
    per_bc_min = counts.min(axis=2)
    genes_cov = (counts >= float(threshold)).sum(axis=2)
    all_ok = per_bc_min >= float(threshold)
    return {
        "mean_depth": float(counts.mean()),
        "p10_depth": float(np.percentile(counts, 10)),
        "p50_depth": float(np.percentile(counts, 50)),
        "p90_depth": float(np.percentile(counts, 90)),
        "min_depth": float(counts.min()),
        "p_all_genes": float(all_ok.mean()),
        "p_all_genes_all_bc": float(all_ok.all(axis=1).mean()),
        "genes_covered_mean": float(genes_cov.mean()),
        "genes_covered_p10": float(np.percentile(genes_cov, 10)),
        "per_bc_min": per_bc_min,
        "genes_cov": genes_cov,
        "counts": counts,
    }


def _time_to_threshold(counts, threshold, hours):
    depth_per_h = np.asarray(counts, dtype=float) / float(hours)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(depth_per_h > 0, float(threshold) / depth_per_h, np.inf)
    return t.max(axis=2)


def scaling_curve(
    size,
    *,
    ref_size: int,
    n_genes: int,
    gene_len: int,
    genome_size: int,
    ks,
    threshold: float = 20.0,
    n_draws: int = 120,
    hours: float = 1.0,
    pores: int = 500,
    active: float = 0.8,
    conc_bc: float = 10.0,
    conc_gene: float = 10.0,
    k: int = 100,
    seed: int = 1234,
):
    """Model time-to-threshold for a k-barcode run, AS vs WGS.

    For each ``k`` the run contains ``k`` barcodes; the run is complete when
    the *slowest* of those barcodes reaches the threshold. The model is
    evaluated at ``hours`` and the completion time is scaled linearly, which is
    the model's own assumption (no pore decay, no start-up).
    """
    rows = []
    for n_bc in ks:
        for mode in ("as", "wgs"):
            counts, _ = simulate_counts(
                size,
                ref_size=ref_size,
                n_genes=n_genes,
                gene_len=gene_len,
                genome_size=genome_size,
                n_bc=int(n_bc),
                n_draws=n_draws,
                mode=mode,
                hours=hours,
                pores=pores,
                active=active,
                conc_bc=conc_bc,
                conc_gene=conc_gene,
                k=k,
                seed=seed + int(n_bc),
            )
            t = _time_to_threshold(counts, threshold, hours)
            finite = t[np.isfinite(t)]
            rows.append(
                {
                    "n_bc": int(n_bc),
                    "mode": mode.upper(),
                    "median_h": float(np.median(finite)) if finite.size else np.inf,
                    "p10_h": float(np.percentile(finite, 10)) if finite.size else np.inf,
                    "p90_h": float(np.percentile(finite, 90)) if finite.size else np.inf,
                    "p_fail": float((~np.isfinite(t)).mean()),
                }
            )
    return pd.DataFrame(rows)


def compare_with_pymc(
    size,
    *,
    ref_size: int,
    n_genes: int,
    gene_len: int,
    genome_size: int,
    n_bc: int,
    n_draws: int = 150,
    mode: str = "both",
    budget_bp: float | None = None,
    hours: float = 1.0,
    pores: int = 500,
    active: float = 0.8,
    conc_bc: float = 10.0,
    conc_gene: float = 10.0,
    k: int = 120,
    seed: int = 1234,
):
    """Compare the fast NumPy path with the canonical PyMC wrapper.

    The comparison is a sanity check, not a calibration: both paths are
    prior-predictive, so they should agree within Monte Carlo error.
    """
    size = np.asarray(size, dtype=float)
    size = size[np.isfinite(size) & (size > 0)]
    rng = np.random.default_rng(int(seed))
    k = int(min(max(k, 2), size.size))
    size_k = rng.choice(size, size=k, replace=False)
    fast, meta = simulate_counts(
        size,
        ref_size=ref_size,
        n_genes=n_genes,
        gene_len=gene_len,
        genome_size=genome_size,
        n_bc=n_bc,
        n_draws=n_draws,
        mode=mode,
        budget_bp=budget_bp,
        hours=hours,
        pores=pores,
        active=active,
        conc_bc=conc_bc,
        conc_gene=conc_gene,
        k=k,
        seed=seed,
        positions=size_k,
    )
    rl = dm.read_length_tuple(
        size_k,
        q_end=0.99,
        ref_size=int(ref_size),
        roi_count=int(n_genes),
        roi_length=int(gene_len),
        genome_size=int(genome_size),
    )
    rows = []
    if mode in ("as", "both"):
        pymc_as = dm.model_sample(
            rl,
            n_draws=n_draws,
            seed=seed,
            number_bc=n_bc,
            roi=n_genes,
            conc_bc=conc_bc,
            conc_roi=conc_gene,
            pores=pores,
            percent_pores=active,
            hours=hours,
        )
        f = fast["as"] if isinstance(fast, dict) else fast
        rows.append({"arm": "AS", "fast_mean": float(f.mean()),
                     "pymc_mean": float(pymc_as.mean()),
                     "ratio": float(f.mean() / pymc_as.mean())})
    if mode in ("wgs", "both"):
        pymc_wgs = dm.data_gen_wgs_as(
            read_length=rl,
            number_roi=n_genes,
            number_bc=n_bc,
            rng=np.random.default_rng(int(seed)),
            _hours=hours,
            pores=pores,
            percent_pores=active,
            _bases=0,
            conc_bc=conc_bc,
            conc_roi=conc_gene,
            bad_ref=False,
            setting="wgs",
            draws=int(n_draws),
            as_array="wgs",
            rejection_bp=800.0,
        )
        f = fast["wgs"] if isinstance(fast, dict) else fast
        rows.append({"arm": "WGS", "fast_mean": float(f.mean()),
                     "pymc_mean": float(np.asarray(pymc_wgs).mean()),
                     "ratio": float(f.mean() / np.asarray(pymc_wgs).mean())})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    from pathlib import Path

    here = Path(__file__).resolve().parent
    raw = np.loadtxt(
        here.parent / "results" / "exp25_read_lengths" / "sheared_barcode04.txt"
    )
    raw = raw[(raw > 0) & (raw <= 50000)]
    size = dm.regenerate_reads(raw, q_end=0.99, n_reads=2000, seed=1234)
    print(
        compare_with_pymc(
            size,
            ref_size=2 * 8000 + 500,
            n_genes=7,
            gene_len=500,
            genome_size=4_600_000,
            n_bc=20,
            n_draws=100,
            mode="both",
            hours=1.0,
            k=120,
            seed=1,
        ).to_string(index=False)
    )
