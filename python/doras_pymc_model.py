import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import numpy as np
    import pandas as pd
    import altair as alt
    from src.compute_read_size import size_dist_ratio_gen

    alt.data_transformers.disable_max_rows()
    return alt, mo, np, pd, size_dist_ratio_gen


@app.cell
def _0(mo):
    mo.md(r"""
    ## ROI read counts - PyMC prior predictive (no posterior)

    Declarative model of **one realization**. Every generative stochastic stage is a real
    random variable - the *prior* we sample:

    - `T ~ Poisson` position read totals (AS includes the adaptive size mix),
    - `bc/loci priors ~ Dirichlet(conc)`,
    - allocation = **Dirichlet-multinomial**: `Multinomial(n, q)` with `q = bc x loci`
      drawn from the Dirichlets, exact integer totals
      (`n_as ~ Binomial(T.sum(), p.sum())`, per cell `Binomial(T_i, p_j)`).

    The deterministic calls are only the glue (size mix, read budgets, `q`, totals).
    No `observed=` anywhere, so `pm.sample_prior_predictive` just draws the prior and
    propagates it - no likelihood, no MCMC, no posterior. Fitting data later is a
    one-line `observed=...` addition on the allocation nodes.
    """)
    return


@app.cell
def _1(mo):

    number_bc_ui = mo.ui.number(label="Number of barcodes", start=1, step=1, stop=100, value=20)
    number_roi_ui = mo.ui.number(label="Number of ROI", start=1, step=1, stop=100, value=7)
    k_ui = mo.ui.number(label="Positions k (reads simulated from the size model)", start=50, step=100, stop=10000, value=1000)
    quantile_ui = mo.ui.number(label="Quantile of the length", start=0.1, stop=0.99, step=0.05, value=0.9)
    read_mu_ui = mo.ui.number(label="Read-length mean (bp)", start=500, step=100, stop=50000, value=4000)
    read_sigma_ui = mo.ui.number(label="Read-length sd (bp)", start=100, step=100, stop=50000, value=5500)
    genome_size_ui = mo.ui.number(label="Size of the genome (Mb, default E.Coli 4.6)", start=1 * 10**6, stop=10 * 10**9, step=0.2 * 10**6, value=4.6 * 10**6)
    roi_length_ui = mo.ui.number(label="Length of each ROI", start=500, step=100, stop=50000, value=500)
    time_ui = mo.ui.number(label="Experiment time (h)", start=1, step=1, stop=72, value=1)
    bases_ui = mo.ui.number(label="Optional GBase (0 = from time and pores)", start=0, step=0.2, stop=500, value=0)
    conc_bc_ui = mo.ui.number(label="Concentration barcodes (Dirichlet)", start=1, step=1, stop=100, value=10)
    conc_loci_ui = mo.ui.number(label="Concentration loci (Dirichlet)", start=1, step=1, stop=100, value=10)
    samples_ui = mo.ui.number(label="Prior samples (realizations)", start=100, step=100, stop=20000, value=200)
    cells_ui = mo.ui.number(label="Sampled cells per run (position x ROI)", start=50, step=50, stop=5000, value=100)
    draw_ui = mo.ui.number(label="Draw to inspect (realization index)", start=0, step=1, stop=1999, value=0)
    run_pmc_btn = mo.ui.run_button(label="New seed (re-sample the prior)", kind="neutral")

    params_form = (
        mo.md(
            "### Model\n\n"
            "{number_bc}\n{number_roi}\n{k}\n{quantile}\n{read_mu}\n{read_sigma}\n"
            "{genome_size}\n{roi_length}\n{time}\n{bases}\n\n"
            "### Prior sampling\n\n"
            "{conc_bc}\n{conc_loci}\n{samples}\n{cells}\n{draw}\n\n"
            "_Set the parameters, then press **Confirm and run**._"
        )
        .batch(
            number_bc=number_bc_ui,
            number_roi=number_roi_ui,
            k=k_ui,
            quantile=quantile_ui,
            read_mu=read_mu_ui,
            read_sigma=read_sigma_ui,
            genome_size=genome_size_ui,
            roi_length=roi_length_ui,
            time=time_ui,
            bases=bases_ui,
            conc_bc=conc_bc_ui,
            conc_loci=conc_loci_ui,
            samples=samples_ui,
            cells=cells_ui,
            draw=draw_ui,
        )
        .form(submit_button_label="Confirm and run", show_clear_button=False)
    )
    mo.vstack([params_form, run_pmc_btn])

    return params_form, run_pmc_btn


@app.cell
def _2(mo, params_form, size_dist_ratio_gen):

    mo.stop(
        params_form.value is None,
        mo.md("Set the parameters above, then press **Confirm and run** to build the model and sample the prior."),
    )

    number_bc = int(params_form.value["number_bc"])
    number_roi = int(params_form.value["number_roi"])
    k = int(params_form.value["k"])
    quantile = float(params_form.value["quantile"])
    read_mu = float(params_form.value["read_mu"])
    read_sigma = float(params_form.value["read_sigma"])
    genome_size = float(params_form.value["genome_size"])
    roi_length = int(params_form.value["roi_length"])
    hours = float(params_form.value["time"])
    bases = float(params_form.value["bases"])
    conc_bc = float(params_form.value["conc_bc"])
    conc_loci = float(params_form.value["conc_loci"])
    samples = int(params_form.value["samples"])
    cells = int(params_form.value["cells"])
    draw_idx = int(params_form.value["draw"])

    r = size_dist_ratio_gen(
        k=k, mu=read_mu, sigma=read_sigma, q=quantile, ref_size=0,
        roi_count=number_roi, genome_size=genome_size, roi_length=roi_length,
    )
    # Small reads should be increased since they do not really make sense for the calculation of the time
    r[1][r[1] < 800] = 800
    # Correct for p over 1
    r[0][r[0] > 1] = 1
    r[4][r[4] > 1] = 1

    return (
        bases,
        cells,
        conc_bc,
        conc_loci,
        draw_idx,
        hours,
        number_bc,
        number_roi,
        quantile,
        r,
        read_mu,
        read_sigma,
        roi_length,
        samples,
    )


@app.cell
def _(mo, np, quantile, r, read_mu, read_sigma):

    _sizes = np.asarray(r[1], dtype=float)
    _srt = np.sort(_sizes)[::-1]
    _cum = np.cumsum(_srt)
    _n50 = int(_srt[np.searchsorted(_cum, _cum[-1] / 2)])
    read_size_summary = mo.md(
        f"**Read-size model** (Gamma, mean {read_mu:,.0f} bp, sd {read_sigma:,.0f} bp, "
        f"reference quantile q = {quantile}). Sampled {_sizes.size} read lengths: "
        f"mean {_sizes.mean():,.0f} bp, median {np.median(_sizes):,.0f} bp, **N50 {_n50:,} bp**, "
        f"max {_sizes.max():,.0f} bp. The 2q-quantile rule gives a reference extension of {int(r[3]):,} bp; "
        f"the model-swept optimum is in the next cell."
    )
    read_size_summary

    return


@app.cell
def _(alt, mo, np, pd, r):

    _read_len_df = pd.DataFrame({"read_length": np.asarray(r[1], dtype=float)})
    _q2_bp = int(r[3])
    read_length_dist = mo.ui.altair_chart(
        (
            alt.Chart(_read_len_df)
            .mark_bar(color="#0072B2")
            .encode(
                x=alt.X("read_length:Q", bin=alt.Bin(maxbins=60), title="Read length (bp)"),
                y=alt.Y("count():Q", title="Reads"),
            )
            + alt.Chart(pd.DataFrame({"x": [_q2_bp]}))
            .mark_rule(color="#D55E00", strokeDash=[4, 3], size=2)
            .encode(x=alt.X("x:Q"))
        ).properties(
            width=440, height=170,
            title=f"Read-length distribution (size model); dashed = 2q-quantile reference {_q2_bp:,} bp",
        )
    )
    mo.ui.altair_chart(read_length_dist)

    return


@app.cell
def _(
    alt,
    conc_bc,
    conc_loci,
    hours,
    mo,
    np,
    number_bc,
    number_roi,
    r,
    roi_length,
):

    from src import doras_model as _dm

    _sweep_ext_kb = np.arange(2.0, 28.1, 2.0)                       # per-side extension grid (kb)
    _sweep_ref = [int(roi_length + 2 * e * 1000) for e in _sweep_ext_kb]
    sweep_df = _dm.sweep_enrichment(
        np.asarray(r[1], dtype=float), _sweep_ref,
        n_sim=3, seed=1234, number_bc=number_bc, roi=number_roi,
        conc_bc=conc_bc, conc_roi=conc_loci,
        hours=hours, engine="pymc",
    )
    _opt_i = int(sweep_df["enrichment"].idxmax())
    optimal_extension_bp = int(sweep_df.loc[_opt_i, "extension_bp"])
    optimal_extension_kb = optimal_extension_bp / 1000.0

    optimal_extension_chart = mo.ui.altair_chart(
        alt.Chart(sweep_df).mark_line(point=True, color="#009E73").encode(
            x=alt.X("extension_bp:Q", title="Reference extension per side (bp)"),
            y=alt.Y("enrichment:Q", title="Model ROI depth"),
        )
        + alt.Chart(sweep_df.iloc[[_opt_i]]).mark_point(size=150, color="#D55E00", filled=True).encode(
            x="extension_bp:Q", y="enrichment:Q"
        )
    )
    _opt_ref = int(sweep_df.loc[_opt_i, "ref_bp"])
    _opt_enr = float(sweep_df.loc[_opt_i, "enrichment"])
    _q2_ext = int(r[3] - roi_length) // 2
    optimal_extension_summary = mo.md(
        f"**Optimal reference extension (model sweep)**: {optimal_extension_kb:.1f} kb per side "
        f"(reference {_opt_ref:,} bp), maximising the model ROI depth ({_opt_enr:.1f} reads). "
        f"The 2q-quantile rule gives {int(r[3]):,} bp ({_q2_ext / 1000:.1f} kb per side), close but not the maximum."
    )
    optimal_extension_view = mo.vstack([optimal_extension_summary, optimal_extension_chart])
    optimal_extension_view

    return


@app.cell
def _3(bases, cells, conc_bc, conc_loci, hours, np, number_bc, number_roi, r):

    import pymc as pm
    import pytensor.tensor as pt

    _r0 = np.minimum(np.asarray(r[0], dtype=np.float64), 1.0)
    _r1 = np.maximum(np.asarray(r[1], dtype=np.float64), 800.0)
    _p  = np.asarray(r[2], dtype=np.float64)
    _p_t = pt.as_tensor(_p)
    _r4 = np.minimum(np.asarray(r[4], dtype=np.float64), 1.0)
    _k  = _r0.shape[0]
    _bc = int(number_bc)
    _roi = int(number_roi)
    _S  = int(cells)
    _bases_v = float(bases)
    _pores = int(500 * 0.8)
    _total_bases = (
        hours * 3600 * 400 * _pores if _bases_v == 0
        else _bases_v * 10**9
    )
    _conc_bc = conc_bc
    _conc_roi = conc_loci

    with pm.Model() as pymc_model:
        # ---------------- AS ----------------
        acc_as = pm.Poisson("acc_as", mu=10000.0 * _r0)
        as_size_pmc = pm.Deterministic("as_size", ((10000.0 - acc_as) * 500.0 + acc_as * _r1) / 10000.0)
        reads_as = pm.Deterministic("reads_as", _total_bases / as_size_pmc)
        T_as = pm.Poisson("T_as", mu=reads_as * _r0)

        bc_prior = pm.Dirichlet("bc_prior", a=_conc_bc * np.ones(_bc))
        loci_prior = pm.Dirichlet("loci_prior", a=_conc_roi * np.ones((_bc, _roi)))
        q_as = pm.Deterministic("q_as", (bc_prior[..., None] * loci_prior).reshape((-1,)))

        n_as = pm.Binomial("n_as", n=T_as.sum(), p=_p.sum())
        per_loci_as = pm.Multinomial("per_loci_as", n=n_as, p=q_as)

        i_idx = pm.Categorical("i_idx", p=pt.ones((_S, _k)) / _k)
        j_idx = pm.Categorical("j_idx", p=pt.ones((_S, _k)) / _k)
        cell_total_as = pm.Binomial("cell_total_as", n=T_as[i_idx], p=_p_t[j_idx])
        as_cells = pm.Multinomial("as_cells", n=cell_total_as, p=pt.broadcast_to(q_as, (_S, _bc * _roi)))

        # ---------------- WGS ----------------
        reads_wgs = pm.Deterministic("reads_wgs", _total_bases / pt.as_tensor(_r1))
        T_wgs = pm.Poisson("T_wgs", mu=reads_wgs * _r4)

        bc_prior_w = pm.Dirichlet("bc_prior_wgs", a=_conc_bc * np.ones(_bc))
        loci_prior_w = pm.Dirichlet("loci_prior_wgs", a=_conc_roi * np.ones((_bc, _roi)))
        q_w = pm.Deterministic("q_wgs", (bc_prior_w[..., None] * loci_prior_w).reshape((-1,)))

        n_wgs = pm.Deterministic("n_wgs", _k * T_wgs.sum())
        per_loci_wgs_pmc = pm.Multinomial("per_loci_wgs", n=n_wgs, p=q_w)
        wgs_cells = pm.Multinomial("wgs_cells", n=T_wgs[i_idx], p=pt.broadcast_to(q_w, (_S, _bc * _roi)))

    print("PyMC model:", len(pymc_model.free_RVs), "random variables,", len(pymc_model.deterministics), "deterministics")

    return pm, pymc_model


@app.cell
def _4(pm, pymc_model, run_pmc_btn, samples):

    import time as _time_pmc

    _pmc_clicks = 0 if run_pmc_btn.value is None else int(run_pmc_btn.value)
    _pmc_seed = 19 + _pmc_clicks
    t0_pmc = _time_pmc.perf_counter()
    prior_pmc = pm.sample_prior_predictive(
        draws=samples,
        model=pymc_model,
        random_seed=_pmc_seed,
        return_inferencedata=False,
    )
    pmc_elapsed = _time_pmc.perf_counter() - t0_pmc

    return pmc_elapsed, prior_pmc


@app.cell
def _5(cells, np, number_bc, number_roi, pd, prior_pmc):
    _bc = int(number_bc)
    _roi = int(number_roi)
    _S = int(cells)
    per_as_pmc = np.asarray(prior_pmc["as_cells"]).astype(np.int32).reshape(-1, _S, _bc, _roi)
    per_wgs_pmc = np.asarray(prior_pmc["wgs_cells"]).astype(np.int32).reshape(-1, _S, _bc, _roi)

    _ds = per_as_pmc.shape[0] * per_as_pmc.shape[1]
    _roi_one = np.tile(np.arange(_roi, dtype=np.int32), _bc * _ds)
    _bc_one = np.tile(np.repeat(np.arange(_bc, dtype=np.int32), _roi), _ds)

    values_pmc = np.concatenate([per_as_pmc.ravel(), per_wgs_pmc.ravel()])
    settings_pmc = np.concatenate([np.ones(per_as_pmc.size), np.zeros(per_wgs_pmc.size)])
    roi_idx_pmc = np.concatenate([_roi_one, _roi_one])
    bc_idx_pmc = np.concatenate([_bc_one, _bc_one])

    df_pmc = pd.DataFrame({
        "values": values_pmc,
        "ROI": roi_idx_pmc,
        "barcodes": bc_idx_pmc,
        "setting": settings_pmc,
        "method": np.where(settings_pmc == 1.0, "DORAS", "WGS"),
    })

    mean_map_pmc = per_as_pmc.mean(axis=(0, 1)).astype(np.float64)
    sd_map_pmc = per_as_pmc.std(axis=(0, 1)).astype(np.float64)
    return df_pmc, mean_map_pmc, per_as_pmc, per_wgs_pmc, sd_map_pmc


@app.cell
def _6(cells, mo, np, per_as_pmc, per_wgs_pmc, pmc_elapsed, samples):
    _sel_as_pmc = per_as_pmc.ravel().astype(np.float64)
    _sel_wgs_pmc = per_wgs_pmc.ravel().astype(np.float64)
    summary_pmc = mo.md(f"""
    **{samples} prior samples x {cells} sampled cells** in **{pmc_elapsed:.1f} s**

    Per-(position, ROI) cell counts:

    - Mean enrichment fold change (DORAS/WGS): {_sel_as_pmc.mean()/_sel_wgs_pmc.mean():.2f}
    - Median: DORAS {np.quantile(_sel_as_pmc, 0.5):,.0f} / WGS {np.quantile(_sel_wgs_pmc, 0.5):,.0f}
    - q5: DORAS {np.quantile(_sel_as_pmc, 0.05):,.0f} / WGS {np.quantile(_sel_wgs_pmc, 0.05):,.0f}
    - q95: DORAS {np.quantile(_sel_as_pmc, 0.95):,.0f} / WGS {np.quantile(_sel_wgs_pmc, 0.95):,.0f}
    """)
    summary_pmc
    return


@app.cell
def _7(alt, df_pmc, mo):

    _sub = df_pmc.groupby("setting", group_keys=False).apply(lambda g: g.sample(n=100_000, random_state=0))
    chart_pmc_hist = (
        alt.Chart(_sub)
        .mark_bar()
        .encode(
            alt.X("values:Q", bin=alt.Bin(maxbins=50), title="Number of reads"),
            alt.Y("count():Q", title="Frequency").stack(None),
            alt.Color("method:N", title="Method"),
            tooltip=[
                alt.Tooltip("values:Q", bin=alt.Bin(maxbins=50), title="Number of read"),
                alt.Tooltip("count():Q", title="Count"),
                alt.Tooltip("method:N", title="Method"),
            ],
        )
        .properties(width=110, height=48)
        .facet(row="ROI:N", column="barcodes:N")
    )
    mo.accordion(
        {
            "Per (barcode x ROI) read-count grid (click to expand; grows with the number of samples)": mo.vstack(
                [
                    mo.ui.altair_chart(chart_pmc_hist),
                    mo.md(
                        "_What this shows: prior-predictive reads per (barcode × ROI) cell for the "
                        "DORAS (AS) and WGS branches, faceted by ROI (rows) and barcode (columns). "
                        "Manuscript: the generative model behind the ROI-depth predictions in Fig. 3 "
                        "and Supplementary Figs. S6–S7._"
                    ),
                ]
            )
        }
    )

    return


@app.cell
def _8(alt, df_pmc, mo):
    _sub = df_pmc.groupby("setting", group_keys=False).apply(lambda g: g.sample(n=100_000, random_state=1))
    chart_pmc_density = (
        alt.Chart(_sub)
        .transform_density("values", as_=["values", "density"], groupby=["method"], counts=True)
        .mark_area()
        .encode(
            alt.X("values:Q", title="Number of reads"),
            alt.Y("density:Q", title="Density"),
            alt.Color("method:N", title="Method"),
            tooltip=[
                alt.Tooltip("values:Q", bin=alt.Bin(maxbins=50), title="Number of read"),
                alt.Tooltip("density:Q", title="density"),
                alt.Tooltip("method:N", title="Method"),
            ],
        )
    )
    mo.vstack(
        [
            mo.ui.altair_chart(chart_pmc_density),
            mo.md(
                "_What this shows: density of the same per-cell read counts (DORAS vs WGS) from "
                "the prior-predictive model. Manuscript: supports the ROI-depth predictions in "
                "Fig. 3 and Supplementary Figs. S6–S7._"
            ),
        ]
    )
    return


@app.cell
def _9(alt, mean_map_pmc, mo, pd, sd_map_pmc):
    def _heat_df_pmc(mat):
        dfm = pd.DataFrame(mat)
        dfm = dfm.reset_index().rename(columns={"index": "barcodes"})
        return dfm.melt(
            id_vars="barcodes",
            value_vars=list(dfm.columns.drop("barcodes")),
            var_name="ROI", value_name="value",
        )

    chart_pmc_mean_map = (
        alt.Chart(_heat_df_pmc(mean_map_pmc))
        .mark_rect()
        .encode(
            x=alt.X("ROI:O", sort=None, title="ROI"),
            y=alt.Y("barcodes:O", sort=None, title="Barcode"),
            color=alt.Color("value:Q", title="mean reads / loci"),
            tooltip=[alt.Tooltip("barcodes:O"), alt.Tooltip("ROI:O"),
                     alt.Tooltip("value:Q", title="mean", format=".3g")],
        )
        .properties(height=380, title="AS mean reads per (barcode, ROI)")
    )
    chart_pmc_sd_map = (
        alt.Chart(_heat_df_pmc(sd_map_pmc))
        .mark_rect()
        .encode(
            x=alt.X("ROI:O", sort=None, title="ROI"),
            y=alt.Y("barcodes:O", sort=None, title="Barcode"),
            color=alt.Color("value:Q", title="sd across realizations"),
            tooltip=[alt.Tooltip("barcodes:O"), alt.Tooltip("ROI:O"),
                     alt.Tooltip("value:Q", title="sd", format=".3g")],
        )
        .properties(height=380, title="AS sd across realizations")
    )
    mo.vstack(
        [
            mo.hstack(items=[chart_pmc_mean_map, chart_pmc_sd_map]),
            mo.md(
                "_What this shows: left = model-expected mean reads per (barcode, ROI) for the "
                "DORAS/AS branch; right = SD across prior draws. Manuscript: this per-cell depth "
                "is what Fig. 3 and Supplementary Figs. S6–S7 summarise._"
            ),
        ]
    )
    return


@app.cell
def _10(alt, draw_idx, mo, np, number_bc, number_roi, pd, prior_pmc):
    _per_loci_draws = np.asarray(prior_pmc["per_loci_as"]).astype(np.float64)  # (draws, bc*roi)
    _d = int(draw_idx) % _per_loci_draws.shape[0]
    single_map = _per_loci_draws[_d].reshape(number_bc, number_roi)
    p90_map = np.percentile(_per_loci_draws, 90, axis=0).reshape(number_bc, number_roi)

    def _heat_df_single(mat):
        dfm = pd.DataFrame(mat)
        dfm = dfm.reset_index().rename(columns={"index": "barcodes"})
        return dfm.melt(
            id_vars="barcodes",
            value_vars=list(dfm.columns.drop("barcodes")),
            var_name="ROI", value_name="value",
        )

    chart_single_map = (
        alt.Chart(_heat_df_single(single_map))
        .mark_rect()
        .encode(
            x=alt.X("ROI:O", sort=None, title="ROI"),
            y=alt.Y("barcodes:O", sort=None, title="Barcode"),
            color=alt.Color("value:Q", title="reads"),
            tooltip=[alt.Tooltip("barcodes:O"), alt.Tooltip("ROI:O"),
                     alt.Tooltip("value:Q", title="count", format=",.0f")],
        )
        .properties(height=380, title=f"Single realization (draw {_d})")
    )
    chart_p90_map = (
        alt.Chart(_heat_df_single(p90_map))
        .mark_rect()
        .encode(
            x=alt.X("ROI:O", sort=None, title="ROI"),
            y=alt.Y("barcodes:O", sort=None, title="Barcode"),
            color=alt.Color("value:Q", title="reads"),
            tooltip=[alt.Tooltip("barcodes:O"), alt.Tooltip("ROI:O"),
                     alt.Tooltip("value:Q", title="count", format=",.0f")],
        )
        .properties(height=380, title="90th percentile across draws")
    )
    mo.vstack(
        [
            mo.hstack(items=[chart_single_map, chart_p90_map]),
            mo.md(
                "_What this shows: left = one prior-predictive realization of AS reads per "
                "(barcode, ROI); right = the 90th percentile across draws. Illustrates the "
                "per-cell heterogeneity the model predicts. Manuscript: context for the depth "
                "distributions behind Fig. 3 / Supplementary Figs. S6–S7._"
            ),
        ]
    )
    return


@app.cell
def _(pd):
    import os
    _res_candidates = [
        os.path.join(os.getcwd(), "results"),
        os.path.join(os.getcwd(), "python", "results"),
    ]
    _res = next((c for c in _res_candidates if os.path.isdir(c)), None)
    if _res is None:
        raise FileNotFoundError(
            "Could not locate python/results; run marimo from figures_repro/python/"
        )
    _curves = pd.read_csv(os.path.join(_res, "exp25_model_curves.csv"))
    _final = pd.read_csv(os.path.join(_res, "exp25_final_table.csv"))
    _hdi = pd.read_csv(os.path.join(_res, "exp25_model_hdi.csv"))
    _model = _curves[_curves["engine"] == "pymc"].copy()
    _model["norm"] = _model.groupby(["condition", "barcode"])["enrichment"].transform(
        lambda s: s / s.max()
    )
    _exp = _final[_final["run"] != "wgs"].copy()
    _exp["norm"] = _exp.groupby(["condition", "barcode"])["fold_totalbp"].transform(
        lambda s: s / s.max()
    )
    _mp = _model[["condition", "barcode", "ext_kb", "norm"]].assign(source="model (PyMC)")
    _ep = (
        _exp[["condition", "barcode", "extension_kb", "norm"]]
        .rename(columns={"extension_kb": "ext_kb"})
        .assign(source="experiment")
    )
    exp25_cmp = pd.concat([_mp, _ep], ignore_index=True)
    exp25_hdi = _hdi
    return exp25_cmp, exp25_hdi, os


@app.cell
def _(alt, exp25_cmp, exp25_hdi, mo):
    _cmp = (
        alt.Chart(exp25_cmp)
        .mark_line(point=True)
        .encode(
            x=alt.X("ext_kb:Q", title="extension (kb per side)"),
            y=alt.Y("norm:Q", title="normalised to own max"),
            color=alt.Color("source:N", title="source"),
            detail="barcode:N",
            column=alt.Column("condition:N", title=None),
        )
        .properties(title="EXP25 sweep: model (PyMC) vs experiment")
    )
    _band = (
        alt.Chart(exp25_hdi)
        .mark_area(opacity=0.25)
        .encode(
            x=alt.X("ext_kb:Q", title="extension (kb per side)"),
            y=alt.Y("hdi_low:Q", title="model ROI depth (mean + 95% HDI)"),
            y2="hdi_high:Q",
            color=alt.Color("condition:N", title="condition"),
        )
    )
    _line = (
        alt.Chart(exp25_hdi)
        .mark_line(point=True)
        .encode(
            x="ext_kb:Q",
            y="mean:Q",
            color=alt.Color("condition:N", title="condition"),
        )
    )
    mo.vstack(
        [
            mo.md("## EXP25 reference-size sweep: model vs experiment"),
            _cmp,
            mo.md(
                "_What this shows: PyMC model enrichment vs measured EXP25 enrichment, each "
                "normalised to its own maximum, per condition and barcode. Manuscript: Fig. 3 "
                "(also Supplementary Fig. S6)._"
            ),
            mo.md("### Model ROI depth with 95% HDI"),
            _band + _line,
            mo.md(
                "_What this shows: model ROI depth (mean and 95% HDI) across the extension grid, "
                "per condition. Manuscript: Supplementary Fig. S7._"
            ),
        ]
    )
    return


@app.cell
def _(mo):
    fig7_draws_ui = mo.ui.slider(1, 20, value=5, step=1, label="simulations (draws)", show_value=True)
    mo.hstack([fig7_draws_ui])
    return (fig7_draws_ui,)


@app.cell
def _(alt, fig7_draws_ui, mo, np, number_roi, os, pd):
    from src import doras_model as dm
    from src import presentation_model as pres

    @mo.cache
    def _fig7_table(n_genes, draws):
        _res = next(
            (
                c
                for c in (
                    os.path.join(os.getcwd(), "results"),
                    os.path.join(os.getcwd(), "python", "results"),
                )
                if os.path.isdir(c)
            ),
            None,
        )
        if _res is None:
            raise FileNotFoundError(
                "Could not locate python/results; run marimo from figures_repro/python/"
            )

        _gene_len = 500
        _genome = 4_600_000
        _raw = np.loadtxt(
            os.path.join(_res, "exp25_read_lengths", "sheared_barcode04.txt")
        )
        _raw = _raw[(_raw > 0) & (_raw <= 50000)]
        _size = dm.regenerate_reads(_raw, q_end=0.99, n_reads=2000, seed=1234)
        _q_hat = dm.gamma_mle_q(_size, q=0.99)["q_hat"]
        _ref = int(2 * _q_hat - _gene_len)

        _rows = []
        for _n in range(1, 21):
            _counts = pres.simulate_two_phase(
                _size,
                ref_size=_ref,
                n_genes=int(n_genes),
                gene_len=_gene_len,
                genome_size=_genome,
                n_bc=_n,
                n_draws=int(draws),
                ext_budget_bp=3.0e9,
                as_budget_bp=1.32e9,
                wgs_budget_bp=4.32e9,
                conc_bc=5.0,
                conc_gene=10.0,
                seed=1234 + _n,
            )
            for _arm in ("doras", "wgs"):
                _arr = np.asarray(_counts[_arm], dtype=float)  # (draws, barcodes, genes)
                _mean_d = _arr.mean(axis=(1, 2))
                _min_d = _arr.min(axis=(1, 2))
                _rows.append(
                    {
                        "number_bc": _n,
                        "setting": _arm.upper(),
                        "mean": float(_mean_d.mean()),
                        "mean_sd": float(_arr.std()),  # spread across barcode x gene cells
                        "min": float(_min_d.mean()),
                        "min_sd": float(_min_d.std()),
                    }
                )
        return pd.DataFrame(_rows)

    fig7 = _fig7_table(int(number_roi), int(fig7_draws_ui.value))

    _thr = 20
    fig7 = fig7.assign(
        y_lower=fig7["mean"] - fig7["mean_sd"],
        y_upper=fig7["mean"] + fig7["mean_sd"],
    )
    _base = alt.Chart(fig7).encode(
        x=alt.X("number_bc:Q", title="Number of samples / barcodes"),
        color=alt.Color("setting:N", title="Sequencing Method"),
    )
    _err = _base.mark_errorbar(size=5, ticks=True).encode(
        y=alt.Y("y_lower:Q", title="Depth (reads per ROI)").scale(type="log"),
        y2="y_upper:Q",
    )
    _mean_pts = _base.mark_circle(size=50).encode(
        y=alt.Y("mean:Q").scale(type="log"),
        tooltip=["number_bc", "setting", "mean", "mean_sd"],
    )
    _shape = (
        alt.when(alt.datum.min < _thr)
        .then(alt.value("triangle-down"))
        .otherwise(alt.value("triangle-up"))
    )
    _min_pts = _base.mark_point(filled=True, size=30, stroke="black").encode(
        y=alt.Y("min:Q").scale(type="log"),
        shape=_shape,
        tooltip=["number_bc", "setting", "min"],
    )
    _hline = (
        alt.Chart(pd.DataFrame({"y": [_thr]}))
        .mark_rule(strokeDash=[4, 4], color="#222222")
        .encode(y="y:Q")
    )

    mo.vstack(
        [
            mo.md(
                "## Figure 7 — multiplexing: DORAS vs WGS at a constant 4.32 Gb budget\n"
                "Reproduces the manuscript Figure 7 (`11_fig7_multiplexing.py`) with "
                "`presentation_model.simulate_two_phase` and the real sheared read lengths "
                "(barcode04). Coloured circles = mean depth; error bars = mean ± SD; "
                "triangles = minimum depth among barcode × ROI cells (up if ≥ 20×, down if "
                "< 20×); dashed line = 20×. DORAS = 3.0 Gb extension + 1.32 Gb AS query; "
                "WGS = 4.32 Gb."
            ),
            _err + _hline + _mean_pts + _min_pts,
        ]
    )
    return


if __name__ == "__main__":
    app.run()
