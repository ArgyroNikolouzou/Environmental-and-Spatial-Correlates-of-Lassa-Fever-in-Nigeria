"""
03_lag_sensitivity.py -- 0-8 week lag profiles for five key predictors.

Raw series: Spearman rho between confirmed cases in week t and the predictor in
week t-k (k = 0..8), on the continuous 2023-2025 weekly sequence (lags cross
year boundaries). N falls with k because the first k weeks of 2023 have no
lagged predictor value in the analysis table (2022 is not part of it).

Null model: 999 Fourier phase-randomized surrogates of each predictor
(Theiler et al. 1992). They keep the amplitude spectrum - hence the size of the
seasonal cycle and the autocorrelation - but draw every phase, including the
phase of the annual harmonic, at random. The null therefore represents a
predictor with the same seasonal amplitude but arbitrary seasonal timing.
Pointwise 2.5-97.5% envelopes and a global (studentized maximum over the nine
lags) 95% envelope are reported; only the global envelope controls the
family-wise error across lags (Myllymaki et al. 2017).

Deseasonalized series: the same lag profile on harmonic anomalies (K = 2) of
both series, with moving-block bootstrap 95% intervals.

Input : derived/analysis_weekly_2023_2025.csv
Output: outputs/lag_sensitivity_table.csv, outputs/lag_global_tests.csv,
        outputs/figures/fig3_lag_null_band.png
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import config as C
from stats_utils import (load_analysis, harmonic_design, rho, phase_randomize,
                         moving_block_bootstrap_rho)


def resid(v, X, fit_mask):
    """Harmonic residuals; coefficients estimated on the weeks with case data
    (same 150 weeks as 02_correlation_deseasonalized.py), applied to all weeks."""
    m = ~np.isnan(v) & fit_mask
    beta, *_ = np.linalg.lstsq(X[m], v[m], rcond=None)
    m = ~np.isnan(v)
    out = np.full_like(v, np.nan)
    out[m] = v[m] - X[m] @ beta
    return out


def lag_rho(x, y, k):
    xs = pd.Series(x).shift(k).values
    m = ~np.isnan(xs) & ~np.isnan(y)
    return rho(xs[m], y[m]), int(m.sum()), xs, m


def main():
    C.ensure_dirs()
    df = load_analysis(cases_only=False)          # 156 weeks; cases missing for 2025 w47-52
    y = df.confirmed_cases.values.astype(float)
    X = harmonic_design(df.week_number, C.HARMONICS_PRIMARY)
    fit_mask = ~np.isnan(y)
    ya = resid(y, X, fit_mask)
    lags = range(C.MAX_LAG + 1)
    rng = np.random.default_rng(C.SEED_SURROGATE)

    rows, glob = [], []
    for vi, (col, label) in enumerate(C.LAG_VARIABLES.items()):
        x = df[col].values.astype(float)
        xa = resid(x, X, fit_mask)
        obs = np.array([lag_rho(x, y, k)[0] for k in lags])
        S = np.empty((C.N_SURROGATES, len(lags)))
        for s in range(C.N_SURROGATES):
            xs = phase_randomize(x, rng)
            S[s] = [lag_rho(xs, y, k)[0] for k in lags]
        m, sd = S.mean(0), S.std(0, ddof=1)
        T = np.max(np.abs(S - m) / sd, axis=1)
        c = np.percentile(T, 95)
        Tobs = np.max(np.abs(obs - m) / sd)
        p_global = (np.sum(T >= Tobs) + 1) / (C.N_SURROGATES + 1)
        lo_pw, hi_pw = np.percentile(S, 2.5, axis=0), np.percentile(S, 97.5, axis=0)
        for k in lags:
            r, n, _, _ = lag_rho(x, y, k)
            ra, na, xas, ma = lag_rho(xa, ya, k)
            ci = moving_block_bootstrap_rho(xas[ma], ya[ma], seed=C.SEED_BOOTSTRAP + 100 * vi + k)
            rows.append({"variable": label, "column": col, "lag_weeks": k, "N": n,
                         "rho_raw": r, "null_pointwise_low": lo_pw[k], "null_pointwise_high": hi_pw[k],
                         "outside_pointwise": bool(r < lo_pw[k] or r > hi_pw[k]),
                         "null_global_low": m[k] - c * sd[k], "null_global_high": m[k] + c * sd[k],
                         "outside_global": bool(abs(r - m[k]) / sd[k] > c),
                         "rho_anom": ra, "anom_ci_low": ci[0], "anom_ci_high": ci[1]})
        glob.append({"variable": label, "T_obs": Tobs, "T_crit_95": c, "p_global": p_global,
                     "lags_outside_pointwise": ";".join(str(k) for k in lags if obs[k] < lo_pw[k] or obs[k] > hi_pw[k])})
    tab = pd.DataFrame(rows)
    gl = pd.DataFrame(glob)

    # Negative control: deseasonalized daylight duration, same lag procedure
    dla = resid(df[C.NEGATIVE_CONTROL].values.astype(float), X, fit_mask)
    ctrl = np.array([lag_rho(dla, ya, k)[0] for k in lags])
    pd.DataFrame({"lag_weeks": list(lags), "rho_anom_daylight": ctrl}).to_csv(
        C.OUTPUT_DIR / "lag_negative_control.csv", index=False)

    # Sensitivity of deseasonalized lag profiles to harmonic order and LGA set
    sens = []
    for fixed in (False, True):
        d2 = load_analysis(fixed_set=fixed, cases_only=False)
        y2 = d2.confirmed_cases.values.astype(float)
        fm2 = ~np.isnan(y2)
        for Kx in C.HARMONICS_SENSITIVITY:
            X2 = harmonic_design(d2.week_number, Kx)
            y2a = resid(y2, X2, fm2)
            for col in list(C.LAG_VARIABLES) + [C.NEGATIVE_CONTROL]:
                x2a = resid(d2[col].values.astype(float), X2, fm2)
                for k in lags:
                    sens.append({"weather_set": "fixed 20 LGAs" if fixed else "annual sets",
                                 "K": Kx, "column": col, "lag_weeks": k,
                                 "rho_anom": lag_rho(x2a, y2a, k)[0]})
    pd.DataFrame(sens).to_csv(C.OUTPUT_DIR / "lag_anomaly_sensitivity.csv", index=False)
    print("negative control (deseasonalized daylight) by lag:", np.round(ctrl, 3))
    tab.to_csv(C.OUTPUT_DIR / "lag_sensitivity_table.csv", index=False)
    gl.to_csv(C.OUTPUT_DIR / "lag_global_tests.csv", index=False)
    print(tab.pivot(index="variable", columns="lag_weeks", values="rho_raw").round(3).to_string())
    print(tab.pivot(index="variable", columns="lag_weeks", values="rho_anom").round(3).to_string())
    print(gl.round(4).to_string(index=False))
    print("pointwise excursions:", int(tab.outside_pointwise.sum()), "of", len(tab),
          "; global excursions:", int(tab.outside_global.sum()))
    print("N by lag:", tab.groupby("lag_weeks").N.first().to_dict())

    # Figure
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.2), sharey=True)
    for ax, (label, sub) in zip(axes.ravel(), tab.groupby("variable", sort=False)):
        k = sub.lag_weeks.values
        ax.fill_between(k, sub.null_global_low, sub.null_global_high, color="0.88", label="95% global null envelope")
        ax.fill_between(k, sub.null_pointwise_low, sub.null_pointwise_high, color="0.72", label="95% pointwise null band")
        ax.plot(k, sub.rho_raw, "o-", color="#b2182b", ms=4, label="observed (raw)")
        out = sub[sub.outside_pointwise]
        ax.plot(out.lag_weeks, out.rho_raw, "o", mfc="none", mec="k", ms=10, label="outside pointwise band")
        ax.plot(k, sub.rho_anom, "s--", color="#2166ac", ms=3.5, label="deseasonalized")
        ax.plot(k, ctrl, ":", color="0.25", lw=1.4, label="deseasonalized daylight (negative control)")
        ax.axhline(0, color="0.5", lw=0.6)
        g = gl.set_index("variable").loc[label]
        ax.set_title(f"{label}  (global p = {g.p_global:.2f})", fontsize=9.5)
        ax.set_xticks(range(C.MAX_LAG + 1))
    ax = axes.ravel()[-1]
    ax.axis("off")
    h, l = axes.ravel()[0].get_legend_handles_labels()
    ax.legend(h, l, loc="upper left", fontsize=8.5, frameon=False)
    n_by_lag = tab.groupby("lag_weeks").N.first()
    ax.text(0.02, 0.35, "Valid weekly pairs by lag:\n" + "\n".join(f"  lag {k}: N = {n}" for k, n in n_by_lag.items()),
            fontsize=8, family="monospace", va="top", transform=ax.transAxes)
    for a in axes[1]:
        a.set_xlabel("Lag (weeks)")
    for a in axes[:, 0]:
        a.set_ylabel("Spearman's rho")
    fig.tight_layout()
    fig.savefig(C.FIG_DIR / "fig3_lag_null_band.png", dpi=250)
    plt.close(fig)


if __name__ == "__main__":
    main()
