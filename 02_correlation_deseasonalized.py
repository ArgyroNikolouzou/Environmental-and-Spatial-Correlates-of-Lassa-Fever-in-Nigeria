"""
02_correlation_deseasonalized.py -- raw and deseasonalized Spearman correlations.

For each of the 26 analysed predictors:
  rho_raw   Spearman rho between weekly predictor and weekly confirmed cases (N = 150)
  rho_anom  Spearman rho between harmonic-regression residuals of both series
            (intercept + K = 2 annual/semi-annual harmonics, 52-week period)
  95% CI    moving-block bootstrap (block 13 weeks, 2000 resamples) on rho_anom
  n_eff     Pyper & Peterman (1998) effective sample size, raw and anomaly series
Sensitivity analyses:
  harmonic order K in {1,2,3,4,6}, K = 2 with year effects, log(1+cases),
  and the fixed 20-LGA weather series (no compositional change between years).
Daylight duration is the negative-control exposure.

Input : derived/analysis_weekly_2023_2025.csv, derived/analysis_weekly_2023_2025_fixed.csv
Output: outputs/spearman_raw_anomaly.csv, outputs/anomaly_harmonic_sensitivity.csv,
        outputs/correlation_summary.txt
"""
import numpy as np
import pandas as pd

import config as C
from stats_utils import (load_analysis, predictor_columns, harmonic_residual, harmonic_design,
                         rho, moving_block_bootstrap_rho, n_eff_pyper_peterman, short)


def anomalies(df, col, K, extra=None):
    X = harmonic_design(df.week_number, K)
    if extra is not None:
        X = np.column_stack([X, extra])
    y = df[col].values.astype(float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def main():
    C.ensure_dirs()
    df = load_analysis()
    pred = predictor_columns(df)
    K = C.HARMONICS_PRIMARY
    y = df.confirmed_cases.values.astype(float)
    ya = anomalies(df, "confirmed_cases", K)
    clusters = pd.read_csv(C.OUTPUT_DIR / "multicollinearity_clusters.csv").set_index("parameter")

    rows = []
    for i, v in enumerate(pred):
        x = df[v].values.astype(float)
        xa = anomalies(df, v, K)
        lo, hi = moving_block_bootstrap_rho(xa, ya, seed=C.SEED_BOOTSTRAP + i)
        rows.append({"parameter": v, "rho_raw": rho(x, y), "rho_anom": rho(xa, ya),
                     "anom_ci_low": lo, "anom_ci_high": hi,
                     "n_eff_raw": n_eff_pyper_peterman(x, y),
                     "n_eff_anom": n_eff_pyper_peterman(xa, ya),
                     "cluster": int(clusters.loc[v, "cluster"]),
                     "medoid": bool(clusters.loc[v, "medoid"])})
    res = pd.DataFrame(rows)
    # fixed 20-LGA weather series: raw and anomaly coefficients for every predictor
    fx0 = load_analysis(fixed_set=True)
    yfx0, yafx0 = fx0.confirmed_cases.values.astype(float), anomalies(fx0, "confirmed_cases", K)
    res["rho_raw_fixed_set"] = [rho(fx0[v].values, yfx0) for v in res.parameter]
    res["rho_anom_fixed_set"] = [rho(anomalies(fx0, v, K), yafx0) for v in res.parameter]
    res = res.reindex(res.rho_raw.abs().sort_values(ascending=False).index)
    res.to_csv(C.OUTPUT_DIR / "spearman_raw_anomaly.csv", index=False)

    # Sensitivity of anomaly correlations
    key = list(C.LAG_VARIABLES) + ["relative_humidity_2m_mean (%)", C.NEGATIVE_CONTROL]
    fx = load_analysis(fixed_set=True)
    yearfx = np.column_stack([(df.year == 2024).astype(float), (df.year == 2025).astype(float)])
    sens = []
    for Kx in C.HARMONICS_SENSITIVITY:
        yak = anomalies(df, "confirmed_cases", Kx)
        sens.append({"specification": f"K={Kx}", **{short(v): rho(anomalies(df, v, Kx), yak) for v in key}})
    yak = anomalies(df, "confirmed_cases", K, yearfx)
    sens.append({"specification": "K=2 + year effects",
                 **{short(v): rho(anomalies(df, v, K, yearfx), yak) for v in key}})
    df_log = df.assign(log_cases=np.log1p(df.confirmed_cases))
    yak = anomalies(df_log, "log_cases", K)
    sens.append({"specification": "K=2, log(1+cases)", **{short(v): rho(anomalies(df, v, K), yak) for v in key}})
    yfx = fx.confirmed_cases.values.astype(float)
    sens.append({"specification": "Fixed 20-LGA weather, raw",
                 **{short(v): rho(fx[v].values, yfx) for v in key}})
    yafx = anomalies(fx, "confirmed_cases", K)
    sens.append({"specification": "Fixed 20-LGA weather, K=2",
                 **{short(v): rho(anomalies(fx, v, K), yafx) for v in key}})
    sens = pd.DataFrame(sens)
    sens.to_csv(C.OUTPUT_DIR / "anomaly_harmonic_sensitivity.csv", index=False)

    # Summary
    excl = res[(res.anom_ci_low > 0) | (res.anom_ci_high < 0)]
    control = res.set_index("parameter").loc[C.NEGATIVE_CONTROL]
    harm_r2 = {short(v): 1 - np.var(anomalies(df, v, K)) / np.var(df[v]) for v in key}
    lines = [
        f"N weeks = {len(df)}; harmonic order K = {K}",
        f"R^2 of harmonic fit to confirmed cases = {1 - np.var(ya) / np.var(y):.3f}",
        "R^2 of harmonic fit to key predictors: " + ", ".join(f"{k}={v:.3f}" for k, v in harm_r2.items()),
        f"Negative control (daylight): rho_raw = {control.rho_raw:.3f}, rho_anom = {control.rho_anom:.3f} "
        f"({control.anom_ci_low:.2f}, {control.anom_ci_high:.2f})",
        f"Variables with |rho_anom| > |rho_anom(daylight)| = {abs(control.rho_anom):.3f}: "
        + ", ".join(f"{short(r.parameter)} ({r.rho_anom:+.2f})" for r in res.itertuples()
                    if abs(r.rho_anom) > abs(control.rho_anom)),
        f"Anomaly 95% CI excluding zero ({len(excl)}): "
        + ", ".join(f"{short(r.parameter)} {r.rho_anom:+.2f} ({r.anom_ci_low:+.2f},{r.anom_ci_high:+.2f}); "
                    f"raw {r.rho_raw:+.2f}" for r in excl.itertuples()),
        "Fixed-set vs annual-set raw rho, |difference| > 0.01: " + ", ".join(
            f"{short(r.parameter)} {r.rho_raw:+.3f}->{r.rho_raw_fixed_set:+.3f}" for r in res.itertuples()
            if abs(r.rho_raw - r.rho_raw_fixed_set) > 0.01),
        f"n_eff raw: median {res.n_eff_raw.median():.1f}, range {res.n_eff_raw.min():.1f}-{res.n_eff_raw.max():.1f}",
        f"n_eff anomaly: median {res.n_eff_anom.median():.1f}, range {res.n_eff_anom.min():.1f}-{res.n_eff_anom.max():.1f}",
        "n_eff raw, lag-analysis predictors: " + ", ".join(
            f"{short(v)} {res.set_index('parameter').loc[v, 'n_eff_raw']:.1f}" for v in C.LAG_VARIABLES),
    ]
    (C.OUTPUT_DIR / "correlation_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(res.round(3).to_string(index=False))
    print(sens.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
