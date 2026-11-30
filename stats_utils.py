"""
stats_utils.py -- statistical helpers shared by the analysis scripts.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

import config as C


def load_analysis(fixed_set=False, cases_only=True):
    name = "analysis_weekly_2023_2025_fixed.csv" if fixed_set else "analysis_weekly_2023_2025.csv"
    df = pd.read_csv(C.DERIVED_DIR / name).sort_values(["year", "week_number"]).reset_index(drop=True)
    if cases_only:
        df = df[df.confirmed_cases.notna()].reset_index(drop=True)
    return df


def predictor_columns(df):
    skip = {"year", "week_number", "n_lga", "suspected_cases", "confirmed_cases", "deaths"}
    return [c for c in df.columns if c not in skip and c not in C.EXCLUDED_VARS]


def harmonic_design(week_number, K):
    """Intercept + K pairs of sine/cosine terms with a 52-week fundamental period."""
    t = (np.asarray(week_number, dtype=float) - 1.0) / 52.0
    cols = [np.ones_like(t)]
    for k in range(1, K + 1):
        cols += [np.sin(2 * np.pi * k * t), np.cos(2 * np.pi * k * t)]
    return np.column_stack(cols)


def harmonic_residual(y, week_number, K):
    X = harmonic_design(week_number, K)
    y = np.asarray(y, dtype=float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def rho(x, y):
    return float(spearmanr(x, y)[0])


def moving_block_bootstrap_rho(x, y, n_boot=C.N_BOOT, block=C.BLOCK_LEN, seed=C.SEED_BOOTSTRAP):
    """Percentile 95% interval for Spearman's rho, resampling overlapping blocks of
    consecutive weeks jointly for x and y (Kunsch 1989)."""
    rng = np.random.default_rng(seed)
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    starts = np.arange(n - block + 1)
    nblocks = int(np.ceil(n / block))
    out = np.empty(n_boot)
    for b in range(n_boot):
        s = rng.choice(starts, nblocks, replace=True)
        idx = (s[:, None] + np.arange(block)[None, :]).ravel()[:n]
        out[b] = spearmanr(x[idx], y[idx])[0]
    return np.percentile(out, [2.5, 97.5])


def _acf(z, j):
    z = z - z.mean()
    return float(np.sum(z[:-j] * z[j:]) / np.sum(z * z))


def n_eff_pyper_peterman(x, y):
    """Pyper & Peterman (1998) effective sample size, computed on ranks with the
    conventional maximum lag N/5."""
    rx, ry = rankdata(x), rankdata(y)
    n = len(rx)
    s = sum(((n - j) / n) * _acf(rx, j) * _acf(ry, j) for j in range(1, n // 5 + 1))
    return 1.0 / (1.0 / n + (2.0 / n) * s)


def phase_randomize(x, rng):
    """Fourier phase-randomized surrogate (Theiler et al. 1992): same amplitude
    spectrum (hence same autocorrelation), all phases drawn uniformly at random."""
    x = np.asarray(x, float)
    n = len(x)
    F = np.fft.rfft(x - x.mean())
    ph = rng.uniform(0, 2 * np.pi, len(F))
    ph[0] = 0.0
    if n % 2 == 0:
        ph[-1] = 0.0
    return np.fft.irfft(np.abs(F) * np.exp(1j * ph), n) + x.mean()


def two_sided_perm_p(obs, sims):
    """Two-sided permutation p-value with ties counted in both tails:
    p = min(1, 2 * min(#{sim >= obs}+1, #{sim <= obs}+1) / (R+1))."""
    sims = np.asarray(sims)
    R = sims.shape[-1]
    ge = (sims >= obs - 1e-12).sum(axis=-1)
    le = (sims <= obs + 1e-12).sum(axis=-1)
    return np.minimum(1.0, 2.0 * (np.minimum(ge, le) + 1.0) / (R + 1.0))


def benjamini_hochberg(p, alpha=0.05):
    """Benjamini-Hochberg step-up; returns (reject mask, per-rank critical values)."""
    p = np.asarray(p)
    n = len(p)
    order = np.argsort(p)
    crit = alpha * np.arange(1, n + 1) / n
    passed = np.where(p[order] <= crit)[0]
    reject = np.zeros(n, dtype=bool)
    if len(passed):
        reject[order[: passed.max() + 1]] = True
    crit_by_unit = np.empty(n)
    crit_by_unit[order] = crit
    return reject, crit_by_unit


def short(v):
    """Short label for a variable column name."""
    return v.split(" (")[0]
