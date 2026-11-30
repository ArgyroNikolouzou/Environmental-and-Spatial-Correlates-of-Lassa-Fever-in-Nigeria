"""
04_population_normalization.py -- population-normalized confirmed-case rates.

Numerator: state-level annual confirmed cases from the study workbook (names
harmonized by 00_build_datasets.py). Denominator: 2023 state population
projections in the same workbook, held fixed. Exact (Garwood) Poisson 95%
intervals on the numerator.

Two rates are reported:
  cumulative 2023-2025 rate per 100,000 (2025 = state totals as compiled; see
      derived/reconciliation_state_vs_national.csv for their completeness), and
  mean annual rate 2023-2024 per 100,000 (two calendar years), which does not
      depend on the 2025 state-level cut-off.

Input : derived/state_year_cases_clean.csv
Output: outputs/incidence_normalized.csv (four states), outputs/incidence_all_states.csv
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2

import config as C


def garwood(k, alpha=0.05):
    lo = 0.0 if k == 0 else chi2.ppf(alpha / 2, 2 * k) / 2
    hi = chi2.ppf(1 - alpha / 2, 2 * k + 2) / 2
    return lo, hi


def main():
    C.ensure_dirs()
    sc = pd.read_csv(C.DERIVED_DIR / "state_year_cases_clean.csv")
    rows = []
    for r in sc.itertuples():
        k = int(r.cases_2023_2025)
        lo, hi = garwood(k)
        k2 = int(r.cases_2023 + r.cases_2024)
        lo2, hi2 = garwood(k2)
        rows.append({"state": r.state, "population_2023": int(r.population),
                     "cases_2023": r.cases_2023, "cases_2024": r.cases_2024, "cases_2025": r.cases_2025,
                     "cases_2023_2025": k,
                     "rate_cum_per100k": k / r.population * 1e5,
                     "rate_cum_ci_low": lo / r.population * 1e5, "rate_cum_ci_high": hi / r.population * 1e5,
                     "rate_annual_2023_2024_per100k": k2 / 2 / r.population * 1e5,
                     "rate_annual_ci_low": lo2 / 2 / r.population * 1e5,
                     "rate_annual_ci_high": hi2 / 2 / r.population * 1e5})
    allst = pd.DataFrame(rows).sort_values("rate_cum_per100k", ascending=False).reset_index(drop=True)
    allst["rank_by_rate"] = np.arange(1, len(allst) + 1)
    allst.to_csv(C.OUTPUT_DIR / "incidence_all_states.csv", index=False)
    four = allst[allst.state.isin(C.HIGH_BURDEN_STATES)]
    four.to_csv(C.OUTPUT_DIR / "incidence_normalized.csv", index=False)
    pd.set_option("display.width", 200)
    print(four.round(2).to_string(index=False))
    print(allst.head(8)[["state", "cases_2023_2025", "rate_cum_per100k", "rate_annual_2023_2024_per100k"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
