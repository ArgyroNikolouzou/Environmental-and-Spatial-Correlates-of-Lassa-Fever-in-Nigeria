# Data and code — Lassa fever multi-layer GIS study (revision 3)

Everything in the statistical part of the manuscript (every number, Tables 1, 3, 4
and 5, and Figures 1, 2, 3 and 5) is produced by the scripts in this folder from the
raw files in `lassa-gis-nigeria_dataset_of_cases_and_environmental_drivers-main/`.
No data are downloaded, entered by hand or imputed. The state maps (Figure 4) and the
contextual maps (Figures 6–7) are produced interactively in ArcGIS Pro; see
`CARTOGRAPHY.md`.

## Quick start

```bash
pip install -r requirements.txt      # pinned versions used for the reported results
python run_all.py                     # ~2 minutes; writes derived/ and outputs/
```

All random steps use fixed seeds (`config.py`), so a re-run reproduces every value
exactly with the pinned package versions.

## Folder layout

| Path | Content |
|---|---|
| `lassa-gis-nigeria_dataset_…-main/` | Raw data as deposited (not modified) |
| `config.py` | Paths, settings, seeds, LGA sets, documented cleaning maps |
| `stats_utils.py` | Shared statistical functions |
| `nigeria_state_adjacency.py` | Original queen-contiguity list and the corrected list (5 edges) |
| `00_build_datasets.py` | Builds all cleaned tables in `derived/` and verifies them |
| `01_multicollinearity.py` | VIF (with intercept) and medoid clustering, 26 variables |
| `02_correlation_deseasonalized.py` | Raw/deseasonalized Spearman ρ, block bootstrap, n_eff, sensitivity |
| `03_lag_sensitivity.py` | 0–8 week lags, phase-randomized pointwise and global envelopes, Figure 3 |
| `04_population_normalization.py` | Rates per 100,000 with Garwood intervals (4 states and all 37) |
| `05_spatial_autocorrelation.py` | Moran's I and Gi* (raw, Empirical Bayes), two-sided p, FDR, Figure 5 |
| `06_figures.py` | Figure 1 (workflow) and Figure 2 (weekly z-scores) |
| `run_all.py` | Runs 00–06 in order |
| `derived/` | Cleaned tables + `build_log.txt` (every check and correction) |
| `outputs/` | Result tables (CSV/TXT) and `figures/` |

## Raw inputs used

* `Lassa_population_NBS2023_FCT.xlsx` — sheet `Nigeria Lassa ` (national weekly
  suspected/confirmed cases and deaths, 2020–2025, 2025 to week 46); sheet
  `Data from NCDC` (LGA table of ≥10-case LGAs, state-level annual confirmed cases,
  2023 state population); sheet `Open meteo data` (weekly means for 25 Open-Meteo points).
  This is the workbook that earlier script versions referred to as `Cases Lassa.xlsx`.
* `Open Meteo Nigeria/<LGA>-open-meteo.xlsx` — daily Open-Meteo downloads (only the
  header rows are read, to record grid coordinates). `Weekly.py` converts all of them to
  the `<LGA>-weekly.xlsx` files; re-running it reproduces the deposited weekly files exactly.
* `weekly cases and weather parameters.xlsx` — the original analysis file; it is used
  only to verify that the rebuilt weekly series reproduce it (max difference ≈ 7×10⁻¹²).

## Data corrections applied (all in code, all logged in `derived/build_log.txt`)

* State-name spellings harmonized: `kaduna`→`Kaduna` (the 15 Kaduna cases of 2024 were
  previously lost), `Fct`/`FCT Abuja`→`FCT`, `Nassarawa`→`Nasarawa`.
* States absent from the state table in a year are set to 0 and flagged
  (`absent_from_table_years`); Abia, Akwa Ibom, Borno, Ekiti, Katsina, Kebbi, Kwara, Osun,
  Sokoto and Zamfara are absent in all three years.
* Uzo Uwani weather point: state corrected from Ebonyi to Enugu.
* Weather points: coordinates taken from the Open-Meteo file headers; the LGAs each point
  represents (Akure South→Akure North; Esan Central→Esan West/North East/South East;
  Etsako West→Etsako Central) are documented in `derived/lga_weather_points.csv`.

## Known data limitations (not correctable from the deposited files)

* The state-level totals sum to 81.7 %, 91.2 % and 65.7 % of the national weekly
  confirmed cases for 2023, 2024 and 2025 (weeks 1–46)
  (`derived/reconciliation_state_vs_national.csv`). The source report of each state
  total is not recorded in the workbook.
* No Open-Meteo series exists for Akure North, Esan West, Esan North East and Etsako
  Central; they are represented by neighbouring points.
* Case data for 2025 end at epidemiological week 46.
* The population block in the workbook carries a year label of 2020 (it belongs to the
  religion columns); the population column holds the 2023 projections used in the paper.

## Changes from the previous code version

* `Cases Lassa.xlsx` (missing) replaced by the deposited workbook.
* Script 01 now uses the 26 analysed variables and selects medoids (the previous version
  used 29 variables and an outcome-based selection, giving 10 clusters).
* Deseasonalization, block bootstrap, n_eff, surrogate envelopes, Garwood intervals,
  Empirical-Bayes rates, two-sided p-values, FDR control, the corrected adjacency and
  Figures 1–3 and 5 are now scripted (previously absent).
* Spatial p-values: esda's `p_sim` is a folded one-sided value with a tie problem for
  zero-valued neighbourhoods; two-sided p-values with ties in both tails are now
  computed from the stored permutation distributions (99,999 permutations, fixed seeds).
* The obsolete flowchart script (which stated "Ondo, Edo as significant Gi* hotspots")
  was removed; `Weekly.py` now processes every LGA file.
