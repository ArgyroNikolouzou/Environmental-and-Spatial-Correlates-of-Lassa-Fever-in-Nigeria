"""
00_build_datasets.py -- builds every analysis table from the raw deposited
files and documents each cleaning step. Run this first.

Inputs (all in the deposited data folder):
  Lassa_population_NBS2023_FCT.xlsx  sheets "Nigeria Lassa " (weekly national
      cases), "Data from NCDC" (LGA- and state-level annual confirmed cases,
      state population), "Open meteo data" (weekly LGA weather, 25 points)
  Open Meteo Nigeria/<LGA>-open-meteo.xlsx  (daily Open-Meteo downloads; only
      the header rows are read here, to record the grid coordinates)
  weekly cases and weather parameters.xlsx  (original analysis file; used only
      to verify that the rebuilt series reproduce it exactly)

Outputs (derived/):
  weekly_national_cases.csv          national weekly suspected/confirmed/deaths, 2020-2025
  weekly_weather_annual_sets.csv     weekly weather, mean over the annual LGA sets (primary)
  weekly_weather_fixed_set.csv       weekly weather, mean over a fixed 20-LGA set (sensitivity)
  analysis_weekly_2023_2025.csv      primary analysis table (cases + weather)
  analysis_weekly_2023_2025_fixed.csv  sensitivity analysis table
  lga_cases_clean.csv                LGA x year confirmed cases (>=10 table), names harmonized
  lga_weather_points.csv             weather points, coordinates, years used, what they represent
  state_year_cases_clean.csv         37 states x year, names harmonized, absent = 0 (flagged)
  state_population_2023.csv          population denominators, names harmonized
  state_case_classes.csv             fixed cartographic class per state and year
  reconciliation_state_vs_national.csv  state-table totals vs national weekly totals
  build_log.txt                      every check and correction applied
"""
import re
import numpy as np
import pandas as pd
import config as C

LOG = []


def log(msg):
    print(msg)
    LOG.append(msg)


def read_national_weekly():
    s = pd.read_excel(C.WORKBOOK, sheet_name="Nigeria Lassa ", usecols=range(7))
    s = s.dropna(subset=["epi_year"]).copy()
    s["epi_year"] = s["epi_year"].astype(int)
    s["epi_week"] = s["epi_week"].astype(int)
    # check that NCDC epidemiological weeks coincide with ISO weeks
    iso = pd.to_datetime(s["week_start_date"]).dt.isocalendar()
    mism = int(((iso.week.values != s.epi_week.values) | (iso.year.values != s.epi_year.values)).sum())
    log(f"[national] {len(s)} weekly records {s.epi_year.min()}-{s.epi_year.max()}; "
        f"epi-week vs ISO-week mismatches: {mism}")
    return s


def read_lga_weather():
    om = pd.read_excel(C.WORKBOOK, sheet_name="Open meteo data")
    om = om.dropna(subset=["LGA"]).copy()            # drop the 'Total' footer row
    om["year"] = om["year"].astype(int)
    om["week_number"] = om["week_number"].astype(int)
    log(f"[weather] {om.LGA.nunique()} LGA weather points, years {om.year.min()}-{om.year.max()}")
    return om


def weekly_mean_over(om, sets_by_year):
    wcols = [c for c in om.columns if c not in ("state", "LGA", "year", "week_number",
                                                  "start_date", "end_date")]
    parts = []
    for y, lgas in sets_by_year.items():
        sub = om[(om.year == y) & (om.LGA.isin(lgas))]
        found = sorted(sub.LGA.unique())
        missing = sorted(set(lgas) - set(found))
        if missing:
            raise RuntimeError(f"weather missing for {missing} in {y}")
        g = sub.groupby("week_number")[wcols].mean().reset_index()
        g.insert(0, "year", y)
        g.insert(2, "n_lga", len(found))
        parts.append(g)
    return pd.concat(parts, ignore_index=True)


def verify_against_original(rebuilt):
    orig = pd.read_excel(C.WEEKLY_ANALYSIS_FILE)
    orig = orig.loc[:, ~orig.columns.str.startswith("Unnamed")]
    orig = orig[orig.year.isin(C.STUDY_YEARS)]
    m = rebuilt.merge(orig, on=["year", "week_number"], suffixes=("", "_orig"))
    wcols = [c for c in rebuilt.columns if c not in ("year", "week_number", "n_lga")]
    maxdiff = max(float(np.nanmax(np.abs(m[c] - m[c + "_orig"]))) for c in wcols)
    log(f"[verify] rebuilt annual-set weather vs deposited analysis file: "
        f"{len(m)} weeks, max |difference| = {maxdiff:.2e}")
    if maxdiff > 1e-9:
        raise RuntimeError("rebuilt weather series does not reproduce the deposited file")
    # cases in the original file
    oc = orig.dropna(subset=["confirmed_cases"])
    return oc[["year", "week_number", "confirmed_cases"]]


def harmonize_state(s):
    s = str(s).strip()
    return C.STATE_NAME_FIX.get(s, s)


def read_ncdc_sheet():
    return pd.read_excel(C.WORKBOOK, sheet_name="Data from NCDC", header=None)


def lga_cases(raw):
    b = raw.iloc[2:, 0:4].copy()
    b.columns = ["year", "state", "lga", "confirmed_cases"]
    b = b.dropna(subset=["state"])
    b = b[pd.to_numeric(b["year"], errors="coerce").notna()].copy()
    b["year"] = b["year"].astype(int)
    b["state"] = b["state"].map(harmonize_state)
    b["confirmed_cases"] = pd.to_numeric(b["confirmed_cases"])
    return b


def state_cases(raw):
    b = raw.iloc[2:, 9:12].copy()
    b.columns = ["year", "state_raw", "confirmed_cases"]
    b = b.dropna(subset=["state_raw"])
    b = b[pd.to_numeric(b["year"], errors="coerce").notna()].copy()
    b["year"] = b["year"].astype(int)
    b["confirmed_cases"] = pd.to_numeric(b["confirmed_cases"])
    b["state"] = b["state_raw"].map(harmonize_state)
    changed = b[b.state != b.state_raw.astype(str).str.strip()]
    for _, r in changed.drop_duplicates(["state_raw", "state"]).iterrows():
        log(f"[state names] case table: '{r.state_raw}' -> '{r.state}'")
    dup = b[b.year.isin(C.STUDY_YEARS)].groupby(["year", "state"]).size()
    dup = dup[dup > 1]
    if len(dup):
        log(f"[state names] duplicate state-year rows after harmonization (summed): {dup.to_dict()}")
    unknown = sorted(set(b.state) - set(C.ALL_STATES))
    if unknown:
        raise RuntimeError(f"unrecognized state names: {unknown}")
    p = b[b.year.isin(C.STUDY_YEARS)].pivot_table(index="state", columns="year",
                                                  values="confirmed_cases", aggfunc="sum")
    full = p.reindex(C.ALL_STATES)
    absent = full.isna()
    out = full.fillna(0).astype(int)
    out.columns = [f"cases_{y}" for y in out.columns]
    out["cases_2023_2025"] = out.sum(axis=1)
    out["absent_from_table_years"] = [
        ";".join(str(y) for y in C.STUDY_YEARS if absent.loc[s, y]) for s in out.index]
    never = [s for s in out.index if out.loc[s, "absent_from_table_years"] == "2023;2024;2025"]
    log(f"[state cases] states absent from the state table in all study years (set to 0): {never}")
    return out.reset_index().rename(columns={"index": "state"})


def state_population(raw):
    p = raw.iloc[2:, 22:29].copy()
    p.columns = ["label_year", "state_raw", "dominant_religion", "islam_pct",
                 "christianity_pct", "others_pct", "population"]
    p = p.dropna(subset=["state_raw"]).copy()
    p["state"] = p["state_raw"].map(harmonize_state)
    for _, r in p[p.state != p.state_raw].iterrows():
        log(f"[state names] population table: '{r.state_raw}' -> '{r.state}'")
    p["population"] = pd.to_numeric(p["population"])
    if sorted(p.state) != C.ALL_STATES:
        raise RuntimeError("population table does not cover the 37 units")
    log("[population] note: the workbook labels this block 'year 2020' (column refers to the "
        "religion data); the population column is the 2023 projection used in the manuscript")
    log(f"[population] total of 37 units = {int(p.population.sum()):,}")
    return p[["state", "population"]].sort_values("state").reset_index(drop=True)


def weather_points(om):
    rows = []
    files = {f.name.replace("-open-meteo.xlsx", "").replace("-", " ").lower(): f
             for f in C.METEO_DIR.glob("*-open-meteo.xlsx")}
    for lga in sorted(om.LGA.unique()):
        f = files[lga.lower()]
        h = pd.read_excel(f, header=None, nrows=2)
        lat, lon, elev = float(h.iloc[1, 0]), float(h.iloc[1, 1]), float(h.iloc[1, 2])
        state = om.loc[om.LGA == lga, "state"].iloc[0]
        if lga in C.WEATHER_POINT_STATE_FIX and state != C.WEATHER_POINT_STATE_FIX[lga]:
            log(f"[weather points] state for {lga} corrected: '{state}' -> '{C.WEATHER_POINT_STATE_FIX[lga]}'")
            state = C.WEATHER_POINT_STATE_FIX[lga]
        used = [str(y) for y, s in C.LGA_SETS_ANNUAL.items() if lga in s]
        rows.append({"weather_point": lga, "state": state, "latitude": lat, "longitude": lon,
                     "elevation_m": elev, "years_used": ";".join(used) if used else "none (2023-2025)",
                     "represents_case_lgas": C.WEATHER_POINT_REPRESENTS.get(lga, lga)})
    df = pd.DataFrame(rows)
    return df


def classify(n):
    for lo, hi, lab in C.CASE_CLASSES:
        if lo <= n <= hi:
            return lab


def main():
    C.ensure_dirs()
    nat = read_national_weekly()
    nat.to_csv(C.DERIVED_DIR / "weekly_national_cases.csv", index=False)

    om = read_lga_weather()
    annual = weekly_mean_over(om, C.LGA_SETS_ANNUAL)
    orig_cases = verify_against_original(annual)
    fixed = weekly_mean_over(om, {y: C.LGA_SET_FIXED for y in C.STUDY_YEARS})
    annual.to_csv(C.DERIVED_DIR / "weekly_weather_annual_sets.csv", index=False)
    fixed.to_csv(C.DERIVED_DIR / "weekly_weather_fixed_set.csv", index=False)
    log(f"[weather] annual sets: " + ", ".join(f"{y}: {len(s)} LGAs" for y, s in C.LGA_SETS_ANNUAL.items())
        + f"; fixed set: {len(C.LGA_SET_FIXED)} LGAs")

    cases = nat[nat.epi_year.isin(C.STUDY_YEARS)][
        ["epi_year", "epi_week", "suspected_cases", "confirmed_cases", "deaths"]].rename(
        columns={"epi_year": "year", "epi_week": "week_number"})
    for name, w in (("analysis_weekly_2023_2025.csv", annual),
                    ("analysis_weekly_2023_2025_fixed.csv", fixed)):
        a = w.merge(cases, on=["year", "week_number"], how="left").sort_values(["year", "week_number"])
        a.to_csv(C.DERIVED_DIR / name, index=False)
    chk = cases.merge(orig_cases, on=["year", "week_number"], suffixes=("", "_orig"))
    log(f"[verify] national weekly cases vs original analysis file: "
        f"{int((chk.confirmed_cases != chk.confirmed_cases_orig).sum())} mismatches in {len(chk)} weeks")

    raw = read_ncdc_sheet()
    lc = lga_cases(raw)
    lc.to_csv(C.DERIVED_DIR / "lga_cases_clean.csv", index=False)
    wp = weather_points(om)
    wp.to_csv(C.DERIVED_DIR / "lga_weather_points.csv", index=False)

    # LGAs meeting the >=10 criterion per year vs weather points used
    for y in C.STUDY_YEARS:
        crit = sorted(lc[lc.year == y].lga)
        log(f"[LGA criterion] {y}: {len(crit)} LGAs with >=10 cases; weather averaged over "
            f"{len(C.LGA_SETS_ANNUAL[y])} points")

    sc = state_cases(raw)
    pop = state_population(raw)
    sc = sc.merge(pop, on="state", how="left")
    sc.to_csv(C.DERIVED_DIR / "state_year_cases_clean.csv", index=False)
    pop.to_csv(C.DERIVED_DIR / "state_population_2023.csv", index=False)

    cls = sc[["state"]].copy()
    for y in C.STUDY_YEARS:
        cls[f"class_{y}"] = sc[f"cases_{y}"].map(classify)
    cls.to_csv(C.DERIVED_DIR / "state_case_classes.csv", index=False)

    rec = []
    for y in C.STUDY_YEARS:
        g = nat[nat.epi_year == y]
        rec.append({"year": y, "weeks_in_national_series": len(g),
                    "national_confirmed": int(g.confirmed_cases.sum()),
                    "state_table_sum": int(sc[f"cases_{y}"].sum()),
                    "states_with_cases": int((sc[f"cases_{y}"] > 0).sum())})
    rec = pd.DataFrame(rec)
    rec["state_table_share"] = (rec.state_table_sum / rec.national_confirmed).round(3)
    rec.to_csv(C.DERIVED_DIR / "reconciliation_state_vs_national.csv", index=False)
    log("[reconciliation]\n" + rec.to_string(index=False))

    # share of annual national cases in weeks 47-52 (complete years)
    for y in (2023, 2024):
        g = nat[nat.epi_year == y]
        late = g[g.epi_week >= 47].confirmed_cases.sum()
        log(f"[truncation] {y}: weeks 47-52 = {int(late)} of {int(g.confirmed_cases.sum())} "
            f"({late / g.confirmed_cases.sum():.1%}); weeks 1-46 = {int(g[g.epi_week <= 46].confirmed_cases.sum())}")

    (C.DERIVED_DIR / "build_log.txt").write_text("\n".join(LOG) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
