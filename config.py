"""
config.py -- shared paths, constants and data-cleaning maps used by every
analysis script. Nothing in this file is data; it only records choices.

All inputs are the files deposited in the data folder below. No external
data are downloaded by any script.
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "lassa-gis-nigeria_dataset_of_cases_and_environmental_drivers-main"
METEO_DIR = DATA_DIR / "Open Meteo Nigeria"
WORKBOOK = DATA_DIR / "Lassa_population_NBS2023_FCT.xlsx"          # cases, LGA/state tables, population, weather
WEEKLY_ANALYSIS_FILE = DATA_DIR / "weekly cases and weather parameters.xlsx"  # original analysis file (kept for verification)
DERIVED_DIR = HERE / "derived"       # cleaned tables written by 00_build_datasets.py
OUTPUT_DIR = HERE / "outputs"        # results, tables and figures written by 01-07
FIG_DIR = OUTPUT_DIR / "figures"

STUDY_YEARS = [2023, 2024, 2025]
LAST_CASE_WEEK_2025 = 46             # last epidemiological week with case data in 2025

# Fixed random seeds (every stochastic step is seeded explicitly)
SEED_BOOTSTRAP = 20231
SEED_SURROGATE = 20232
SEED_SPATIAL = 20233

# Resampling settings
N_BOOT = 2000                # moving-block bootstrap resamples
BLOCK_LEN = 13               # weeks (one quarter-year)
N_SURROGATES = 999           # phase-randomized surrogates for the lag analysis
MAX_LAG = 8                  # weeks
N_PERM_SPATIAL = 99_999      # conditional permutations for Moran's I / Gi*
HARMONICS_PRIMARY = 2        # annual + semi-annual harmonic terms
HARMONICS_SENSITIVITY = [1, 2, 3, 4, 6]

# LGA sets whose Open-Meteo series were averaged to build the weekly weather
# series in "weekly cases and weather parameters.xlsx". These are the sets
# listed in the data-repository README; 00_build_datasets.py verifies that
# averaging them reproduces the deposited weekly series to machine precision.
# Names follow the Open-Meteo files ("Akoko" = Akoko South West point).
LGA_SETS_ANNUAL = {
    2023: ["Owo", "Akure South", "Akoko", "Ose", "Etsako West", "Esan Central",
           "Owan West", "Kirfi", "Toro", "Bauchi", "Jalingo", "Bali",
           "Abakaliki", "Makurdi", "Idah"],
    2024: ["Owo", "Akure South", "Akoko", "Ose", "Etsako West", "Esan Central",
           "Owan West", "Toro", "Kirfi", "Bauchi", "Tafawa Balewa", "Ganjuwa",
           "Bali", "Jalingo", "Ardo Kola", "Gassol", "Makurdi", "Abakaliki",
           "Idah", "Uzo Uwani"],
    2025: ["Owo", "Akure South", "Akoko", "Ose", "Kirfi", "Toro", "Bauchi",
           "Tafawa Balewa", "Etsako West", "Esan Central", "Jalingo", "Bali",
           "Ardo Kola"],
}
# Fixed set used for the sensitivity analysis: the union of the three annual
# sets, held constant across all study years (removes compositional change).
LGA_SET_FIXED = sorted(set().union(*LGA_SETS_ANNUAL.values()))

# Which case-reporting LGAs each weather point represents (from the notes in
# lga-coordinates.xlsx of the data repository). Used only for documentation.
WEATHER_POINT_REPRESENTS = {
    "Akure South": "Akure South; Akure North",
    "Esan Central": "Esan Central; Esan West; Esan North East; Esan South East",
    "Etsako West": "Etsako West; Etsako Central",
    "Akoko": "Akoko South West",
}

# Variables excluded before analysis (circular, categorical, duplicate)
EXCLUDED_VARS = ["wind_direction_10m_dominant (°)", "weather_code (wmo code)",
                 "precipitation_sum (mm)"]
NEGATIVE_CONTROL = "daylight_duration (s)"
LAG_VARIABLES = {
    "relative_humidity_2m_min (%)": "Rel. humidity (min)",
    "precipitation_hours (h)": "Precipitation hours",
    "rain_sum (mm)": "Rain sum",
    "temperature_2m_max (°C)": "Air temperature (max)",
    "soil_moisture_0_to_100cm_mean (m³/m³)": "Soil moisture",
}

# State-name harmonization (spelling variants found in the workbook)
STATE_NAME_FIX = {
    "kaduna": "Kaduna", "Fct": "FCT", "FCT Abuja": "FCT",
    "Nassarawa": "Nasarawa", "Teraba": "Taraba",
}
ALL_STATES = sorted([
    "Abia", "Adamawa", "Akwa Ibom", "Anambra", "Bauchi", "Bayelsa", "Benue",
    "Borno", "Cross River", "Delta", "Ebonyi", "Edo", "Ekiti", "Enugu", "FCT",
    "Gombe", "Imo", "Jigawa", "Kaduna", "Kano", "Katsina", "Kebbi", "Kogi",
    "Kwara", "Lagos", "Nasarawa", "Niger", "Ogun", "Ondo", "Osun", "Oyo",
    "Plateau", "Rivers", "Sokoto", "Taraba", "Yobe", "Zamfara"])
# State recorded for a weather point in the workbook that is wrong
# (Uzo Uwani LGA is in Enugu State; Table 1 of the manuscript is correct)
WEATHER_POINT_STATE_FIX = {"Uzo Uwani": "Enugu"}
HIGH_BURDEN_STATES = ["Ondo", "Edo", "Taraba", "Bauchi"]

# Fixed cartographic classes for state case counts (upper bounds inclusive)
CASE_CLASSES = [(0, 0, "0"), (1, 10, "1-10"), (11, 40, "11-40"),
                (41, 80, "41-80"), (81, 10**9, ">80")]


def ensure_dirs():
    for d in (DERIVED_DIR, OUTPUT_DIR, FIG_DIR):
        d.mkdir(parents=True, exist_ok=True)
