"""
06_figures.py -- Figure 1 (workflow) and Figure 2 (weekly z-scores).

Figure 2: weekly national confirmed cases and the weekly weather series
(mean over the annual LGA sets). Each series is z-scored once over the whole
2023-2025 period (cases: 150 weeks; weather: 156 weeks), so the scale is
common to the three years of a row. The y-axis covers the full range of all
plotted values (no clipping).

Input : derived/analysis_weekly_2023_2025.csv
Output: outputs/figures/fig1_workflow.pdf, outputs/figures/fig2_weekly_zscores.png
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

import config as C
from stats_utils import load_analysis

ROWS = [("rain_sum (mm)", "Mean daily rainfall (mm/day)"),
        ("precipitation_hours (h)", "Mean daily precipitation hours (h/day)"),
        ("relative_humidity_2m_mean (%)", "Mean relative humidity (%)"),
        ("daylight_duration (s)", "Daylight duration (s) -\ncalendar-only benchmark")]


def fig2():
    df = load_analysis(cases_only=False)
    z = lambda s: (s - s.mean()) / s.std(ddof=1)
    df["z_cases"] = z(df.confirmed_cases)
    for col, _ in ROWS:
        df["z_" + col] = z(df[col])
    zc = ["z_cases"] + ["z_" + c for c, _ in ROWS]
    lo, hi = np.nanmin(df[zc].values), np.nanmax(df[zc].values)
    fig, axes = plt.subplots(len(ROWS), 3, figsize=(13, 11.5), sharex=True, sharey=True)
    letters = iter("abcdefghijkl")
    for i, (col, lab) in enumerate(ROWS):
        for j, yr in enumerate(C.STUDY_YEARS):
            ax = axes[i, j]
            d = df[df.year == yr]
            ax.plot(d.week_number, d["z_" + col], color="#2166ac", lw=1.4, label=lab.split(" -")[0].split("\n")[0])
            ax.plot(d.week_number, d.z_cases, color="#b2182b", lw=1.4, label="Confirmed cases")
            ax.axhline(0, color="0.8", lw=0.6)
            ax.set_ylim(lo - 0.2, hi + 0.2)
            ax.set_xlim(1, 52)
            ax.text(0.90, 0.10, f"({next(letters)})", transform=ax.transAxes, fontsize=9,
                    fontweight="bold", va="top",
                    bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
            if i == 0:
                ax.set_title(f"{yr}" + (" (cases: weeks 1-46)" if yr == 2025 else ""), fontsize=10)
            if j == 0:
                ax.set_ylabel(lab + "\nz-score", fontsize=8.5)
            if j == 2:
                ax.legend(fontsize=7, loc="upper right")
            if i == len(ROWS) - 1:
                ax.set_xlabel("Epidemiological week")
    fig.tight_layout()
    fig.savefig(C.FIG_DIR / "fig2_weekly_zscores.png", dpi=250)
    plt.close(fig)


BOXES = [
    ("1  Data acquisition", "NCDC weekly surveillance (2023-2025;\n2025 to week 46); state and LGA tables\n"
     "Open-Meteo daily weather (25 points;\n20 used for 2023-2025)\nCHIRPS rainfall, DEM, lithology, land use\n"
     "NPC 2023 population (37 units)"),
    ("2  Preprocessing", "ISO-week aggregation of daily weather\nAnnual LGA sets (15/20/13) and a fixed\n"
     "20-LGA set (sensitivity)\nExclusion of circular, categorical and\nduplicate variables (29 -> 26)\n"
     "State-name harmonization; state vs\nnational reconciliation"),
    ("3  Temporal analysis", "Raw and deseasonalized Spearman rho\n(harmonic K = 2; K = 1-6 sensitivity)\n"
     "Daylight duration as negative control\nBlock bootstrap; effective N\n"
     "Redundancy screen (VIF; medoids, 9 clusters)\n0-8 week lags vs phase-randomized null\n(pointwise and global envelopes)"),
    ("4  Spatial analysis", "Fixed-class state choropleths\nRates per 100,000 with Poisson intervals\n"
     "Global Moran's I and local Gi*\n(two adjacency structures)\nRaw counts and Empirical-Bayes rates\n"
     "Two-sided permutation p; FDR over 37 units"),
    ("5  Contextual overlays", "Land use, lithology, elevation and\nannual rainfall around the recurrent\n"
     "high-burden states\n(descriptive, not tested)"),
    ("6  Synthesis", "Dry-season pattern (Dec-Mar)\nSame-week weather signal not separable\n"
     "from seasonality\nRecurrent high reported burden in four\nstates; no local cluster after FDR\n"
     "Basis for panel-based modelling"),
]


def fig1():
    fig, ax = plt.subplots(figsize=(12, 6.4))
    ax.axis("off")
    pos = [(0.01, 0.52), (0.34, 0.52), (0.67, 0.52), (0.67, 0.02), (0.34, 0.02), (0.01, 0.02)]
    colors = ["#d1e5f0", "#d1e5f0", "#fddbc7", "#fddbc7", "#e0e0e0", "#d9f0d3"]
    w, h = 0.31, 0.45
    for (title, body), (x, y), col in zip(BOXES, pos, colors):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008", fc=col, ec="0.3", lw=1))
        ax.text(x + 0.012, y + h - 0.03, title, fontsize=11, fontweight="bold", va="top",
                    bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
        ax.text(x + 0.012, y + h - 0.10, body, fontsize=8.6, va="top", linespacing=1.35)
    arrows = [((0.32, 0.745), (0.34, 0.745)), ((0.65, 0.745), (0.67, 0.745)),
              ((0.825, 0.52), (0.825, 0.47)), ((0.67, 0.245), (0.65, 0.245)), ((0.34, 0.245), (0.32, 0.245))]
    for a, b in arrows:
        ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="-|>", lw=1.6, color="0.2"))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    fig.savefig(C.FIG_DIR / "fig1_workflow.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    C.ensure_dirs()
    fig1()
    fig2()
