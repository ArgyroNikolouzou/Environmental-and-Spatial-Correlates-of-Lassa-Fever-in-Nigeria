"""
05_spatial_autocorrelation.py -- Global Moran's I and local Getis-Ord Gi* on
cumulative 2023-2025 state-level confirmed cases (36 states + FCT).

Weights : first-order queen contiguity from nigeria_state_adjacency.py.
          Primary = corrected list (85 edges); sensitivity = original list (84 edges).
Moran's I: row-standardized weights; (a) raw cumulative counts, (b) Empirical-Bayes
          standardized rates (Assuncao & Reis 1999; esda.moran.Moran_Rate).
Gi*     : binary weights, focal unit included (star=True); (a) raw counts,
          (b) Empirical-Bayes smoothed rates (esda.smoothing.Empirical_Bayes),
          which are non-negative as Gi* requires.
Inference: 99,999 conditional permutations with fixed seeds. Two-sided
          pseudo p-values are computed from the stored permutation
          distributions with ties counted in both tails:
              p = min(1, 2*(min(#{sim>=obs}, #{sim<=obs}) + 1)/(R + 1)).
          (esda's own p_sim is a folded ONE-sided value and, for units whose
          observed statistic equals the minimum attainable value - e.g. a
          zero-case state with zero-case neighbours - it counts the ties on
          the wrong side and returns 1/(R+1).)
          Local tests: Benjamini-Hochberg FDR at 0.05 over the 37 units
          (as recommended for LISA by Caldas de Castro & Singer 2006).

Input : derived/state_year_cases_clean.csv
Output: outputs/global_morans_i.csv, outputs/getis_ord_results.csv,
        outputs/figures/fig5_getis_ord_fdr.png
"""
import numpy as np
import pandas as pd
import libpysal
from esda.moran import Moran, Moran_Rate
from esda.getisord import G_Local
from esda.smoothing import Empirical_Bayes
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import config as C
from stats_utils import two_sided_perm_p, benjamini_hochberg
from nigeria_state_adjacency import adjacency, corrected_adjacency, check_symmetry, n_edges


def weights(adj, states, transform):
    w = libpysal.weights.W({s: adj[s] for s in states}, silence_warnings=True)
    w.transform = transform
    return w


def main():
    C.ensure_dirs()
    sc = pd.read_csv(C.DERIVED_DIR / "state_year_cases_clean.csv").set_index("state").loc[C.ALL_STATES]
    states = list(sc.index)
    y = sc.cases_2023_2025.values.astype(float)
    pop = sc.population.values.astype(float)
    eb_smoothed = np.asarray(Empirical_Bayes(y, pop).r).ravel() * 1e5

    structures = {"corrected": corrected_adjacency(), "original": adjacency}
    glob_rows, local_rows = [], []
    for sname, adj in structures.items():
        assert not check_symmetry(adj)
        wr = weights(adj, states, "r")
        np.random.seed(C.SEED_SPATIAL)
        m_raw = Moran(y, wr, permutations=C.N_PERM_SPATIAL)
        np.random.seed(C.SEED_SPATIAL)
        m_eb = Moran_Rate(y, pop, wr, adjusted=True, permutations=C.N_PERM_SPATIAL)
        for label, m in (("raw counts", m_raw), ("EB-standardized rates", m_eb)):
            glob_rows.append({"weights": sname, "edges": n_edges(adj), "variable": label,
                              "I": m.I, "E_I": m.EI, "z_sim": m.z_sim,
                              "p_two_sided": float(two_sided_perm_p(m.I, m.sim)),
                              "p_one_sided_esda": m.p_sim, "permutations": C.N_PERM_SPATIAL})
        for label, v in (("raw counts", y), ("EB-smoothed rates", eb_smoothed)):
            wb = weights(adj, states, "B")
            g = G_Local(v, wb, transform="B", permutations=C.N_PERM_SPATIAL, star=True,
                        seed=C.SEED_SPATIAL, keep_simulations=True)
            p2 = np.array([two_sided_perm_p(g.Gs[i], g.rGs[i]) for i in range(len(states))])
            rej, crit = benjamini_hochberg(p2)
            for i, s in enumerate(states):
                local_rows.append({"weights": sname, "variable": label, "state": s,
                                   "value": v[i], "cumulative_cases": y[i], "Gi_star_z": g.Zs[i],
                                   "p_two_sided": p2[i], "p_one_sided_esda": g.p_sim[i],
                                   "bh_critical": crit[i], "fdr_significant": bool(rej[i])})
    gl = pd.DataFrame(glob_rows)
    lo = pd.DataFrame(local_rows)
    gl.to_csv(C.OUTPUT_DIR / "global_morans_i.csv", index=False)
    lo.to_csv(C.OUTPUT_DIR / "getis_ord_results.csv", index=False)
    pd.set_option("display.width", 200)
    print(gl.round(4).to_string(index=False))
    for (sname, label), sub in lo.groupby(["weights", "variable"], sort=False):
        sub = sub.sort_values("p_two_sided")
        print(f"\n[{sname} / {label}] p<0.05 uncorrected: {int((sub.p_two_sided < 0.05).sum())}; "
              f"FDR-significant: {sub[sub.fdr_significant].state.tolist()}")
        print(sub.head(8)[["state", "cumulative_cases", "Gi_star_z", "p_two_sided", "p_one_sided_esda",
                           "bh_critical"]].round(4).to_string(index=False))

    # Figure 5: primary analysis (corrected weights, raw counts)
    sub = lo[(lo.weights == "corrected") & (lo.variable == "raw counts")].sort_values("p_two_sided").head(14)
    sub = sub.iloc[::-1]
    fig, ax = plt.subplots(figsize=(8.6, 5.6))
    colors = ["#b2182b" if z > 0 else "#4d7fa6" for z in sub.Gi_star_z]
    ax.barh(sub.state, -np.log10(sub.p_two_sided), color=colors, edgecolor="k", lw=0.5)
    for yy, r in enumerate(sub.itertuples()):
        ax.text(-np.log10(r.p_two_sided) + 0.02, yy, f"{int(r.cumulative_cases)} cases, z={r.Gi_star_z:+.2f}",
                va="center", fontsize=8, color="0.25")
    first_crit = 0.05 / len(C.ALL_STATES)
    ax.axvline(-np.log10(first_crit), color="k", lw=1.6,
               label=f"smallest BH critical value (p = {first_crit:.4f})")
    ax.axvline(-np.log10(0.05), color="0.5", ls=":", lw=1.2, label="uncorrected p = 0.05")
    ax.set_xlabel(r"$-\log_{10}$(two-sided permutation pseudo $p$)")
    ax.set_xlim(0, max(3.2, -np.log10(first_crit) + 0.4))
    ax.set_title(r"Local Getis-Ord $G_i^*$, cumulative confirmed cases 2023-2025" "\n"
                 r"red = positive $G_i^*$, blue = negative $G_i^*$; 99,999 permutations", fontsize=10)
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(C.FIG_DIR / "fig5_getis_ord_fdr.png", dpi=250)
    plt.close(fig)


if __name__ == "__main__":
    main()
