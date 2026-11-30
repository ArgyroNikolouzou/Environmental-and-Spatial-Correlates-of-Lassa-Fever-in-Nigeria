"""
01_multicollinearity.py -- redundancy screen of the 26 analysed predictors.

  1. Variance inflation factors (statsmodels; design matrix includes an intercept).
  2. Average-linkage hierarchical clustering on d_ij = 1 - |Spearman rho_ij|,
     cut at d = 0.20.
  3. Cluster representative = medoid (smallest mean dissimilarity to the
     other members). The outcome is NOT used in the selection.

Input : derived/analysis_weekly_2023_2025.csv (from 00_build_datasets.py)
Output: outputs/vif_results.csv, outputs/multicollinearity_clusters.csv,
        outputs/reduced_variable_set.csv
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from statsmodels.stats.outliers_influence import variance_inflation_factor

import config as C
from stats_utils import load_analysis, predictor_columns

CUT = 0.20


def main():
    C.ensure_dirs()
    df = load_analysis()
    pred = predictor_columns(df)
    X = df[pred]
    print(f"{len(df)} weeks, {len(pred)} predictors")

    Xc = sm.add_constant(X).values
    vif = pd.DataFrame({"parameter": pred,
                        "VIF": [variance_inflation_factor(Xc, i + 1) for i in range(len(pred))]})
    vif = vif.sort_values("VIF", ascending=False)
    vif.to_csv(C.OUTPUT_DIR / "vif_results.csv", index=False)
    print(f"VIF > 10: {(vif.VIF > 10).sum()} of {len(vif)}; median VIF = {vif.VIF.median():.0f}; "
          f"lowest = {vif.iloc[-1].parameter} ({vif.iloc[-1].VIF:.1f})")

    corr = X.corr(method="spearman").abs()
    D = 1 - corr.values
    np.fill_diagonal(D, 0)
    D = (D + D.T) / 2
    Z = linkage(squareform(D, checks=False), method="average")
    cl = pd.Series(fcluster(Z, t=CUT, criterion="distance"), index=pred, name="cluster")

    rows = []
    for c in sorted(cl.unique()):
        members = cl[cl == c].index.tolist()
        sub = 1 - corr.loc[members, members]
        medoid = sub.mean().idxmin() if len(members) > 1 else members[0]
        for m in members:
            rows.append({"parameter": m, "cluster": c, "n_members": len(members),
                         "medoid": m == medoid,
                         "min_abs_rho_within": round(float(corr.loc[members, members].values.min()), 3)})
    tab = pd.DataFrame(rows)
    tab.to_csv(C.OUTPUT_DIR / "multicollinearity_clusters.csv", index=False)
    tab[tab.medoid].to_csv(C.OUTPUT_DIR / "reduced_variable_set.csv", index=False)
    print(f"{cl.nunique()} clusters; sizes: {sorted(tab.groupby('cluster').size().tolist(), reverse=True)}")
    print(tab[tab.medoid][["cluster", "parameter", "n_members"]].to_string(index=False))


if __name__ == "__main__":
    main()
