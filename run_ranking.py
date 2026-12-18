"""Stage 4-5: do chemical hydrolysis and biodegradation rank the polymers the same way?

Inputs, all written by earlier scripts:
- results/hydrolysis/h_pointwise_apparent_k.csv: degree of hydrolysis from Fig. 6, mean of the two digitisation passes.
- data/raw/mousa2023_table2_biodegradation.csv: mean of the two biological replicates at days 28 and 56.
- results/biodegradation/b5_river_rate_constants.csv: river-water apparent k (first-order, exploratory).

Kendall tau is descriptive only: with four polymers no p-value is meaningful.

Writes results/ranking_metrics_values.csv and results/ranking_hydrolysis_vs_biodegradation.csv.

    python run_ranking.py
"""
from pathlib import Path

import pandas as pd
from scipy.stats import kendalltau

ROOT = Path(__file__).resolve().parent
POLYMERS = ["PCL", "PMDO-DB 10%", "PMDO-DB 18%", "PMe-MDO"]


def metric_values():
    cols = {}
    h = pd.read_csv(ROOT / "results" / "hydrolysis" / "h_pointwise_apparent_k.csv")
    for t in (10, 30, 300):
        s = h[h.time_min == t].set_index("polymer").degree_of_hydrolysis
        cols[f"hydrolysis DH at {t} min"] = s
    b = pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")
    b = b[b.polymer.isin(POLYMERS)]
    for inoc in ("river water", "activated sludge"):
        for day in (28, 56):
            s = b[(b.inoculum == inoc) & (b.day == day)].groupby("polymer").biodegradation_mean_pct.mean()
            cols[f"biodegradation {inoc} day {day} (mean of 2 replicates)"] = s
    k = pd.read_csv(ROOT / "results" / "biodegradation" / "b5_river_rate_constants.csv").set_index("polymer")
    cols["biodegradation river apparent k (first-order, exploratory)"] = k.apparent_k_per_day
    return pd.DataFrame(cols).loc[POLYMERS].round(4)


def main():
    v = metric_values()
    ref = v["hydrolysis DH at 10 min"]
    rows = []
    for m in v.columns:
        s = v[m]
        tau = kendalltau(ref, s).statistic
        rows.append({
            "metric": m,
            "order_fastest_first": " > ".join(s.sort_values(ascending=False).index),
            "kendall_tau_vs_hydrolysis_10min": round(float(tau), 2),
            "PMeMDO_slowest": bool(s.idxmin() == "PMe-MDO"),
        })
    out = ROOT / "results"
    v.rename_axis("polymer").to_csv(out / "ranking_metrics_values.csv")
    pd.DataFrame(rows).to_csv(out / "ranking_hydrolysis_vs_biodegradation.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
