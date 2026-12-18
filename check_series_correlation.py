"""Code check: coverage of the pooled-fit profile interval when replicate series differ (Stage 5).

Points from one replicate series share one inoculum batch, so they are not independent. Here each simulated
series gets its own random shift in log k (between-series SD sigma_b), as the data suggest, and the 95 %
profile interval for the PMe-MDO/PCL ratio from the pooled river-water fit is checked for coverage.
Simulated data test the method only; they are not results.

    python tests/check_series_correlation.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from degkin import biodeg as B  # noqa: E402


def main(n_sim=200, seed=20261218):
    d = pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")
    d = d[d.inoculum == "river water"].reset_index(drop=True)
    dmax = 67.0
    k = {"PCL": 0.027, "PMDO-DB 10%": 0.058, "PMDO-DB 18%": 0.027, "PMe-MDO": 0.006}
    true_log_r = np.log(k["PMe-MDO"] / k["PCL"])
    rng = np.random.default_rng(seed)
    out = {}
    for sigma_b in (0.0, 0.3, 0.6):
        hits = 0
        for _ in range(n_sim):
            shift = {key: rng.normal(0, sigma_b) for key in d.groupby(["polymer", "bio_replicate"]).groups}
            kk = np.array([k[p] * np.exp(shift[(p, r)]) for p, r in zip(d.polymer, d.bio_replicate)])
            y = dmax * (1 - np.exp(-kk * d.day.to_numpy(float))) + rng.normal(0, 6.0, len(d))
            s = d.assign(biodegradation_mean_pct=y)
            m = B.FirstOrder(s, inocula=["river water"])
            th, ss = m.fit()
            j = m.names.index("log r PMe-MDO | river water")
            lo, hi = m.profile_ci(th, ss, j)
            hits += lo <= true_log_r <= hi
        out[f"coverage_sigma_b_{sigma_b}"] = hits / n_sim
    return out


if __name__ == "__main__":
    res = main()
    (ROOT / "results" / "validation").mkdir(parents=True, exist_ok=True)
    (ROOT / "results" / "validation" / "series_correlation_coverage.json").write_text(json.dumps(res, indent=2))
    print(res)
