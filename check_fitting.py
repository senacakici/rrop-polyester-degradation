"""Code checks on simulated curves with known parameters (Stage 5). These are tests of the code, not results.

    python tests/check_fitting.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from degkin import biodeg as B  # noqa: E402
from degkin import hydrolysis as H  # noqa: E402


def design():
    """The sampling design of Table 2 (same series and days), values replaced by simulated ones."""
    return pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")


def simulate(d, dmax, k, sd=0.0, rng=None):
    ii = d["inoculum"].map({x: i for i, x in enumerate(B.INOCULA)}).to_numpy()
    ip = d["polymer"].map({x: i for i, x in enumerate(B.POLYMERS)}).to_numpy()
    y = dmax[ii] * (1 - np.exp(-k[ii, ip] * d["day"].to_numpy(float)))
    if sd:
        y = y + rng.normal(0, sd, len(y))
    return d.assign(biodegradation_mean_pct=y)


def main():
    out = {}
    d = design()
    dmax = np.array([66.0, 64.0])
    k = np.array([[0.030, 0.05, 0.028, 0.006], [0.018, 0.020, 0.014, 0.005]])

    # 1. noise-free recovery, joint model
    sim = simulate(d, dmax, k)
    m = B.FirstOrder(sim)
    th, ss = m.fit()
    dm, kk = m.unpack(th)
    out["recovery_max_rel_error_k"] = float(np.max(np.abs(kk / k - 1)))
    out["recovery_max_abs_error_dmax"] = float(np.max(np.abs(dm - dmax)))
    assert out["recovery_max_rel_error_k"] < 1e-4 and out["recovery_max_abs_error_dmax"] < 1e-3, out

    # 2. coverage of the 95 % profile interval for r(PMe-MDO) in the river sub-model, noise SD 10
    rng = np.random.default_rng(20261218)
    true_log_r = np.log(k[0, 3] / k[0, 0])
    hits, n_sim = 0, 200
    for _ in range(n_sim):
        s = simulate(d, dmax, k, sd=10.0, rng=rng)
        mr = B.FirstOrder(s, inocula=["river water"])
        thr, ssr = mr.fit()
        j = mr.names.index("log r PMe-MDO | river water")
        lo, hi = mr.profile_ci(thr, ssr, j)
        hits += lo <= true_log_r <= hi
    out["coverage_rMe_river_sd10"] = hits / n_sim

    # 3. lack-of-fit test is calibrated: its p-values under the true model are not concentrated near 0
    ps = []
    for _ in range(200):
        s = simulate(d, dmax, k, sd=10.0, rng=rng)
        mm = B.FirstOrder(s)
        tt, _ = mm.fit()
        ps.append(B.lack_of_fit(mm, tt, len(tt))["p"])
    out["lof_false_positive_rate"] = float(np.mean(np.array(ps) < 0.05))

    # 4. hydrolysis fits recover known parameters, noise-free
    t = np.array([10.0, 30.0, 300.0])
    f1 = H.fit_first_order(t, H.first_order(t, 0.012))
    fp = H.fit_plateau(t, H.plateau_first_order(t, 0.6, 0.05))
    out["hydrolysis_k_rel_error"] = abs(f1["k_per_min"] / 0.012 - 1)
    out["plateau_xeq_abs_error"] = abs(fp["xeq"] - 0.6)
    out["plateau_k_rel_error"] = abs(fp["k_per_min"] / 0.05 - 1)
    assert out["hydrolysis_k_rel_error"] < 1e-6 and out["plateau_xeq_abs_error"] < 1e-4, out

    # 5. time-to-level on a known series
    toy = pd.DataFrame(dict(inoculum="river water", polymer="PCL", bio_replicate=1, day=[28, 56, 84],
                            biodegradation_mean_pct=[30, 59, 61], biodegradation_sd_pct=[5, 5, 5]))
    tl = B.time_to_level(toy).iloc[0]
    assert (tl["lower_day"], tl["upper_day"]) == (56, 84)
    out["time_to_level_check"] = "56-84 d as expected"
    return out


if __name__ == "__main__":
    res = main()
    for k_, v in res.items():
        print(f"{k_}: {v}")
