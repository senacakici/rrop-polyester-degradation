"""Chemical hydrolysis (KOH in THF/methanol) kinetics, following docs/03_method.md H2-H5.

Input: degree of hydrolysis X (fraction, 0-1) at times t (min) per polymer, digitised from Fig. 6 of
Mousa et al. 2023. Nothing in this module supplies data; it only fits what it is given.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, stats

SAPONIFICATION_CEILING = 0.10  # KOH per ester group in the test (data/inspection/hydrolysis_stoichiometry.csv)


def first_order(t, k):
    return 1.0 - np.exp(-k * np.asarray(t, float))


def plateau_first_order(t, xeq, k):
    return xeq * (1.0 - np.exp(-k * np.asarray(t, float)))


def fit_first_order(t, x) -> dict:
    """Least-squares k' for X = 1 - exp(-k' t); 95 % profile interval with an F-based threshold."""
    t = np.asarray(t, float)
    x = np.asarray(x, float)
    ss = lambda lk: float(np.sum((x - first_order(t, np.exp(lk))) ** 2))
    grid = np.linspace(-14, 4, 1801)
    lk0 = grid[np.argmin([ss(g) for g in grid])]
    r = optimize.minimize_scalar(ss, bounds=(max(-14, lk0 - 0.02), min(4, lk0 + 0.02)), method="bounded",
                                 options=dict(xatol=1e-10))
    lk, ssmin = float(r.x), float(r.fun)
    n = len(t)
    if n < 2 or ssmin <= 0:
        lo, hi = lk, lk
    else:
        thr = ssmin * (1 + stats.f.ppf(0.95, 1, n - 1) / (n - 1))
        f = lambda v: ss(v) - thr
        lo = optimize.brentq(f, -14, lk) if f(-14) > 0 else -np.inf
        hi = optimize.brentq(f, lk, 4) if f(4) > 0 else np.inf
    return dict(k_per_min=np.exp(lk), k_low=np.exp(lo), k_high=np.exp(hi), ss=ssmin, n=n,
                rmse=np.sqrt(ssmin / n), half_life_min=np.log(2) / np.exp(lk))


def fit_plateau(t, x) -> dict:
    """Sensitivity fit X = Xeq (1 - exp(-k' t)); with three points it has one degree of freedom."""
    t = np.asarray(t, float)
    x = np.asarray(x, float)
    best = None
    for lk0 in np.linspace(-10, 2, 25):
        r = optimize.least_squares(lambda p: x - plateau_first_order(t, p[0], np.exp(p[1])),
                                   [max(x.max(), 1e-3), lk0], bounds=([0, -14], [1.0, 4]))
        if best is None or r.cost < best.cost:
            best = r
    return dict(xeq=best.x[0], k_per_min=np.exp(best.x[1]), ss=2 * best.cost, n=len(t), df=len(t) - 2)


def summarize(dh: pd.DataFrame, reference: str = "PCL") -> pd.DataFrame:
    """dh: columns polymer, time_min, degree_of_hydrolysis (fraction). One row per polymer."""
    rows = []
    for pol, g in dh.groupby("polymer", sort=False):
        g = g.sort_values("time_min")
        f1 = fit_first_order(g["time_min"], g["degree_of_hydrolysis"])
        fp = fit_plateau(g["time_min"], g["degree_of_hydrolysis"])
        rows.append(dict(polymer=pol, n_points=len(g), max_X=g["degree_of_hydrolysis"].max(),
                         exceeds_saponification_ceiling=bool(g["degree_of_hydrolysis"].max() > SAPONIFICATION_CEILING),
                         k_per_min=f1["k_per_min"], k_low=f1["k_low"], k_high=f1["k_high"], rmse=f1["rmse"],
                         half_life_min=f1["half_life_min"], plateau_xeq=fp["xeq"], plateau_k_per_min=fp["k_per_min"]))
    out = pd.DataFrame(rows)
    if reference in set(out["polymer"]):
        kref = float(out.loc[out["polymer"] == reference, "k_per_min"].iloc[0])
        out["ratio_to_" + reference] = out["k_per_min"] / kref
    return out
