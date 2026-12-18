"""Stages 4-5, chemical hydrolysis part (docs/03_method.md, H1-H5).

    python run_hydrolysis.py

Needs data/digitised/fig6_degree_of_hydrolysis.csv (columns: polymer, time_min, degree_of_hydrolysis,
digitisation_pass), digitised from Fig. 6 of Mousa et al. 2023. Until that file exists the script stops
without writing results: it never substitutes assumed values.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from degkin import hydrolysis as H  # noqa: E402

DATA = ROOT / "data" / "digitised" / "fig6_degree_of_hydrolysis.csv"
OUT = ROOT / "results" / "hydrolysis"


def main():
    if not DATA.exists():
        print(f"{DATA.relative_to(ROOT)} not found: Fig. 6 has not been digitised yet, so no hydrolysis results.")
        return None
    dh = pd.read_csv(DATA)
    OUT.mkdir(parents=True, exist_ok=True)
    passes = []
    for p, g in dh.groupby("digitisation_pass"):
        passes.append(H.summarize(g.drop(columns="digitisation_pass")).assign(digitisation_pass=p))
    by_pass = pd.concat(passes, ignore_index=True)
    mean_dh = dh.groupby(["polymer", "time_min"], sort=False, as_index=False)["degree_of_hydrolysis"].mean()
    main_fit = H.summarize(mean_dh)
    spread = by_pass.groupby("polymer")["k_per_min"].agg(lambda s: s.max() / s.min() - 1).rename(
        "digitisation_rel_spread_k")
    main_fit = main_fit.merge(spread, on="polymer", how="left")
    by_pass.to_csv(OUT / "h_fits_by_digitisation_pass.csv", index=False)
    main_fit.to_csv(OUT / "h_rate_constants.csv", index=False)

    # point-wise apparent first-order constants: if X = 1 - exp(-k t) held, these would not depend on t
    pw = mean_dh.assign(k_apparent_per_min=-np.log(1 - mean_dh["degree_of_hydrolysis"]) / mean_dh["time_min"])
    ref = pw[pw.polymer == "PCL"].set_index("time_min")["k_apparent_per_min"]
    pw["ratio_to_PCL_same_time"] = pw["k_apparent_per_min"] / pw["time_min"].map(ref)
    # digitisation error of +/- 0.5 % points propagated to k (dk = dX / (t (1 - X)))
    pw["k_digitisation_halfwidth"] = 0.005 / (pw["time_min"] * (1 - pw["degree_of_hydrolysis"]))
    pw.to_csv(OUT / "h_pointwise_apparent_k.csv", index=False)

    # residuals of the single-k fit
    res = []
    for pol, g in mean_dh.groupby("polymer", sort=False):
        k = float(main_fit.loc[main_fit.polymer == pol, "k_per_min"].iloc[0])
        for _, r in g.iterrows():
            res.append(dict(polymer=pol, time_min=r.time_min, observed=r.degree_of_hydrolysis,
                            fitted=float(H.first_order(r.time_min, k)), residual=r.degree_of_hydrolysis - float(H.first_order(r.time_min, k))))
    pd.DataFrame(res).to_csv(OUT / "h_first_order_residuals.csv", index=False)

    # ranking at each time point (fastest first)
    rank = (mean_dh.sort_values(["time_min", "degree_of_hydrolysis"], ascending=[True, False])
            .groupby("time_min")["polymer"].apply(lambda s: " > ".join(s)).rename("order_fastest_first").reset_index())
    rank.to_csv(OUT / "h_ranking_by_time.csv", index=False)
    return main_fit


if __name__ == "__main__":
    res = main()
    if res is not None:
        print(res.round(4).to_string(index=False))
