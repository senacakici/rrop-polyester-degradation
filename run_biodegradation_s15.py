"""Stage 5: what the digitised Fig. S15 curves add to the Table 2 analysis.

    python run_biodegradation_s15.py      (after run_digitise.py and run_biodegradation.py)

1. Onset (time to 10 %) and time to 60 %, as intervals between sampling days, from Table 2 plus the S15
   points at days that Table 2 does not report (7, 14, 21, 42, and 112/140 for PMe-MDO).
2. Concavity check. Any first-order curve D(t) = Dmax(1 - exp(-kt)) is concave and passes through the
   origin, so D(14)/D(28) >= 0.5 and D(7)/D(14) >= 0.5. A clearly smaller ratio means the curve speeds up
   after a slow start (lag), which a first-order model cannot describe. No model is fitted here.
3. River water: residuals of the first-order fit (b5) at the early S15 days.
Writes results/biodegradation/s15_*.csv.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results" / "biodegradation"
DIG_ERR = 1.0  # % points; S15 readout error where the curve is visible (median 0.3, see s15_readout_vs_table2.csv)


def combined():
    t2 = pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")
    t2 = t2.rename(columns={"biodegradation_mean_pct": "pct"})[["inoculum", "polymer", "bio_replicate", "day", "pct"]]
    t2["source"] = "Table 2"
    s15 = pd.read_csv(ROOT / "data" / "digitised" / "s15_biodegradation_digitised.csv")
    s15 = s15.rename(columns={"biodegradation_pct": "pct"})[["inoculum", "polymer", "bio_replicate", "day", "pct"]]
    s15["source"] = "Fig. S15 (digitised)"
    s15 = s15.merge(t2[["inoculum", "polymer", "bio_replicate", "day"]], how="left", indicator=True)
    s15 = s15[s15["_merge"] == "left_only"].drop(columns="_merge")
    zero = t2[["inoculum", "polymer", "bio_replicate"]].drop_duplicates().assign(day=0, pct=0.0, source="start")
    return pd.concat([zero, t2, s15]).sort_values(["inoculum", "polymer", "bio_replicate", "day"]).reset_index(drop=True)


def crossing(g, level):
    hit = g[g.pct >= level]
    if hit.empty:
        return f"not reached by day {int(g.day.max())}", np.nan, np.nan
    j = hit.index[0]
    prev = g.loc[:j].iloc[-2]
    return f"{int(prev.day)}-{int(g.loc[j, 'day'])} d", prev.day, g.loc[j, "day"]


def main():
    df = combined()
    rows = []
    for (inoc, pol, rep), g in df.groupby(["inoculum", "polymer", "bio_replicate"], sort=False):
        g = g.reset_index(drop=True)
        t10, a10, b10 = crossing(g, 10)
        t60, a60, b60 = crossing(g, 60)
        t60_tab, _, _ = crossing(g[g.source != "Fig. S15 (digitised)"].reset_index(drop=True), 60)
        v = dict(zip(g.day, g.pct))
        r1 = v.get(14, np.nan) / v.get(28, np.nan) if v.get(28, 0) > 0 else np.nan
        r0 = v.get(7, np.nan) / v.get(14, np.nan) if v.get(14, 0) and v.get(14, 0) > 0 else np.nan
        # ratio is below 0.5 beyond digitisation error if D14 + err < 0.5 (D28 - err)
        sig = bool(np.isfinite(r1) and v[14] + DIG_ERR < 0.5 * (v[28] - DIG_ERR))
        # general form of the check: for a concave curve through the origin D(t)/t never increases.
        # Acceleration is flagged where (D2 - e2)/t2 > (D1 + e1)/t1 for consecutive points, with e = 2 % points
        # for digitised values and max(2, SD/sqrt(3)) for Table 2 means.
        t2 = pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")
        sd = t2[(t2.inoculum == inoc) & (t2.polymer == pol) & (t2.bio_replicate == rep)].set_index("day")["biodegradation_sd_pct"]
        pts = g[g.day > 0].reset_index(drop=True)
        err = [max(2.0, sd.get(d_, 0) / np.sqrt(3)) for d_ in pts.day]
        accel = [f"{int(pts.day[i])}->{int(pts.day[i + 1])} d" for i in range(len(pts) - 1)
                 if (pts.pct[i + 1] - err[i + 1]) / pts.day[i + 1] > (pts.pct[i] + err[i]) / pts.day[i]]
        rows.append(dict(inoculum=inoc, polymer=pol, bio_replicate=rep, n_points=len(g) - 1,
                         accelerating_between=", ".join(accel) if accel else "none",
                         onset_t10=t10, t60_table_only=t60_tab, t60_with_s15=t60,
                         D7=v.get(7, np.nan), D14=v.get(14, np.nan), D28=v.get(28, np.nan),
                         ratio_D14_D28=r1, ratio_D7_D14=r0, slow_start_beyond_error=sig))
    summ = pd.DataFrame(rows)
    summ.to_csv(OUT / "s15_onset_t60_concavity.csv", index=False)
    df.to_csv(OUT / "s15_combined_series.csv", index=False)

    # river-water first-order fit (b5) evaluated at the early S15 days
    pars = pd.read_csv(OUT / "b5_river_parameters.csv").set_index("parameter")["estimate"]
    kk = pd.read_csv(OUT / "b5_river_rate_constants.csv").set_index("polymer")["apparent_k_per_day"]
    dmax = pars["Dmax (% ThOD)"]
    early = df[(df.inoculum == "river water") & (df.source == "Fig. S15 (digitised)") & (df.day <= 42)].copy()
    early["first_order_prediction"] = dmax * (1 - np.exp(-early.polymer.map(kk) * early.day))
    early["residual"] = early.pct - early.first_order_prediction
    early.to_csv(OUT / "s15_river_early_residuals.csv", index=False)
    return summ, early


if __name__ == "__main__":
    s, e = main()
    pd.set_option("display.width", 220)
    print(s.round(2).to_string(index=False))
    print(e.round(1).to_string(index=False))
