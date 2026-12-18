"""Stage 2: data inspection and feasibility checks for the degradation-kinetics project.

    python run_inspection.py

Reads the two tables transcribed from Mousa et al., Polym. Chem. 2023, 14, 5154 (doi:10.1039/d3py00630a, CC BY 3.0)
and writes data/inspection/*.csv and figures/inspection/table2_overview.png. No model is fitted here.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RAW, OUT, FIG = ROOT / "data" / "raw", ROOT / "data" / "inspection", ROOT / "figures"

# Hydrolysis protocol of Mousa et al. 2023 (Experimental section): 100 mg polymer in 8 mL THF,
# 1.25 mL of 0.5 wt% KOH in methanol, room temperature, sampled at 10 min, 30 min and 5 h.
POLYMER_MG, KOH_SOLUTION_ML, KOH_WT_FRACTION = 100.0, 1.25, 0.005
METHANOL_DENSITY_G_ML = 0.792          # assumption: density of the dilute KOH solution taken as that of methanol
M_KOH, M_MEOH = 56.11, 32.04

STYLE = {"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight"}
COLORS = {"PCL": "#6B6B6B", "PMDO-DB 10%": "#9ecae1", "PMDO-DB 18%": "#3182bd", "PMe-MDO": "#08306b"}
MARKERS = {"PCL": "s", "PMDO-DB 10%": "o", "PMDO-DB 18%": "D", "PMe-MDO": "^"}


def stoichiometry(poly: pd.DataFrame) -> pd.DataFrame:
    """Moles of KOH, methanol and ester groups in one hydrolysis experiment."""
    sol_g = KOH_SOLUTION_ML * METHANOL_DENSITY_G_ML
    koh_mmol = sol_g * KOH_WT_FRACTION / M_KOH * 1000
    meoh_mmol = sol_g * (1 - KOH_WT_FRACTION) / M_MEOH * 1000
    ester_mmol = POLYMER_MG / poly["repeat_unit_g_mol"]
    return pd.DataFrame({"polymer": poly["polymer"], "ester_mmol": ester_mmol, "KOH_mmol": koh_mmol,
                         "methanol_mmol": meoh_mmol, "KOH_per_ester": koh_mmol / ester_mmol,
                         "methanol_per_ester": meoh_mmol / ester_mmol})


def random_scission_mn(poly: pd.DataFrame, fractions=(0.0, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5)) -> pd.DataFrame:
    """Number-average molar mass after a fraction X of backbone esters is cleaved at random.

    Each cleavage of a backbone bond in a tree-like (branched or linear) molecule adds one molecule, so
    N(X) = N0 + X * n_ester and Mn(X) = m / N(X) = 1 / (1/Mn0 + X/M0), with M0 the repeat-unit molar mass.
    """
    rows = []
    for _, r in poly.dropna(subset=["Mn_kg_mol"]).iterrows():
        mn0, m0 = r["Mn_kg_mol"] * 1000, r["repeat_unit_g_mol"]
        for x in fractions:
            rows.append({"polymer": r["polymer"], "cleaved_fraction": x, "Mn_g_mol": 1 / (1 / mn0 + x / m0)})
    return pd.DataFrame(rows)


def series_summary(bio: pd.DataFrame) -> pd.DataFrame:
    """Per inoculum x polymer x biological replicate: points, last day, whether the 60 % pass level was reached."""
    rows = []
    for (inoc, pol, rep), g in bio.groupby(["inoculum", "polymer", "bio_replicate"], sort=False):
        g = g.sort_values("day")
        hit = g[g["biodegradation_mean_pct"] >= 60]
        rows.append({"inoculum": inoc, "polymer": pol, "bio_replicate": rep, "n_points": len(g),
                     "days": " ".join(str(d) for d in g["day"]), "last_day": g["day"].max(),
                     "last_value_pct": g["biodegradation_mean_pct"].iloc[-1],
                     "first_day_at_or_above_60": hit["day"].min() if len(hit) else np.nan,
                     "day28_pct": g.loc[g["day"] == 28, "biodegradation_mean_pct"].squeeze()})
    return pd.DataFrame(rows)


def replicate_gap(bio: pd.DataFrame) -> pd.DataFrame:
    """Difference between the two biological replicates at the days both report."""
    w = bio.pivot_table(index=["inoculum", "polymer", "day"], columns="bio_replicate",
                        values="biodegradation_mean_pct").dropna()
    w = w.rename(columns={1: "replicate_1", 2: "replicate_2"}).reset_index()
    w["abs_difference_pct_points"] = (w["replicate_1"] - w["replicate_2"]).abs()
    return w


def fig_table2(bio: pd.DataFrame):
    plt.rcParams.update(STYLE)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True, gridspec_kw=dict(wspace=0.08))
    for ax, inoc, letter in zip(axes, ["river water", "activated sludge"], "ab"):
        sub = bio[bio["inoculum"] == inoc]
        for (pol, rep), g in sub.groupby(["polymer", "bio_replicate"], sort=False):
            g = g.sort_values("day")
            t = np.r_[0, g["day"]]
            y = np.r_[0, g["biodegradation_mean_pct"]]
            e = np.r_[0, g["biodegradation_sd_pct"]]
            ax.errorbar(t + (rep - 1.5) * 1.5, y, yerr=e, color=COLORS[pol], marker=MARKERS[pol], ms=3.5,
                        mfc=COLORS[pol] if rep == 1 else "white", mec=COLORS[pol], lw=0.9,
                        ls="-" if rep == 1 else "--", elinewidth=0.6, capsize=0,
                        label=f"{pol}" if rep == 1 else None)
        ax.axhline(60, color="#6B6B6B", lw=0.6, ls=":")
        ax.axvline(28, color="#6B6B6B", lw=0.6, ls=":")
        ax.set_xlim(-5, 205); ax.set_ylim(-5, 100)
        ax.set_xlabel("Day of the closed bottle test")
        ax.set_title(inoc.capitalize(), loc="left")
        ax.text(-0.12 if letter == "a" else -0.07, 1.04, letter, transform=ax.transAxes, fontweight="bold", fontsize=9)
    axes[0].set_ylabel("Biodegradation (% of ThOD)")
    axes[0].text(200, 61.5, "60 % pass level", fontsize=6.5, color="#6B6B6B", ha="right", va="bottom")
    axes[1].legend(loc="lower right", title="solid: replicate 1, dashed: 2", title_fontsize=6.5)
    return fig


def main():
    OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(exist_ok=True)
    poly = pd.read_csv(RAW / "mousa2023_table1_polymers.csv")
    bio = pd.read_csv(RAW / "mousa2023_table2_biodegradation.csv")
    stoichiometry(poly).round(4).to_csv(OUT / "hydrolysis_stoichiometry.csv", index=False)
    random_scission_mn(poly).round({"Mn_g_mol": 0}).to_csv(OUT / "random_scission_mn.csv", index=False)
    series_summary(bio).to_csv(OUT / "biodegradation_series.csv", index=False)
    replicate_gap(bio).to_csv(OUT / "biodegradation_replicate_gap.csv", index=False)
    fig = fig_table2(bio)
    (FIG / "inspection").mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "inspection" / "table2_overview.png")
    plt.close(fig)
    print(stoichiometry(poly).round(3).to_string(index=False))
    print(series_summary(bio).to_string(index=False))
    print(replicate_gap(bio).groupby("day")["abs_difference_pct_points"].describe().round(1).to_string())


if __name__ == "__main__":
    main()
