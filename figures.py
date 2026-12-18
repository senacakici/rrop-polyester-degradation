"""Figures for the report (Stage 6). Plain matplotlib; every number is read from the result tables.

Each function takes the project root and returns a matplotlib Figure. make_figures.py saves them.
Colours: PCL black (reference); the two branched PMDO samples are two blues (one family, branching);
PMe-MDO (methyl side group) vermillion. Each polymer also has its own marker, so the figures read in grey.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

POLYMERS = ["PCL", "PMDO-DB 10%", "PMDO-DB 18%", "PMe-MDO"]
LABEL = {"PCL": "PCL", "PMDO-DB 10%": "PMDO-DB 10 %", "PMDO-DB 18%": "PMDO-DB 18 %", "PMe-MDO": "PMe-MDO"}
COLOR = {"PCL": "#1A1A1A", "PMDO-DB 10%": "#4A86C5", "PMDO-DB 18%": "#163F73", "PMe-MDO": "#D55E00"}
MARKER = {"PCL": "o", "PMDO-DB 10%": "s", "PMDO-DB 18%": "D", "PMe-MDO": "^"}
GREY = "#6B6B6B"

STYLE = {
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8, "axes.titleweight": "normal",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
}


def letter(ax, s, dx=-0.16, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def _polymer_handles(markersize=5):
    return [Line2D([], [], color=COLOR[p], marker=MARKER[p], ms=markersize, lw=1.2, label=LABEL[p]) for p in POLYMERS]


# ---------------------------------------------------------------------------------------------- data
def load(root: Path) -> dict:
    r = Path(root)
    d = {
        "pw": pd.read_csv(r / "results/hydrolysis/h_pointwise_apparent_k.csv"),
        "hk": pd.read_csv(r / "results/hydrolysis/h_rate_constants.csv").set_index("polymer"),
        "nmr": pd.read_csv(r / "results/hydrolysis/h_nmr_crosscheck.csv"),
        "series": pd.read_csv(r / "results/biodegradation/s15_combined_series.csv"),
        "t2": pd.read_csv(r / "data/raw/mousa2023_table2_biodegradation.csv"),
        "riv": pd.read_csv(r / "results/biodegradation/b5_river_parameters.csv"),
        "rivk": pd.read_csv(r / "results/biodegradation/b5_river_rate_constants.csv").set_index("polymer"),
        "sludge": pd.read_csv(r / "results/biodegradation/b5_sludge_conditional_on_assumed_plateau.csv"),
        "c3": pd.read_csv(r / "results/biodegradation/c3_replicate_level_ratio_PMeMDO_PCL.csv"),
        "pairs": pd.read_csv(r / "results/biodegradation/b2_replicate_pairs.csv"),
        "c5": pd.read_csv(r / "results/biodegradation/c5_between_replicate_sd_by_polymer.csv").set_index("polymer"),
        "early": pd.read_csv(r / "results/biodegradation/s15_river_early_residuals.csv"),
        "resid": pd.read_csv(r / "results/biodegradation/b4_residuals_joint_model.csv"),
        "rank": pd.read_csv(r / "results/ranking_metrics_values.csv").set_index("polymer"),
        "cov": json.loads((r / "results/validation/series_correlation_coverage.json").read_text()),
    }
    return d


def ratio_table(d: dict) -> pd.DataFrame:
    """Apparent rate relative to PCL, every estimate the report uses, one row each."""
    rows = []
    pw = d["pw"]
    for p in POLYMERS[1:]:
        v = pw[(pw.polymer == p) & pw.time_min.isin([10, 30])].ratio_to_PCL_same_time
        rows.append(dict(polymer=p, source="Hydrolysis, Fig. 6, 10-30 min", kind="range",
                         est=float(v.mean()), lo=float(v.min()), hi=float(v.max())))
    nm = d["nmr"][d["nmr"].time_min == 10].set_index("polymer")
    k = {c: -np.log(1 - nm[c]) for c in ("DH_5H", "DH_2H")}
    lo, hi = sorted(float(k[c]["PMe-MDO"] / k[c]["PCL"]) for c in k)
    rows.append(dict(polymer="PMe-MDO", source="Hydrolysis, raw NMR spectra, 10 min", kind="range",
                     est=(lo + hi) / 2, lo=lo, hi=hi))
    riv = d["riv"].set_index("parameter")
    for p in POLYMERS[1:]:
        r = riv.loc[f"apparent k ratio {p} / PCL"]
        rows.append(dict(polymer=p, source="Biodegradation, river, pooled fit (95 % profile CI)", kind="ci",
                         est=r.estimate, lo=r.ci_low, hi=r.ci_high))
    c3 = d["c3"]
    for _, r in c3.iterrows():
        tag = "df 2" if r.df == 2 else "df 4"
        rows.append(dict(polymer="PMe-MDO", source=f"Biodegradation, river, replicate level (95 % t CI, {tag})",
                         kind="ci", est=r.ratio_PMeMDO_PCL, lo=r.ci_low, hi=r.ci_high))
    sl = d["sludge"]
    for p, col in (("PMDO-DB 10%", "ratio_PMDO10"), ("PMDO-DB 18%", "ratio_PMDO18"), ("PMe-MDO", "ratio_PMeMDO")):
        rows.append(dict(polymer=p, source="Biodegradation, sludge, if plateau 60-100 % (conditional)",
                         kind="conditional", est=float(sl[col].median()), lo=float(sl[col].min()),
                         hi=float(sl[col].max())))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------ figure 1
def fig_hydrolysis(root: Path):
    d = load(root)
    pw, hk, nmr = d["pw"], d["hk"], d["nmr"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1.1, 1, 1], wspace=0.55))

    ax = axes[0]
    t = np.geomspace(4, 400, 200)
    for p in POLYMERS:
        g = pw[pw.polymer == p]
        ax.plot(t, 100 * (1 - np.exp(-hk.loc[p, "k_per_min"] * t)), color=COLOR[p], lw=0.8, ls=(0, (3, 2)))
        ax.plot(g.time_min, 100 * g.degree_of_hydrolysis, ls="none", marker=MARKER[p], ms=5,
                color=COLOR[p], mec="white", mew=0.5, label=LABEL[p], zorder=3)
    ax.set_xscale("log")
    ax.set_xticks([10, 30, 100, 300])
    ax.set_xticklabels(["10", "30", "100", "300"])
    ax.set_xlim(4, 420)
    ax.set_ylim(0, 104)
    ax.set_xlabel("Time (min, log scale)")
    ax.set_ylabel("Degree of hydrolysis (%)")
    ax.set_title("Side group slows it most")
    ax.text(0.03, 0.97, "dashes:\nsingle-k fit", transform=ax.transAxes, ha="left", va="top", fontsize=7, color=GREY)
    letter(ax, "a", dx=-0.22)

    ax = axes[1]
    ax.axvspan(-0.25, 1.25, color="#EDEDED", lw=0, zorder=0)
    ax.text(0.5, 0.05, "used for\ncomparison", ha="center", va="bottom", fontsize=7, color=GREY)
    ax.axhline(1, color=COLOR["PCL"], lw=0.8, ls=":")
    ax.text(2.3, 1.02, "PCL", va="bottom", ha="right", fontsize=7, color=COLOR["PCL"])
    for p in POLYMERS[1:]:
        g = pw[pw.polymer == p].sort_values("time_min")
        ax.plot(range(3), g.ratio_to_PCL_same_time, color=COLOR[p], marker=MARKER[p], ms=5, lw=1.2,
                mec="white", mew=0.5)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["10", "30", "300"])
    ax.set_xlim(-0.35, 2.35)
    ax.set_ylim(0, 1.15)
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Apparent k′(t) / k′ of PCL")
    ax.set_title("Stable at 10–30 min")
    letter(ax, "b", dx=-0.25)

    ax = axes[2]
    order = [("PCL", 10), ("PCL", 300), ("PMe-MDO", 10), ("PMe-MDO", 300)]
    for i, (p, tm) in enumerate(order):
        r = nmr[(nmr.polymer == p) & (nmr.time_min == tm)].iloc[0]
        ax.plot(i - 0.18, 100 * r.DH_fig6, ls="none", marker="_", ms=11, mew=1.6, color=COLOR[p])
        ax.plot(i, 100 * r.DH_5H, ls="none", marker=MARKER[p], ms=5, color=COLOR[p])
        ax.plot(i + 0.18, 100 * r.DH_2H, ls="none", marker=MARKER[p], ms=5, mfc="white", mec=COLOR[p], mew=1)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["10 min", "5 h", "10 min", "5 h"])
    for xc, p in ((0.5, "PCL"), (2.5, "PMe-MDO")):
        ax.text(xc, -0.2, LABEL[p], transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8,
                color=COLOR[p])
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, 104)
    ax.set_ylabel("Degree of hydrolysis (%)")
    ax.set_title("Fig. 6 fits the 5 H count")
    h = [Line2D([], [], color=GREY, marker="_", ms=10, mew=1.6, ls="none", label="Fig. 6"),
         Line2D([], [], color=GREY, marker="o", ms=5, ls="none", label="spectrum, 5 H"),
         Line2D([], [], color=GREY, marker="o", ms=5, mfc="white", ls="none", label="spectrum, 2 H")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(0.36, 0.3), handlelength=0.8, borderaxespad=0.1, fontsize=7)
    letter(ax, "c", dx=-0.25)
    fig.legend(handles=_polymer_handles(5), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.2), fontsize=8,
               handlelength=1.6, columnspacing=1.6)
    return fig


# ------------------------------------------------------------------------------------------ figure 2
def fig_biodegradation(root: Path):
    d = load(root)
    s = d["series"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True, gridspec_kw=dict(wspace=0.12))
    titles = {"river water": "River water: PMe-MDO lags the others",
              "activated sludge": "Activated sludge: slow start, same last place"}
    for ax, inoc, L in zip(axes, ("river water", "activated sludge"), "ab"):
        ax.axhline(60, color=GREY, lw=0.7, ls=(0, (4, 3)), zorder=0)
        ax.axvline(28, color=GREY, lw=0.6, ls=":", zorder=0)
        for p in POLYMERS:
            for rep, ls in ((1, "-"), (2, (0, (4, 2)))):
                g = s[(s.inoculum == inoc) & (s.polymer == p) & (s.bio_replicate == rep)].sort_values("day")
                if g.empty:
                    continue
                ax.plot(g.day, g.pct, color=COLOR[p], lw=1.1, ls=ls)
                tab = g[g.source == "Table 2"]
                dig = g[g.source.str.startswith("Fig. S15")]
                ax.plot(tab.day, tab.pct, ls="none", marker=MARKER[p], ms=4, color=COLOR[p], mec="white", mew=0.4)
                ax.plot(dig.day, dig.pct, ls="none", marker=MARKER[p], ms=4, mfc="white", mec=COLOR[p], mew=0.8)
        ax.set_xlim(-4, 204)
        ax.set_ylim(0, 75)
        ax.set_xticks([0, 28, 56, 84, 112, 140, 168, 196])
        ax.set_xlabel("Time (days)")
        ax.set_title(titles[inoc])
        letter(ax, L, dx=-0.12 if L == "a" else -0.07)
    axes[0].set_ylabel("Biodegradation (% of ThOD)")
    axes[0].text(200, 61.5, "60 % pass level", ha="right", va="bottom", fontsize=7, color=GREY)
    axes[1].text(29.5, 73, "day 28", ha="left", va="top", fontsize=7, color=GREY)
    h = _polymer_handles(4) + [
        Line2D([], [], color=GREY, lw=1.1, label="replicate 1"),
        Line2D([], [], color=GREY, lw=1.1, ls=(0, (4, 2)), label="replicate 2"),
        Line2D([], [], color=GREY, marker="o", ms=4, ls="none", label="Table 2"),
        Line2D([], [], color=GREY, marker="o", ms=4, mfc="white", ls="none", label="Fig. S15 reading")]
    fig.legend(handles=h, loc="lower center", ncol=8, bbox_to_anchor=(0.5, -0.09), handlelength=1.6,
               columnspacing=1.0, fontsize=7)
    return fig


# ------------------------------------------------------------------------------------------ figure 3
def fig_structure_effects(root: Path):
    d = load(root)
    rt = ratio_table(d)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.42))

    ax = axes[0]
    # one row per estimate; colour = polymer, marker and line = kind of estimate (key below the panel)
    style = {
        "Hydrolysis, Fig. 6, 10-30 min": dict(m="o", fill=True, lw=3.0, ls="-", a=0.4, lab="hydrolysis, Fig. 6, 10–30 min"),
        "Hydrolysis, raw NMR spectra, 10 min": dict(m="o", fill=False, lw=3.0, ls="-", a=0.4, lab="hydrolysis, raw spectra (5 H to 2 H)"),
        "Biodegradation, river, pooled fit (95 % profile CI)": dict(m="s", fill=True, lw=1.2, ls="-", a=1, lab="river, pooled fit, 95 % CI"),
        "Biodegradation, river, replicate level (95 % t CI, df 2)": dict(m="v", fill=True, lw=1.2, ls="-", a=1, lab="river, replicate level, 95 % CI (df 2)"),
        "Biodegradation, river, replicate level (95 % t CI, df 4)": dict(m="v", fill=False, lw=1.0, ls=(0, (3, 1.5)), a=1, lab="river, replicate level, 95 % CI (df 4)"),
        "Biodegradation, sludge, if plateau 60-100 % (conditional)": dict(m="D", fill=False, lw=1.0, ls=":", a=1, lab="sludge, only if plateau 60–100 %"),
    }
    xmin, xmax = 0.03, 6
    y, ticks = 0.0, []
    for p in POLYMERS[1:]:
        g = rt[rt.polymer == p]
        ys = []
        for _, r in g.iterrows():
            st = style[r.source]
            col = COLOR[p]
            ax.plot([r.lo, min(r.hi, xmax)], [y, y], color=col, lw=st["lw"], ls=st["ls"], alpha=st["a"],
                    solid_capstyle="butt")
            if r.hi > xmax:
                ax.annotate("", xy=(xmax * 1.04, y), xytext=(xmax * 0.75, y),
                            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=7))
            ax.plot(r.est, y, marker=st["m"], ms=4.5, color=col, mfc=col if st["fill"] else "white", mec=col, mew=1)
            ys.append(y)
            y -= 0.55
        ticks.append((p, float(np.mean(ys))))
        y -= 0.6
    ax.axvline(1, color=COLOR["PCL"], lw=0.8, ls=":")
    ax.text(1.06, 0.45, "PCL", fontsize=7, color=COLOR["PCL"], va="center")
    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax * 1.12)
    ax.set_xticks([0.03, 0.1, 0.3, 1, 3])
    ax.set_xticklabels(["0.03", "0.1", "0.3", "1", "3"])
    ax.set_yticks([t for _, t in ticks])
    ax.set_yticklabels([LABEL[p].replace(" ", "\n", 1) if p != "PMe-MDO" else LABEL[p] for p, _ in ticks])
    for lab, (p, _) in zip(ax.get_yticklabels(), ticks):
        lab.set_color(COLOR[p])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(y + 0.3, 0.75)
    ax.set_xlabel("Apparent rate relative to PCL (log scale)")
    ax.set_title("Side group slows both processes")
    key = [Line2D([], [], color=GREY, marker=st["m"], ms=4.5, mfc=GREY if st["fill"] else "white", mec=GREY,
                  lw=min(st["lw"], 2.0), ls=st["ls"], alpha=1, label=st["lab"]) for st in style.values()]
    ax.legend(handles=key, loc="upper left", bbox_to_anchor=(-0.28, -0.2), ncol=2, fontsize=7, handlelength=2.2,
              columnspacing=1.2)
    letter(ax, "a", dx=-0.28)

    ax = axes[1]
    rk = d["rank"]
    cols = ["hydrolysis DH at 10 min",
            "biodegradation river water day 28 (mean of 2 replicates)",
            "biodegradation river water day 56 (mean of 2 replicates)",
            "biodegradation activated sludge day 28 (mean of 2 replicates)",
            "biodegradation activated sludge day 56 (mean of 2 replicates)",
            "biodegradation river apparent k (first-order, exploratory)"]
    names = ["Hydrolysis", "River, day 28", "River, day 56", "Sludge, day 28", "Sludge, day 56", "River, k"]
    ranks = rk[cols].rank(ascending=False)
    for p in POLYMERS:
        ax.plot(range(len(cols)), ranks.loc[p], color=COLOR[p], marker=MARKER[p], ms=5, lw=1.2,
                mec="white", mew=0.5)
        ax.text(len(cols) - 0.75, ranks.loc[p].iloc[-1], LABEL[p], color=COLOR[p], fontsize=7, va="center")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(names, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_yticks([1, 2, 3, 4])
    ax.set_yticklabels(["1 (fastest)", "2", "3", "4 (slowest)"])
    ax.set_ylim(4.4, 0.6)
    ax.set_xlim(-0.3, len(cols) + 0.95)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", length=0)
    ax.set_title("Same last place, other ranks vary")
    letter(ax, "b", dx=-0.36)
    return fig


# ------------------------------------------------------------------------------------------ figure 4
def fig_uncertainty(root: Path):
    d = load(root)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=0.62, width_ratios=[1, 1.1, 1]))

    ax = axes[0]
    pr = d["pairs"]
    rng = np.random.default_rng(1)
    for i, p in enumerate(POLYMERS):
        g = pr[pr.polymer == p]
        x = i + rng.uniform(-0.12, 0.12, len(g))
        ax.plot(x, g.abs_diff, ls="none", marker=MARKER[p], ms=4, color=COLOR[p], alpha=0.75, mec="none")
        ax.plot([i - 0.25, i + 0.25], [d["c5"].loc[p, "between_sd"]] * 2, color=COLOR[p], lw=2)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["PCL", "DB\n10 %", "DB\n18 %", "PMe-\nMDO"], fontsize=7)
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylim(0, 40)
    ax.set_ylabel("Replicate difference (points)")
    ax.set_title("Agreement differs")
    letter(ax, "a", dx=-0.42)

    ax = axes[1]
    e = d["early"]
    riv = d["riv"].set_index("parameter")
    dmax = riv.loc["Dmax (% ThOD)", "estimate"]
    t = np.linspace(0, 60, 200)
    for p in ("PCL", "PMe-MDO"):
        k = d["rivk"].loc[p, "apparent_k_per_day"]
        ax.plot(t, dmax * (1 - np.exp(-k * t)), color=COLOR[p], lw=0.9, ls=(0, (3, 2)))
        g = d["series"]
        g = g[(g.inoculum == "river water") & (g.polymer == p) & (g.bio_replicate == 1) & (g.day <= 56)]
        ax.plot(g.day, g.pct, color=COLOR[p], marker=MARKER[p], ms=4, lw=1.1, mec="white", mew=0.4,
                label=LABEL[p])
    ax.set_xlim(-2, 60)
    ax.set_ylim(0, 70)
    ax.set_xticks([0, 14, 28, 42, 56])
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Biodegradation (% of ThOD)")
    ax.set_title("Fit misses the lag")
    hh, ll = ax.get_legend_handles_labels()
    hh.append(Line2D([], [], color=GREY, lw=0.9, ls=(0, (3, 2))))
    ll.append("first-order fit")
    ax.legend(hh, ll, loc="upper left", handlelength=1.6, borderaxespad=0.1, fontsize=7)
    letter(ax, "b", dx=-0.36)

    ax = axes[2]
    cov = d["cov"]
    sb = [float(k.split("_")[-1]) for k in cov]
    cv = list(cov.values())
    lo, hi = d["c3"].sd_log_k.min(), d["c3"].sd_log_k.max()
    ax.axvspan(lo, hi, color="#EDEDED", lw=0, zorder=0)
    ax.text((lo + hi) / 2, 0.52, "spread seen\nin the data", ha="center", fontsize=7, color=GREY)
    ax.axhline(0.95, color=GREY, lw=0.7, ls=(0, (4, 3)))
    ax.text(0.0, 0.965, "nominal 0.95", fontsize=7, color=GREY, va="bottom")
    ax.plot(sb, cv, color=COLOR["PMe-MDO"], marker="o", ms=5, lw=1.2)
    ax.set_xlim(-0.05, 0.68)
    ax.set_ylim(0.45, 1.02)
    ax.set_xlabel("Between-replicate SD of log k")
    ax.set_ylabel("Coverage of the 95 % interval")
    ax.set_title("Pooled CI too narrow")
    letter(ax, "c", dx=-0.42)
    return fig


# --------------------------------------------------------------------------------------- summary
def fig_summary(root: Path):
    d = load(root)
    pw, hk, s = d["pw"], d["hk"], d["series"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.25), gridspec_kw=dict(wspace=0.62, width_ratios=[1, 1.05, 0.8]))
    ax = axes[0]
    t = np.geomspace(4, 400, 200)
    for p in POLYMERS:
        g = pw[pw.polymer == p]
        ax.plot(t, 100 * (1 - np.exp(-hk.loc[p, "k_per_min"] * t)), color=COLOR[p], lw=0.8, ls=(0, (3, 2)))
        ax.plot(g.time_min, 100 * g.degree_of_hydrolysis, ls="none", marker=MARKER[p], ms=4.5, color=COLOR[p],
                mec="white", mew=0.4, label=LABEL[p])
    ax.set_xscale("log")
    ax.set_xticks([10, 30, 100, 300])
    ax.set_xticklabels(["10", "30", "100", "300"])
    ax.set_xlim(4, 420)
    ax.set_ylim(0, 104)
    ax.set_xlabel("Time (min, log scale)")
    ax.set_ylabel("Degree of hydrolysis (%)")
    ax.set_title("Chemical hydrolysis")
    letter(ax, "a", dx=-0.3)

    ax = axes[1]
    ax.axhline(60, color=GREY, lw=0.7, ls=(0, (4, 3)), zorder=0)
    for p in POLYMERS:
        for rep, ls in ((1, "-"), (2, (0, (4, 2)))):
            g = s[(s.inoculum == "river water") & (s.polymer == p) & (s.bio_replicate == rep)].sort_values("day")
            ax.plot(g.day, g.pct, color=COLOR[p], lw=1.0, ls=ls, marker=MARKER[p], ms=3, mec="white", mew=0.3)
    ax.set_xlim(-4, 204)
    ax.set_ylim(0, 75)
    ax.set_xticks([0, 28, 56, 112, 196])
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Biodegradation (% ThOD)")
    ax.set_title("Biodegradation, river")
    ax.text(200, 61.5, "60 %", ha="right", va="bottom", fontsize=7, color=GREY)
    letter(ax, "b", dx=-0.28)

    ax = axes[2]
    rt = ratio_table(d)
    pick = [("PMDO-DB 10%", "Hydrolysis, Fig. 6, 10-30 min", "hydrolysis"),
            ("PMDO-DB 10%", "Biodegradation, river, pooled fit (95 % profile CI)", "river"),
            ("PMDO-DB 18%", "Hydrolysis, Fig. 6, 10-30 min", "hydrolysis"),
            ("PMDO-DB 18%", "Biodegradation, river, pooled fit (95 % profile CI)", "river"),
            ("PMe-MDO", "Hydrolysis, Fig. 6, 10-30 min", "hydrolysis"),
            ("PMe-MDO", "Biodegradation, river, replicate level (95 % t CI, df 2)", "river, df 2"),
            ("PMe-MDO", "Biodegradation, river, replicate level (95 % t CI, df 4)", "river, df 4")]
    xmax = 6
    ys = []
    for i, (p, src, lab) in enumerate(pick):
        y = -(i + min(i // 2, 2) * 0.6)
        r = rt[(rt.polymer == p) & (rt.source == src)].iloc[0]
        ax.plot([r.lo, min(r.hi, xmax)], [y, y], color=COLOR[p], lw=2.6 if r.kind == "range" else 1.2,
                alpha=0.45 if r.kind == "range" else 1, solid_capstyle="butt",
                ls=(0, (3, 1.5)) if src.endswith("df 4)") else "-")
        if r.hi > xmax:
            ax.annotate("", xy=(xmax * 1.02, y), xytext=(xmax * 0.7, y),
                        arrowprops=dict(arrowstyle="-|>", color=COLOR[p], lw=1.2, mutation_scale=7))
        ax.plot(r.est, y, marker=MARKER[p], ms=4.5, color=COLOR[p])
        ys.append((y, lab, p))
    ax.axvline(1, color=COLOR["PCL"], lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_xlim(0.03, xmax * 1.1)
    ax.set_xticks([0.03, 0.1, 0.3, 1, 3])
    ax.set_xticklabels(["0.03", "0.1", "0.3", "1", "3"])
    ax.set_yticks([v[0] for v in ys])
    ax.set_yticklabels([v[1] for v in ys], fontsize=7)
    for t_, v in zip(ax.get_yticklabels(), ys):
        t_.set_color(COLOR[v[2]])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-8.4, 0.8)
    ax.set_xlabel("Rate relative to PCL")
    ax.set_title("Rate vs PCL")
    letter(ax, "c", dx=-0.62)
    fig.legend(handles=_polymer_handles(4.5), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.21), fontsize=8,
               handlelength=1.6, columnspacing=1.6)
    return fig


# ------------------------------------------------------------------------------------ validation
def fig_fit_diagnostics(root: Path):
    d = load(root)
    r = d["resid"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.5), sharey=True, gridspec_kw=dict(wspace=0.12))
    for ax, inoc, L in zip(axes, ("river water", "activated sludge"), "ab"):
        ax.axhline(0, color=GREY, lw=0.7)
        for i, p in enumerate(POLYMERS):
            for rep in (1, 2):
                g = r[(r.inoculum == inoc) & (r.polymer == p) & (r.bio_replicate == rep)]
                ax.plot(g.day + (i - 1.5) * 2.2, g.residual_joint, ls="none", marker=MARKER[p], ms=4.5,
                        color=COLOR[p], mfc=COLOR[p] if rep == 1 else "white", mec=COLOR[p],
                        label=LABEL[p] if rep == 1 else None)
        ax.set_xticks([28, 56, 84, 112, 140, 196])
        ax.set_xlim(15, 205)
        ax.set_xlabel("Time (days)")
        ax.set_title({"river water": "River water", "activated sludge": "Activated sludge"}[inoc])
        letter(ax, L, dx=-0.12 if L == "a" else -0.07)
    axes[0].set_ylabel("Observed − fitted (points)")
    h = _polymer_handles(4.5)
    for x in h:
        x.set_linestyle("none")
    h += [Line2D([], [], color=GREY, marker="o", ms=4.5, ls="none", label="replicate 1"),
          Line2D([], [], color=GREY, marker="o", ms=4.5, mfc="white", ls="none", label="replicate 2")]
    fig.legend(handles=h, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.17), fontsize=7, handlelength=1)
    return fig


def fig_nmr_spectra(root: Path):
    import sys
    sys.path.insert(0, str(Path(root) / "src"))
    from degkin import jcamp as J

    specs = J.read_1h_spectra(Path(root) / "data/source/nmr_s14.jdx")
    order = {"214e": "pristine", "214f-hyd-10min": "10 min", "214f-d-hyd-5h": "5 h"}
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    off = 0
    for key, lab in order.items():
        s = next(x for x in specs if x["title"] == key)
        ppm, y = s["ppm"], s["y"]
        m = (ppm > 7.1) & (ppm < 7.4)
        ppm = ppm - (float(ppm[m][np.argmax(y[m])]) - 7.26)
        w = (ppm > 3.4) & (ppm < 4.4)
        yy = y[w] / y[(ppm > 3.4) & (ppm < 4.4)].max()
        ax.plot(ppm[w], yy + off, color=COLOR["PMe-MDO"], lw=0.8)
        ax.text(4.38, off + 0.12, lab, fontsize=7, va="bottom", ha="left")
        off += 1.15
    for lo, hi, txt in ((3.98, 4.16, "ester OCH₂\n3.98–4.16"), (3.60, 3.72, "HOCH₂ + OCH₃\n3.60–3.72")):
        ax.axvspan(lo, hi, color="#EDEDED", lw=0, zorder=0)
        ax.text((lo + hi) / 2, off + 0.05, txt, ha="center", va="bottom", fontsize=7, color=GREY)
    ax.set_xlim(4.4, 3.4)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Chemical shift (ppm)")
    ax.set_title("PMe-MDO ¹H NMR: integration windows", pad=22)
    return fig


def fig_digitisation_check(root: Path):
    import sys
    from PIL import Image

    sys.path.insert(0, str(Path(root)))
    import importlib.util
    spec = importlib.util.spec_from_file_location("rd", Path(root) / "run_digitise.py")
    rd = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rd)
    r = Path(root)
    f6 = Image.open(r / "data/digitised/fig6_extracted.png")
    s15 = Image.open(r / "data/digitised/figS15_extracted.png")
    dh = pd.read_csv(r / "data/digitised/fig6_degree_of_hydrolysis.csv")
    meta = pd.read_csv(r / "data/digitised/fig6_calibration.csv", index_col=0)["value"]
    a, b = [float(v) for v in meta["calibration"].strip("[]").split(",")]
    x0, x25, x300 = (float(meta[k]) for k in ("x_tick_0_px", "x_tick_25_px", "x_tick_300_px"))
    pts = pd.read_csv(r / "data/digitised/s15_biodegradation_digitised.csv")
    panels = rd.s15_calibration(s15)
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.25, wspace=0.08)
    ax = fig.add_subplot(gs[0, :])
    ax.imshow(f6)
    ax.set_axis_off()
    for _, q in dh[dh.digitisation_pass.str.startswith("A")].iterrows():
        xp = x300 if q.time_min == 300 else x0 + (x25 - x0) * q.time_min / 25
        ax.plot(xp, (100 * q.degree_of_hydrolysis - b) / a, marker="+", ms=5, mew=0.8, color="#d62728")
    ax.set_title("Fig. 6: marker centres found (red crosses)")
    letter(ax, "a", dx=-0.02, dy=1.10)
    for k, (inoc, crop) in enumerate((("river water", (95, 120, 270, 560)), ("activated sludge", (776, 120, 951, 560)))):
        ax = fig.add_subplot(gs[1, k])
        ax.imshow(s15.crop(crop))
        ax.set_axis_off()
        p = panels[inoc]
        for _, q in pts[(pts.inoculum == inoc) & (pts.day <= 60)].dropna().iterrows():
            xp = (q.day - p["cx"][1]) / p["cx"][0] - crop[0]
            yp = (q.biodegradation_pct - p["cy"][1]) / p["cy"][0] - crop[1]
            ax.plot(xp, yp, marker="o", ms=4, mfc="none", mew=0.8, color="#d62728")
        ax.set_title(f"Fig. S15 {'AB'[k]}, days 0–60 ({inoc})")
        letter(ax, "bc"[k], dx=-0.04, dy=1.10)
    return fig
