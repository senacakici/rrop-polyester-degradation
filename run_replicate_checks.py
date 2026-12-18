"""Stage 5 re-check: are the biological replicates independent units, and are the tests used appropriate?

    python run_replicate_checks.py

Writes results/biodegradation/c*.csv. Deterministic.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from degkin import biodeg as B  # noqa: E402

OUT = ROOT / "results" / "biodegradation"


def run_effect(bio, days=(28, 56)):
    """Two-way additive ANOVA per inoculum x day: polymer (4) x replicate label (2).

    If each replicate label were one test run shared by all polymers, a run effect would shift all
    polymers of that run together. Its F statistic is tested against the polymer x replicate interaction.
    """
    rows, contrasts = [], []
    resid_ss, resid_df = 0.0, 0
    tables = {}
    for inoc in B.INOCULA:
        for day in days:
            t = (bio[(bio.inoculum == inoc) & (bio.day == day)]
                 .pivot(index="polymer", columns="bio_replicate", values="biodegradation_mean_pct")
                 .loc[B.POLYMERS])
            y = t.to_numpy(float)
            g = y.mean()
            pol = y.mean(axis=1, keepdims=True) - g
            rep = y.mean(axis=0, keepdims=True) - g
            inter = y - g - pol - rep
            ss_rep = 4 * float(np.sum(rep ** 2))
            ss_int = float(np.sum(inter ** 2))
            F = ss_rep / (ss_int / 3)
            rows.append(dict(inoculum=inoc, day=day, rep1_minus_rep2_mean=float(rep[0, 0] - rep[0, 1]),
                             signs_rep1_minus_rep2=" ".join(f"{v:+.0f}" for v in (y[:, 0] - y[:, 1])),
                             F_run=F, p_run=float(stats.f.sf(F, 1, 3)), ss_interaction=ss_int))
            resid_ss += ss_int
            resid_df += 3
            tables[(inoc, day)] = t
    s_block = np.sqrt(resid_ss / resid_df)
    tcrit = stats.t.ppf(0.975, resid_df)
    for (inoc, day), t in tables.items():
        means = t.mean(axis=1)
        for a, b, label in B.CONTRASTS:
            d = means[a] - means[b]
            contrasts.append(dict(day=day, inoculum=inoc, contrast=f"{a} - {b}", difference=d,
                                  ci_low=d - tcrit * s_block, ci_high=d + tcrit * s_block, sd=s_block,
                                  df=resid_df, p=2 * stats.t.sf(abs(d) / s_block, resid_df)))
    con = pd.DataFrame(contrasts)
    con["p_holm"] = B.holm(con["p"].to_numpy())
    return pd.DataFrame(rows), con


def two_stage(bio, dmax_river):
    """Replicate-level analysis: one apparent k per replicate series (river, Dmax fixed), then compare log k."""
    psk = B.per_series_k(bio[bio.inoculum == "river water"], {"river water": dmax_river})
    psk["log_k"] = np.log(psk["k_per_day"])
    w = psk.pivot(index="polymer", columns="bio_replicate", values="log_k").loc[B.POLYMERS]
    d = (w[1] - w[2]).to_numpy()
    rows = []
    for label, groups in (("variance pooled over all 4 polymers (df 4)", B.POLYMERS),
                          ("variance from PCL and PMe-MDO only (df 2)", ["PCL", "PMe-MDO"])):
        sel = np.array([p in groups for p in B.POLYMERS])
        s2 = float(np.mean(d[sel] ** 2 / 2))
        df = int(sel.sum())
        diff = float(w.loc["PMe-MDO"].mean() - w.loc["PCL"].mean())
        se = np.sqrt(s2)  # difference of two 2-replicate means
        tcrit = stats.t.ppf(0.975, df)
        rows.append(dict(analysis=label, ratio_PMeMDO_PCL=np.exp(diff), ci_low=np.exp(diff - tcrit * se),
                         ci_high=np.exp(diff + tcrit * se), sd_log_k=np.sqrt(s2), df=df,
                         p=2 * stats.t.sf(abs(diff) / se, df)))
    return psk, pd.DataFrame(rows)


def sign_consistency(bio):
    """At every day measured for both polymers, is every PMe-MDO replicate below every PCL replicate?"""
    rows = []
    for inoc in B.INOCULA:
        for day in sorted(bio.day.unique()):
            a = bio[(bio.inoculum == inoc) & (bio.day == day) & (bio.polymer == "PMe-MDO")]["biodegradation_mean_pct"]
            b = bio[(bio.inoculum == inoc) & (bio.day == day) & (bio.polymer == "PCL")]["biodegradation_mean_pct"]
            if len(a) and len(b):
                rows.append(dict(inoculum=inoc, day=day, PMeMDO=" ".join(map(str, a)), PCL=" ".join(map(str, b)),
                                 all_PMeMDO_below_all_PCL=bool(a.max() < b.min()), gap_min=float(b.min() - a.max())))
    return pd.DataFrame(rows)


def variance_by_polymer(bio, days=(28, 56)):
    w, _ = B.replicate_variability(bio)
    w = w[w.day.isin(days)]
    return w.groupby("polymer").agg(n_pairs=("abs_diff", "size"), mean_abs_diff=("abs_diff", "mean"),
                                    between_sd=("abs_diff", lambda d: float(np.sqrt(np.mean(d ** 2 / 2))))).reset_index()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    bio = pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")
    runs, blocked = run_effect(bio)
    m = B.FirstOrder(bio, inocula=["river water"])
    th, _ = m.fit()
    psk, ts = two_stage(bio, th[0])
    sc = sign_consistency(bio)
    vp = variance_by_polymer(bio)
    runs.to_csv(OUT / "c1_run_effect_anova.csv", index=False)
    blocked.to_csv(OUT / "c2_contrasts_if_replicates_are_runs.csv", index=False)
    ts.to_csv(OUT / "c3_replicate_level_ratio_PMeMDO_PCL.csv", index=False)
    sc.to_csv(OUT / "c4_sign_consistency_PMeMDO_vs_PCL.csv", index=False)
    vp.to_csv(OUT / "c5_between_replicate_sd_by_polymer.csv", index=False)
    return dict(runs=runs, blocked=blocked, two_stage=ts, psk=psk, sign=sc, var=vp)


if __name__ == "__main__":
    r = main()
    for k, v in r.items():
        print(k)
        print(v.round(3).to_string(index=False))
