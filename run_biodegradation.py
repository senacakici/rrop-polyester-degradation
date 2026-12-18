"""Stages 4-5, biodegradation part: analysis of Table 2 of Mousa et al. 2023 as fixed in docs/03_method.md.

    python run_biodegradation.py

Writes results/biodegradation/*.csv. Deterministic: no random numbers are used.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from degkin import biodeg as B  # noqa: E402

OUT = ROOT / "results" / "biodegradation"


def support_tests(bio):
    """S1-S3 for the joint model and for each inoculum alone."""
    rows = []
    joint = B.FirstOrder(bio)
    thj, ssj = joint.fit()
    lof = B.lack_of_fit(joint, thj, len(thj))
    dmax_j, _ = joint.unpack(thj)
    for idx, inoc in enumerate(B.INOCULA):
        lo, hi = joint.profile_ci(thj, ssj, idx)
        rows.append(dict(model="joint (both inocula)", inoculum=inoc, Dmax=dmax_j[idx], Dmax_low=lo, Dmax_high=hi,
                         S1_plateau_bounded_40_100=bool(np.isfinite(lo) and np.isfinite(hi) and lo >= 40 and hi <= 100),
                         lof_F=lof["F"], lof_p=lof["p"], S2_no_lack_of_fit=bool(lof["p"] > 0.05)))
    for inoc in B.INOCULA:
        m = B.FirstOrder(bio, inocula=[inoc])
        th, ss = m.fit()
        lo, hi = m.profile_ci(th, ss, 0)
        lf = B.lack_of_fit(m, th, len(th))
        rows.append(dict(model="single inoculum", inoculum=inoc, Dmax=th[0], Dmax_low=lo, Dmax_high=hi,
                         S1_plateau_bounded_40_100=bool(np.isfinite(lo) and np.isfinite(hi) and lo >= 40 and hi <= 100),
                         lof_F=lf["F"], lof_p=lf["p"], S2_no_lack_of_fit=bool(lf["p"] > 0.05)))
    tests = pd.DataFrame(rows)

    # S3 per group, against the single-inoculum plateau
    dmax_single = dict(zip(tests.loc[tests.model == "single inoculum", "inoculum"],
                           tests.loc[tests.model == "single inoculum", "Dmax"]))
    s3 = bio.groupby(["inoculum", "polymer"])["biodegradation_mean_pct"].max().rename("max_observed").reset_index()
    s3["Dmax_fitted"] = s3["inoculum"].map(dmax_single)
    s3["S3_plateau_approached"] = s3["max_observed"] >= s3["Dmax_fitted"] - 10

    resid = bio.assign(fitted_joint=joint.predict(thj), residual_joint=joint.y - joint.predict(thj))
    return tests, s3, resid, lof


def river_model(bio):
    m = B.FirstOrder(bio, inocula=["river water"])
    th, ss = m.fit()
    rows = []
    for j, nm in enumerate(m.names):
        lo, hi = m.profile_ci(th, ss, j)
        if nm.startswith("Dmax"):
            rows.append(dict(parameter="Dmax (% ThOD)", estimate=th[j], ci_low=lo, ci_high=hi))
        elif nm.startswith("log k"):
            rows.append(dict(parameter="apparent k, PCL (1/day)", estimate=np.exp(th[j]), ci_low=np.exp(lo), ci_high=np.exp(hi)))
        else:
            pol = nm.split("log r ")[1].split(" |")[0]
            rows.append(dict(parameter=f"apparent k ratio {pol} / PCL", estimate=np.exp(th[j]), ci_low=np.exp(lo),
                             ci_high=np.exp(hi)))
    pars = pd.DataFrame(rows)
    dmax, k = m.unpack(th)
    kk = pd.DataFrame(dict(polymer=B.POLYMERS, apparent_k_per_day=k[0], half_time_to_plateau_day=np.log(2) / k[0]))
    lof = B.lack_of_fit(m, th, len(th))
    return m, th, ss, pars, kk, lof


def summarize(model, th):
    dmax, k = model.unpack(th)
    k = k[0]
    return dict(Dmax=dmax[0], k_PCL=k[0], ratio_PMDO10=k[1] / k[0], ratio_PMDO18=k[2] / k[0], ratio_PMeMDO=k[3] / k[0])


def river_sensitivity(bio, m, th):
    rows = [dict(variant="primary: unweighted", **summarize(m, th))]
    w = 1 / np.maximum(bio["biodegradation_sd_pct"].to_numpy(float), 3) ** 2
    mw = B.FirstOrder(bio, inocula=["river water"], weights=w)
    thw, _ = mw.fit()
    rows.append(dict(variant="weighted 1/max(SD,3)^2", **summarize(mw, thw)))
    for pol in B.POLYMERS:
        for rep in (1, 2):
            sub = bio[~((bio.inoculum == "river water") & (bio.polymer == pol) & (bio.bio_replicate == rep))]
            ml = B.FirstOrder(sub, inocula=["river water"])
            thl, _ = ml.fit()
            rows.append(dict(variant=f"leave out {pol} replicate {rep}", **summarize(ml, thl)))
    for D in (60, 70, 80, 100):
        mf = B.FirstOrder(bio, inocula=["river water"], fixed_dmax=D)
        thf, _ = mf.fit()
        rows.append(dict(variant=f"Dmax fixed at {D} %", **summarize(mf, thf)))
    return pd.DataFrame(rows)


def sludge_conditional(bio):
    """Sludge plateau is not determined (S1 fails): k ratios only conditional on an assumed plateau."""
    rows = []
    for D in (60, 70, 80, 100):
        mf = B.FirstOrder(bio, inocula=["activated sludge"], fixed_dmax=D)
        thf, ssf = mf.fit()
        rows.append(dict(assumed_Dmax=D, ss=ssf, **summarize(mf, thf)))
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    bio = pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")

    t60 = B.time_to_level(bio)
    pairs, by_day = B.replicate_variability(bio)
    con = B.model_free_contrasts(bio)
    tests, s3, resid, lof_joint = support_tests(bio)
    m, th, ss, pars, kk, lof_river = river_model(bio)
    sens = river_sensitivity(bio, m, th)
    psk = B.per_series_k(bio[bio.inoculum == "river water"], {"river water": th[0]})
    cond = sludge_conditional(bio)

    t60.to_csv(OUT / "b1_time_to_60.csv", index=False)
    pairs.to_csv(OUT / "b2_replicate_pairs.csv", index=False)
    by_day.to_csv(OUT / "b2_replicate_by_day.csv", index=False)
    con.to_csv(OUT / "b3_structure_contrasts.csv", index=False)
    tests.to_csv(OUT / "b4_support_tests.csv", index=False)
    s3.to_csv(OUT / "b4_plateau_approached.csv", index=False)
    resid.to_csv(OUT / "b4_residuals_joint_model.csv", index=False)
    pd.DataFrame([dict(model="joint", **lof_joint), dict(model="river water", **lof_river)]).to_csv(
        OUT / "b4_lack_of_fit.csv", index=False)
    pars.to_csv(OUT / "b5_river_parameters.csv", index=False)
    kk.to_csv(OUT / "b5_river_rate_constants.csv", index=False)
    sens.to_csv(OUT / "b5_river_sensitivity.csv", index=False)
    psk.to_csv(OUT / "b5_river_per_replicate_k.csv", index=False)
    cond.to_csv(OUT / "b5_sludge_conditional_on_assumed_plateau.csv", index=False)
    return dict(t60=t60, by_day=by_day, con=con, tests=tests, s3=s3, resid=resid, pars=pars, kk=kk,
                sens=sens, psk=psk, cond=cond, river_model=(m, th), lof_joint=lof_joint, lof_river=lof_river)


if __name__ == "__main__":
    r = main()
    print(r["tests"].round(3).to_string(index=False))
    print(r["pars"].round(4).to_string(index=False))
