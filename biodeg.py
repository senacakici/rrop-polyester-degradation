"""Biodegradation (OECD 301D) analysis of Table 2 in Mousa et al. 2023, following docs/03_method.md.

All functions take the long table data/raw/mousa2023_table2_biodegradation.csv
(columns: inoculum, polymer, bio_replicate, day, biodegradation_mean_pct, biodegradation_sd_pct).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, stats

POLYMERS = ["PCL", "PMDO-DB 10%", "PMDO-DB 18%", "PMe-MDO"]
INOCULA = ["river water", "activated sludge"]
LEVEL = 60.0


# ---------------------------------------------------------------- B1: time to 60 %
def time_to_level(bio: pd.DataFrame, level: float = LEVEL) -> pd.DataFrame:
    """Interval (last day below, first day at or above] per replicate series; censored if never reached."""
    rows = []
    for (inoc, pol, rep), g in bio.groupby(["inoculum", "polymer", "bio_replicate"], sort=False):
        g = g.sort_values("day")
        days = np.r_[0, g["day"].to_numpy()]
        vals = np.r_[0.0, g["biodegradation_mean_pct"].to_numpy()]
        sds = np.r_[0.0, g["biodegradation_sd_pct"].to_numpy()]
        hit = np.flatnonzero(vals >= level)
        if hit.size:
            j = hit[0]
            rows.append(dict(inoculum=inoc, polymer=pol, bio_replicate=rep, reached=True,
                             lower_day=int(days[j - 1]), upper_day=int(days[j]),
                             value_at_crossing=vals[j], sd_at_crossing=sds[j],
                             crossing_uncertain=bool(vals[j] - sds[j] < level),
                             result=f"{int(days[j - 1])}-{int(days[j])} d"))
        else:
            rows.append(dict(inoculum=inoc, polymer=pol, bio_replicate=rep, reached=False,
                             lower_day=int(days[-1]), upper_day=np.nan, value_at_crossing=np.nan,
                             sd_at_crossing=np.nan, crossing_uncertain=False,
                             result=f"not reached by day {int(days[-1])} ({vals[-1]:.0f} %)"))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- B2: replicate variability
def replicate_variability(bio: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    w = bio.pivot_table(index=["inoculum", "polymer", "day"], columns="bio_replicate",
                        values="biodegradation_mean_pct").dropna().reset_index()
    w.columns.name = None
    w = w.rename(columns={1: "rep1", 2: "rep2"})
    w["abs_diff"] = (w["rep1"] - w["rep2"]).abs()
    bottle = bio.groupby("day")["biodegradation_sd_pct"].median().rename("median_bottle_sd")
    per_day = w.groupby("day").agg(n_pairs=("abs_diff", "size"), median_abs_diff=("abs_diff", "median"),
                                   max_abs_diff=("abs_diff", "max"),
                                   pooled_between_sd=("abs_diff", lambda d: float(np.sqrt(np.mean(d ** 2 / 2)))))
    per_day = per_day.join(bottle).reset_index()
    return w, per_day


# ---------------------------------------------------------------- B3: model-free contrasts
CONTRASTS = [("PMe-MDO", "PCL", "side group"), ("PMDO-DB 10%", "PCL", "branched PMDO vs PCL"),
             ("PMDO-DB 18%", "PCL", "branched PMDO vs PCL"), ("PMDO-DB 18%", "PMDO-DB 10%", "more branching")]


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    m = len(p)
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj


def model_free_contrasts(bio: pd.DataFrame, days=(28, 56)) -> pd.DataFrame:
    w, _ = replicate_variability(bio)
    rows = []
    for day in days:
        wd = w[w["day"] == day]
        if len(wd) != 8:
            raise ValueError(f"day {day}: {len(wd)} complete groups, expected 8")
        s = float(np.sqrt(np.mean(wd["abs_diff"] ** 2 / 2)))
        df = len(wd)
        tcrit = stats.t.ppf(0.975, df)
        means = wd.set_index(["inoculum", "polymer"])[["rep1", "rep2"]].mean(axis=1)
        for inoc in INOCULA:
            for a, b, label in CONTRASTS:
                d = means[(inoc, a)] - means[(inoc, b)]
                rows.append(dict(day=day, inoculum=inoc, contrast=f"{a} - {b}", meaning=label,
                                 mean_a=means[(inoc, a)], mean_b=means[(inoc, b)], difference=d,
                                 ci_low=d - tcrit * s, ci_high=d + tcrit * s, pooled_sd=s, df=df,
                                 p=2 * stats.t.sf(abs(d) / s, df)))
    out = pd.DataFrame(rows)
    out["p_holm"] = holm(out["p"].to_numpy())
    return out


# ---------------------------------------------------------------- B4: first-order model
class FirstOrder:
    """D(t) = Dmax_i (1 - exp(-k_g t)); k_g = k_PCL,i * r_g (r_PCL = 1).

    theta = [Dmax_river, Dmax_sludge, log k_PCL river, log r10, log r18, log rMe, log k_PCL sludge, log r10, log r18, log rMe]
    With shared_dmax=True the first two entries are tied (theta has 9 entries, one Dmax).
    """

    def __init__(self, data: pd.DataFrame, shared_dmax: bool = False, weights: np.ndarray | None = None,
                 fixed_dmax: float | None = None, inocula: list[str] | None = None):
        self.inocula = list(inocula or INOCULA)
        self.d = data[data["inoculum"].isin(self.inocula)].reset_index(drop=True)
        self.t = self.d["day"].to_numpy(float)
        self.y = self.d["biodegradation_mean_pct"].to_numpy(float)
        self.w = np.ones_like(self.y) if weights is None else np.asarray(weights, float)[data["inoculum"].isin(self.inocula).to_numpy()]
        self.shared = shared_dmax
        self.fixed = fixed_dmax
        self.i_inoc = self.d["inoculum"].map({k: i for i, k in enumerate(self.inocula)}).to_numpy()
        self.i_pol = self.d["polymer"].map({k: i for i, k in enumerate(POLYMERS)}).to_numpy()
        ni = len(self.inocula)
        self.n_dmax = 0 if fixed_dmax is not None else (1 if (shared_dmax or ni == 1) else ni)
        self.names = (([] if fixed_dmax is not None else (["Dmax"] if self.n_dmax == 1 and ni > 1 else
                       [f"Dmax | {i}" for i in self.inocula]))
                      + [f"{'log k' if p == 'PCL' else 'log r'} {p} | {i}" for i in self.inocula for p in POLYMERS])

    def unpack(self, th):
        th = np.asarray(th, float)
        ni = len(self.inocula)
        if self.fixed is not None:
            dmax = np.full(ni, float(self.fixed))
        elif self.n_dmax == 1:
            dmax = np.full(ni, th[0])
        else:
            dmax = th[:ni]
        lk = th[self.n_dmax:].reshape(ni, 4)  # [inoculum, polymer]
        logk = lk[:, :1] + np.c_[np.zeros((ni, 1)), lk[:, 1:]]
        return dmax, np.exp(logk)

    def predict(self, th, t=None, i_inoc=None, i_pol=None):
        dmax, k = self.unpack(th)
        t = self.t if t is None else t
        ii = self.i_inoc if i_inoc is None else i_inoc
        ip = self.i_pol if i_pol is None else i_pol
        return dmax[ii] * (1 - np.exp(-k[ii, ip] * t))

    def resid(self, th):
        return np.sqrt(self.w) * (self.y - self.predict(th))

    def ss(self, th):
        return float(np.sum(self.resid(th) ** 2))

    def start(self):
        th = []
        th += [65.0] * self.n_dmax
        for _ in self.inocula:
            th += [np.log(0.02), 0.0, 0.0, np.log(0.2)]
        return np.array(th)

    def fit(self, start=None, fix: dict | None = None):
        """Least squares; `fix` holds {index: value} for profiling."""
        start = self.start() if start is None else np.asarray(start, float)
        fix = fix or {}
        free = [j for j in range(len(start)) if j not in fix]
        lo = np.full(len(start), -np.inf)
        hi = np.full(len(start), np.inf)
        lo[: self.n_dmax] = 1.0
        hi[: self.n_dmax] = 400.0
        lo[self.n_dmax:] = -15.0
        hi[self.n_dmax:] = 15.0

        def full(x):
            th = start.copy()
            th[free] = x
            for j, v in fix.items():
                th[j] = v
            return th

        x0 = np.clip(start[free], lo[free] + 1e-9, hi[free] - 1e-9)
        best = None
        for jitter in (0.0, 0.5, -0.5):
            x_init = x0.copy()
            x_init[np.array(free) >= self.n_dmax] += jitter
            x_init = np.clip(x_init, lo[free] + 1e-9, hi[free] - 1e-9)
            r = optimize.least_squares(lambda x: self.resid(full(x)), x_init, bounds=(lo[free], hi[free]),
                                       method="trf", x_scale="jac", max_nfev=20000, ftol=1e-12, xtol=1e-12)
            if best is None or r.cost < best.cost:
                best = r
        return full(best.x), 2 * best.cost

    def profile_ci(self, theta_hat, ss_hat, j, n_par=None, step=None, limit=None):
        """95 % profile interval for parameter j (F-based threshold); NaN/inf where unbounded."""
        n = len(self.y)
        p = len(theta_hat) if n_par is None else n_par
        thr = ss_hat * (1 + stats.f.ppf(0.95, 1, n - p) / (n - p))
        is_dmax = j < self.n_dmax
        step = step or (5.0 if is_dmax else 0.25)
        limit = limit or ((1.0, 400.0) if is_dmax else (theta_hat[j] - 12, theta_hat[j] + 12))

        def g(v):
            th, s = self.fit(start=theta_hat, fix={j: v})
            return s - thr

        out = []
        for direction, bound in ((-1, limit[0]), (1, limit[1])):
            a = theta_hat[j]
            b = a
            found = False
            while (b - bound) * direction < 0:
                b_next = b + direction * step
                if (b_next - bound) * direction > 0:
                    b_next = bound
                if g(b_next) > 0:
                    out.append(optimize.brentq(g, b, b_next, xtol=1e-6) if direction < 0 else
                               optimize.brentq(g, b, b_next, xtol=1e-6))
                    found = True
                    break
                b = b_next
                if b == bound:
                    break
            if not found:
                out.append(-np.inf if direction < 0 else np.inf)
        return tuple(out)


def lack_of_fit(model: FirstOrder, theta: np.ndarray, n_par: int) -> dict:
    """Classical lack-of-fit F test: cells are inoculum x polymer x day."""
    d = model.d.assign(fit=model.predict(theta), y=model.y)
    cells = d.groupby(["inoculum", "polymer", "day"])
    ss_pe = float(cells["y"].apply(lambda v: np.sum((v - v.mean()) ** 2)).sum())
    n_cells = cells.ngroups
    df_pe = len(d) - n_cells
    ss_res = float(np.sum((d["y"] - d["fit"]) ** 2))
    ss_lof = ss_res - ss_pe
    df_lof = n_cells - n_par
    F = (ss_lof / df_lof) / (ss_pe / df_pe)
    return dict(n=len(d), cells=n_cells, n_par=n_par, ss_res=ss_res, ss_pure_error=ss_pe, df_pure_error=df_pe,
                ss_lack_of_fit=ss_lof, df_lack_of_fit=df_lof, F=F, p=float(stats.f.sf(F, df_lof, df_pe)),
                rmse=np.sqrt(ss_res / len(d)), pure_error_sd=np.sqrt(ss_pe / df_pe))


def nested_f(ss_small, p_small, ss_big, p_big, n):
    F = ((ss_small - ss_big) / (p_big - p_small)) / (ss_big / (n - p_big))
    return F, float(stats.f.sf(F, p_big - p_small, n - p_big))


def per_series_k(bio: pd.DataFrame, dmax: dict) -> pd.DataFrame:
    """One apparent first-order k per replicate series with Dmax fixed per inoculum (a curve summary, not a mechanism constant)."""
    rows = []
    for (inoc, pol, rep), g in bio.groupby(["inoculum", "polymer", "bio_replicate"], sort=False):
        t = g["day"].to_numpy(float)
        y = g["biodegradation_mean_pct"].to_numpy(float)
        D = dmax[inoc]
        f = lambda lk: np.sum((y - D * (1 - np.exp(-np.exp(lk) * t))) ** 2)
        r = optimize.minimize_scalar(f, bounds=(-15, 5), method="bounded", options=dict(xatol=1e-9))
        at_bound = r.x > 4.9
        rows.append(dict(inoculum=inoc, polymer=pol, bio_replicate=rep, n_points=len(t),
                         k_per_day=np.exp(r.x) if not at_bound else np.inf, rmse=np.sqrt(r.fun / len(t))))
    return pd.DataFrame(rows)

