"""How many independent biological replicates would a follow-up biodegradation test need? (input to the proposal)

Two-sided two-sample t-test, alpha = 0.05, power 0.80, for a difference in biodegradation (percentage points of ThOD)
between two polymers at one day. The SD is the pooled between-replicate SD of Table 2 (results/biodegradation/
b2_replicate_by_day.csv: 12.7 points at day 28, 9.0 at day 56). Also gives the power of the present design (n = 2).

    python run_power.py

Writes results/power_replicates.csv.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent


def power(n, delta, sd, alpha=0.05):
    df = 2 * n - 2
    nc = delta / (sd * np.sqrt(2 / n))
    tc = stats.t.ppf(1 - alpha / 2, df)
    return 1 - stats.nct.cdf(tc, df, nc) + stats.nct.cdf(-tc, df, nc)


def main():
    by_day = pd.read_csv(ROOT / "results" / "biodegradation" / "b2_replicate_by_day.csv")
    sd_col = [c for c in by_day.columns if "pooled" in c.lower() and "sd" in c.lower()][0]
    rows = []
    for day in (28, 56):
        sd = float(by_day.loc[by_day.day == day, sd_col].iloc[0])
        for delta in (10, 15, 20):
            n = next(n for n in range(2, 500) if power(n, delta, sd) >= 0.80)
            rows.append(dict(day=day, between_replicate_sd=round(sd, 1), difference_points=delta,
                             replicates_needed_per_polymer=n, power_at_that_n=round(power(n, delta, sd), 3),
                             power_with_2_replicates=round(power(2, delta, sd), 3)))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "power_replicates.csv", index=False)
    return out


if __name__ == "__main__":
    print(main().to_string(index=False))
