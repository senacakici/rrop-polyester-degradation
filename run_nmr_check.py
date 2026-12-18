"""Stage 5: cross-check the digitised Fig. 6 values against the raw 1H NMR spectra deposited with the ESI.

    python run_nmr_check.py

The ESI data include the 1H spectra behind Fig. S13 (PCL: pristine, 10 min, 5 h) and Fig. S14 (PMe-MDO:
pristine, 10 min, 5 h) as JCAMP-DX files. For each spectrum this script integrates
  - the ester OCH2 region (3.98-4.16 ppm), 2 H per intact ester, and
  - the 3.60-3.72 ppm region, which holds the new HOCH2 (2 H per cleaved ester, triplet near 3.64 ppm)
    and, where methanol took part, the methyl ester OCH3 (3 H per cleaved ester, singlet at 3.66 ppm).
Two limiting readings of the degree of hydrolysis follow:
  DH_2H: the 3.6 ppm region counted as HOCH2 only (the ESI formula read literally),
  DH_5H: the 3.6 ppm region counted as HOCH2 + OCH3, i.e. every cleavage gives a methyl ester.
Spectra are re-referenced to CHCl3 at 7.26 ppm first. Writes results/hydrolysis/h_nmr_crosscheck.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from degkin import jcamp as J  # noqa: E402

SRC = ROOT / "data" / "source"
OUT = ROOT / "results" / "hydrolysis"

# sample identity: S13 holds three pages (order checked below by the size of the 3.6 ppm signal);
# S14 titles name the time ("214e" is the pristine polymer)
FIG6 = ROOT / "data" / "digitised" / "fig6_degree_of_hydrolysis.csv"


def reference(ppm, y):
    m = (ppm > 7.1) & (ppm < 7.4)
    return ppm - (float(ppm[m][np.argmax(y[m])]) - 7.26)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for fname, polymer in (("nmr_s13.jdx", "PCL"), ("nmr_s14.jdx", "PMe-MDO")):
        specs = J.read_1h_spectra(SRC / fname)
        for s in specs:
            if s["n_decoded"] != s["n_expected"]:
                raise RuntimeError(f"{fname}: decoded {s['n_decoded']} of {s['n_expected']} points")
            x = reference(s["ppm"], s["y"])
            io = J.integrate(x, s["y"], 3.98, 4.16)
            i36 = J.integrate(x, s["y"], 3.60, 3.72)
            rows.append(dict(polymer=polymer, file=fname, spectrum=s["title"], I_OCH2=io, I_3p6=i36,
                             DH_2H=i36 / (i36 + io), DH_5H=(i36 / 5) / ((i36 / 5) + (io / 2)),
                             stored_integrals=s["stored_integrals"]))
    df = pd.DataFrame(rows)
    # assign times: within each polymer, rank by DH (pristine < 10 min < 5 h), and check against titles where present
    df["time_min"] = np.nan
    for pol, g in df.groupby("polymer"):
        order = g.sort_values("DH_5H").index
        df.loc[order, "time_min"] = [0, 10, 300]
    for i, r in df.iterrows():
        t = r.spectrum
        if "10min" in t and r.time_min != 10 or "5h" in t and "page" not in t and r.time_min != 300:
            raise RuntimeError(f"time assignment disagrees with the title: {t}")
    fig6 = pd.read_csv(FIG6).groupby(["polymer", "time_min"])["degree_of_hydrolysis"].mean().rename("DH_fig6")
    df = df.merge(fig6.reset_index(), on=["polymer", "time_min"], how="left")
    # the authors' own stored integrals (S14 only): same two readings
    def stored_dh(st, five):
        if len(st) < 2 or not (st[0][0] > 3.9 and 3.5 < st[1][0] < 3.8):
            return np.nan
        io, i36 = st[0][2], st[1][2]
        return (i36 / 5) / ((i36 / 5) + (io / 2)) if five else i36 / (i36 + io)
    df["DH_2H_stored_integrals"] = [stored_dh(s, False) for s in df.stored_integrals]
    df["DH_5H_stored_integrals"] = [stored_dh(s, True) for s in df.stored_integrals]
    df = df.drop(columns="stored_integrals")
    df.to_csv(OUT / "h_nmr_crosscheck.csv", index=False)
    return df


if __name__ == "__main__":
    print(main().round(4).to_string(index=False))
