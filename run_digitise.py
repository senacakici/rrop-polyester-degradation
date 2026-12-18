"""Stage 4: digitise Fig. 6 (chemical hydrolysis) and Fig. S15 (biodegradation curves) of Mousa et al. 2023,
and check the transcribed Table 2 against the article PDF.

    python run_digitise.py

Inputs (data/source/): mousa2023_article.pdf, mousa2023_esi.pdf (CC BY; see README).
Writes data/digitised/*.csv and *.png. Deterministic.
"""
import re
import sys
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import pdfplumber
import pypdfium2 as pdfium

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "data" / "source"
OUT = ROOT / "data" / "digitised"


def page_images(pdf_path, page_index):
    page = pdfium.PdfDocument(str(pdf_path))[page_index]
    objs = [o for o in page.get_objects() if o.type == pdfium.raw.FPDF_PAGEOBJ_IMAGE]
    return [o.get_bitmap(render=False).to_pil().convert("RGB") for o in objs]


# ------------------------------------------------------------------------------------------ Fig. 6
FIG6_MASKS = {
    "PCL": lambda R, G, B: (R < 70) & (G < 70) & (B < 70),
    "PMDO-DB 10%": lambda R, G, B: (R > 200) & (G > 100) & (G < 190) & (B < 90),
    "PMDO-DB 18%": lambda R, G, B: (G > 90) & (R < 80) & (B < 80),
    "PMe-MDO": lambda R, G, B: (R > 140) & (R < 230) & (G > 80) & (G < 160) & (B > 80) & (B < 160) & (R - G > 30),
}


def digitise_fig6(img):
    a = np.asarray(img).astype(int)
    R, G, B = a[..., 0], a[..., 1], a[..., 2]
    dark = a.mean(axis=2) < 100
    ax_x = int(np.argmax(dark[:, :250].sum(axis=0)))
    left = dark[:, ax_x - 9:ax_x - 1].sum(axis=1)
    rows = np.where(left >= 6)[0]
    ticks = [g.mean() for g in np.split(rows, np.where(np.diff(rows) > 1)[0] + 1) if len(g)]
    ax_y = int(np.argmax(dark[400:].sum(axis=1))) + 400
    ticks = np.array(sorted(t for t in ticks if t <= ax_y + 2))[::-1][:11]   # 0, 10, ..., 100 % from the bottom
    if len(ticks) != 11:
        raise RuntimeError(f"expected 11 y ticks, found {len(ticks)}")
    cal = np.polyfit(ticks, np.arange(0, 101, 10), 1)
    cal_resid = float(np.abs(np.arange(0, 101, 10) - np.polyval(cal, ticks)).max())
    below = dark[ax_y + 1:ax_y + 9, :].sum(axis=0)
    cols = np.where(below >= 6)[0]
    xt = [g.mean() for g in np.split(cols, np.where(np.diff(cols) > 1)[0] + 1) if len(g)]
    x0 = min(xt, key=lambda v: abs(v - ax_x))                    # tick at t = 0
    x25 = [v for v in xt if v > x0 + 250][0]                    # tick at t = 25 min (two minor ticks per 25 min)
    x300 = [v for v in xt if v > x25 + 280][0]                  # tick at t = 300 min, after the axis break
    rows_out = []
    for pol, f in FIG6_MASKS.items():
        m = f(R, G, B).astype(np.uint8)
        n, lab, st, cen = cv2.connectedComponentsWithStats(m, 8)
        for i in range(1, n):
            x, y, w, h, area = st[i]
            square_like = abs(int(w) - int(h)) <= 3 and 9 <= w <= 18 and 100 <= area <= 300
            if not square_like or cen[i][0] < x0 + 100:      # drop legend symbols and text
                continue
            t_axis = (cen[i][0] - x0) / (x25 - x0) * 25
            time = 10 if abs(t_axis - 10) < 1 else 30 if abs(t_axis - 30) < 1 else 300 if abs(cen[i][0] - x300) < 6 else None
            if time is None:
                continue
            for pas, ypix in (("A: bounding-box centre", y + (h - 1) / 2), ("B: pixel centroid", cen[i][1])):
                rows_out.append(dict(polymer=pol, time_min=time, x_axis_reading_min=round(t_axis, 2) if time < 300 else np.nan,
                                     digitisation_pass=pas, degree_of_hydrolysis=float(np.polyval(cal, ypix)) / 100))
    out = pd.DataFrame(rows_out).sort_values(["polymer", "time_min", "digitisation_pass"]).reset_index(drop=True)
    counts = out.groupby(["polymer", "digitisation_pass"]).size()
    if not (counts == 3).all():
        raise RuntimeError(f"expected 3 markers per polymer and pass, got\n{counts}")
    meta = dict(y_ticks_px=[round(t, 1) for t in ticks], calibration=cal.tolist(), calibration_max_residual_pct=cal_resid,
                x_tick_0_px=x0, x_tick_25_px=x25, x_tick_300_px=x300)
    return out, meta


# ------------------------------------------------------------------------------------------ Fig. S15
S15_MASKS = {
    "PCL": lambda R, G, B: (R < 60) & (G < 60) & (B < 60),
    "PMDO-DB 10%": lambda R, G, B: (R > 180) & (G > 110) & (G < 200) & (B < 110) & (R - B > 100),
    "PMDO-DB 18%": lambda R, G, B: (G > 90) & (R < 100) & (B < 100) & (G - R > 40),
    "PMe-MDO": lambda R, G, B: (R > 125) & (R < 180) & (G > 80) & (G < 130) & (B > 80) & (B < 130) & (np.abs(G - B) < 18),
}


def s15_calibration(img):
    a = np.asarray(img).astype(int)
    dark = a.mean(axis=2) < 90
    panels = {}
    for inoc, (xa, xb) in {"river water": (0, 690), "activated sludge": (690, a.shape[1])}.items():
        sub = dark[:, xa:xb]
        ax_x = int(np.argmax(sub[:, :200].sum(axis=0))) + xa
        ax_y = int(np.argmax(sub.sum(axis=1)))
        left = dark[:, ax_x - 8:ax_x - 1].sum(axis=1)
        rows = np.where(left >= 5)[0]
        yt = sorted(g.mean() for g in np.split(rows, np.where(np.diff(rows) > 1)[0] + 1) if len(g) and g.mean() > 100)
        below = dark[ax_y + 2:ax_y + 9, ax_x - 5:ax_x + 600].sum(axis=0)
        cols = np.where(below >= 5)[0] + ax_x - 5
        xt = sorted(g.mean() for g in np.split(cols, np.where(np.diff(cols) > 1)[0] + 1) if len(g))
        if len(xt) != 12 or len(yt) != 6:
            raise RuntimeError(f"{inoc}: {len(xt)} x ticks, {len(yt)} y ticks")
        # least-squares calibration over all ticks: x 0..220 d by 20, y 100..0 % by 20
        cx = np.polyfit(xt, np.arange(0, 221, 20), 1)
        cy = np.polyfit(yt, np.arange(100, -1, -20), 1)
        panels[inoc] = dict(cx=cx, cy=cy, x0=xt[0], legend_right=ax_x + 350,
                            resid_day=float(np.abs(np.arange(0, 221, 20) - np.polyval(cx, xt)).max()),
                            resid_pct=float(np.abs(np.arange(100, -1, -20) - np.polyval(cy, yt)).max()))
    return panels


def s15_clusters(img, panels, inoc, pol, day, spread=3):
    a = np.asarray(img).astype(int)
    m = S15_MASKS[pol](a[..., 0], a[..., 1], a[..., 2])
    p = panels[inoc]
    x = int(round(np.polyval(np.polyfit(np.polyval(p["cx"], [0, 1000]), [0, 1000], 1), day)))
    ylo = 258 if x < p["legend_right"] else 128
    ys = []
    for dx in range(-spread, spread + 1):
        col = np.where(m[ylo:544, x + dx])[0] + ylo
        if col.size:
            ys += [g.mean() for g in np.split(col, np.where(np.diff(col) > 1)[0] + 1)]
    ys = sorted(ys)
    merged = []
    for v in ys:
        if merged and abs(v - merged[-1][-1]) <= 3:
            merged[-1].append(v)
        else:
            merged.append([v])
    return [float(np.polyval(p["cy"], np.mean(g))) for g in merged if len(g) >= 2]


def digitise_s15(img, ident):
    panels = s15_calibration(img)
    rows = []
    for _, r in ident.iterrows():
        cl = s15_clusters(img, panels, r.inoculum, r.polymer, r.day)
        best = min(cl, key=lambda v: abs(v - r.approx_value)) if cl else np.nan
        ok = bool(cl) and abs(best - r.approx_value) <= 3
        rows.append(dict(inoculum=r.inoculum, polymer=r.polymer, bio_replicate=r.bio_replicate, day=r.day,
                         biodegradation_pct=round(best, 1) if ok else np.nan, basis=r.basis,
                         source="Fig. S15, digitised"))
    return pd.DataFrame(rows), panels


def s15_readout_check(img, panels, table):
    """Readout accuracy where Table 2 gives the value: nearest crossing of the polymer's colour at that day."""
    rows = []
    for _, r in table.iterrows():
        cl = s15_clusters(img, panels, r.inoculum, r.polymer, r.day)
        if cl:
            v = min(cl, key=lambda c: abs(c - r.biodegradation_mean_pct))
            rows.append(dict(inoculum=r.inoculum, polymer=r.polymer, bio_replicate=r.bio_replicate, day=r.day,
                             table_value=r.biodegradation_mean_pct, s15_reading=round(v, 1),
                             abs_diff=round(abs(v - r.biodegradation_mean_pct), 1)))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------ Table 2 check
def table2_from_pdf(pdf_path):
    with pdfplumber.open(pdf_path) as pdf:
        text = next(t for t in (p.extract_text() or "" for p in pdf.pages) if "Inoculum Polyester Day28" in t)
    seg = text.split("Inoculum Polyester Day28", 1)[1].split("aMeanandstandarddeviation", 1)[0]
    pairs = [(int(a), int(b)) for a, b in re.findall(r"(\d+) ?± ?(\d+)", seg)]
    return pairs


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    art, esi = SRC / "mousa2023_article.pdf", SRC / "mousa2023_esi.pdf"
    fig6 = page_images(art, 8)[1]
    s15 = page_images(esi, 11)[0]
    s12 = page_images(esi, 8)[0]
    fig6.save(OUT / "fig6_extracted.png")
    s15.save(OUT / "figS15_extracted.png")
    s12.save(OUT / "figS12_extracted.png")

    dh, meta = digitise_fig6(fig6)
    dh.to_csv(OUT / "fig6_degree_of_hydrolysis.csv", index=False)
    pd.Series({k: str(v) for k, v in meta.items()}).to_csv(OUT / "fig6_calibration.csv", header=["value"])

    ident = pd.read_csv(OUT / "s15_curve_identification.csv")
    s15d, panels = digitise_s15(s15, ident)
    s15d.to_csv(OUT / "s15_biodegradation_digitised.csv", index=False)
    table = pd.read_csv(ROOT / "data" / "raw" / "mousa2023_table2_biodegradation.csv")
    chk = s15_readout_check(s15, panels, table)
    chk.to_csv(OUT / "s15_readout_vs_table2.csv", index=False)
    pd.DataFrame([dict(inoculum=k, max_tick_residual_day=v["resid_day"], max_tick_residual_pct=v["resid_pct"])
                  for k, v in panels.items()]).to_csv(OUT / "s15_calibration.csv", index=False)

    pdf_pairs = table2_from_pdf(art)
    csv_pairs = list(zip(table.biodegradation_mean_pct.astype(int), table.biodegradation_sd_pct.astype(int)))
    # the CSV is ordered by series then day, the PDF row by row: compare as multisets and in order
    t2 = dict(n_pdf=len(pdf_pairs), n_csv=len(csv_pairs),
              same_multiset=sorted(pdf_pairs) == sorted(csv_pairs), same_order=pdf_pairs == csv_pairs)
    pd.Series(t2).to_csv(OUT / "table2_pdf_check.csv", header=["value"])
    return dict(dh=dh, meta=meta, s15=s15d, readout=chk, table2=t2, panels=panels)


if __name__ == "__main__":
    r = main()
    print(r["table2"])
    print(r["dh"].pivot_table(index=["polymer", "time_min"], columns="digitisation_pass",
                              values="degree_of_hydrolysis").round(4).to_string())
    print("S15 readout vs Table 2: median |diff|", r["readout"].abs_diff.median(), "max", r["readout"].abs_diff.max())
