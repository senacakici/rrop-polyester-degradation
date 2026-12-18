"""Minimal reader for the 1D 1H spectra in MestReNova JCAMP-DX 6.0 exports (XYDATA and NTUPLES pages).

Decodes ASDF compression (SQZ, DIF, DUP) as defined in JCAMP-DX (McDonald & Wilks 1988). Returns spectra
as (ppm, intensity) arrays. Only what this project needs: no 2D processing, no peak tables.
"""
from __future__ import annotations

import re

import numpy as np

SQZ = {"@": 0, **{c: i + 1 for i, c in enumerate("ABCDEFGHI")}, **{c: -(i + 1) for i, c in enumerate("abcdefghi")}}
DIF = {"%": 0, **{c: i + 1 for i, c in enumerate("JKLMNOPQR")}, **{c: -(i + 1) for i, c in enumerate("jklmnopqr")}}
DUP = {**{c: i + 1 for i, c in enumerate("STUVWXYZ")}, "s": 9}
# no exponent form for AFFN numbers: E/e are SQZ characters in ASDF data lines
TOKEN = re.compile(r"[@A-Ia-i%J-Rj-rS-Zs]\d*|[+-]?\d+(?:\.\d*)?")


def _decode_lines(lines: list[str]) -> np.ndarray:
    ys: list[float] = []
    last_was_dif = False
    for line in lines:
        line = line.split("$$")[0].strip()
        if not line:
            continue
        toks = TOKEN.findall(line)
        if not toks:
            continue
        toks = toks[1:]  # first token is the abscissa
        line_vals: list[float] = []
        prev_kind, prev_diff = None, 0.0
        first_y = True
        for t in toks:
            c = t[0]
            if c in SQZ:
                v = float(str(SQZ[c]) + t[1:]) if SQZ[c] >= 0 else -float(str(-SQZ[c]) + t[1:])
                line_vals.append(v)
                prev_kind = "sqz"
            elif c in DIF:
                d = float(str(DIF[c]) + t[1:]) if DIF[c] >= 0 else -float(str(-DIF[c]) + t[1:])
                base = line_vals[-1] if line_vals else ys[-1]
                line_vals.append(base + d)
                prev_kind, prev_diff = "dif", d
            elif c in DUP:
                n = int(str(DUP[c]) + t[1:])
                for _ in range(n - 1):
                    line_vals.append(line_vals[-1] + prev_diff if prev_kind == "dif" else line_vals[-1])
            else:  # plain AFFN number
                line_vals.append(float(t))
                prev_kind = "affn"
            first_y = False
        # Y-check: after a line that ended in DIF form, the next line repeats the last ordinate first
        if last_was_dif and ys and line_vals:
            line_vals = line_vals[1:]
        ys.extend(line_vals)
        last_was_dif = prev_kind == "dif"
    return np.asarray(ys, float)


def _field(block: str, key: str) -> str | None:
    m = re.search(r"^##" + re.escape(key) + r"=\s*(.*)$", block, re.M)
    return m.group(1).strip() if m else None


def read_1h_spectra(path) -> list[dict]:
    """All 1D spectra in a file: XYDATA blocks and each page of an NTUPLES block."""
    text = open(path, encoding="utf-8", errors="replace").read()
    blocks = re.split(r"(?=^##TITLE=)", text, flags=re.M)
    out = []
    for b in blocks:
        dtype = _field(b, "DATA TYPE") or ""
        sf = _field(b, ".OBSERVE FREQUENCY")
        title = re.search(r"\(title, ASCII[^\n]*\n\$\$ ([^\n]*)", b)
        title = title.group(1).strip() if title else ""
        date = _field(b, "LONGDATE")
        if dtype == "NMR SPECTRUM" and "##XYDATA=" in b:
            sf = float(sf)
            firstx, lastx = float(_field(b, "FIRSTX")), float(_field(b, "LASTX"))
            n = int(_field(b, "NPOINTS"))
            yf = float(_field(b, "YFACTOR"))
            body = b.split("##XYDATA=", 1)[1].split("\n", 1)[1]
            body = body.split("\n##", 1)[0]
            y = _decode_lines(body.splitlines())[:n] * yf
            x = np.linspace(firstx, lastx, n) / sf
            ints = re.search(r"##\$OBSERVED INTEGRALS=\s*\(X Y Z\)\n((?:\(.*\)\n)+)", b)
            stored = [tuple(float(v) for v in r.strip("()\n").split(",")) for r in ints.group(1).splitlines()] if ints else []
            out.append(dict(title=title, date=date, ppm=x, y=y, n_decoded=len(y), n_expected=n, stored_integrals=stored))
        elif dtype == "nD NMR SPECTRUM" and "##NTUPLES=" in b and "##PAGE=" in b:
            sf = float(sf)
            first = [float(v) for v in _field(b, "FIRST").split(",")]
            last = [float(v) for v in _field(b, "LAST").split(",")]
            fac = [float(v) for v in _field(b, "FACTOR").split(",")]
            dims = [int(v) for v in _field(b, "VAR_DIM").split(",")]
            n = dims[1]
            pages = re.split(r"^##PAGE=", b, flags=re.M)[1:]
            for k, p in enumerate(pages):
                body = p.split("##DATA TABLE=", 1)[1].split("\n", 1)[1].split("\n##", 1)[0]
                y = _decode_lines(body.splitlines())[:n] * fac[2]
                x = np.linspace(first[1], last[1], n) / sf
                out.append(dict(title=f"{title} | page {k + 1} ({p.splitlines()[0].strip()})", date=date, ppm=x, y=y,
                                n_decoded=len(y), n_expected=n, stored_integrals=[]))
    return out


def integrate(ppm: np.ndarray, y: np.ndarray, lo: float, hi: float, baseline_width: float = 0.03) -> float:
    """Area between lo and hi ppm above a straight baseline through the mean signal just outside the region."""
    order = np.argsort(ppm)
    x, s = ppm[order], y[order]
    left = s[(x >= lo - baseline_width) & (x < lo)].mean()
    right = s[(x > hi) & (x <= hi + baseline_width)].mean()
    m = (x >= lo) & (x <= hi)
    base = left + (right - left) * (x[m] - lo) / (hi - lo)
    return float(np.trapezoid(s[m] - base, x[m]))
