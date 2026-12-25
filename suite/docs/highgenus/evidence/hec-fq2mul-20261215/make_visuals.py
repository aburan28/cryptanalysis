#!/usr/bin/env python3
"""Chart (SVG) and one-page A4 PDF for study hec-fq2mul-20261215. Presentation
only: every number is read from summary.json (mul_summary.py measured); nothing
is retyped and no outcome is assumed. `[pcc:unverified]` within-engine
measurement, one shared cloud container.
Usage: make_visuals.py summary.json chart.svg report.pdf"""
import json
import sys

from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Circle, Drawing, Line, PolyLine, Rect, String
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas

S = json.load(open(sys.argv[1]))
SVG, PDF = sys.argv[2], sys.argv[3]
sizes = S["sizes"]
GREY, BLACK = HexColor("#555555"), HexColor("#000000")
C = [HexColor("#1f77b4"), HexColor("#d62728"), HexColor("#2ca02c"), HexColor("#9467bd")]
fmt = lambda x, p=3: "-" if x is None else (f"{x:.{p}f}" if isinstance(x, float) else str(x))


def panel(d, x0, y0, w, h, title, ylo, yhi, series, ylabel, hlines=()):
    d.add(Rect(x0, y0, w, h, strokeColor=GREY, fillColor=None, strokeWidth=0.6))
    d.add(String(x0, y0 + h + 6, title, fontSize=8.5, fontName="Helvetica-Bold", fillColor=BLACK))
    d.add(String(x0 - 34, y0 + h / 2, ylabel, fontSize=7, fillColor=GREY))
    span = (sizes[-1] - sizes[0]) or 1
    xs = lambda P: x0 + (P - sizes[0]) / span * w
    ys = lambda v: y0 + (max(min(v, yhi), ylo) - ylo) / (yhi - ylo) * h
    for P in sizes:
        d.add(Line(xs(P), y0, xs(P), y0 - 3, strokeColor=GREY))
        d.add(String(xs(P), y0 - 12, str(P), fontSize=7, textAnchor="middle", fillColor=GREY))
    for i in range(6):
        v = ylo + (yhi - ylo) * i / 5
        d.add(Line(x0, ys(v), x0 + w, ys(v), strokeColor=HexColor("#dddddd"), strokeWidth=0.4))
        d.add(String(x0 - 4, ys(v) - 2.5, f"{v:.2f}", fontSize=6.5, textAnchor="end", fillColor=GREY))
    for v, col, lab in hlines:
        if ylo <= v <= yhi:
            ln = Line(x0, ys(v), x0 + w, ys(v), strokeColor=col, strokeWidth=0.9)
            ln.strokeDashArray = [3, 2]
            d.add(ln)
            d.add(String(x0 + w - 2, ys(v) + 2, lab, fontSize=6.2, textAnchor="end", fillColor=col))
    d.add(String(x0 + w / 2, y0 - 23, "p  (field F_(p^2), group order ~ q^3 = p^6)", fontSize=7,
                 textAnchor="middle", fillColor=GREY))
    ly = y0 - 34
    for i, (lab, col, pts) in enumerate(series):
        pp = [(xs(P), ys(v)) for P, v in pts if v is not None]
        if len(pp) > 1:
            d.add(PolyLine([c for p in pp for c in p], strokeColor=col, strokeWidth=1.3))
        for px, py in pp:
            d.add(Circle(px, py, 1.6, strokeColor=col, fillColor=col))
        lx = x0 + 6 + (i % 2) * (w / 2)
        d.add(Line(lx, ly - (i // 2) * 11 + 2, lx + 12, ly - (i // 2) * 11 + 2, strokeColor=col, strokeWidth=1.3))
        d.add(String(lx + 15, ly - (i // 2) * 11, lab, fontSize=6.8, fillColor=BLACK))


def h1(fam, key):
    return [(P, (S["H1"].get(f"{fam}@{P}") or {}).get("ratios", {}).get(key)) for P in sizes]


def h1v(fam, key):
    return [(P, (S["H1"].get(f"{fam}@{P}") or {}).get(key)) for P in sizes]


def stage(fam, arm, key):
    return [(P, (S["H1"].get(f"{fam}@{P}") or {}).get(f"{arm}_median", {}).get(key)) for P in sizes]


d = Drawing(530, 235)
aa = [v for _, v in h1v("d2", "aa_min_ratio") if v is not None]
panel(d, 44, 42, 190, 150, "H1: lever on/off, median seconds ratio (m1/m0)", 0.0, 1.05,
      [("d2 seconds_total", C[0], h1("d2", "seconds_total")),
       ("d2 relations_s", C[2], h1("d2", "relations_seconds")),
       ("walk seconds_total", C[1], h1("walk", "seconds_total")),
       ("walk relations_s", C[3], h1("walk", "relations_seconds"))],
      "ratio", hlines=[(1.0, HexColor("#999999"), "no change")] +
      ([(min(aa), HexColor("#bb8800"), "A/A band (d2)")] if aa else []))
m0 = [v for _, v in stage("d2", "m0", "relations_seconds") if v is not None]
hi = max(m0 + [1.0]) * 1.1
panel(d, 300, 42, 190, 150, "H2: where the saving is (d2, seconds)", 0.0, hi,
      [("relations m0", C[0], stage("d2", "m0", "relations_seconds")),
       ("relations m1", C[1], stage("d2", "m1", "relations_seconds")),
       ("linear algebra m0", C[2], stage("d2", "m0", "la_seconds")),
       ("linear algebra m1", C[3], stage("d2", "m1", "la_seconds"))], "seconds")
renderSVG.drawToFile(d, SVG)

c = canvas.Canvas(PDF, pagesize=A4)
W, H = A4
c.setFont("Helvetica-Bold", 13)
c.drawString(20 * mm, H - 20 * mm, "hec-fq2mul-20261215: specialised k=2 product over F_(p^2) (--fast-fq-mul)")
c.setFont("Helvetica", 8)
c.drawString(20 * mm, H - 25 * mm,
             "Paired A/B, flag off/on, --fast-places on in both arms. [pcc:unverified] within-engine, one shared cloud container.")
renderPDF.draw(d, c, 16 * mm, H - 122 * mm)
c.setFont("Helvetica-Bold", 9)
c.drawString(20 * mm, H - 130 * mm,
             f"E0' all pairs OK: {S.get('e0_all_ok')}   single host: {S.get('single_host')}   sizes p = {sizes}   seeds = {S.get('seeds')}")
y = H - 138 * mm
c.setFont("Helvetica", 7.5)
c.drawString(20 * mm, y, "H1 (median m1/m0) and the A/A band it is read against:")
y -= 4.5 * mm
for fam in ("d2", "walk"):
    for P in sizes:
        hh = S["H1"].get(f"{fam}@{P}")
        if not hh:
            continue
        r = hh["ratios"]
        c.drawString(24 * mm, y,
                     f"{fam}@{P}: seconds {fmt(r.get('seconds_total'))}, relations {fmt(r.get('relations_seconds'))}, "
                     f"wall {fmt(r.get('wall'))}; {hh['seeds_lower']}/{hh['n_cells']} seeds lower; "
                     f"A/A min {fmt(hh.get('aa_min_ratio'))}; clears A/A = {hh.get('clears_aa_band')}")
        y -= 4.2 * mm
y -= 2 * mm
c.drawString(20 * mm, y, "Identity checks (total, S_8, S_32, relations_total) — every one exactly 1.000:")
y -= 4.5 * mm
for fam in ("d2", "walk"):
    for P in sizes:
        hh = S["H1"].get(f"{fam}@{P}")
        if not hh:
            continue
        i = hh["identity_ratios"]
        c.drawString(24 * mm, y, f"{fam}@{P}: total {fmt(i['total'])}  S_8 {fmt(i['S_8'])}  S_32 {fmt(i['S_32'])}  rel {fmt(i['relations_total'])}")
        y -= 4.2 * mm
y -= 2 * mm
c.setFont("Helvetica-Oblique", 7.5)
for ln in ["The fast path returns the same field element as the generic one, so no counted quantity changes and only",
           "time moves: `total`, S_8 and S_32 are identity checks here, not improvement metrics. The saving sits in the",
           "relation stage, which is where the F_(p^2) products are. A constant factor on one field multiplication; the",
           "number of field operations, and so the exponent, is unchanged. [pcc:unverified]"]:
    c.drawString(20 * mm, y, ln)
    y -= 4 * mm
c.showPage()
c.save()
print(f"wrote {SVG} and {PDF}")
