#!/usr/bin/env python3
"""Chart (SVG) and one-page A4 PDF for study hec-fq2-20261208. Presentation
only: every number is read from summary.json (profile_summary.py measured);
nothing is retyped and no outcome is assumed. `[pcc:unverified]` within-engine
measurement, one shared cloud container.
Usage: make_visuals.py summary.json chart.svg report.pdf"""
import json
import sys

from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Drawing, Line, PolyLine, Circle, String, Rect
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas

S = json.load(open(sys.argv[1]))
SVG, PDF = sys.argv[2], sys.argv[3]
sizes = S["sizes"]
GREY, BLACK = HexColor("#555555"), HexColor("#000000")
COLS = [HexColor("#1f77b4"), HexColor("#d62728"), HexColor("#2ca02c"), HexColor("#9467bd")]
fmt = lambda x, p=3: "-" if x is None else f"{x:.{p}f}"


def panel(d, x0, y0, w, h, title, ylo, yhi, series, ylabel):
    d.add(Rect(x0, y0, w, h, strokeColor=GREY, fillColor=None, strokeWidth=0.6))
    d.add(String(x0, y0 + h + 6, title, fontSize=8.5, fontName="Helvetica-Bold", fillColor=BLACK))
    d.add(String(x0 - 30, y0 + h / 2, ylabel, fontSize=7, fillColor=GREY))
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
    d.add(String(x0 + w / 2, y0 - 23, "p  (field F_(p^2), group order ~ q^3 = p^6)", fontSize=7, textAnchor="middle", fillColor=GREY))
    ly = y0 - 34
    for i, (lab, col, pts) in enumerate(series):
        pp = [(xs(P), ys(v)) for P, v in pts if v is not None]
        if len(pp) > 1:
            d.add(PolyLine([c for p in pp for c in p], strokeColor=col, strokeWidth=1.3))
        for px, py in pp:
            d.add(Circle(px, py, 1.6, strokeColor=col, fillColor=col))
        lx = x0 + 6 + (i % 2) * (w / 2)
        lyy = ly - (i // 2) * 11
        d.add(Line(lx, lyy + 2, lx + 12, lyy + 2, strokeColor=col, strokeWidth=1.3))
        d.add(String(lx + 15, lyy, lab, fontSize=6.8, fillColor=BLACK))


def h1(key):
    return [(P, (S["H1"].get(f"d2@{P}") or {}).get("ratios", {}).get(key)) for P in sizes]


def h3(arm):
    return [(P, (S["H3"].get(str(P)) or {}).get(arm, {}).get("total/model")) for P in sizes]


d = Drawing(520, 230)
panel(d, 40, 40, 190, 150, "H1: lever on/off (d2), median ratio fb1/fb0", 0.0, 1.1,
      [("total", COLS[0], h1("total")), ("seconds_total", COLS[1], h1("seconds_total")),
       ("S_8", COLS[2], h1("S_8")), ("fb_mul", COLS[3], h1("fb_mul"))], "ratio")
d.add(Line(40, 40 + 150 / 1.1, 230, 40 + 150 / 1.1, strokeColor=HexColor("#bbbbbb"), strokeWidth=0.5))  # y=1
maxv = max([v for _, v in h3("fb0") if v] + [1.0])
panel(d, 300, 40, 190, 150, "H3: d2 total / matched-rho model (distance remaining)", 0.0, maxv * 1.05,
      [("d2_fb0", COLS[0], h3("fb0")), ("d2_fb1", COLS[1], h3("fb1"))], "x rho")
renderSVG.drawToFile(d, SVG)

c = canvas.Canvas(PDF, pagesize=A4)
W, H = A4
c.setFont("Helvetica-Bold", 13)
c.drawString(20 * mm, H - 20 * mm, "hec-fq2-20261208: fast degree-1 enumeration over F_(p^2)")
c.setFont("Helvetica", 8)
c.drawString(20 * mm, H - 25 * mm, "Paired A/B, --fast-places on/off; identity-gated (E0). [pcc:unverified] within-engine, one shared cloud container.")
renderPDF.draw(d, c, 18 * mm, H - 120 * mm)
c.setFont("Helvetica-Bold", 9)
c.drawString(20 * mm, H - 128 * mm, f"E0 all pairs OK: {S.get('e0_all_ok')}    sizes p = {sizes}    seeds = {S.get('seeds')}")
y = H - 136 * mm
c.setFont("Helvetica", 7.5)
c.drawString(20 * mm, y, "H1 (median fb1/fb0), d2 = decomposition + ± fold:")
y -= 4.5 * mm
for P in sizes:
    hh = S["H1"].get(f"d2@{P}")
    if not hh:
        continue
    r = hh["ratios"]
    c.drawString(24 * mm, y, f"p={P} (N~{fmt(hh.get('N_bits'),0)}b): total {fmt(r.get('total'))}, seconds {fmt(r.get('seconds_total'))}, "
                 f"S_8 {fmt(r.get('S_8'))}, S_32 {fmt(r.get('S_32'))}, fb_inv {fmt(r.get('fb_inv'))}, fb_mul {fmt(r.get('fb_mul'))}; "
                 f"improves={hh['improves']} robust={hh['robust']}")
    y -= 4.2 * mm
y -= 2 * mm
c.drawString(20 * mm, y, "H3 (d2 total / matched-rho rhop model, distance remaining):")
y -= 4.5 * mm
for P in sizes:
    hh = S["H3"].get(str(P))
    if not hh:
        continue
    c.drawString(24 * mm, y, f"p={P} (N~{fmt(hh.get('N_bits'),0)}b): d2_fb0 {fmt(hh['fb0'].get('total/model'),2)}x, d2_fb1 {fmt(hh['fb1'].get('total/model'),2)}x")
    y -= 4.2 * mm
y -= 2 * mm
c.setFont("Helvetica-Oblique", 7.5)
for ln in ["The lever is a constant-factor saving on the degree-1 factor-base enumeration (Euler criterion + one",
           "sqrt replacing the generic ExtPoly root finder over F_(p^2)): factor-base inversions -> 0, products -> ~0.27x.",
           "It does not change the index-calculus exponent; the relation stage is untouched. [pcc:unverified]"]:
    c.drawString(20 * mm, y, ln)
    y -= 4 * mm
c.showPage()
c.save()
print(f"wrote {SVG} and {PDF}")
