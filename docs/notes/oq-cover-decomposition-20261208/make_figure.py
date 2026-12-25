#!/usr/bin/env python3
"""Scaling figure (SVG) + one-page report (PDF) for the Õ(q) cover-and-decomposition note.

Presentation only: no engine code, no run. Every measured number below is read
(by hand, with the source in a comment) from this repository's committed evidence
READMEs; nothing is produced by this script beyond the plot and the PDF. The
authoritative log-log slopes are the seed-bootstrap fits in those READMEs; the
dashed fit lines drawn here are a plain 4-point OLS for the eye only, and the
caption cites the README slope beside each.

Usage: python3 -I make_figure.py oq-scaling.svg oq-cover-decomposition.pdf

`[pcc:unverified]` within-engine measurement on one shared cloud container.
"""
import sys
import math

from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Drawing, Line, Circle, PolyLine, Rect, String
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas

# ---------------------------------------------------------------------------
# Measured counted `total` (field products), median over 3 seeds, nb 40/44/48/52.
# Source: suite/docs/highgenus/evidence/hec-profile-20261208/README.md, table T1.
NBS = [40, 44, 48, 52]
SERIES = [
    # (label, hexcolour, {nb: total}, authoritative README slope text)
    ("order-14 fold (fast-places on) f14_fb1", "#1b6ca8",
     {40: 38_648_331, 44: 109_660_422, 48: 303_753_713, 52: 885_164_723},
     "slope 1.149 (hec-profile H4)"),
    ("± fold f2_fb1", "#d1495b",
     {40: 212_803_705, 44: 773_079_820, 48: 4_121_056_428, 52: 16_004_696_448},
     "slope 1.613 (hec-profile H4)"),
    ("Enge–Gaudry walk walk_fb1", "#8d6e63",
     {40: 1_769_488_653, 44: 27_987_289_964},  # walk measured at nb 40, 44 only
     "slope 2.99 (hec-decomposition)"),
    ("rho model (automorphism) rhopa", "#2e7d32",
     {40: 175_034_385, 44: 688_781_899, 48: 2_645_894_685, 52: 10_576_795_143},
     "slope 1.500 (hec-profile H4)"),
    ("rho model (involution) rhop", "#66bb6a",
     {40: 463_097_454, 44: 1_822_345_612, 48: 7_000_379_332, 52: 27_983_569_615},
     "slope 1.500 (hec-profile H4)"),
]
# Nominal ground-field size q = 2^(nb/3) (the literal convention of hec-decomposition D4).
Q = {nb: 2.0 ** (nb / 3.0) for nb in NBS}

# Derived / quoted reference exponents for genus 3 (note sections in brackets).
REF_SLOPES = [
    (1.0, "#000000", "Diem plane quartic q^1  (§5.1)"),
    (4.0 / 3.0, "#5e35b1", "double large prime q^{4/3}  (§4.3)"),
    (10.0 / 7.0, "#00838f", "single large prime q^{10/7}  (§4.2)"),
    (1.5, "#2e7d32", "Pollard rho q^{3/2}  (§2)"),
    (2.0, "#b71c1c", "plain decomposition q^2  (§3.3)"),
]

GREY = HexColor("#777777")
LGREY = HexColor("#dddddd")
BLACK = HexColor("#000000")


def ols(xs, ys):
    """Plain least-squares slope/intercept of ys on xs (illustrative fit line)."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    return b, a


def build_drawing(w=520, h=360):
    d = Drawing(w, h)
    # plot box
    x0, y0, pw, ph = 70, 70, 330, 250
    # data ranges in log10
    lxs = [math.log10(Q[nb]) for nb in NBS]
    all_y = [math.log10(v) for _, _, pts, _ in SERIES for v in pts.values()]
    lxmin, lxmax = min(lxs), max(lxs)
    lymin, lymax = math.floor(min(all_y)), math.ceil(max(all_y))

    def X(lx):
        return x0 + (lx - lxmin) / (lxmax - lxmin) * pw

    def Yv(ly):
        return y0 + (ly - lymin) / (lymax - lymin) * ph

    d.add(Rect(x0, y0, pw, ph, strokeColor=GREY, fillColor=None, strokeWidth=0.8))
    d.add(String(x0, y0 + ph + 22, "Genus-3 index calculus: measured counted cost vs derived exponents",
                 fontSize=10.5, fontName="Helvetica-Bold", fillColor=BLACK))
    d.add(String(x0, y0 + ph + 9,
                 "log₁₀(counted field products)  vs  log₁₀ q,  q = 2^(nb/3);  points measured, dashed = derived slope rulers",
                 fontSize=7.3, fillColor=GREY))

    # y decade gridlines
    ly = lymin
    while ly <= lymax + 1e-9:
        yy = Yv(ly)
        d.add(Line(x0, yy, x0 + pw, yy, strokeColor=LGREY, strokeWidth=0.4))
        d.add(String(x0 - 6, yy - 2.5, f"10^{int(ly)}", fontSize=6.8, textAnchor="end", fillColor=GREY))
        ly += 1
    # x ticks at nb
    for nb in NBS:
        xx = X(math.log10(Q[nb]))
        d.add(Line(xx, y0, xx, y0 - 3, strokeColor=GREY))
        d.add(String(xx, y0 - 12, f"nb {nb}", fontSize=6.8, textAnchor="middle", fillColor=GREY))
        d.add(String(xx, y0 - 20, f"q≈{Q[nb]:,.0f}", fontSize=6.0, textAnchor="middle", fillColor=GREY))
    d.add(String(x0 + pw / 2, y0 - 32, "group-order bits nb  (q = 2^(nb/3))",
                 fontSize=7.3, textAnchor="middle", fillColor=GREY))

    # reference slope rulers, anchored at bottom-left data corner
    anchor_lx = lxmin
    anchor_ly = lymin + 0.35
    for slope, col, _lab in REF_SLOPES:
        x_end_lx = lxmax
        y_end_ly = anchor_ly + slope * (x_end_lx - anchor_lx)
        if y_end_ly > lymax:
            x_end_lx = anchor_lx + (lymax - anchor_ly) / slope
            y_end_ly = lymax
        d.add(Line(X(anchor_lx), Yv(anchor_ly), X(x_end_lx), Yv(y_end_ly),
                   strokeColor=HexColor(col), strokeWidth=0.8, strokeDashArray=[3, 2]))
        d.add(String(X(x_end_lx) + 2, Yv(y_end_ly) - 2, f"q^{slope:.2f}",
                     fontSize=6.0, fillColor=HexColor(col)))

    # measured series
    for lab, col, pts, _slopetxt in SERIES:
        c = HexColor(col)
        xs = [math.log10(Q[nb]) for nb in NBS if nb in pts]
        ys = [math.log10(pts[nb]) for nb in NBS if nb in pts]
        pline = []
        for lx, ly2 in zip(xs, ys):
            pline += [X(lx), Yv(ly2)]
            d.add(Circle(X(lx), Yv(ly2), 2.4, strokeColor=c, fillColor=c))
        if len(xs) > 1:
            d.add(PolyLine(pline, strokeColor=c, strokeWidth=1.1))
            b, a = ols(xs, ys)
            d.add(Line(X(xs[0]), Yv(a + b * xs[0]), X(xs[-1]), Yv(a + b * xs[-1]),
                       strokeColor=c, strokeWidth=0.6, strokeDashArray=[1, 2]))

    # legend
    ly2 = y0 + ph - 6
    d.add(String(x0 + pw + 14, ly2 + 14, "measured arms (slope: README fit)", fontSize=6.8,
                 fontName="Helvetica-Bold", fillColor=BLACK))
    for lab, col, pts, slopetxt in SERIES:
        c = HexColor(col)
        d.add(Circle(x0 + pw + 18, ly2, 2.4, strokeColor=c, fillColor=c))
        d.add(String(x0 + pw + 24, ly2 - 2, lab, fontSize=5.9, fillColor=BLACK))
        d.add(String(x0 + pw + 24, ly2 - 9, slopetxt, fontSize=5.4, fillColor=GREY))
        ly2 -= 20
    return d, w, h


def write_svg(d, path):
    renderSVG.drawToFile(d, path)


CAPTION = [
    "Measured points: counted field products (median of 3 seeds), all from",
    "suite/docs/highgenus/evidence/hec-profile-20261208 table T1 (order-14, ± fold,",
    "walk_fb1, rho models at nb 40–52); the walk slope label 2.99 is from",
    "hec-decomposition-20261204 D4.",
    "Dashed rulers are the genus-3 exponents derived or quoted in the note:",
    "q^1 Diem plane quartic (§5.1), q^{4/3} double large prime (§4.3),",
    "q^{10/7} single large prime (§4.2), q^{3/2} Pollard rho (§2), q^2 plain (§3.3).",
    "",
    "The rho models fit q^{1.50} and plain decomposition (Arm 1, elsewhere) q^{1.98},",
    "confirming the abscissa is q. The order-14 arm fits ≈ q^{1.13}, BELOW every",
    "exponent above: at nb 40–52 the metric is dominated by the near-linear relation",
    "and Θ(p log p) factor-base stages, the q^2 linear algebra is only ≈ 15% and the",
    "order-14 automorphism fold is a constant ≈14× on columns — a toy-size / constant",
    "effect, NOT a sub-q^{4/3} exponent. Documentation does not establish a speedup.",
    "[pcc:unverified] — see README.md §6 for the full reading and links.",
]

TABLE = [
    ("method (genus 3)", "exponent of q", "label"),
    ("Pollard rho", "q^1.5", "derived (quoted const.)"),
    ("plain degree-1 decomposition", "q^2", "derived-here"),
    ("single large prime", "q^10/7 = q^1.428", "quoted [Theriault03]"),
    ("double large prime", "q^4/3 = q^1.333", "quoted [GTTD07/Diem11]"),
    ("plane quartic (line relations)", "q^1", "quoted [Diem06]"),
    ("cover+decomp over F_{q^6}", "q^8/3 vs rho q^3", "quoted+derived [JV12]"),
]


def write_pdf(d, w, h, path):
    c = canvas.Canvas(path, pagesize=A4)
    pw, ph = A4
    # page 1: figure
    c.setFont("Helvetica-Bold", 13)
    c.drawString(20 * mm, ph - 20 * mm, "The Õ(q) cover-and-decomposition deck: cost models vs measured scaling")
    c.setFont("Helvetica", 8)
    c.drawString(20 * mm, ph - 25 * mm,
                 "Technical note, 2026-12-08  —  genus-3 index calculus  —  presentation only, establishes no speedup  [pcc:unverified]")
    scale = (pw - 40 * mm) / w
    renderPDF.draw(d, c, 20 * mm, ph - 25 * mm - h * scale - 6 * mm, showBoundary=0)
    ty = ph - 25 * mm - h * scale - 14 * mm
    c.setFont("Helvetica", 7.2)
    for line in CAPTION:
        c.drawString(20 * mm, ty, line)
        ty -= 3.8 * mm
    c.showPage()
    # page 2: derived-exponent table + pointer
    c.setFont("Helvetica-Bold", 12)
    c.drawString(20 * mm, ph - 20 * mm, "Derived / quoted exponents for genus 3")
    y = ph - 30 * mm
    colx = [20 * mm, 85 * mm, 130 * mm]
    for i, row in enumerate(TABLE):
        c.setFont("Helvetica-Bold" if i == 0 else "Helvetica", 8.5)
        for xx, cell in zip(colx, row):
            c.drawString(xx, y, cell)
        y -= 6 * mm
    y -= 4 * mm
    c.setFont("Helvetica-Oblique", 8)
    foot = [
        "Every formula is labelled quoted-from-source (with the paper) or derived-here in README.md.",
        "Sources: Pollard 1978; Gaudry 2009; Theriault ASIACRYPT 2003; Gaudry-Theriault-Thome-Diem",
        "Math.Comp. 2007 (eprint 2004/153); Diem ANTS 2006 (eprint 2005/119); Diem Math.Comp. 2011;",
        "Gaudry-Hess-Smart 2002; Joux-Vitse EUROCRYPT 2012 (eprint 2011/020); Nagao 2007; Semaev 2004.",
        "",
        "Measured evidence (this repository): hec-profile-20261208 (PR #2435), hec-restart-20261207",
        "(PR #2373), hec-decomposition-20261204. research-kb was unreachable: no novelty claim is made.",
        "This note is collation and derivation only; the measured record is the three A/B studies.",
    ]
    for line in foot:
        c.drawString(20 * mm, y, line)
        y -= 5 * mm
    c.showPage()
    c.save()


def main():
    svg_path, pdf_path = sys.argv[1], sys.argv[2]
    d, w, h = build_drawing()
    write_svg(d, svg_path)
    d2, w2, h2 = build_drawing()
    write_pdf(d2, w2, h2, pdf_path)
    print(f"wrote {svg_path} and {pdf_path}")


if __name__ == "__main__":
    main()
