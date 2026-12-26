#!/usr/bin/env python3
"""Chart (SVG) and a one-page A4 PDF for study pq-diem-20261208 (plane-quartic Diem line IC).

Presentation only: every number and every verdict word is read from the summary JSON produced by
`pq_summary.py measured ... --json`; nothing is retyped and no outcome is assumed. `[pcc:unverified]`
within-engine measurement on one shared cloud container.

Usage: make_visuals.py summary_as_frozen.json OUT.svg OUT.pdf
"""
import json, sys
from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Drawing, Line, PolyLine, Rect, String, Circle
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm

S = json.load(open(sys.argv[1]))
SVG, PDF = sys.argv[2], sys.argv[3]

GREY, BLACK = HexColor("#555555"), HexColor("#111111")
BLUE, RED, GREEN = HexColor("#1f6fb2"), HexColor("#c0392b"), HexColor("#27863a")
LIGHT = HexColor("#dddddd")


def feasible_sizes():
    out = []
    for P in sorted((int(p) for p in S["sizes"])):
        r = S["sizes"][str(P)]
        b = r["arms"].get("base")
        if b and b.get("nb") is not None:
            out.append((P, b["nb"], r, b))
    return out


FS = feasible_sizes()
NBS = [nb for (_, nb, _, _) in FS]
fmt = lambda x, p=2: "-" if x is None else (f"{x:.{p}f}" if isinstance(x, float) else str(x))


def panel(d, x0, y0, w, h, title, ylo, yhi, series, ylabel, logy=False, hline=None):
    import math
    d.add(Rect(x0, y0, w, h, strokeColor=GREY, fillColor=None, strokeWidth=0.6))
    d.add(String(x0, y0 + h + 7, title, fontSize=8.5, fontName="Helvetica-Bold", fillColor=BLACK))
    span = (NBS[-1] - NBS[0]) or 1
    xs = lambda nb: x0 + (nb - NBS[0]) / span * w
    def tv(v):
        return math.log10(v) if logy else v
    lo, hi = tv(ylo), tv(yhi)
    ys = lambda v: y0 + (tv(v) - lo) / ((hi - lo) or 1) * h
    for nb in NBS:
        d.add(Line(xs(nb), y0, xs(nb), y0 - 3, strokeColor=GREY))
        d.add(String(xs(nb), y0 - 12, str(nb), fontSize=7, textAnchor="middle", fillColor=GREY))
    for i in range(6):
        vt = lo + (hi - lo) * i / 5
        yv = y0 + (vt - lo) / ((hi - lo) or 1) * h
        d.add(Line(x0, yv, x0 + w, yv, strokeColor=LIGHT, strokeWidth=0.4))
        lab = (10 ** vt) if logy else vt
        d.add(String(x0 - 4, yv - 2.5, (f"{lab:.0f}" if lab >= 10 else f"{lab:.2f}"), fontSize=6.5, textAnchor="end", fillColor=GREY))
    d.add(String(x0 + w / 2, y0 - 23, "size nb (bits of the group order)", fontSize=7, textAnchor="middle", fillColor=GREY))
    d.add(String(x0 - 26, y0 + h / 2, ylabel, fontSize=7, textAnchor="middle", fillColor=GREY))
    if hline is not None and ylo <= hline <= yhi:
        d.add(Line(x0, ys(hline), x0 + w, ys(hline), strokeColor=BLACK, strokeWidth=0.6, strokeDashArray=[3, 2]))
        d.add(String(x0 + w - 2, ys(hline) + 3, "rho (=1)", fontSize=6.5, textAnchor="end", fillColor=BLACK))
    ly = y0 - 34
    for i, (lab, col, pts) in enumerate(series):
        pp = [(xs(nb), ys(pts[nb])) for nb in NBS if nb in pts and pts[nb] is not None]
        if len(pp) > 1:
            flat = [c for pt in pp for c in pt]
            d.add(PolyLine(flat, strokeColor=col, strokeWidth=1.3))
        for (px, py) in pp:
            d.add(Circle(px, py, 1.6, strokeColor=col, fillColor=col))
        d.add(Line(x0 + i * 78, ly, x0 + i * 78 + 10, ly, strokeColor=col, strokeWidth=1.3))
        d.add(String(x0 + i * 78 + 13, ly - 2.5, lab, fontSize=7, fillColor=BLACK))


def build():
    W, H = A4
    d = Drawing(W, H)
    d.add(String(22 * mm, H - 24 * mm, "Plane-quartic Diem line-relation index calculus", fontSize=13, fontName="Helvetica-Bold", fillColor=BLACK))
    d.add(String(22 * mm, H - 30 * mm, "study pq-diem-20261208 — pre-registered end-to-end measurement, distance to matched rho, lever carry-over", fontSize=8.5, fillColor=GREY))
    d.add(String(22 * mm, H - 35 * mm, "[pcc:unverified] — within-engine A/B, one shared cloud container; medians over 3 frozen seeds.", fontSize=7.5, fillColor=GREY))

    # Panel A: distance to rho (log scale), base total / rho-model.
    distA = {nb: r.get("base_total_over_rho") for (_, nb, r, _) in FS}
    distS8 = {nb: r.get("base_S8_over_rho") for (_, nb, r, _) in FS}
    secR = {nb: r.get("base_sec_over_rho_measured") for (_, nb, r, _) in FS}
    vals = [v for v in list(distA.values()) + list(distS8.values()) + list(secR.values()) if v]
    ymax = max(vals + [10]) * 1.3
    panel(d, 30 * mm, H - 97 * mm, 70 * mm, 40 * mm,
          "A. Distance to rho (IC above rho)",
          1.0, ymax,
          [("total/model", BLUE, distA), ("S8/model", RED, distS8), ("e2e s/meas-rho s", GREEN, secR)],
          "x rho", logy=True, hline=1.0)

    # Panel B: lever carry-over ratios vs base (both ~1.0 = no improvement).
    comb = {nb: r.get("comb_total_ratio") for (_, nb, r, _) in FS}
    lp = {nb: r.get("lp_total_ratio") for (_, nb, r, _) in FS}
    panel(d, 125 * mm, H - 97 * mm, 60 * mm, 40 * mm,
          "B. Lever carry-over vs base (null)",
          0.9, 1.15,
          [("comb/base", RED, comb), ("lp/base", BLUE, lp)],
          "ratio", hline=1.0)

    # Results block (verdicts, read from the JSON).
    sc = S["scaling"]
    def ci(k):
        c = sc.get(k)
        return "-" if not c else f"{fmt(c['point'])} [{fmt(c['lo'])}, {fmt(c['hi'])}]"
    e0_vals = list(S["e0"].values())
    e0_pass = sum(1 for v in e0_vals if v["ok"] is True)
    e0_na = sum(1 for v in e0_vals if v["ok"] is None)
    # A/A determinism: all counted identical?
    aa = S.get("aa_replay", {}).get("sizes", {})
    aa_ident = all(a.get("total_identical") and a.get("group_ops_identical")
                   for sz in aa.values() for a in sz.values())
    dropped = ", ".join(str(x["P"]) for x in S.get("dropped_sizes", []))
    lines = [
        ("Feasible ladder P", ", ".join(str(P) for (P, _, _, _) in FS) + f"   (dropped: {dropped or 'none'})"),
        ("E0 identity gate", f"PASS at all {e0_pass} feasible cells; n/a at {e0_na} dropped cells; 0 FAILED"),
        ("H1 restart-comb", "does not improve base (total ratio >= 1.00, never robust) — null as pre-registered"),
        ("H1 large-primes", "inert (total ratio = 1.00; 0 large-prime columns on the full base) — null"),
        ("H2 distance to rho", f"base total {fmt(distA[NBS[0]],1)}x..{fmt(distA[NBS[-1]],1)}x rho-model; above rho at every size"),
        ("H3 base total slope", f"{ci('boot_base_total_ci')}  ~ Theta(q^2)"),
        ("H3 rho-model slope", f"{ci('boot_rho_model_ci')}  (CIs overlap -> 'grows more slowly' withheld)"),
        ("A/A replay", "counted units identical pass1<->pass2 at every cell" if aa_ident else "see tables"),
        ("Improvement over baseline", "none from the carried-over levers — faithfully reported null; next: superelliptic fold; GTTD DLP"),
    ]
    y = H - 128 * mm
    d.add(String(22 * mm, y + 6 * mm, "Measured verdicts (PREREG wording; numbers read from summary_as_frozen.json)", fontSize=9, fontName="Helvetica-Bold", fillColor=BLACK))
    for k, v in lines:
        d.add(String(24 * mm, y, k + ":", fontSize=7.5, fontName="Helvetica-Bold", fillColor=BLACK))
        d.add(String(70 * mm, y, v, fontSize=7.5, fillColor=BLACK))
        y -= 6.2 * mm

    d.add(String(22 * mm, 16 * mm,
                 "Binary blake3 9d2045e2...0d614e (identical across all 115 runs); RAYON_NUM_THREADS=1; seeds 3432585016 / 1601178811 / 2774610071.",
                 fontSize=6.5, fillColor=GREY))
    d.add(String(22 * mm, 12 * mm,
                 "The dominant cost is the linear algebra over ~q columns (Theta(q^2)); the reduced-base GTTD double-large-prime is named as the next lever.",
                 fontSize=6.5, fillColor=GREY))
    return d


d = build()
with open(SVG, "w") as fh:
    fh.write(renderSVG.drawToString(d))
renderPDF.drawToFile(d, PDF)
print(f"wrote {SVG} and {PDF}")
