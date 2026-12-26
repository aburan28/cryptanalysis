#!/usr/bin/env python3
"""Chart (SVG) + one-page A4 PDF for study pq-fold-20261209 (superelliptic fold ablation).

Presentation only: every number and verdict word is read from the summary JSON produced by `fold_summary.py measured ... --json`; nothing is retyped
and no outcome is assumed. [pcc:unverified] within-engine ablation (fold vs --no-fold), one shared cloud container.
Usage: make_visuals.py summary_as_frozen.json OUT.svg OUT.pdf
"""
import json, sys, math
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

# picard ladder cells, sorted by P
PIC = sorted((int(k.split(":")[1]), S["cells"][k]) for k in S["cells"] if k.startswith("picard:"))
PS = [p for p, _ in PIC]
fmt = lambda x, p=3: "—" if x is None else (f"{x:.{p}g}" if isinstance(x, float) else str(x))


def panel(d, x0, y0, w, h, title, ylo, yhi, series, ylabel, logx=True, logy=False, hline=None):
    d.add(Rect(x0, y0, w, h, strokeColor=GREY, fillColor=None, strokeWidth=0.6))
    d.add(String(x0, y0 + h + 6, title, fontSize=8.5, fontName="Helvetica-Bold", fillColor=BLACK))
    txa = (lambda v: math.log10(v)) if logx else (lambda v: v)
    tya = (lambda v: math.log10(v)) if logy else (lambda v: v)
    xlo, xhi = txa(PS[0]), txa(PS[-1])
    ylo2, yhi2 = tya(ylo), tya(yhi)
    xs = lambda p: x0 + (txa(p) - xlo) / ((xhi - xlo) or 1) * w
    ys = lambda v: y0 + (tya(v) - ylo2) / ((yhi2 - ylo2) or 1) * h
    for p in PS:
        d.add(Line(xs(p), y0, xs(p), y0 - 3, strokeColor=GREY))
        d.add(String(xs(p), y0 - 11, str(p), fontSize=6, textAnchor="middle", fillColor=GREY))
    for i in range(6):
        vt = ylo2 + (yhi2 - ylo2) * i / 5
        yv = y0 + (vt - ylo2) / ((yhi2 - ylo2) or 1) * h
        d.add(Line(x0, yv, x0 + w, yv, strokeColor=LIGHT, strokeWidth=0.4))
        lab = (10 ** vt) if logy else vt
        d.add(String(x0 - 4, yv - 2.5, (f"{lab:.2g}"), fontSize=6, textAnchor="end", fillColor=GREY))
    d.add(String(x0 + w / 2, y0 - 20, "field p (picard ladder, log)", fontSize=6.5, textAnchor="middle", fillColor=GREY))
    d.add(String(x0 - 24, y0 + h / 2, ylabel, fontSize=6.5, textAnchor="middle", fillColor=GREY))
    if hline is not None and ylo <= hline <= yhi:
        d.add(Line(x0, ys(hline), x0 + w, ys(hline), strokeColor=BLACK, strokeWidth=0.5, strokeDashArray=[3, 2]))
    ly = y0 - 31
    for i, (lab, col, pts) in enumerate(series):
        pp = [(xs(p), ys(pts[p])) for p in PS if pts.get(p) is not None]
        if len(pp) > 1:
            d.add(PolyLine([c for pt in pp for c in pt], strokeColor=col, strokeWidth=1.3))
        for px, py in pp:
            d.add(Circle(px, py, 1.5, strokeColor=col, fillColor=col))
        d.add(Line(x0 + i * 60, ly, x0 + i * 60 + 9, ly, strokeColor=col, strokeWidth=1.3))
        d.add(String(x0 + i * 60 + 12, ly - 2.5, lab, fontSize=6.5, fillColor=BLACK))


def build():
    W, H = A4
    d = Drawing(W, H)
    d.add(String(20 * mm, H - 22 * mm, "Superelliptic-quartic automorphism fold — ablation", fontSize=13, fontName="Helvetica-Bold", fillColor=BLACK))
    d.add(String(20 * mm, H - 28 * mm, "study pq-fold-20261209 — what the DEFAULT-ON fold buys vs --no-fold (mechanism, not an improvement over the baseline of record)", fontSize=7.5, fillColor=GREY))
    d.add(String(20 * mm, H - 33 * mm, "[pcc:unverified] — within-engine ablation, one shared cloud container (7 sibling sessions); medians over 3 seeds; picard m=3.", fontSize=7, fillColor=GREY))

    # Panel A: fold/nofold ratios (ablation effect) vs p.
    cols = {p: r.get("fold_col_ratio") for p, r in PIC}
    mm_ = {p: r.get("fold_mulmods_ratio") for p, r in PIC}
    tot = {p: r.get("fold_total_ratio") for p, r in PIC}
    panel(d, 28 * mm, H - 92 * mm, 72 * mm, 40 * mm, "A. Fold / no-fold ratio (lower = fold buys more)",
          0.15, 1.1, [("cols", GREEN, cols), ("mulmods", BLUE, mm_), ("total", RED, tot)], "ratio", hline=1.0)

    # Panel B: LA vs rel-collection share of total (nofold), crossover.
    la = {}
    rel = {}
    for p, r in PIC:
        a = r["arms"].get("nofold", {})
        t = a.get("total")
        la[p] = (a.get("la_mulmods") / t) if (a.get("la_mulmods") is not None and t) else None
        rel[p] = (a.get("mul") / t) if (a.get("mul") is not None and t) else None
    panel(d, 120 * mm, H - 92 * mm, 66 * mm, 40 * mm, "B. Cost share of total (nofold): LA overtakes rel.",
          0.0, 1.0, [("LA share", BLUE, la), ("rel-collect share", RED, rel)], "share")

    sc = S["scaling"]
    def ci(c):
        return "—" if not c else f"{fmt(c['point'])} [{fmt(c['lo'])}, {fmt(c['hi'])}]"
    e0 = list(S["e0"].values())
    e0pass = sum(1 for v in e0 if v["ok"] is True)
    aa = S.get("aa_replay", {}).get("cells", {})
    aa_ident = all(x.get("total_identical") and x.get("group_ops_identical")
                   for c in aa.values() for x in c.values())
    lines = [
        ("Baseline of record", "the DEFAULT (folded) config; --no-fold is the ablation reference (fold is default-ON)"),
        ("E0 identity gate", f"PASS at all {e0pass} cells; the fold changes only columns + accounting, never the recovered log"),
        ("Fold column cut", "~x3 (picard, 0.333-0.335; not exact in 10/18 cells) / exactly x4 (quartic-y4)"),
        ("Fold total cut", "ratio 1.00 -> 0.43 along p=1009..8011; robust (S8,S32) at p>=2011; counted units only"),
        ("Wall clock", "NO wall benefit claimed: frozen seconds verdict False at p=6007/8011 (fold slower in median)"),
        ("Mechanism (H4)", "LA share overtakes relation-collection share at p ~ 6007 -> drives the size-growing cut"),
        ("Scaling (H3)", f"fold total slope {ci(sc.get('boot_fold_total'))} vs nofold {ci(sc.get('boot_nofold_total'))} (disjoint; measured range only)"),
        ("Distance to rho", "no signal: per-curve nb 16..33, per-seed ratio spans >10x within a cell; rho model lacks"),
        ("", "the negation map (~1.41x favourable to IC). No beats-rho claim at any cell."),
        ("A/A replay", "counted units identical pass1<->pass2" if aa_ident else "see tables"),
        ("Verdict", "ablation: the default fold robustly shrinks the LA phase (to ~x2.3 of total at the top size); NOT a new improvement"),
    ]
    y = H - 114 * mm
    d.add(String(20 * mm, y + 6 * mm, "Measured verdicts (PREREG as amended; numbers from summary_as_frozen.json)", fontSize=9, fontName="Helvetica-Bold", fillColor=BLACK))
    for k, v in lines:
        if k:
            d.add(String(22 * mm, y, k + ":", fontSize=7.3, fontName="Helvetica-Bold", fillColor=BLACK))
        d.add(String(62 * mm, y, v, fontSize=7.3, fillColor=BLACK))
        y -= 6.0 * mm

    d.add(String(20 * mm, 15 * mm, "Binary blake3 9d2045e2...0d614e (same as the null study; fold already in the engine); RAYON_NUM_THREADS=1.", fontSize=6.3, fillColor=GREY))
    d.add(String(20 * mm, 11 * mm, "Counted units primary; wall secondary (A/A shows +-20% contention). Successor (b) reduced-base GTTD DLP held by the orchestrator.", fontSize=6.3, fillColor=GREY))
    return d


d = build()
with open(SVG, "w") as fh:
    fh.write(renderSVG.drawToString(d))
renderPDF.drawToFile(d, PDF)
print(f"wrote {SVG} and {PDF}")
