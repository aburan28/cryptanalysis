#!/usr/bin/env python3
"""Chart (SVG) and one-page A4 PDF for study hec-restart-20261207. Presentation only: every number and every verdict word is read from
summary.json (restart_comb_summary.py measured) and replay.json (restart_replay_check.py); nothing is retyped and no outcome is assumed.
`[pcc:unverified]` within-engine measurement, one shared cloud container.
Usage: make_visuals.py summary.json replay.json OUT.svg OUT.pdf"""
import json, sys
from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Drawing, Line, PolyLine, Rect, String
from reportlab.lib.colors import Color, HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen import canvas

S, R = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
SVG, PDF = sys.argv[3], sys.argv[4]
NBS = S["nbs"]
W = S["window"]
GREY, BLACK = HexColor("#555555"), HexColor("#000000")
fmt = lambda x, p=3: "-" if x is None else f"{x:.{p}f}"


def panel(d, x0, y0, w, h, title, ylo, yhi, series, ylabel):
    """series: list of (label, colour, dash, {nb: value})."""
    d.add(Rect(x0, y0, w, h, strokeColor=GREY, fillColor=None, strokeWidth=0.6))
    d.add(String(x0, y0 + h + 6, title, fontSize=8.5, fontName="Helvetica-Bold", fillColor=BLACK))
    xs = lambda nb: x0 + (nb - NBS[0]) / (NBS[-1] - NBS[0]) * w
    ys = lambda v: y0 + (v - ylo) / (yhi - ylo) * h
    for nb in NBS:
        d.add(Line(xs(nb), y0, xs(nb), y0 - 3, strokeColor=GREY))
        d.add(String(xs(nb), y0 - 12, str(nb), fontSize=7, textAnchor="middle", fillColor=GREY))
    n = 5
    for i in range(n + 1):
        v = ylo + (yhi - ylo) * i / n
        d.add(Line(x0, ys(v), x0 + w, ys(v), strokeColor=HexColor("#dddddd"), strokeWidth=0.4))
        d.add(String(x0 - 4, ys(v) - 2.5, f"{v:.2f}", fontSize=7, textAnchor="end", fillColor=GREY))
    d.add(String(x0 + w / 2, y0 - 23, "size nb (bits of the group order)", fontSize=7, textAnchor="middle", fillColor=GREY))
    ly = y0 - 36
    for i, (lab, col, dash, pts) in enumerate(series):
        pp = [(xs(nb), ys(pts[nb])) for nb in NBS if nb in pts and pts[nb] is not None]
        if len(pp) > 1:
            pl = PolyLine([c for p in pp for c in p], strokeColor=col, strokeWidth=1.3)
            if dash:
                pl.strokeDashArray = dash
            d.add(pl)
        for px, py in pp:
            d.add(Rect(px - 1.6, py - 1.6, 3.2, 3.2, fillColor=col, strokeColor=col))
        lx = x0 + (i % 2) * (w / 2 + 6)
        d.add(Line(lx, ly - (i // 2) * 9 + 2.5, lx + 14, ly - (i // 2) * 9 + 2.5, strokeColor=col, strokeWidth=1.3,
                   **({"strokeDashArray": dash} if dash else {})))
        d.add(String(lx + 18, ly - (i // 2) * 9, lab, fontSize=6.8, fillColor=BLACK))


def h1(fam, key):
    return {nb: S["H1"].get(f"{nb}|{fam}", {}).get(key) for nb in NBS if S["H1"].get(f"{nb}|{fam}", {}).get("status") == "ok"}


def h3(arm, model, key):
    return {nb: S["H3"].get(f"{nb}|{arm}|{model}", {}).get(key) for nb in NBS if S["H3"].get(f"{nb}|{arm}|{model}", {}).get("status") == "ok"}


GREEN, DGREEN, RED, DRED, BLUE = HexColor("#1b7837"), HexColor("#7fbf7b"), HexColor("#b2182b"), HexColor("#ef8a62"), HexColor("#2166ac")
A = [("order-14, total", GREEN, None, h1("f14", "total_ratio")), ("order-14, wall", DGREEN, [3, 2], h1("f14", "wall_ratio")),
     ("± fold, total", RED, None, h1("f2", "total_ratio")), ("± fold, wall", DRED, [3, 2], h1("f2", "wall_ratio")),
     ("walk, total (nb 40, 44)", BLUE, None, h1("walk", "total_ratio")), ("walk, wall (nb 40, 44)", HexColor("#92c5de"), [3, 2], h1("walk", "wall_ratio"))]
B = [("w0 (off), total / rhopa", GREEN, None, h3("f14_w0", "rhopa", "total_over_model")),
     ("w0 (off), wall / rhopa", DGREEN, [3, 2], h3("f14_w0", "rhopa", "wall_over_model")),
     (f"w{W} (on), total / rhopa", RED, None, h3(f"f14_w{W}", "rhopa", "total_over_model")),
     (f"w{W} (on), wall / rhopa", DRED, [3, 2], h3(f"f14_w{W}", "rhopa", "wall_over_model"))]

d = Drawing(520, 205)
panel(d, 38, 62, 205, 120, "A: comb on / off, ratio of medians (<1: comb cheaper)", 0.5, 1.1, A, "ratio")
panel(d, 292, 62, 205, 120, "B: order-14 arm / matched rho model rhopa", 0.0, 0.45, B, "ratio")
renderSVG.drawToFile(d, SVG)

# --- one-page PDF
c = canvas.Canvas(PDF, pagesize=A4)
pw, ph = A4
x, y = 16 * mm, ph - 18 * mm
c.setFont("Helvetica-Bold", 12)
c.drawString(x, y, "Fixed-base comb for relation-walk restarts, genus 3, y^2 = c(x^7 + a)")
y -= 5 * mm
c.setFont("Helvetica", 8)
c.setFillColor(GREY)
c.drawString(x, y, f"study hec-restart-20261207, comb window {W}, seeds {', '.join(str(s) for s in S['seeds_by_nb'][str(NBS[0])])}; single thread, one shared container. [pcc:unverified]")
c.setFillColor(BLACK)
y -= 4 * mm


def para(text, size=8.2, lead=10.2, bold=False):
    global y
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    for ln in simpleSplit(text, c._fontname, size, pw - 2 * x):
        c.drawString(x, y, ln)
        y -= lead
    y -= 1.2 * mm


e0 = "holds in every pair" if S["e0_all_hold"] else f"FAILS in {len(S['e0_failed'])} pairs"
claims = [(k, v) for k, v in S["H1"].items() if v.get("status") == "ok"]
yes = [k.replace("|", " ") for k, v in claims if v.get("claim")]
no = [k.replace("|", " ") for k, v in claims if not v.get("claim")]
para(f"Identity gate E0 (same relations, matrix and logarithm with the comb on and off): {e0}. Pairs with an H1 claim (E0 and robust and total and wall lower in the median and in 2 of 3 seeds): "
     f"{len(yes)} of {len(claims)}. Without a claim: {', '.join(no) if no else 'none'}.")
h = S["H1"]
para("H1 at the registered headline sizes (order-14 fold, comb on / off, ratio of medians): " + "; ".join(
    f"nb {nb} total {fmt(h[f'{nb}|f14']['total_ratio'])}, wall {fmt(h[f'{nb}|f14']['wall_ratio'])}, S8 {fmt(h[f'{nb}|f14']['S8_ratio'])}, S32 {fmt(h[f'{nb}|f14']['S32_ratio'])}" for nb in (48, 52)) + ".")
r52 = S["H3"]
r52 = S["H3"]
below = lambda arm, model: all(v["total_over_model"] < 1 and v["wall_over_model"] < 1 for k, v in S["H3"].items()
                               if v.get("status") == "ok" and k.split("|")[1] == arm and k.split("|")[2] == model)
tail = ("below 1 (both total and wall) at every size for the order-14 arm against " + " and ".join(
    f"{m} ({'comb off and on' if below('f14_w0', m) and below(f'f14_w{W}', m) else 'NOT at every size'})" for m in ("rhop", "rhopa")))
para("Distance to the matched rho model rhopa at nb 52 (order-14 arm, ratio of medians): comb off total " + fmt(r52["52|f14_w0|rhopa"]["total_over_model"]) + f", wall {fmt(r52['52|f14_w0|rhopa']['wall_over_model'])}; "
     f"comb on total {fmt(r52[f'52|f14_w{W}|rhopa']['total_over_model'])}, wall {fmt(r52[f'52|f14_w{W}|rhopa']['wall_over_model'])}. Across sizes: {tail}. Reported as the distance remaining, not as a gate.")
p = S["predictions"]
def pred(k, v):
    if v.get("holds"):
        return f"{k.split('_')[0]} holds ({fmt(v['value'])})"
    lo, hi = (v["range"] if "range" in v else (None, v.get("bound")))
    side = "below" if (lo is not None and v["value"] < lo) else "above"
    return f"{k.split('_')[0]} missed, {side} the registered {'range' if 'range' in v else 'bound'} ({fmt(v['value'])})"
para("Registered predictions (not blind, not rules): " + "; ".join(pred(k, v) for k, v in p.items() if isinstance(v, dict) and "value" in v)
     + f"; P5 {p['P5_every_pair_passes_E0']}.")
w = R["wall_p2_over_p1"]
para(f"Replay (pass 2 of seed {R['seed']}, post-hoc): all {len(R['rows'])} cells repeat their stripped JSON and operation counts: {R['all_repeat_ok']}; wall p2/p1 over {w['n']} arms: "
     f"min {fmt(w['min'])}, median {fmt(w['median'])}, max {fmt(w['max'])} (the A/A noise floor of one wall).")
y -= 1 * mm
# chart
dw, dh = 520, 205
sc = (pw - 2 * x) / dw
c.saveState()
c.translate(x, y - dh * sc)
c.scale(sc, sc)
renderPDF.draw(d, c, 0, 0)
c.restoreState()
y -= dh * sc + 4 * mm
para("Method and caveats: the comb returns the same group element for the same (alpha, beta), so walks, relations, matrix and logarithm are identical (E0) and only operation counts and times change. "
     "The rho comparators are cost models (expected group operations x measured field products per addition), not measured walks. One family, toy sizes, three seeds per size, one host; "
     "an engine-internal constant-factor result, not an asymptotic claim and not a novelty claim (research-kb was unreachable). The README has the full verdict table and disclosures.", size=7.4, lead=9)
c.showPage()
c.save()
print("wrote", SVG, PDF)
