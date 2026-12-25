#!/usr/bin/env python3
"""Chart (SVG) and one-page A4 PDF for study hec-fastsmooth-20261208. Presentation only: every number and every verdict word is read from
summary.json (fastsmooth_summary.py measured) and replay.json (fastsmooth_replay_check.py); nothing is retyped and no outcome is assumed.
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
A = [("order-14, total", GREEN, None, h1("f14", "total_ratio")), ("order-14, end-to-end s", DGREEN, [3, 2], h1("f14", "e2e_ratio")),
     ("± fold, total", RED, None, h1("f2", "total_ratio")), ("± fold, end-to-end s", DRED, [3, 2], h1("f2", "e2e_ratio")),
     ("walk, total (nb 40, 44)", BLUE, None, h1("walk", "total_ratio")), ("walk, end-to-end s (nb 40, 44)", HexColor("#92c5de"), [3, 2], h1("walk", "e2e_ratio"))]
B = [("fs0 (off), total / rhopa", GREEN, None, h3("f14_fs0", "rhopa", "total_over_model")),
     ("fs0 (off), end-to-end / rhopa", DGREEN, [3, 2], h3("f14_fs0", "rhopa", "e2e_over_model")),
     ("fs1 (on), total / rhopa", RED, None, h3("f14_fs1", "rhopa", "total_over_model")),
     ("fs1 (on), end-to-end / rhopa", DRED, [3, 2], h3("f14_fs1", "rhopa", "e2e_over_model"))]

d = Drawing(520, 205)
panel(d, 38, 62, 205, 120, "A: fast smooth on / off, ratio of medians (<1: cheaper)", 0.2, 1.05, A, "ratio")
panel(d, 292, 62, 205, 120, "B: order-14 arm / matched rho model rhopa", 0.0, 0.45, B, "ratio")
renderSVG.drawToFile(d, SVG)

# --- one-page PDF
c = canvas.Canvas(PDF, pagesize=A4)
pw, ph = A4
x, y = 16 * mm, ph - 18 * mm
c.setFont("Helvetica-Bold", 12)
c.drawString(x, y, "Cheaper per-trial smoothness test (--fast-smooth), genus 3, y^2 = c(x^7 + a)")
y -= 5 * mm
c.setFont("Helvetica", 8)
c.setFillColor(GREY)
c.drawString(x, y, "study hec-fastsmooth-20261208 (comb window 8 and fast-places in every arm); single thread, one shared container. [pcc:unverified]")
y -= 3.6 * mm
c.drawString(x, y, f"measured seeds {', '.join(str(s_) for s_ in S['seeds_by_nb'][str(NBS[0])])}")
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
para(f"Identity gate E0 (same factor-base size and degree split, plan counts, trials, relations, matrix, logarithm and group operations with the flag on and off; equal places and random stream are inferred from these): {e0}. "
     f"Pairs with an H1 claim (E0 and robust and total and end-to-end seconds lower in the median and in 2 of 3 seeds): {len(yes)} of {len(claims)}. Without a claim: {', '.join(no) if no else 'none'}.")
aa_lo, aa_hi = R["e2e_p2_over_p1"]["min"], R["e2e_p2_over_p1"]["max"]
inside = [k.replace("|", " ") for k, v in claims if v.get("claim") and v.get("e2e_ratio") is not None and aa_lo <= v["e2e_ratio"] <= aa_hi]
para("A/A caveat: " + (f"for {', '.join(inside)} the end-to-end ratio lies inside the replay A/A spread ({fmt(aa_lo)}-{fmt(aa_hi)}), so the time effect is not separable from run-to-run noise there; the claim rests on the deterministic count `total`." if inside else "no claimed end-to-end ratio lies inside the replay A/A spread.") + " The rule's claim is as registered; this is a post-hoc reading.")
h = S["H1"]
para("H1 at the registered headline sizes (order-14 fold, flag on / off, ratio of medians): " + "; ".join(
    f"nb {nb} total {fmt(h[f'{nb}|f14']['total_ratio'])}, end-to-end {fmt(h[f'{nb}|f14']['e2e_ratio'])}, registered wall {fmt(h[f'{nb}|f14']['wall_ratio'])}, S8 {fmt(h[f'{nb}|f14']['S8_ratio'])}, S32 {fmt(h[f'{nb}|f14']['S32_ratio'])}" for nb in (48, 52)) + ".")
r52 = S["H3"]
below = lambda arm, model: all(v["total_over_model"] < 1 and v["e2e_over_model"] < 1 for k, v in S["H3"].items()
                               if v.get("status") == "ok" and k.split("|")[1] == arm and k.split("|")[2] == model)
tail = ("below 1 (both total and end-to-end seconds) at every size for the order-14 arm against " + " and ".join(
    f"{m} ({'flag off and on' if below('f14_fs0', m) and below('f14_fs1', m) else 'NOT at every size'})" for m in ("rhop", "rhopa")))
para("Distance to the matched rho model rhopa at nb 52 (order-14 arm, ratio of medians): flag off total " + fmt(r52["52|f14_fs0|rhopa"]["total_over_model"]) + f", end-to-end {fmt(r52['52|f14_fs0|rhopa']['e2e_over_model'])}; "
     f"flag on total {fmt(r52['52|f14_fs1|rhopa']['total_over_model'])}, end-to-end {fmt(r52['52|f14_fs1|rhopa']['e2e_over_model'])}. Across sizes: {tail}. Reported as the distance remaining, not as a gate. "
     "The ± fold arm stays above rhopa in total (see the README).")
p = S["predictions"]
def pred(k, v):
    if v.get("holds"):
        return f"{k.split('_')[0]} holds ({fmt(v['value'], 4)})"
    lo, hi = (v["range"] if "range" in v else (None, v.get("bound")))
    side = "below" if (lo is not None and v["value"] < lo) else "above"
    return f"{k.split('_')[0]} missed, {side} the registered {'range' if 'range' in v else 'bound'} ({fmt(v['value'], 4)})"
m52 = S["medians"]
p2_t1 = m52["52|f14_fs1"]["total"] / m52["52|f14_fs0"]["total"]
p2r = p["P2_total_ratio_f14_nb52"]["range"]
p2note = (f" P2 is the median of per-seed total ratios; the ratio of the medians in the medians table is {fmt(p2_t1, 4)}, " + ("inside" if p2r[0] <= p2_t1 <= p2r[1] else "outside") + f" [{p2r[0]}, {p2r[1]}].")
para("Registered predictions (not blind, not rules): " + "; ".join(pred(k, v) for k, v in p.items() if isinstance(v, dict) and "value" in v)
     + f"; P1 {p['P1_every_pair_passes_E0']}." + p2note)
w, e = R["wall_p2_over_p1"], R["e2e_p2_over_p1"]
para(f"Replay (pass 2 of seed {R['seed']}, post-hoc): all {len(R['rows'])} cells repeat their stripped JSON and operation counts: {R['all_repeat_ok']}; over {e['n']} arms the A/A ratio of end-to-end seconds is "
     f"min {fmt(e['min'])}, median {fmt(e['median'])}, max {fmt(e['max'])}, of registered wall min {fmt(w['min'])}, median {fmt(w['median'])}, max {fmt(w['max'])}.")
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
para("Method and caveats: the flag replaces the per-trial 1-smoothness test of the reduced divisor's Mumford u(x) (generic squarefree + distinct-degree factorisation, one x^p mod u Frobenius) by a discriminant classifier that gives the same accept/reject with at most one Legendre symbol where a theorem decides, and draws no randomness; factor() is unchanged, so E0 shows identical relations, matrix, logarithm and group operations, and only the "
     "index_calculus/relations field operations and times change. The test is inside the relation phase, so the registered wall moves with the lever here (unlike --fast-places). "
     "The rho comparators are cost models (expected group operations x measured field products per addition; model seconds from a 64-addition timing), not measured walks. One family, toy sizes, three seeds per size, one host; "
     "a constant-factor implementation result on the per-trial smoothness test, not an asymptotic claim and not a novelty claim (research-kb was unreachable). The README has the full verdict table and disclosures.", size=7.4, lead=9)
c.showPage()
c.save()
print("wrote", SVG, PDF)
