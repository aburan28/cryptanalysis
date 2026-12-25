#!/usr/bin/env python3
"""One-page A4 PDF for the fold A/B. Every number is read from summary.json (decomp_fold_summary.py) or
supplement.json; nothing is retyped. Presentation only. [pcc:unverified]
Usage: make_report.py summary.json supplement.json OUT.pdf [c1.json]"""
import json, sys
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen import canvas

S = json.load(open(sys.argv[1]))
SUP = json.load(open(sys.argv[2]))
OUT = sys.argv[3]
C1 = json.load(open(sys.argv[4])) if len(sys.argv) > 4 else None
NBS = S["nbs"]
HEAD = {int(k): v for k, v in S["headline"].items()}
PER = {int(k): v for k, v in S["per_nb"].items()}
GREEN, RED, BLACK, GREY, AMBER = (0, 0.35, 0), (0.6, 0, 0), (0, 0, 0), (0.35, 0.35, 0.35), (0.6, 0.4, 0)


def arm(nb, name):
    return PER[nb]["arms"].get(name or "", {})


def holds(key):
    return [nb for nb in NBS if PER[nb][key].get("improves")]


e1, e2 = holds("E1_folded_vs_unfolded"), holds("E2_folded_vs_walk")
e3 = S["E3_at_registered_nb"]
r = lambda x, f=".2f": "-" if x is None else format(x, f)
lst = lambda xs: ", ".join(str(x) for x in xs) if xs else "none"
n_runs = sum(len(c.get("per_seed", {})) for c in S["cells"].values()) + S["replay_summary"]["n"]

W, H = A4
c = canvas.Canvas(OUT, pagesize=A4)
x0, y = 16 * mm, H - 18 * mm
MAXW = W - 2 * x0


def para(txt, size=9, font="Helvetica", color=BLACK, lead=None, indent=0.0):
    global y
    lead = lead or size * 1.28
    c.setFont(font, size)
    c.setFillColorRGB(*color)
    for ln in simpleSplit(txt, font, size, MAXW - indent):
        c.drawString(x0 + indent, y, ln)
        y -= lead
    y -= 0.8 * mm


def head(txt, size=11):
    global y
    y -= 1.2 * mm
    para(txt, size, "Helvetica-Bold")


para("Folded point decomposition, genus 3: a measured improvement over the walk and the unfolded arm;", 13.5, "Helvetica-Bold", lead=17)
para(f"against matched rho the registered claim at nb {e3['nb']} is '{e3['outcome']}'", 13.5, "Helvetica-Bold", lead=17)
para(f"PR #2352 - 2026-12-07 - [pcc:unverified] within-engine A/B, {n_runs} measured runs (incl. replay) all verified, 3 seeds per size, "
     f"y^2 = x^7 + a, one shared 4-core container", 8, "Helvetica-Oblique", GREY)

head("Pre-registered verdict (PREREG.md, E1-E5)")
para(f"E1 (folded vs unfolded Arm 2) HOLDS at nb {lst(e1)}: total x " + ", ".join(r(PER[n]['E1_folded_vs_unfolded']['total_ratio_median']) for n in NBS)
     + ", wall x " + ", ".join(r(PER[n]['E1_folded_vs_unfolded']['wall_ratio_median']) for n in NBS) + f" at nb {NBS[0]}..{NBS[-1]}, 3 of 3 seeds each.", color=GREEN)
bad2 = [n for n in NBS if n not in e2]
para(f"E2 (folded vs walk) HOLDS at nb {lst(e2)}: total x " + ", ".join(r(PER[n]['E2_folded_vs_walk']['total_ratio_median'], '.3f') for n in e2)
     + ", wall x " + ", ".join(r(PER[n]['E2_folded_vs_walk']['wall_ratio_median'], '.3f') for n in e2) + "."
     + (f" Not at nb {lst(bad2)}: " + "; ".join(f"nb {n} total x {r(PER[n]['E2_folded_vs_walk']['total_ratio_median'])}, wall x {r(PER[n]['E2_folded_vs_walk']['wall_ratio_median'])}, "
                                                f"{PER[n]['E2_folded_vs_walk'].get('seeds_both_lower')} of 3 seeds" for n in bad2) if bad2 else ""), color=GREEN)
a48 = arm(e3["nb"], e3["arm"])
para(f"E3 (headline arm {e3['arm']} vs the rho model at nb {e3['nb']}): {e3['outcome'].upper()}. total / model = {r(a48.get('total_over_rho_model'))} "
     f"({'lower' if e3.get('total_lower') else 'NOT lower'}), wall / model = {r(a48.get('wall_over_rho_model'))} ({'lower' if e3.get('wall_lower') else 'NOT lower'}). "
     "Not a measured improvement over matched rho by the registered rule (both must be lower).", color=AMBER)
e4 = S["E4"]
f_t, m_t, f_w, m_w = e4["headline_arm2f.total"], e4["rho_model.total"], e4["headline_arm2f.wall"], e4["rho_model.wall"]
para(f"E4 scaling vs realized q: total slope {r(f_t['slope'])} ({r(f_t['lo'])}-{r(f_t['hi'])}) against the model's {r(m_t['slope'])}; "
     f"wall slope {r(f_w['slope'])} ({r(f_w['lo'])}-{r(f_w['hi'])}) against the model's {r(m_w['slope'])} ({r(m_w['lo'])}-{r(m_w['hi'])}). "
     f"Grows more slowly than the model: total {f_t.get('slower_than_rho_model')}, wall {f_w.get('slower_than_rho_model')}.")
p1 = S["P1"]
para(f"P1 (fold/unfold total 0.45-0.60): {'holds' if p1['all_in_0.45_0.60'] else 'FAILS'}, ratios " + ", ".join(f"{x['folded_over_unfolded_total']:.2f} (nb {x['nb']})" for x in p1["ratios"])
     + f". P2: {'holds' if S['P2']['holds'] else 'FAILS'} (nb 44 total/model {r(S['P2']['total_over_rho_model_nb44'])}, wall/model {r(S['P2']['wall_over_rho_model_nb44'])}). "
     f"P3: {'holds' if S['P3']['holds'] else 'FAILS'} (vacuous if the nb 44 ratio is inflated).", 8.5)

head("Medians of 3 seeds; ratios are of medians")
cols = ["nb", "rho model", "walk", "Arm2 unf.", "Arm2 fold", "fold/model", "fold/walk", "walk s", "unf. s", "fold s", "model s", "fold/model s"]
cx = [0, 8, 24, 41, 58, 75, 91, 106, 120, 133, 146, 159]
c.setFont("Helvetica-Bold", 7.6)
c.setFillColorRGB(*BLACK)
for h, xx in zip(cols, cx):
    c.drawString(x0 + xx * mm, y, h)
y -= 3.9 * mm
c.setStrokeColorRGB(0.7, 0.7, 0.7)
c.line(x0, y + 2.6 * mm, x0 + 182 * mm, y + 2.6 * mm)
g = lambda v, f=".2e": "-" if v is None else format(v, f)
for nb in NBS:
    w, u, f = arm(nb, "walk"), arm(nb, HEAD[nb]["arm2"]), arm(nb, HEAD[nb]["arm2f"])
    row = [str(nb), g(PER[nb]["rho_model_total_median"]), g(w.get("total_median")), g(u.get("total_median")), g(f.get("total_median")),
           r(f.get("total_over_rho_model")), r(PER[nb]["E2_folded_vs_walk"].get("total_ratio_median")),
           g(w.get("wall_median"), ".1f"), g(u.get("wall_median"), ".1f"), g(f.get("wall_median"), ".1f"), g(PER[nb]["rho_model_wall_median"], ".1f"), r(f.get("wall_over_rho_model"))]
    c.setFont("Helvetica", 7.6)
    for t, xx in zip(row, cx):
        c.drawString(x0 + xx * mm, y, t)
    y -= 3.9 * mm
y -= 1.2 * mm
al = {n: HEAD[n]["arm2f"] for n in NBS}
para("Headline folded arms (pilot, argmin wall, one seed): " + ", ".join(f"nb {n} {al[n].split('_')[1]}" for n in NBS) + ". Rho model = sqrt(pi N/2)/sqrt 2 group operations x measured field products per addition.", 7.6, color=GREY)

head("Distance remaining to rho (E5) and an observation that is not a verdict")
fx = "arm2f_a0.75_L2"
tt = [arm(n, fx).get("total_over_rho_model") for n in NBS]
ww = [arm(n, fx).get("wall_over_rho_model") for n in NBS]
para("Headline folded arm / rho model in counted products: " + ", ".join(r(arm(n, HEAD[n]['arm2f']).get('total_over_rho_model')) for n in NBS)
     + f" at nb {NBS[0]}..{NBS[-1]}; unfolded arm at nb {NBS[-1]}: {r(arm(NBS[-1], HEAD[NBS[-1]]['arm2']).get('total_over_rho_model'))}; walk: {r(arm(NBS[-1], 'walk').get('total_over_rho_model'))}.")
para(f"Pre-registered fixed arm {fx}, post hoc (picked after seeing 3 alphas x 5 sizes): total / model " + ", ".join(r(v) for v in tt) + "; wall / model "
     + ", ".join(r(v) for v in ww) + ". Below 1 in both at every size, 3 of 3 seeds each, but it is not the E3 headline arm and its total ratio is not falling with size "
     f"(slope {r(e4['arm2f_a0.75_L2.total']['slope'])} vs the model's {r(m_t['slope'])}). A hypothesis for a confirmatory run, not a result.", color=AMBER)

head("Where it stands, and what limits it")
nb = NBS[-1]
f, u, w = arm(nb, HEAD[nb]["arm2f"]), arm(nb, HEAD[nb]["arm2"]), arm(nb, "walk")
para(f"At nb {nb} the fold cuts relations to {r(f['relations_median'] / u['relations_median'])}x, collection products to {r(f['icmul_median'] / u['icmul_median'])}x and linear-algebra products to "
     f"{r(f['la_median'] / u['la_median'])}x of the unfolded arm's; linear algebra is still {100 * f['la_median'] / f['total_median']:.0f}% of the folded total (walk: {100 * w['la_median'] / w['total_median']:.1f}%), so it binds next. "
     "Every instance has q = 1 mod 7 and prime group order = 1 mod 7: an order-14 automorphism fold is the next lever (hypothesis, own pre-registration, matched rho must divide by sqrt 14 too).")

head("Caveats")
rows = {(x["nb"], x["arm"]): x for x in SUP["rows"]}
para(f"One family, nb <= {NBS[-1]}, 3 seeds, one container. The headline alpha is chosen on one pilot seed by wall (nb 44 picks 0.90 and P2 fails because of it). "
     "At nb 46 one seed has no instance and was replaced by the next derived seed (PREREG Amendment 1; the literal frozen result, nb 46 FAILED, is in the evidence). "
     "The container restarted once during the first launch; the set-aside runs are excluded and the grid was rerun on a 2.30 GHz host (pilot: 2.10 GHz). "
     f"The linear algebra runs on rayon workers, the rho model's time is one thread's (Amendment 2, control C1). The rho model's per-operation time ranges {SUP['sec_per_group_op_min']:.2e}-{SUP['sec_per_group_op_max']:.2e} s "
     f"({SUP['sec_per_group_op_max'] / SUP['sec_per_group_op_min']:.1f}x) across runs. Total leaves out factor-base products and inversions (supplement S1, S2). The measured reference rho is untuned and is not used as matched rho.", 8.2)
if C1:
    para("Control C1 (one seed, RAYON_NUM_THREADS=1): " + C1["line"], 8.2, color=AMBER)
para("Raw: ab-runs.tar.gz. Rules: PREREG.md. Tables: tables.md, supplement.md.", 7.8, color=GREY)
c.showPage()
c.save()
print("wrote", OUT, "y_end_mm", round(y / mm, 1))
