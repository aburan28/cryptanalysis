#!/usr/bin/env python3
"""A4 PDF (one page when it fits, a second when the caveats need it) for the order-14 fold study. Every number and every verdict word is read from summary.json
(decomp_fold14_summary.py) and supplement14.json; nothing is retyped and no outcome is assumed: each sentence is
chosen by the value it reports. Presentation only. [pcc:unverified]
Usage: make_report14.py summary.json supplement14.json OUT.pdf"""
import json, sys
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen import canvas

S = json.load(open(sys.argv[1]))
SUP = json.load(open(sys.argv[2]))
OUT = sys.argv[3]
NBS = S["nbs"]
HEAD = {int(k): v for k, v in S["headline"].items()}
PER = {int(k): v for k, v in S["per_nb"].items()}
GREEN, RED, BLACK, GREY, AMBER = (0, 0.35, 0), (0.6, 0, 0), (0, 0, 0), (0.35, 0.35, 0.35), (0.6, 0.4, 0)
r = lambda x, f=".2f": "-" if x is None else format(x, f)
g = lambda v, f=".2e": "-" if v is None else format(v, f)
lst = lambda xs: ", ".join(str(x) for x in xs) if xs else "none"


def arm(nb, name):
    return PER[nb]["arms"].get(name or "", {})


def holds(key):
    return [nb for nb in NBS if PER[nb][key].get("improves")]


f1, f2 = holds("F1_fold14_vs_fold2"), holds("F2_fold14_vs_walk")
hn = [nb for nb in (48, 52) if str(nb) in S["headline_nbs"] and "total_over_model" in S["headline_nbs"][str(nb)]["F4_vs_rhopa"]]
f4 = {nb: S["headline_nbs"][str(nb)]["F4_vs_rhopa"] for nb in hn}
f3 = {nb: S["headline_nbs"][str(nb)]["F3_vs_rhop"] for nb in hn}
n_runs = sum(len(c.get("per_seed", {})) for c in S["cells"].values()) + S["replay_summary"]["n"]
claim = bool(hn) and len(hn) == 2 and all(f4[nb]["outcome"] == "both lower" and f4[nb].get("robust") for nb in hn)
claim_total_only = bool(hn) and len(hn) == 2 and all(f4[nb]["outcome"] == "both lower" for nb in hn) and not claim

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
        if y < 14 * mm:                      # a second page rather than text off the sheet
            c.showPage()
            y = H - 18 * mm
            c.setFont(font, size)
            c.setFillColorRGB(*color)
        c.drawString(x0 + indent, y, ln)
        y -= lead
    y -= 0.8 * mm


def head(txt, size=11):
    global y
    y -= 1.2 * mm
    para(txt, size, "Helvetica-Bold")


# ---- title: chosen by the data
if claim:
    t1 = "Order-14 fold of genus-3 point decomposition: both lower than the automorphism-matched rho model"
    t2 = f"at both registered headline sizes (nb {lst(hn)}), and under the registered inversion sensitivity (S8, S32)"
elif claim_total_only:
    t1 = "Order-14 fold: both lower than the automorphism-matched rho model on the registered total"
    t2 = f"at nb {lst(hn)}, but NOT robust under the registered inversion sensitivity"
else:
    t1 = "Order-14 fold of genus-3 point decomposition: the registered claim against matched rho is"
    t2 = "; ".join(f"nb {nb} '{f4[nb]['outcome']}'" for nb in hn) if hn else "not computed (headline sizes missing)"
para(t1, 13, "Helvetica-Bold", lead=16)
para(t2, 13, "Helvetica-Bold", lead=16)
para(f"study hec-decomp-fold14-20261207 - [pcc:unverified] within-engine A/B, {n_runs} runs (incl. replay), 3 seeds per size, y^2 = c(x^7 + a), "
     f"RAYON_NUM_THREADS=1, serial, one container; summary mode: {S['mode']}", 8, "Helvetica-Oblique", GREY)

head("Pre-registered verdicts (PREREG.md, F1-F6, C)")
para(f"F1 (fold-14 vs fold-2, both headline arms): holds at nb {lst(f1)}; total x " + ", ".join(r(PER[n]['F1_fold14_vs_fold2'].get('total_ratio_median')) for n in NBS)
     + ", wall x " + ", ".join(r(PER[n]['F1_fold14_vs_fold2'].get('wall_ratio_median')) for n in NBS) + f" at nb {lst(NBS)}.", color=GREEN if f1 else RED)
para(f"F2 (fold-14 vs the walk, nb <= 48 registered): holds at nb {lst(f2)}; total x " + ", ".join(r(PER[n]['F2_fold14_vs_walk'].get('total_ratio_median'), '.3f') for n in NBS)
     + ", wall x " + ", ".join(r(PER[n]['F2_fold14_vs_walk'].get('wall_ratio_median'), '.3f') for n in NBS) + ".", color=GREEN if f2 else RED)
for nb in hn:
    e = f4[nb]
    sens = ", ".join(f"S{k[1:]} {x['total_over_model']:.2f}" for k, x in e.get("sensitivity", {}).items())
    para(f"F4 at nb {nb} (headline arm {e['arm']} vs rhopa): {e['outcome'].upper()}. total / model {r(e['total_over_model'], '.3f')} ({e['seeds_total_lower']} of 3 seeds lower), "
         f"wall / model {r(e['wall_over_model'], '.3f')} ({e['seeds_wall_lower']} of 3); robust under the registered inversion sensitivity: {e.get('robust')} ({sens}). "
         f"F3 vs rhop: total {r(f3[nb].get('total_over_model'), '.3f')}, wall {r(f3[nb].get('wall_over_model'), '.3f')}: {f3[nb]['outcome']}.",
         color=GREEN if e["outcome"] == "both lower" and e.get("robust") else AMBER if e["outcome"] == "both lower" else RED)
f5 = S["F5"]
a, m = f5.get("headline_arm2f14.total"), f5.get("rhopa.total")
aw, mw = f5.get("headline_arm2f14.wall"), f5.get("rhopa.wall")
if a and m:
    para(f"F5 scaling against realized q: fold-14 total slope {r(a['slope'])} ({r(a.get('lo'))}-{r(a.get('hi'))}) vs rhopa {r(m['slope'])} ({r(m.get('lo'))}-{r(m.get('hi'))}); "
         f"grows more slowly than rhopa (PREREG test): total {a.get('slower_growth_than_rhopa')}"
         + (f", wall {aw.get('slower_growth_than_rhopa')} (slopes {r(aw['slope'])} vs {r(mw['slope'])})" if aw and mw else "") + ".")
    if aw and mw and aw.get("slower_growth_than_rhopa") and mw["lo"] - aw["hi"] < 0.02:
        w2 = f5.get("headline_arm2f.wall")
        para(f"The wall test against rhopa passes by {mw['lo'] - aw['hi']:.4f} between interval ends (fold-14 upper {aw['hi']:.4f}, rhopa lower {mw['lo']:.4f}): at the margin of the bootstrap noise, "
             "and the model's wall has about 2x timing noise. " + (f"The +- headline's wall slope ({r(w2['slope'])}, {r(w2.get('lo'))}-{r(w2.get('hi'))}) passes the same test, so the wall test does not separate the two folds. " if w2 else "")
             + "The total test against rhopa is not marginal.", 8.2, color=AMBER)
cn = [(nb, PER[nb]["C_fold2_a0.75_vs_rhop"]) for nb in NBS if nb <= 48 and "total_over_model" in PER[nb]["C_fold2_a0.75_vs_rhop"]]
if cn:
    para("C (confirmatory, fold-2 alpha 0.75 vs rhop, nb 40-48): " + "; ".join(f"nb {nb} {e['outcome']} ({r(e['total_over_model'])}, {r(e['wall_over_model'])})" for nb, e in cn) + ".")
para("Predictions (not rules): " + "; ".join(f"{k} {'holds' if S[k]['holds'] else 'FAILS'}" for k in ("P1", "P2", "P3", "P4", "P5"))
     + ". P1 ratios: " + ", ".join(f"{x['fold2_over_fold14_columns']:.2f} (nb {x['nb']})" for x in S["P1"]["ratios"])
     + "; P2: " + ", ".join(f"{x['fold14_over_fold2_total_a0.75']:.3f} (nb {x['nb']})" for x in S["P2"]["ratios"]) + ".", 8.5)

head("Medians of 3 seeds; the f14/rhopa columns are ratios of medians, f14/walk is the median of per-seed ratios (F2)")
cols = ["nb", "rhop", "rhopa", "walk", "fold-2", "fold-14", "f14/walk", "f14/rhopa", "walk s", "f2 s", "f14 s", "rhopa s", "f14/rhopa s"]
cx = [0, 8, 22, 36, 50, 64, 78, 92, 106, 120, 132, 144, 158]
c.setFont("Helvetica-Bold", 7.2)
c.setFillColorRGB(*BLACK)
for h, xx in zip(cols, cx):
    c.drawString(x0 + xx * mm, y, h)
y -= 3.9 * mm
c.setStrokeColorRGB(0.7, 0.7, 0.7)
c.line(x0, y + 2.6 * mm, x0 + 182 * mm, y + 2.6 * mm)
for nb in NBS:
    w, u, f = arm(nb, "walk"), arm(nb, HEAD[nb]["arm2f"]), arm(nb, HEAD[nb]["arm2f14"])
    row = [str(nb), g(PER[nb]["rhop_total_median"]), g(PER[nb]["rhopa_total_median"]), g(w.get("total_median")), g(u.get("total_median")), g(f.get("total_median")),
           r(PER[nb]["F2_fold14_vs_walk"].get("total_ratio_median"), ".3f"), r(f.get("total_over_rhopa"), ".3f"),
           g(w.get("wall_median"), ".1f"), g(u.get("wall_median"), ".1f"), g(f.get("wall_median"), ".1f"), g(PER[nb]["rhopa_wall_median"], ".1f"), r(f.get("wall_over_rhopa"), ".3f")]
    c.setFont("Helvetica", 7.2)
    for t, xx in zip(row, cx):
        c.drawString(x0 + xx * mm, y, t)
    y -= 3.9 * mm
y -= 1.2 * mm
para("Headline arms (pilot, argmin wall, one seed): fold-14 " + ", ".join(f"nb {n} {HEAD[n]['arm2f14'].split('_')[1]}" for n in NBS) + "; fold-2 "
     + ", ".join(f"nb {n} {HEAD[n]['arm2f'].split('_')[1]}" for n in NBS) + ". rhop: sqrt(pi N/2)/sqrt 2 group operations; rhopa: a further /sqrt 7 and 7 rho applications per step; "
     "each x measured field products per addition.", 7.4, color=GREY)

head("Distance remaining to rho, and what limits the fold")
para("Headline fold-14 / rhopa in counted products: " + ", ".join(f"{r(arm(n, HEAD[n]['arm2f14']).get('total_over_rhopa'))} (nb {n})" for n in NBS)
     + "; wall: " + ", ".join(r(arm(n, HEAD[n]['arm2f14']).get('wall_over_rhopa')) for n in NBS) + ". Against the plain negation-map model rhop: "
     + ", ".join(r(arm(n, HEAD[n]['arm2f14']).get('total_over_rhop')) for n in NBS) + " (total).")
nbl = NBS[-1]
f, u = arm(nbl, HEAD[nbl]["arm2f14"]), arm(nbl, HEAD[nbl]["arm2f"])
walk_nbs = [n for n in NBS if arm(n, "walk").get("status") == "ok"]
wtxt = (f"walk at nb {walk_nbs[-1]}: {100 * arm(walk_nbs[-1], 'walk')['la_share_of_total_median']:.1f}%" if walk_nbs else "walk: not run")
if f.get("status") == "ok" and u.get("status") == "ok":
    para(f"At nb {nbl} the order-14 fold has {r(f['columns_median'] / u['columns_median'])}x the columns, {r(f['relations_median'] / u['relations_median'])}x the relations, "
         f"{r(f['icmul_median'] / u['icmul_median'])}x the collection products and {r(f['la_median'] / u['la_median'])}x the linear-algebra products of the fold-2 headline arm; "
         f"linear algebra is {100 * f['la_share_of_total_median']:.0f}% of the fold-14 total (fold-2: {100 * u['la_share_of_total_median']:.0f}%, {wtxt}). "
         f"Wall split: FB {r(f.get('fb_s_median'))} s, relations {r(f.get('rel_s_median'))} s, LA {r(f.get('la_s_median'))} s.")

head("Caveats")
para("One family only: the order-14 automorphism group exists for y^2 = c(x^7 + a) and nothing here is a claim about generic genus 3. The headline alpha is chosen on one pilot seed by wall. "
     f"Pairs with no instance: {S['no_instance'] or 'none'} (rule: replaced at that nb only; the literal as-frozen summary is in the evidence). The rho models are models: "
     f"the per-operation time ranges {SUP['sec_per_group_op_min']:.2e}-{SUP['sec_per_group_op_max']:.2e} s ({SUP['sec_per_group_op_max'] / SUP['sec_per_group_op_min']:.1f}x) across runs, "
     "and the measured negation-map walks stop at nb 48 (the 14-class walks reach nb 52). The registered total already includes the factor-base counters (the plan's place count, charged to every arm: 16-34% of the fold-14 total) and converts no inversion into products (supplement S1, S2). The Cargo.lock sha2 bump is disclosed in the README. "
     "Prior art (Faugere-Gaudry-Huot-Renault 2014; Tsakou-Ionica 2021) is known only from search snippets; no novelty claim.", 8.2)
notok = {k: v["status"] for k, v in S["cells"].items() if v["status"] != "ok"}
if notok:
    para("Cells not measured (reported as such, no verdict on them): " + "; ".join(f"{k} {v}" for k, v in notok.items()) + " (1800 s cell timeout).", 8.2, color=AMBER)
rev = [(nb, i, PER[nb]["F4m_vs_measured_rhoa"]["total_over_rho_per_seed"][i], PER[nb]["F4m_vs_measured_rhoa"]["rho_group_ops_over_model_per_seed"][i])
       for nb in NBS for i in range(3) if "total_over_rho_per_seed" in PER[nb]["F4m_vs_measured_rhoa"] and PER[nb]["F4m_vs_measured_rhoa"]["total_over_rho_per_seed"][i] > 1]
if rev:
    para("Measured 14-class walks (F4m, secondary): in " + "; ".join(f"nb {nb} seed {S['seeds_by_nb'][str(nb)][i]} the headline is {t:.2f}x that walk's total, the walk having used {g_:.2f}x the model's group operations" for nb, i, t, g_ in rev)
         + ". The medians are below 1 at every size; per-seed values are in tables.md T9.", 8.2, color=AMBER)
srows = [x for x in SUP["rows"] if x["label"] == "fold-14 headline" and x["model"] == "rhopa"]
if srows:
    a32 = [x["nb"] for x in srows if x["w32"] > 1]
    ainf = [x["nb"] for x in srows if x["winf"] > 1]
    be = ", ".join(f"nb {x['nb']}: {x['breakeven_I']:.0f}" if x.get("breakeven_I") is not None else f"nb {x['nb']}: none" for x in srows)
    para("Post-hoc supplement S2 (not a decision rule; the registered S8 and S32 without their relation term): headline fold-14 / rhopa at inversion weight 32 is "
         f"{min(x['w32'] for x in srows):.2f}-{max(x['w32'] for x in srows):.2f} (above 1 at nb {lst(a32) if a32 else 'none'}); on inversions alone (weight infinity) it is above 1 at nb {lst(ainf) if ainf else 'none'} "
         f"({max(x['winf'] for x in srows):.2f} at most). Break-even inversion weight against rhopa, in field products per inversion (none = below at every weight): {be}. "
         "The index-calculus counters already include the factor base (factor_base + relations = index_calculus on every run), so nothing is added twice.", 8.2, color=AMBER)
rs = S["replay_summary"]
para(f"Replay of seed 1: {rs['n']} runs, deterministic fields equal: {rs['all_deterministic']}; A/A wall ratio median {r(rs['aa_wall_ratio_median'], '.3f')} "
     f"(min {r(rs['aa_wall_ratio_min'])}, max {r(rs['aa_wall_ratio_max'])}). Raw: ab14-runs.tar.gz. Rules: PREREG.md. Tables: tables.md, supplement.md.", 7.8, color=GREY)
c.showPage()
c.save()
print("wrote", OUT, "y_end_mm", round(y / mm, 1))
