#!/usr/bin/env python3
"""Markdown tables for the README from summary.json (written by decomp_fold_summary.py).
Presentation only: no decision logic, nothing retyped. Usage: make_tables.py summary.json OUT.md"""
import json, statistics as st, sys

S = json.load(open(sys.argv[1]))
OUT = sys.argv[2]
NBS = S["nbs"]
HEAD = {int(k): v for k, v in S["headline"].items()}


def g(x, fmt):
    return "–" if x is None else format(x, fmt)


def arm(nb, name):
    return S["per_nb"][str(nb)]["arms"].get(name, {}) if name else {}


# ---- T1: headline arms against the walk and the rho model.
t1 = ["| nb | rho model total | rho model wall s | walk total | walk wall s | Arm 2 (unfolded) | total | wall s | folded Arm 2 | total | wall s | folded/rho model total | folded/rho model wall | folded/walk total | folded/walk wall |",
      "|---:|---:|---:|---:|---:|:--|---:|---:|:--|---:|---:|---:|---:|---:|---:|"]
for nb in NBS:
    v = S["per_nb"][str(nb)]
    w, u, f = arm(nb, "walk"), arm(nb, HEAD[nb]["arm2"]), arm(nb, HEAD[nb]["arm2f"])
    e2 = v["E2_folded_vs_walk"]
    t1.append("| {nb} | {rt} | {rw} | {wt} | {ww} | {un} | {ut} | {uw} | {fn} | {ft} | {fw} | {fr} | {frw} | {fwt} | {fww} |".format(
        nb=nb, rt=g(v["rho_model_total_median"], ".3g"), rw=g(v["rho_model_wall_median"], ".1f"),
        wt=g(w.get("total_median"), ".3g") if w.get("status") == "ok" else (w.get("status") or "–"),
        ww=g(w.get("wall_median"), ".1f") if w.get("status") == "ok" else "–",
        un=HEAD[nb]["arm2"], ut=g(u.get("total_median"), ".3g") if u.get("status") == "ok" else u.get("status", "–"),
        uw=g(u.get("wall_median"), ".1f") if u.get("status") == "ok" else "–",
        fn=HEAD[nb]["arm2f"], ft=g(f.get("total_median"), ".3g") if f.get("status") == "ok" else f.get("status", "–"),
        fw=g(f.get("wall_median"), ".1f") if f.get("status") == "ok" else "–",
        fr=g(f.get("total_over_rho_model"), ".2f"), frw=g(f.get("wall_over_rho_model"), ".2f"),
        fwt=g(e2.get("total_ratio_median"), ".2f"), fww=g(e2.get("wall_ratio_median"), ".2f")))

# ---- T2: every arm that ran, ratio to the rho model (E5).
arms = sorted({a for nb in NBS for a in S["per_nb"][str(nb)]["arms"]})
t2 = ["| arm | " + " | ".join(f"nb {nb} total/rho · wall/rho" for nb in NBS) + " |", "|:--|" + "---:|" * len(NBS)]
for a in arms:
    cells = []
    for nb in NBS:
        e = arm(nb, a)
        cells.append("–" if e.get("status") != "ok" else f"{g(e.get('total_over_rho_model'), '.2f')} · {g(e.get('wall_over_rho_model'), '.2f')}")
    t2.append(f"| {a} | " + " | ".join(cells) + " |")

# ---- T3: decision rules per nb.
t3 = ["| nb | E1 folded vs unfolded (total ×, wall ×, seeds both lower, holds) | E2 folded vs walk (total ×, wall ×, seeds, holds) | E3 folded vs rho model |", "|---:|:--|:--|:--|"]
for nb in NBS:
    v = S["per_nb"][str(nb)]
    def fmt(e):
        if e.get("improves") is None:
            return "not computed"
        return f"{e['total_ratio_median']:.2f}, {e['wall_ratio_median']:.2f}, {e['seeds_both_lower']}/{len(S['seeds_by_nb'][str(nb)])}, **{'yes' if e['improves'] else 'no'}**"
    t3.append(f"| {nb} | {fmt(v['E1_folded_vs_unfolded'])} | {fmt(v['E2_folded_vs_walk'])} | {v['E3']['outcome']} |")

# ---- T4: per-seed values of the headline folded arm, unfolded arm and walk.
t4 = ["| nb | seed | arm | total | wall s | rho model total | rho model wall s |", "|---:|---:|:--|---:|---:|---:|---:|"]
for nb in NBS:
    for name in (HEAD[nb]["arm2f"], HEAD[nb]["arm2"], "walk"):
        c = S["cells"].get(f"{nb}/{name}")
        r = S["cells"].get(f"{nb}/rhop")
        if not c or c["status"] != "ok":
            continue
        for seed, d in c["per_seed"].items():
            rd = (r or {}).get("per_seed", {}).get(seed, {})
            t4.append(f"| {nb} | {seed} | {name} | {g(d.get('total'), '.3g')} | {g(d.get('wall'), '.1f')} | {g(rd.get('rho_model'), '.3g')} | {g(rd.get('rho_model_wall'), '.1f')} |")

# ---- T5: scaling (E4).
t5 = ["| series | slope (95% seed-bootstrap) | sizes | points |", "|:--|:--|:--|---:|"]
for k, e in S["E4"].items():
    if not e:
        t5.append(f"| {k} | not computed (needs ≥ 3 sizes with verified cells) | | |")
        continue
    slo = f" ({e['lo']:.2f}–{e['hi']:.2f})" if "lo" in e else ""
    # JSON key `slower_than_rho_model` is the PREREG test "upper end of this series' interval < lower end of the model's",
    # i.e. the series GROWS MORE SLOWLY than the rho model; the key name is the summarizer's, the label here is the meaning.
    sl = "; grows more slowly than the rho model (PREREG test): " + str(e["slower_than_rho_model"]) if "slower_than_rho_model" in e else ""
    t5.append(f"| {k} | {e['slope']:.2f}{slo}{sl} | {e['sizes'][0]}–{e['sizes'][-1]} | {e['n_points']} |")

# ---- T6: fold versus unfold at equal alpha (P1).
t6 = ["| nb | alpha | folded/unfolded total |", "|---:|---:|---:|"] + [
    f"| {x['nb']} | {x['alpha']:.2f} | {x['folded_over_unfolded_total']:.2f} |" for x in S["P1"]["ratios"]]

# ---- T7: controls.
rs = S["replay_summary"]
t7 = [f"- replay (pass 2 of seed 1): {rs['n']} runs, deterministic fields equal in all: **{rs['all_deterministic']}**",
      f"- A/A wall ratio pass 2 / pass 1: median {g(rs['aa_wall_ratio_median'], '.3f')} (min {g(rs['aa_wall_ratio_min'], '.2f')}, max {g(rs['aa_wall_ratio_max'], '.2f')})",
      f"- paired-instance and single-thread gates: {'all OK' if all(v['ok'] for v in S['gates'].values()) else 'FAILED: ' + str([k for k, v in S['gates'].items() if not v['ok']])}",
      f"- cells not ok: {({k: v['status'] for k, v in S['cells'].items() if v['status'] != 'ok'}) or 'none'}",
      f"- summary mode: **{S['mode']}**; seeds by nb: {S['seeds_by_nb']}; (nb, seed) with no instance: {S['no_instance'] or 'none'}"]

out = ["## T1\n" + "\n".join(t1), "## T2\n" + "\n".join(t2), "## T3\n" + "\n".join(t3), "## T4\n" + "\n".join(t4),
       "## T5\n" + "\n".join(t5), "## T6\n" + "\n".join(t6), "## T7\n" + "\n".join(t7)]
open(OUT, "w").write("\n\n".join(out) + "\n")
print(open(OUT).read())
