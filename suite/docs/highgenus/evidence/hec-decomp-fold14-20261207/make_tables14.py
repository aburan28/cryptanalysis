#!/usr/bin/env python3
"""Markdown tables for the README from summary.json (written by decomp_fold14_summary.py).
Presentation only: no decision logic, nothing retyped. Usage: make_tables14.py summary.json OUT.md"""
import json, sys

S = json.load(open(sys.argv[1]))
OUT = sys.argv[2]
NBS = S["nbs"]
HEAD = {int(k): v for k, v in S["headline"].items()}
PER = {int(k): v for k, v in S["per_nb"].items()}


def g(x, fmt):
    return "–" if x is None else format(x, fmt)


def arm(nb, name):
    return PER[nb]["arms"].get(name, {}) if name else {}


def val(e, key, fmt):
    return g(e.get(key), fmt) if e.get("status") == "ok" else (e.get("status") or "–")


# ---- T1: headline arms against both rho models, the fold-2 headline and the walk.
t1 = ["| nb | `rhop` total | `rhop` wall s | `rhopa` total | `rhopa` wall s | walk total | walk wall s | fold-2 | total | wall s | fold-14 | total | wall s |",
      "|---:|---:|---:|---:|---:|---:|---:|:--|---:|---:|:--|---:|---:|"]
for nb in NBS:
    v = PER[nb]
    w, f2, f14 = arm(nb, "walk"), arm(nb, HEAD[nb]["arm2f"]), arm(nb, HEAD[nb]["arm2f14"])
    t1.append(f"| {nb} | {g(v['rhop_total_median'], '.3g')} | {g(v['rhop_wall_median'], '.1f')} | {g(v['rhopa_total_median'], '.3g')} | "
              f"{g(v['rhopa_wall_median'], '.1f')} | {val(w, 'total_median', '.3g')} | {val(w, 'wall_median', '.1f')} | {HEAD[nb]['arm2f']} | "
              f"{val(f2, 'total_median', '.3g')} | {val(f2, 'wall_median', '.1f')} | {HEAD[nb]['arm2f14']} | "
              f"{val(f14, 'total_median', '.3g')} | {val(f14, 'wall_median', '.1f')} |")

# ---- T2: every arm that ran, ratio to both models (F6).
arms = sorted({a for nb in NBS for a in PER[nb]["arms"]})
t2 = []
for m, label in (("rhop", "negation-map model"), ("rhopa", "automorphism-matched model")):
    t2 += [f"**{label} (`{m}`)**: total / model total · wall / model wall", "",
           "| arm | " + " | ".join(f"nb {nb}" for nb in NBS) + " |", "|:--|" + "---:|" * len(NBS)]
    for a in arms:
        cells = []
        for nb in NBS:
            e = arm(nb, a)
            cells.append("–" if e.get("status") != "ok" else f"{g(e.get(f'total_over_{m}'), '.3f')} · {g(e.get(f'wall_over_{m}'), '.3f')}")
        t2.append(f"| {a} | " + " | ".join(cells) + " |")
    t2.append("")

# ---- T3: decision rules per nb.
def imp(e):
    if e.get("improves") is None:
        return "not computed"
    return f"{e['total_ratio_median']:.3f}, {e['wall_ratio_median']:.3f}, {e['seeds_both_lower']}/3, **{'yes' if e['improves'] else 'no'}**"


def vm(e):
    if "total_over_model" not in e:
        return e.get("outcome", "not computed")
    sens = ", ".join(f"S{k[1:]}: {x['total_over_model']:.2f}" for k, x in e.get("sensitivity", {}).items())
    return f"{e['total_over_model']:.3f} · {e['wall_over_model']:.3f}: **{e['outcome']}**, robust: {e.get('robust')} ({sens})"


t3 = ["| nb | F1 fold-14 vs fold-2 (total ×, wall ×, seeds both lower, holds) | F2 fold-14 vs walk | F3 vs `rhop` (total × · wall ×) | F4 vs `rhopa` (total × · wall ×) |",
      "|---:|:--|:--|:--|:--|"]
for nb in NBS:
    v = PER[nb]
    t3.append(f"| {nb} | {imp(v['F1_fold14_vs_fold2'])} | {imp(v['F2_fold14_vs_walk'])} | {vm(v['F3_vs_rhop'])} | {vm(v['F4_vs_rhopa'])} |")

t3b = ["| nb | F4 with the fixed α 0.75 arm (`arm2f14_a0.75_L2`) vs `rhopa` | C `arm2f_a0.75_L2` vs `rhop` (nb ≤ 48 registered) | F3m headline vs measured `rho` (total × · wall ×) | F4m headline vs measured `rhoa` |",
       "|---:|:--|:--|:--|:--|"]
for nb in NBS:
    v = PER[nb]

    def mm(e):
        return e.get("outcome", "not computed") if "total_over_rho" not in e else f"{e['total_over_rho']:.3f} · {e['wall_over_rho']:.3f}: {e['outcome']}"
    t3b.append(f"| {nb} | {vm(v['F4_fixed_a0.75_vs_rhopa'])} | {vm(v['C_fold2_a0.75_vs_rhop'])} | {mm(v['F3m_vs_measured_rho'])} | {mm(v['F4m_vs_measured_rhoa'])} |")

# ---- T4: per-seed values of the headline arms and the models.
t4 = ["| nb | seed | arm | total | wall s | `rhop` total | `rhop` wall s | `rhopa` total | `rhopa` wall s |", "|---:|---:|:--|---:|---:|---:|---:|---:|---:|"]
for nb in NBS:
    for name in (HEAD[nb]["arm2f14"], HEAD[nb]["arm2f"], "walk"):
        c = S["cells"].get(f"{nb}/{name}")
        if not c or c["status"] != "ok":
            continue
        for seed, d in c["per_seed"].items():
            r1 = S["cells"].get(f"{nb}/rhop", {}).get("per_seed", {}).get(seed, {})
            r2 = S["cells"].get(f"{nb}/rhopa", {}).get("per_seed", {}).get(seed, {})
            t4.append(f"| {nb} | {seed} | {name} | {g(d.get('total'), '.3g')} | {g(d.get('wall'), '.2f')} | {g(r1.get('rho_model'), '.3g')} | "
                      f"{g(r1.get('rho_model_wall'), '.1f')} | {g(r2.get('rho_model'), '.3g')} | {g(r2.get('rho_model_wall'), '.1f')} |")

# ---- T5: scaling (F5).
t5 = ["| series | slope (95% seed-bootstrap) | sizes | points |", "|:--|:--|:--|---:|"]
for k, e in S["F5"].items():
    if not e:
        t5.append(f"| {k} | not computed (needs ≥ 3 sizes with verified cells) | | |")
        continue
    slo = f" ({e['lo']:.2f}–{e['hi']:.2f})" if "lo" in e else ""
    sl = "".join(f"; grows more slowly than {m} (PREREG test): {e[f'slower_growth_than_{m}']}" for m in ("rhop", "rhopa") if f"slower_growth_than_{m}" in e)
    t5.append(f"| {k} | {e['slope']:.2f}{slo}{sl} | {e['sizes'][0]}–{e['sizes'][-1]} | {e['n_points']} |")

# ---- T6: predictions.
t6 = ["| prediction | holds | values |", "|:--|:--|:--|"]
for k, desc in (("P1", "columns ± fold / order-14 fold in [6, 8]"), ("P2", "fold-14 / fold-2 total at α 0.75 in [0.08, 0.30]"),
                ("P3", "headline total / `rhopa` ≤ 0.5 at nb 48 and 52"), ("P4", "LA ≤ 15% of the headline total"), ("P5", "slope below `rhopa`'s")):
    p = S[k]
    vals = {kk: vv for kk, vv in p.items() if kk != "holds"}
    t6.append(f"| {k}: {desc} | **{p['holds']}** | `{json.dumps(vals, default=str)[:300]}` |")

# ---- T7: stage shares of the fold-14 headline.
t7 = ["| nb | FB s | relations s | LA s | LA share of total | columns | relations | `icinv` |", "|---:|---:|---:|---:|---:|---:|---:|---:|"]
for nb in NBS:
    e = arm(nb, HEAD[nb]["arm2f14"])
    if e.get("status") == "ok":
        t7.append(f"| {nb} | {g(e.get('fb_s_median'), '.2f')} | {g(e.get('rel_s_median'), '.2f')} | {g(e.get('la_s_median'), '.2f')} | "
                  f"{g(e.get('la_share_of_total_median'), '.3f')} | {g(e.get('columns_median'), '.0f')} | {g(e.get('relations_median'), '.0f')} | {g(e.get('icinv_median'), '.3g')} |")

# ---- T8: controls.
rs = S["replay_summary"]
t8 = [f"- replay (pass 2 of seed 1): {rs['n']} runs, deterministic fields equal in all: **{rs['all_deterministic']}**",
      f"- A/A wall ratio pass 2 / pass 1: median {g(rs['aa_wall_ratio_median'], '.3f')} (min {g(rs['aa_wall_ratio_min'], '.2f')}, max {g(rs['aa_wall_ratio_max'], '.2f')})",
      f"- paired-instance and single-thread gates: {'all OK' if all(v['ok'] for v in S['gates'].values()) else 'FAILED: ' + str([k for k, v in S['gates'].items() if not v['ok']])}",
      f"- cells not ok: {({k: v['status'] for k, v in S['cells'].items() if v['status'] != 'ok'}) or 'none'}",
      f"- summary mode: **{S['mode']}**; seeds by nb: {S['seeds_by_nb']}; (nb, seed) with no instance: {S['no_instance'] or 'none'}"]

# ---- T9: per-seed comparison with the measured walks (PREREG F3m/F4m: "with the per-seed ratios of the walk's group operations to the model's").
t9 = ["| nb | seed | headline / measured `rho` total · wall | measured `rho` group ops / `rhop` model's | headline / measured `rhoa` total · wall | measured `rhoa` group ops / `rhopa` model's |", "|---:|---:|:--|---:|:--|---:|"]
for nb in NBS:
    a, b = PER[nb]["F3m_vs_measured_rho"], PER[nb]["F4m_vs_measured_rhoa"]
    for i, seed in enumerate(S["seeds_by_nb"][str(nb)]):
        def one(e, key):
            return "–" if key not in e else f"{e[key][i]:.3f}"
        c1 = f"{a['total_over_rho_per_seed'][i]:.3f} · {a['wall_over_rho_per_seed'][i]:.3f}" if "total_over_rho_per_seed" in a else None
        c2 = "not computed" if "total_over_rho_per_seed" not in b else f"{b['total_over_rho_per_seed'][i]:.3f} · {b['wall_over_rho_per_seed'][i]:.3f}"
        o1 = one(a, "rho_group_ops_over_model_per_seed")
        if c1 is None:
            cell = S["cells"].get(f"{nb}/rho")
            run = (cell or {}).get("per_seed", {}).get(str(seed), {})
            head = S["cells"].get(f"{nb}/{HEAD[nb]['arm2f14']}", {}).get("per_seed", {}).get(str(seed), {})
            mod = S["cells"].get(f"{nb}/rhop", {}).get("per_seed", {}).get(str(seed), {})
            if cell is None:
                c1, o1 = "not run", "–"
            elif run.get("rho_measured_mul") and head.get("total") and mod.get("rho_model"):
                # cell not measured (another seed hit the timeout); this seed's finished run is shown, descriptive only.
                # group-op ratio = measured ops / (model total / 234 products per addition; c_j.add_mul is 234 in every model run)
                c1 = f"{head['total'] / run['rho_measured_mul']:.3f} · {head['wall'] / run['rho_seconds']:.3f} (cell not measured; this run finished)"
                o1 = f"{run['rho_group_ops'] * 234 / mod['rho_model']:.3f}"
            else:
                c1, o1 = "timed out (1800 s), not measured", "–"
        t9.append(f"| {nb} | {seed} | {c1} | {o1} | {c2} | {one(b, 'rho_group_ops_over_model_per_seed')} |")

out = ["## T1 headline arms, medians\n" + "\n".join(t1), "## T2 gap to rho (F6)\n" + "\n".join(t2), "## T3 decision rules (F1-F4)\n" + "\n".join(t3),
       "## T3b fixed-α arm, confirmatory C, measured walks (secondary)\n" + "\n".join(t3b), "## T4 per seed\n" + "\n".join(t4),
       "## T5 scaling (F5)\n" + "\n".join(t5), "## T6 predictions\n" + "\n".join(t6), "## T7 stages of the fold-14 headline\n" + "\n".join(t7),
       "## T8 controls\n" + "\n".join(t8), "## T9 per seed against the measured walks (secondary, F3m / F4m)\n" + "\n".join(t9)]
open(OUT, "w").write("\n\n".join(out) + "\n")
print(open(OUT).read())
