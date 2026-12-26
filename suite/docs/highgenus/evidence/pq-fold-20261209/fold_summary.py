#!/usr/bin/env python3
"""Summarizer and frozen decision rules for study pq-fold-20261209 (superelliptic-quartic automorphism fold).

Recomputes every table from the raw run JSONs under OUTDIR so an independent fact-check can reproduce it. No engine code; reads only the run JSON
fields the PREREG names. [pcc:unverified] until a bench record says otherwise.

Usage:
  fold_summary.py measured OUTDIR [--test-seeds S,S,...] [--json summary.json] [--md tables.md] [--as-frozen]

Arms: nofold (baseline), fold (treatment), rhop, rho. E0 is over fold/nofold and EXCLUDES columns_in (the fold is designed to change it).
Metrics (PREREG "Metrics"):
  total = linear_algebra.stats.mulmods + field_ops.index_calculus.mul ; S_w = total + w*field_ops.index_calculus.inv (w in 8,32)
  rho model total = rho.prediction.expected_group_ops * field_ops.c_j.add_mul (c_j from the cell's nofold arm)
"""
import argparse, glob, json, math, os, statistics
from collections import defaultdict

MEASURED = {1: 269372172, 2: 3450205160, 3: 3905605652}
REPLACEMENTS = {1: 2111776756, 2: 894713461, 3: 3429565054}
M_OF = {"picard": 3, "quartic-y4": 4}
SCALE_MODEL = "picard"           # only the picard ladder enters the H3 scaling fit
SOLVE_ARMS = ("nofold", "fold")


def load_runs(outdir):
    runs = defaultdict(dict)  # (pass,model,P,seed) -> arm -> json
    for path in sorted(glob.glob(os.path.join(outdir, "fold_*_p*.json"))):
        base = os.path.basename(path)
        if base.endswith(".err"):
            continue
        stem = base[len("fold_"):-len(".json")]           # <model>_<P>_<seed>_<arm>_p<pass>
        try:
            rest, pw = stem.rsplit("_p", 1)
            model, P, seed, arm = rest.split("_")
            passn, P, seed = int(pw), int(P), int(seed)
        except ValueError:
            continue
        try:
            with open(path) as fh:
                d = json.load(fh)
        except Exception:
            d = {"status": "unreadable"}
        runs[(passn, model, P, seed)][arm] = d
    return runs


def g(d, path, default=None):
    x = d
    for k in path.split("."):
        if isinstance(x, dict) and k in x:
            x = x[k]
        else:
            return default
    return x


def run_gate(arm, d):
    if not isinstance(d, dict) or d.get("status") in ("error", "unreadable"):
        return False, "error/unreadable"
    if arm in SOLVE_ARMS:
        if not g(d, "index_calculus.verified"):
            return False, "verified != true"
        if not g(d, "index_calculus.matches_planted"):
            return False, "matches_planted != true"
        if g(d, "relations.walk_threads") not in (1, None):
            return False, "walk_threads != 1"
        return True, "ok"
    if arm == "rhop":
        return (bool(g(d, "rho.prediction.expected_group_ops")), "predicted")
    if arm == "rho":
        return (bool(g(d, "rho.verified")), "ok" if g(d, "rho.verified") else "rho.verified != true")
    return False, "unknown arm"


def metrics(d):
    mul = g(d, "field_ops.index_calculus.mul")
    inv = g(d, "field_ops.index_calculus.inv")
    mm = g(d, "linear_algebra.stats.mulmods")
    total = (mm or 0) + (mul or 0) if (mm is not None or mul is not None) else None
    st = g(d, "seconds_total")
    fs, rs, ls = g(d, "factor_base.seconds"), g(d, "relations.seconds"), g(d, "linear_algebra.seconds")
    wall = (fs + rs + ls) if None not in (fs, rs, ls) else None
    n = g(d, "group.n")
    return {
        "total": total, "mul": mul, "inv": inv, "mulmods": mm,
        "seconds_total": st, "wall": wall,
        "outside": (st - wall) if (st is not None and wall is not None) else None,
        "group_ops": g(d, "index_calculus.group_ops"),
        "S8": (total + 8 * inv) if (total is not None and inv is not None) else None,
        "S32": (total + 32 * inv) if (total is not None and inv is not None) else None,
        "nb": (int(n).bit_length() if n else None), "n": n,
        "fb": g(d, "factor_base.size"),
        "lines_smooth": g(d, "relations.lines.smooth"),
        "la_cols": g(d, "linear_algebra.stats.columns_in"),
        "la_rows": g(d, "linear_algebra.stats.rows_in"),
        "recovered": g(d, "index_calculus.recovered"),
        "cj_add_mul": g(d, "field_ops.c_j.add_mul"),
        "fb_seconds": fs, "fb_group_ops": g(d, "factor_base.group_ops"),
        "rel_seconds": rs, "rel_group_ops": g(d, "relations.group_ops"),
        "line_smooth_rate": g(d, "relations.line_smooth_rate"),
        "la_seconds": ls, "la_mulmods": mm,
    }


def identity_e0(cell):
    present = [a for a in SOLVE_ARMS if a in cell]
    if len(present) < 2:
        return None, f"only {present} present"
    keys = ["index_calculus.recovered", "group.n", "factor_base.size",
            "relations.lines.smooth", "linear_algebra.stats.rows_in"]
    diffs = []
    for k in keys:
        va, vb = g(cell["nofold"], k), g(cell["fold"], k)
        if va != vb:
            diffs.append(f"{k}: nofold={va} fold={vb}")
    return (len(diffs) == 0), ("; ".join(diffs) if diffs else "equal")


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def ols_slope(xs, ys):
    pts = [(x, y) for x, y in zip(xs, ys) if x and y and x > 0 and y > 0]
    if len(pts) < 2:
        return None
    lx = [math.log(x) for x, _ in pts]
    ly = [math.log(y) for _, y in pts]
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    den = sum((a - mx) ** 2 for a in lx)
    return (sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / den) if den else None


def summarize(outdir, test_seeds, as_frozen):
    runs = load_runs(outdir)
    seeds_measured = test_seeds if test_seeds else list(MEASURED.values())
    byMP = defaultdict(dict)   # (model,P) -> seed -> arm -> gated
    e0_by_cell = {}
    for (passn, model, P, seed), cell in runs.items():
        if passn != 1:
            continue
        gated = {}
        for arm, d in cell.items():
            ok, why = run_gate(arm, d)
            gated[arm] = {"json": d, "ok": ok, "why": why, "m": metrics(d) if ok else None}
        solve = {a: cell[a] for a in SOLVE_ARMS if a in gated and gated[a]["ok"]}
        e0_by_cell[(model, P, seed)] = identity_e0(solve)
        byMP[(model, P)][seed] = gated

    out = {"study": "pq-fold-20261209", "outdir": outdir, "as_frozen": as_frozen,
           "seeds_used": seeds_measured, "cells": {}, "e0": {}, "seeds_in_use": {}, "dropped": []}

    for (model, P) in sorted(byMP):
        seeds_here = [s for s in seeds_measured if s in byMP[(model, P)]]
        used = [s for s in (seeds_measured + list(REPLACEMENTS.values()))
                if s in byMP[(model, P)] and "fold" in byMP[(model, P)][s] and byMP[(model, P)][s]["fold"]["ok"]]
        out["seeds_in_use"][f"{model}:{P}"] = used
        row = {"model": model, "P": P, "m": M_OF.get(model), "seeds": seeds_here, "arms": {}}
        for arm in ("nofold", "fold", "rhop", "rho"):
            vals = [byMP[(model, P)][s][arm]["m"] for s in seeds_here
                    if arm in byMP[(model, P)][s] and byMP[(model, P)][s][arm]["ok"]]
            if not vals:
                continue
            agg = {}
            for key in ("total", "seconds_total", "wall", "outside", "group_ops", "S8", "S32", "nb", "fb",
                        "lines_smooth", "mulmods", "mul", "inv", "cj_add_mul", "fb_seconds", "fb_group_ops",
                        "rel_seconds", "rel_group_ops", "line_smooth_rate", "la_seconds", "la_mulmods",
                        "la_cols", "la_rows"):
                agg[key] = med([v.get(key) for v in vals])
            if arm in ("rhop", "rho"):
                egos, secs = [], []
                for s in seeds_here:
                    c = byMP[(model, P)].get(s, {})
                    if arm in c and c[arm]["ok"]:
                        egos.append(g(c[arm]["json"], "rho.prediction.expected_group_ops"))
                        secs.append(g(c[arm]["json"], "rho.prediction.predicted_seconds") if arm == "rhop"
                                    else g(c[arm]["json"], "rho.seconds"))
                agg["expected_group_ops"] = med(egos)
                agg["model_or_measured_seconds"] = med(secs)
            row["arms"][arm] = {"n_seeds": len(vals), **agg}

        nf, fo, rhop, rho = (row["arms"].get(a) for a in ("nofold", "fold", "rhop", "rho"))
        # H1: fold improves nofold?
        if nf and fo:
            per_seed = 0
            for s in seeds_here:
                cn = byMP[(model, P)].get(s, {}).get("nofold")
                cf = byMP[(model, P)].get(s, {}).get("fold")
                if cn and cf and cn["ok"] and cf["ok"]:
                    nt, ft = cn["m"]["total"], cf["m"]["total"]
                    ns, fss = cn["m"]["seconds_total"], cf["m"]["seconds_total"]
                    if None not in (nt, ft, ns, fss) and ft < nt and fss < ns:
                        per_seed += 1
            med_lower = (fo.get("total") is not None and nf.get("total") is not None and fo["total"] < nf["total"]
                         and fo.get("seconds_total") is not None and nf.get("seconds_total") is not None
                         and fo["seconds_total"] < nf["seconds_total"])
            robust = (fo.get("S8") is not None and nf.get("S8") and fo["S8"] < nf["S8"]
                      and fo.get("S32") is not None and nf.get("S32") and fo["S32"] < nf["S32"])
            row["fold_improves_nofold"] = bool(med_lower and per_seed >= 2)
            row["fold_robust"] = bool(robust)
            row["fold_seeds_lower"] = per_seed
            row["fold_total_ratio"] = (fo.get("total") / nf.get("total")) if (fo.get("total") and nf.get("total")) else None
            row["fold_col_ratio"] = (fo.get("la_cols") / nf.get("la_cols")) if (fo.get("la_cols") and nf.get("la_cols")) else None
            row["fold_mulmods_ratio"] = (fo.get("la_mulmods") / nf.get("la_mulmods")) if (fo.get("la_mulmods") and nf.get("la_mulmods")) else None
        # H2: distance to rho for both arms (c_j from nofold)
        if rhop and nf:
            cj = nf.get("cj_add_mul")
            model_total = (rhop.get("expected_group_ops") * cj) if (rhop.get("expected_group_ops") and cj) else None
            row["rho_model_total"] = model_total
            for arm_name, a in (("nofold", nf), ("fold", fo)):
                if a and model_total:
                    row[f"{arm_name}_total_over_rho"] = (a.get("total") / model_total) if a.get("total") else None
                    ms = rhop.get("model_or_measured_seconds")
                    row[f"{arm_name}_sec_over_rho_model"] = (a.get("seconds_total") / ms) if (a.get("seconds_total") and ms) else None
            if rho and rho.get("model_or_measured_seconds"):
                for arm_name, a in (("nofold", nf), ("fold", fo)):
                    if a and a.get("seconds_total"):
                        row[f"{arm_name}_sec_over_rho_measured"] = a["seconds_total"] / rho["model_or_measured_seconds"]
        out["cells"][f"{model}:{P}"] = row
        if not used:
            msgs = set()
            for (pp, mm2, PP, seed), c in runs.items():
                if pp == 1 and mm2 == model and PP == P and "fold" in c and isinstance(c["fold"], dict):
                    if c["fold"].get("message"):
                        msgs.add(c["fold"]["message"])
            out["dropped"].append({"cell": f"{model}:{P}", "why": sorted(msgs)})

    for (model, P, seed), (ok, why) in sorted(e0_by_cell.items()):
        out["e0"][f"{model}:{P}:{seed}"] = {"ok": ok, "why": why}

    # A/A replay (pass 2 vs pass 1) for measured seed 1.
    seed1 = MEASURED[1]
    out["aa_replay"] = {"seed": seed1, "cells": {}}
    for (model, P) in sorted(byMP):
        c1 = runs.get((1, model, P, seed1), {})
        c2 = runs.get((2, model, P, seed1), {})
        arms_out = {}
        for arm in ("nofold", "fold", "rhop", "rho"):
            d1, d2 = c1.get(arm), c2.get(arm)
            if d1 is None or d2 is None:
                continue
            if not (run_gate(arm, d1)[0] and run_gate(arm, d2)[0]):
                continue
            m1, m2 = metrics(d1), metrics(d2)
            arms_out[arm] = {
                "total_identical": m1.get("total") == m2.get("total"),
                "group_ops_identical": m1.get("group_ops") == m2.get("group_ops"),
                "mulmods_identical": m1.get("mulmods") == m2.get("mulmods"),
                "seconds_ratio_p2_over_p1": (m2["seconds_total"] / m1["seconds_total"])
                    if (m1.get("seconds_total") and m2.get("seconds_total")) else None,
            }
        out["aa_replay"]["cells"][f"{model}:{P}"] = arms_out

    # H3 scaling over the picard ladder only.
    Ps = sorted(P for (model, P) in byMP if model == SCALE_MODEL and out["cells"].get(f"{model}:{P}", {}).get("arms", {}).get("nofold"))
    def series(arm, key):
        return [out["cells"][f"{SCALE_MODEL}:{P}"]["arms"].get(arm, {}).get(key) for P in Ps]
    def per_seed_tbl(getter):
        t = {}
        for P in Ps:
            t[P] = {}
            for s in out["cells"][f"{SCALE_MODEL}:{P}"]["seeds"]:
                v = getter(P, s)
                if v and v > 0:
                    t[P][s] = v
        return t
    def base_getter(arm):
        def gt(P, s):
            c = byMP[(SCALE_MODEL, P)].get(s, {}).get(arm)
            return c["m"]["total"] if (c and c["ok"]) else None
        return gt
    def boot(tbl, B=2000, master=0xad32900a3440df82):
        import random
        rng = random.Random(master)
        if not Ps or any(len(tbl[P]) == 0 for P in Ps):
            return None
        slopes = []
        for _ in range(B):
            xs, ys = [], []
            for P in Ps:
                ks = list(tbl[P].keys())
                chosen = [rng.choice(ks) for _ in ks]
                xs.append(P); ys.append(statistics.median([tbl[P][s] for s in chosen]))
            sl = ols_slope(xs, ys)
            if sl is not None:
                slopes.append(sl)
        if not slopes:
            return None
        slopes.sort()
        return {"point": ols_slope(Ps, [statistics.median(list(tbl[P].values())) for P in Ps]),
                "lo": slopes[int(0.025 * (len(slopes) - 1))], "hi": slopes[int(0.975 * (len(slopes) - 1))], "B": B}
    out["scaling"] = {
        "model": SCALE_MODEL, "P": Ps,
        "nofold_total_slope": ols_slope(Ps, series("nofold", "total")),
        "fold_total_slope": ols_slope(Ps, series("fold", "total")),
        "nofold_seconds_slope": ols_slope(Ps, series("nofold", "seconds_total")),
        "boot_nofold_total": boot(per_seed_tbl(base_getter("nofold"))),
        "boot_fold_total": boot(per_seed_tbl(base_getter("fold"))),
    }
    return out


def fmt_md(out):
    L = []
    def f(x, p=3):
        return "—" if x is None else (f"{x:.{p}g}" if isinstance(x, float) else str(x))
    L.append(f"# Study {out['study']} — summary ({'as-frozen' if out['as_frozen'] else 'seeds-in-use'})")
    L += ["", "`[pcc:unverified]` — within-engine A/B (fold vs --no-fold), one shared cloud container.", ""]

    L += ["## Identity gate E0 (per cell, over fold/nofold; excludes columns_in)", "",
          "| model:P:seed | E0 | detail |", "|---|---|---|"]
    for k, v in out["e0"].items():
        L.append(f"| {k} | {'PASS' if v['ok'] else ('FAIL' if v['ok'] is False else 'n/a')} | {v['why']} |")
    L.append("")

    L += ["## H1 — ablation: what the existing default-ON fold buys vs --no-fold (medians)",
          "",
          "The fold is default-ON in the shipped engine (Amendment 1): this is a mechanism/ablation measurement of what the fold buys, NOT an",
          "improvement over the baseline of record (the default/folded config). `fold reduces` means folded total+seconds below --no-fold. `[pcc:unverified]`",
          "",
          "| model:P | m | nb | fold/nofold cols | fold/nofold mulmods | fold/nofold total | seeds lower | fold reduces (ablation)? | robust? |",
          "|---|--:|--:|--:|--:|--:|--:|:--|:--|"]
    for key in sorted(out["cells"]):
        r = out["cells"][key]
        if not r["arms"].get("fold") or not r["arms"].get("nofold"):
            continue
        nb = r["arms"]["fold"].get("nb")
        L.append(f"| {key} | {r.get('m')} | {f(nb)} | {f(r.get('fold_col_ratio'))} | {f(r.get('fold_mulmods_ratio'))} | "
                 f"{f(r.get('fold_total_ratio'))} | {f(r.get('fold_seeds_lower'))} | {r.get('fold_improves_nofold')} | {r.get('fold_robust')} |")
    L.append("")

    L += ["## H2 — distance to matched rho; FOLDED (default) arm is the headline (distance remaining)", "",
          "| model:P | nb | fold total/rho | fold s/meas-rho | nofold total/rho (ablation ref) | fold narrows vs nofold? |",
          "|---|--:|--:|--:|--:|:--|"]
    for key in sorted(out["cells"]):
        r = out["cells"][key]
        if not r["arms"].get("fold"):
            continue
        nfr, for_ = r.get("nofold_total_over_rho"), r.get("fold_total_over_rho")
        narrows = (for_ is not None and nfr is not None and for_ < nfr)
        L.append(f"| {key} | {f(r['arms']['fold'].get('nb'))} | {f(for_)} | {f(r.get('fold_sec_over_rho_measured'))} | "
                 f"{f(nfr)} | {narrows} |")
    L.append("")

    L += ["## H4 — where the cost is, and the LA-vs-relation-collection share test (medians)", "",
          "Amendment 1: the \"LA overtakes relation collection as q grows\" hypothesis is tested directly by the two share columns",
          "(LA share = linear_algebra.mulmods/total; rel-collection share = field_ops.index_calculus.mul/total). A crossover shows as",
          "the LA share rising past the rel share along the ladder. `[pcc:unverified]`",
          "",
          "| model:P | arm | nb | rel s | LA s | LA mulmods | ic_mul | LA share | rel share | LA cols | LA rows | e2e s | total |",
          "|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|"]
    for key in sorted(out["cells"]):
        r = out["cells"][key]
        for arm in ("nofold", "fold"):
            a = r["arms"].get(arm)
            if not a:
                continue
            tot = a.get("total")
            la_share = (a.get("la_mulmods") / tot) if (a.get("la_mulmods") is not None and tot) else None
            rel_share = (a.get("mul") / tot) if (a.get("mul") is not None and tot) else None
            L.append(f"| {key} | {arm} | {f(a.get('nb'))} | {f(a.get('rel_seconds'))} | {f(a.get('la_seconds'))} | "
                     f"{f(a.get('la_mulmods'))} | {f(a.get('mul'))} | {f(la_share)} | {f(rel_share)} | "
                     f"{f(a.get('la_cols'))} | {f(a.get('la_rows'))} | {f(a.get('seconds_total'))} | {f(tot)} |")
    L.append("")

    aa = out.get("aa_replay", {})
    L += [f"## A/A replay — pass 2 vs pass 1 (repeatability, seed {aa.get('seed')})", "",
          "| model:P | arm | total identical | group_ops identical | mulmods identical | s ratio p2/p1 |",
          "|---|---|:--|:--|:--|--:|"]
    for key in sorted(aa.get("cells", {})):
        for arm in ("nofold", "fold", "rhop", "rho"):
            a = aa["cells"][key].get(arm)
            if not a:
                continue
            L.append(f"| {key} | {arm} | {a['total_identical']} | {a['group_ops_identical']} | {a['mulmods_identical']} | {f(a['seconds_ratio_p2_over_p1'])} |")
    L.append("")

    for d in out.get("dropped", []):
        L.append(f"- **{d['cell']} dropped**: no verified recovery for any seed; reported not measured. "
                 f"Refusal(s): {' / '.join(d['why']) if d['why'] else 'n/a'} `[pcc:unverified]`")
    if out.get("dropped"):
        L.append("")

    sc = out["scaling"]
    def ci(c):
        return "—" if not c else f"{f(c['point'])} [{f(c['lo'])}, {f(c['hi'])}]"
    L += [f"## H3 scaling (picard ladder; OLS slope on log q, seed bootstrap 95% CI)", "",
          f"- nofold total slope: {ci(sc.get('boot_nofold_total'))}",
          f"- fold total slope: {ci(sc.get('boot_fold_total'))}",
          f"- nofold seconds slope (point): {f(sc.get('nofold_seconds_slope'))}", ""]
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measured")
    m.add_argument("outdir")
    m.add_argument("--test-seeds", default="")
    m.add_argument("--json", default="")
    m.add_argument("--md", default="")
    m.add_argument("--as-frozen", action="store_true")
    a = ap.parse_args()
    if a.cmd == "measured":
        ts = [int(x) for x in a.test_seeds.split(",") if x.strip()] if a.test_seeds else None
        out = summarize(a.outdir, ts, a.as_frozen)
        if a.json:
            with open(a.json, "w") as fh:
                json.dump(out, fh, indent=2, sort_keys=True, default=str)
        md = fmt_md(out)
        if a.md:
            with open(a.md, "w") as fh:
                fh.write(md + "\n")
        print(md)


if __name__ == "__main__":
    main()
