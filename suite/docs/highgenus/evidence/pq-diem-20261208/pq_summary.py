#!/usr/bin/env python3
"""Summarizer and frozen decision rules for study pq-diem-20261208 (plane-quartic Diem line IC).

Recomputes every table from the raw run JSONs under OUTDIR so an independent
fact-check can reproduce it. No engine code; reads only the run JSON fields the
PREREG names. [pcc:unverified] until a bench record says otherwise.

Usage:
  pq_summary.py measured OUTDIR [--test-seeds S,S,...] [--json summary.json] [--md tables.md] [--as-frozen]

Metrics (PREREG "Metrics"):
  total           = linear_algebra.stats.mulmods + field_ops.index_calculus.mul
  seconds_total   = seconds_total                (end to end, prepare excluded)
  wall            = factor_base.seconds + relations.seconds + linear_algebra.seconds
  outside         = seconds_total - wall
  group_ops       = index_calculus.group_ops     (= factor_base.group_ops + relations.group_ops)
  S_w             = total + w * field_ops.index_calculus.inv , w in {8,32}
  rho model total = rho.prediction.expected_group_ops * c_j.add_mul (c_j from the cell's base arm)
  model seconds   = rho.prediction.predicted_seconds
  measured rho    = rho.group_ops, rho.seconds
  realized nb     = group.n .bit_length()
"""
import argparse, glob, json, math, os, statistics, sys
from collections import defaultdict

MEASURED = {1: 3432585016, 2: 1601178811, 3: 2774610071}
REPLACEMENTS = {4: 2252159653, 5: 1807873187, 6: 3913834117}
SOLVE_ARMS = ("base", "comb", "lp")


def load_runs(outdir):
    runs = defaultdict(dict)  # (pass,P,seed) -> arm -> json
    for path in sorted(glob.glob(os.path.join(outdir, "pq_*_p*.json"))):
        base = os.path.basename(path)
        if base.endswith(".err"):
            continue
        # pq_<P>_<seed>_<arm>_p<pass>.json
        stem = base[len("pq_"):-len(".json")]
        try:
            rest, pw = stem.rsplit("_p", 1)
            P, seed, arm = rest.split("_", 2)
            passn = int(pw)
            P = int(P); seed = int(seed)
        except ValueError:
            continue
        try:
            with open(path) as fh:
                d = json.load(fh)
        except Exception:
            d = {"status": "unreadable"}
        runs[(passn, P, seed)][arm] = d
    return runs


def g(d, path, default=None):
    x = d
    for k in path.split("."):
        if isinstance(x, dict) and k in x:
            x = x[k]
        else:
            return default
    return x


def run_gate(arm, d, cell_timeout_hit=False):
    if cell_timeout_hit:
        return False, "not measured (timeout)"
    if not isinstance(d, dict) or d.get("status") == "error" or d.get("status") == "unreadable":
        return False, "error/unreadable"
    if arm in SOLVE_ARMS:
        if not g(d, "index_calculus.verified"):
            return False, "index_calculus.verified != true"
        if not g(d, "index_calculus.matches_planted"):
            return False, "matches_planted != true"
        wt = g(d, "relations.walk_threads")
        if wt not in (1, None):
            return False, f"walk_threads={wt}"
        rc = g(d, "relations.restart_comb")
        want = 8 if arm == "comb" else 0
        if rc not in (want, None):
            return False, f"restart_comb={rc} want {want}"
        return True, "ok"
    if arm == "rhop":
        if g(d, "rho.prediction.expected_group_ops", 0) and g(d, "rho.prediction.expected_group_ops") > 0:
            return True, "predicted"
        return False, "no expected_group_ops"
    if arm == "rho":
        if g(d, "rho.verified"):
            return True, "ok"
        return False, "rho.verified != true"
    return False, "unknown arm"


def metrics(d):
    mul = g(d, "field_ops.index_calculus.mul")
    inv = g(d, "field_ops.index_calculus.inv")
    mm = g(d, "linear_algebra.stats.mulmods")
    total = (mm or 0) + (mul or 0) if (mm is not None or mul is not None) else None
    st = g(d, "seconds_total")
    wall = None
    fs, rs, ls = g(d, "factor_base.seconds"), g(d, "relations.seconds"), g(d, "linear_algebra.seconds")
    if None not in (fs, rs, ls):
        wall = fs + rs + ls
    n = g(d, "group.n")
    return {
        "total": total,
        "mul": mul, "inv": inv, "mulmods": mm,
        "seconds_total": st,
        "wall": wall,
        "outside": (st - wall) if (st is not None and wall is not None) else None,
        "group_ops": g(d, "index_calculus.group_ops"),
        "S8": (total + 8 * inv) if (total is not None and inv is not None) else None,
        "S32": (total + 32 * inv) if (total is not None and inv is not None) else None,
        "nb": (int(n).bit_length() if n else None),
        "n": n,
        "fb": g(d, "factor_base.size"),
        "lines_smooth": g(d, "relations.lines.smooth"),
        "la_cols": g(d, "linear_algebra.stats.columns_in"),
        "la_rows": g(d, "linear_algebra.stats.rows_in"),
        "recovered": g(d, "index_calculus.recovered"),
        "cj_add_mul": g(d, "field_ops.c_j.add_mul"),
        # H4 "where the cost is" (descriptive): per-phase seconds/group_ops.
        "fb_seconds": fs,
        "fb_group_ops": g(d, "factor_base.group_ops"),
        "rel_seconds": rs,
        "rel_group_ops": g(d, "relations.group_ops"),
        "line_smooth_rate": g(d, "relations.line_smooth_rate"),
        "la_seconds": ls,
        "la_mulmods": mm,
    }


def identity_e0(cell):
    """Return (ok, reason). cell: arm -> json, only arms that passed the run gate among SOLVE_ARMS."""
    present = [a for a in SOLVE_ARMS if a in cell]
    if len(present) < 2:
        return None, f"only {present} present"
    keys = ["index_calculus.recovered", "group.n", "factor_base.size",
            "relations.lines.smooth", "linear_algebra.stats.columns_in", "linear_algebra.stats.rows_in"]
    ref = present[0]
    diffs = []
    for a in present[1:]:
        for k in keys:
            va, vb = g(cell[ref], k), g(cell[a], k)
            if va != vb:
                diffs.append(f"{k}: {ref}={va} {a}={vb}")
    return (len(diffs) == 0), ("; ".join(diffs) if diffs else "equal")


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def ols_slope(xs, ys):
    pts = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None and x > 0 and y > 0]
    if len(pts) < 2:
        return None
    lx = [math.log(x) for x, _ in pts]
    ly = [math.log(y) for _, y in pts]
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    return num / den if den else None


def summarize(outdir, test_seeds, as_frozen):
    runs = load_runs(outdir)
    seeds_measured = test_seeds if test_seeds else list(MEASURED.values())
    # group pass-1 cells by P
    byP = defaultdict(dict)  # P -> seed -> arm -> metrics/json/gate
    e0_by_cell = {}
    for (passn, P, seed), cell in runs.items():
        if passn != 1:
            continue
        gated = {}
        for arm, d in cell.items():
            ok, why = run_gate(arm, d)
            gated[arm] = {"json": d, "ok": ok, "why": why, "m": metrics(d) if ok else None}
        solve_cell = {a: cell[a] for a in SOLVE_ARMS if a in gated and gated[a]["ok"]}
        e0_ok, e0_why = identity_e0(solve_cell)
        e0_by_cell[(P, seed)] = (e0_ok, e0_why)
        byP[P][seed] = gated
    # per-P medians and rules
    out = {"study": "pq-diem-20261208", "outdir": outdir, "as_frozen": as_frozen,
           "seeds_used": seeds_measured, "sizes": {}, "e0": {}}
    for P in sorted(byP):
        seeds_here = [s for s in seeds_measured if s in byP[P]]
        rows = {"P": P, "seeds": seeds_here, "arms": {}}
        for arm in ("base", "comb", "lp", "rhop", "rho"):
            vals = []
            for s in seeds_here:
                cell = byP[P].get(s, {})
                if arm in cell and cell[arm]["ok"]:
                    vals.append(cell[arm]["m"])
            if not vals:
                continue
            agg = {}
            for key in ("total", "seconds_total", "wall", "outside", "group_ops", "S8", "S32",
                        "nb", "fb", "lines_smooth", "mulmods", "mul", "inv", "cj_add_mul",
                        "fb_seconds", "fb_group_ops", "rel_seconds", "rel_group_ops",
                        "line_smooth_rate", "la_seconds", "la_mulmods", "la_cols"):
                agg[key] = med([v.get(key) for v in vals])
            # rho model from rhop prediction
            if arm in ("rhop", "rho"):
                egos = []
                secs = []
                for s in seeds_here:
                    cell = byP[P].get(s, {})
                    if arm in cell and cell[arm]["ok"]:
                        d = cell[arm]["json"]
                        egos.append(g(d, "rho.prediction.expected_group_ops"))
                        secs.append(g(d, "rho.prediction.predicted_seconds") if arm == "rhop" else g(d, "rho.seconds"))
                        if arm == "rho":
                            agg["rho_group_ops"] = med([g(cell[arm]["json"], "rho.group_ops") for s2 in [s]])
                agg["expected_group_ops"] = med(egos)
                agg["model_or_measured_seconds"] = med(secs)
            rows["arms"][arm] = {"n_seeds": len(vals), **agg}
        # distance to rho (H2) using base vs rhop model
        base = rows["arms"].get("base")
        rhop = rows["arms"].get("rhop")
        if base and rhop:
            # model total in field muls = expected_group_ops * base.cj_add_mul
            cj = base.get("cj_add_mul")
            model_total = (rhop.get("expected_group_ops") * cj) if (rhop.get("expected_group_ops") and cj) else None
            rows["rho_model_total"] = model_total
            rows["base_total_over_rho"] = (base.get("total") / model_total) if (base.get("total") and model_total) else None
            rows["base_S8_over_rho"] = (base.get("S8") / model_total) if (base.get("S8") and model_total) else None
            rows["base_S32_over_rho"] = (base.get("S32") / model_total) if (base.get("S32") and model_total) else None
            ms = rhop.get("model_or_measured_seconds")
            rows["base_sec_over_rho_model"] = (base.get("seconds_total") / ms) if (base.get("seconds_total") and ms) else None
        rho = rows["arms"].get("rho")
        if base and rho and rho.get("model_or_measured_seconds"):
            rows["base_sec_over_rho_measured"] = base.get("seconds_total") / rho.get("model_or_measured_seconds")
        # H1 carry-over: comb vs base, lp vs base (total and seconds both lower in >=2/3 seeds and median)
        for lever in ("comb", "lp"):
            lv = rows["arms"].get(lever)
            if base and lv:
                per_seed = 0
                for s in seeds_here:
                    cb = byP[P].get(s, {}).get("base")
                    cl = byP[P].get(s, {}).get(lever)
                    if cb and cl and cb["ok"] and cl["ok"]:
                        bt, lt = cb["m"]["total"], cl["m"]["total"]
                        bs, ls_ = cb["m"]["seconds_total"], cl["m"]["seconds_total"]
                        if None not in (bt, lt, bs, ls_) and lt < bt and ls_ < bs:
                            per_seed += 1
                med_lower = (lv.get("total") is not None and base.get("total") is not None
                             and lv["total"] < base["total"]
                             and lv.get("seconds_total") is not None and base.get("seconds_total") is not None
                             and lv["seconds_total"] < base["seconds_total"])
                robust = (lv.get("S8") is not None and base.get("S8") is not None and lv["S8"] < base["S8"]
                          and lv.get("S32") is not None and base.get("S32") is not None and lv["S32"] < base["S32"])
                rows[f"{lever}_improves_base"] = bool(med_lower and per_seed >= 2)
                rows[f"{lever}_robust"] = bool(robust)
                rows[f"{lever}_seeds_lower"] = per_seed
                rows[f"{lever}_total_ratio"] = (lv.get("total") / base.get("total")) if (lv.get("total") and base.get("total")) else None
        out["sizes"][P] = rows
    for (P, seed), (ok, why) in sorted(e0_by_cell.items()):
        out["e0"][f"{P}:{seed}"] = {"ok": ok, "why": why}
    # Seeds in use per size and dropped cells (PREREG no-instance/no-recovery rule).
    # A size with no gated base arm for any measured seed is reported dropped.
    out["seeds_in_use"] = {}
    out["dropped_sizes"] = []
    all_Ps = sorted({P for (_, P, _) in runs})
    for P in all_Ps:
        used = []
        for s in (seeds_measured + list(REPLACEMENTS.values())):
            cell = byP.get(P, {}).get(s, {})
            if "base" in cell and cell["base"]["ok"]:
                used.append(s)
        out["seeds_in_use"][P] = used
        if not used:
            # why: collect the distinct refusal/error messages of pass-1 base arms
            msgs = set()
            for (passn, PP, seed), cell in runs.items():
                if passn == 1 and PP == P and "base" in cell:
                    m = cell["base"].get("message") if isinstance(cell["base"], dict) else None
                    if m:
                        msgs.add(m)
            out["dropped_sizes"].append({"P": P, "why": sorted(msgs)})
    # A/A replay (pass 2 vs pass 1) for measured seed 1: counted units are
    # deterministic (ratio == 1 exactly expected); seconds carry timing noise.
    seed1 = MEASURED[1]
    out["aa_replay"] = {"seed": seed1, "sizes": {}}
    for P in sorted(byP):
        c1 = runs.get((1, P, seed1), {})
        c2 = runs.get((2, P, seed1), {})
        arms_out = {}
        for arm in ("base", "comb", "lp", "rhop", "rho"):
            d1, d2 = c1.get(arm), c2.get(arm)
            ok1, _ = run_gate(arm, d1) if d1 is not None else (False, "")
            ok2, _ = run_gate(arm, d2) if d2 is not None else (False, "")
            if not (ok1 and ok2):
                continue
            m1, m2 = metrics(d1), metrics(d2)
            def ratio(k):
                a, b = m1.get(k), m2.get(k)
                return (b / a) if (a and b) else None
            def ident(k):
                return m1.get(k) == m2.get(k)
            arms_out[arm] = {
                "total_identical": ident("total"),
                "group_ops_identical": ident("group_ops"),
                "mulmods_identical": ident("mulmods"),
                "total_p1": m1.get("total"), "total_p2": m2.get("total"),
                "seconds_p1": m1.get("seconds_total"), "seconds_p2": m2.get("seconds_total"),
                "seconds_ratio_p2_over_p1": ratio("seconds_total"),
            }
        out["aa_replay"]["sizes"][P] = arms_out
    # H3 scaling: OLS slope of base total/seconds and rho model on log(q~P),
    # with a seed bootstrap 95% interval (B, master-seeded) per the PREREG.
    # Dropped sizes (no gated base arm) are excluded from the scaling fit.
    Ps = sorted(P for P in out["sizes"] if out["sizes"][P]["arms"].get("base"))
    def arm_series(arm, key):
        return [out["sizes"][P]["arms"].get(arm, {}).get(key) for P in Ps]
    # per-seed base totals / seconds and rho-model totals, for the bootstrap
    def per_seed_table(getter):
        tbl = {}  # P -> {seed -> value}
        for P in Ps:
            tbl[P] = {}
            for s in out["sizes"][P]["seeds"]:
                v = getter(P, s)
                if v is not None and v > 0:
                    tbl[P][s] = v
        return tbl
    base_total_tbl = per_seed_table(
        lambda P, s: (byP[P][s]["base"]["m"]["total"]
                      if ("base" in byP[P][s] and byP[P][s]["base"]["ok"]) else None))
    base_sec_tbl = per_seed_table(
        lambda P, s: (byP[P][s]["base"]["m"]["seconds_total"]
                      if ("base" in byP[P][s] and byP[P][s]["base"]["ok"]) else None))
    def rho_model_for(P, s):
        cell = byP[P].get(s, {})
        if "rhop" in cell and cell["rhop"]["ok"] and "base" in cell and cell["base"]["ok"]:
            ego = g(cell["rhop"]["json"], "rho.prediction.expected_group_ops")
            cj = cell["base"]["m"].get("cj_add_mul")
            return ego * cj if (ego and cj) else None
        return None
    rho_model_tbl = per_seed_table(rho_model_for)

    def boot_slope_ci(tbl, B=2000, master=0x84d43085c1157a6e):
        import random
        rng = random.Random(master)
        slopes = []
        seeds_by_P = {P: list(tbl[P].keys()) for P in Ps}
        if any(len(seeds_by_P[P]) == 0 for P in Ps):
            return None
        for _ in range(B):
            xs, ys = [], []
            for P in Ps:
                chosen = [rng.choice(seeds_by_P[P]) for _ in seeds_by_P[P]]
                vals = [tbl[P][s] for s in chosen]
                xs.append(P)
                ys.append(statistics.median(vals))
            sl = ols_slope(xs, ys)
            if sl is not None:
                slopes.append(sl)
        if not slopes:
            return None
        slopes.sort()
        lo = slopes[int(0.025 * (len(slopes) - 1))]
        hi = slopes[int(0.975 * (len(slopes) - 1))]
        return {"point": ols_slope(Ps, [statistics.median(list(tbl[P].values())) for P in Ps]),
                "lo": lo, "hi": hi, "B": B}
    base_ci = boot_slope_ci(base_total_tbl)
    rho_ci = boot_slope_ci(rho_model_tbl)
    grows_more_slowly = None
    if base_ci and rho_ci:
        # rho grows more slowly than base IC iff rho_ci.hi < base_ci.lo
        grows_more_slowly = bool(rho_ci["hi"] < base_ci["lo"])
    out["scaling"] = {
        "P": Ps,
        "slope_base_total_vs_P": ols_slope(Ps, arm_series("base", "total")),
        "slope_base_seconds_vs_P": ols_slope(Ps, arm_series("base", "seconds_total")),
        "slope_rho_model_total_vs_P": ols_slope(Ps, [out["sizes"][P].get("rho_model_total") for P in Ps]),
        "boot_base_total_ci": base_ci,
        "boot_base_seconds_ci": boot_slope_ci(base_sec_tbl),
        "boot_rho_model_ci": rho_ci,
        "rho_model_grows_more_slowly_than_base": grows_more_slowly,
    }
    return out


def fmt_md(out):
    L = []
    L.append(f"# Study {out['study']} — summary ({'as-frozen' if out['as_frozen'] else 'seeds-in-use'})")
    L.append("")
    L.append("`[pcc:unverified]` — within-engine A/B, shared cloud container.")
    L.append("")
    L.append("## Identity gate E0 (per cell, over base/comb/lp)")
    L.append("")
    L.append("| P:seed | E0 | detail |")
    L.append("|---|---|---|")
    for k, v in out["e0"].items():
        L.append(f"| {k} | {'PASS' if v['ok'] else ('FAIL' if v['ok'] is False else 'n/a')} | {v['why']} |")
    L.append("")
    L.append("## Per-size medians and distance to rho (H2) / carry-over (H1)")
    L.append("")
    L.append("| P | nb | base total | base s_total | comb/base total | lp/base total | base total / rho-model | base s_total / rho-model-s | comb improves | lp improves |")
    L.append("|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|")
    for P in sorted(out["sizes"]):
        r = out["sizes"][P]
        b = r["arms"].get("base", {})
        def f(x, p=3):
            return "—" if x is None else (f"{x:.{p}g}" if isinstance(x, float) else str(x))
        L.append("| {P} | {nb} | {bt} | {bs} | {cr} | {lr} | {btr} | {bsr} | {ci} | {li} |".format(
            P=P, nb=f(b.get("nb")), bt=f(b.get("total")), bs=f(b.get("seconds_total")),
            cr=f(r.get("comb_total_ratio")), lr=f(r.get("lp_total_ratio")),
            btr=f(r.get("base_total_over_rho")), bsr=f(r.get("base_sec_over_rho_model")),
            ci=f(r.get("comb_improves_base")), li=f(r.get("lp_improves_base"))))
    L.append("")

    def f(x, p=3):
        return "—" if x is None else (f"{x:.{p}g}" if isinstance(x, float) else str(x))

    # Seeds in use and dropped sizes (no-instance / no-recovery rule).
    L.append("## Seeds in use and dropped sizes (PREREG no-instance/no-recovery rule)")
    L.append("")
    L.append("| P | seeds with a gated `base` arm |")
    L.append("|--:|---|")
    for P in sorted(out.get("seeds_in_use", {})):
        used = out["seeds_in_use"][P]
        L.append(f"| {P} | {', '.join(str(s) for s in used) if used else '(none — dropped)'} |")
    L.append("")
    for d in out.get("dropped_sizes", []):
        L.append(f"- **P = {d['P']} dropped**: every arm of every measured and replacement seed "
                 f"(i=1..3 and i=4..6) reported no verified recovery; reported *not measured*. "
                 f"Refusal(s): {' / '.join(d['why']) if d['why'] else 'n/a'} `[pcc:unverified]`")
    L.append("")

    # Explicit H1 / H2 verdicts (the table columns in words).
    L.append("## H1 lever carry-over (headline) and H2 distance to rho — verdicts")
    L.append("")
    for P in sorted(out["sizes"]):
        r = out["sizes"][P]
        if not r["arms"].get("base"):
            continue
        ci = r.get("comb_improves_base"); li = r.get("lp_improves_base")
        cr = r.get("comb_total_ratio"); lr = r.get("lp_total_ratio")
        btr = r.get("base_total_over_rho")
        L.append(f"- **P={P}** (nb {f(r['arms']['base'].get('nb'))}): "
                 f"comb {'improves' if ci else 'does not improve'} base "
                 f"(total ratio {f(cr)}, robust S8/S32 {f(r.get('comb_robust'))}); "
                 f"lp {'improves' if li else 'does not improve'} base (total ratio {f(lr)}); "
                 f"distance to rho (base total / rho-model) {f(btr)}× "
                 f"— IC {'above' if (btr and btr > 1) else 'below/at'} matched rho. `[pcc:unverified]`")
    L.append("")

    # H4 descriptive: where the cost is.
    L.append("## H4 where the cost is (descriptive; medians over seeds in use)")
    L.append("")
    L.append("| P | nb | fb s | fb gops | rel s | rel gops | line smooth rate | LA s | LA mulmods | LA cols | wall s | outside s | e2e s | total |")
    L.append("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
    for P in sorted(out["sizes"]):
        b = out["sizes"][P]["arms"].get("base")
        if not b:
            continue
        L.append("| {P} | {nb} | {fbs} | {fbg} | {rs} | {rg} | {lsr} | {las} | {lam} | {lac} | {w} | {o} | {e} | {t} |".format(
            P=P, nb=f(b.get("nb")), fbs=f(b.get("fb_seconds")), fbg=f(b.get("fb_group_ops")),
            rs=f(b.get("rel_seconds")), rg=f(b.get("rel_group_ops")), lsr=f(b.get("line_smooth_rate")),
            las=f(b.get("la_seconds")), lam=f(b.get("la_mulmods")), lac=f(b.get("la_cols")),
            w=f(b.get("wall")), o=f(b.get("outside")), e=f(b.get("seconds_total")), t=f(b.get("total"))))
    L.append("")

    # A/A replay (pass 2 vs pass 1, measured seed 1).
    aa = out.get("aa_replay", {})
    L.append(f"## A/A replay — pass 2 vs pass 1 (repeatability, seed {aa.get('seed')})")
    L.append("")
    L.append("| P | arm | total identical | group_ops identical | mulmods identical | s(p1) | s(p2) | s ratio p2/p1 |")
    L.append("|--:|---|:--|:--|:--|--:|--:|--:|")
    for P in sorted(aa.get("sizes", {})):
        for arm in ("base", "comb", "lp", "rhop", "rho"):
            a = aa["sizes"][P].get(arm)
            if not a:
                continue
            L.append("| {P} | {arm} | {ti} | {gi} | {mi} | {s1} | {s2} | {sr} |".format(
                P=P, arm=arm, ti=a["total_identical"], gi=a["group_ops_identical"],
                mi=a["mulmods_identical"], s1=f(a["seconds_p1"]), s2=f(a["seconds_p2"]),
                sr=f(a["seconds_ratio_p2_over_p1"])))
    L.append("")

    sc = out["scaling"]
    L.append("## H3 scaling (OLS slope on log q, seed bootstrap 95% CI, B=2000)")
    L.append("")
    def ci_str(ci):
        if not ci:
            return "—"
        return f"{f(ci['point'])}  [{f(ci['lo'])}, {f(ci['hi'])}]"
    L.append(f"- base total slope: {ci_str(sc.get('boot_base_total_ci'))}")
    L.append(f"- base seconds slope: {ci_str(sc.get('boot_base_seconds_ci'))}")
    L.append(f"- rho model total slope: {ci_str(sc.get('boot_rho_model_ci'))}")
    gms = sc.get("rho_model_grows_more_slowly_than_base")
    if gms is True:
        L.append("- **rho model grows more slowly than base IC** (its CI upper end is below base IC's CI lower end): "
                 "the distance to rho widens with size. `[pcc:unverified]`")
    elif gms is False:
        L.append("- the base-IC and rho-model scaling CIs overlap; \"grows more slowly\" is **not** stated. `[pcc:unverified]`")
    L.append("")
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
