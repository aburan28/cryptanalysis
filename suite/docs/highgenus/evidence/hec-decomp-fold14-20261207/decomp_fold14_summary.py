#!/usr/bin/env python3
"""Summarise a decomp_fold14_ab.sh output directory under PREREG.md (study hec-decomp-fold14-20261207).

Computes nothing the pre-registration does not define. Standard library only.

    decomp_fold14_summary.py pilot PILOT_DIR [--plan-a A.tsv] [--plan-b B.tsv] [--ext-plan EXT.tsv]
    decomp_fold14_summary.py measured MEASURED_DIR --pilot PILOT_DIR [--json OUT.json] [--as-frozen]

`pilot` reads the pilot runs, applies the headline rule (argmin of wall, ties by total, over the
verified runs that finished) per family and nb on the pilot seed of that nb, and writes
  --ext-plan  the grid-edge extension runs still to be made (the edge rule, once),
  --plan-a    measured stage A per nb: both headline arms, the fixed alpha 0.75 arms, rhop, rhopa, rhoa,
  --plan-b    measured stage B per nb: walk and rho (the runner skips them above their nb caps).
`measured` applies the gates and the decision rules F1-F6, C, the secondary measured-rho comparisons and
the sensitivity of PREREG "Metrics", and checks the predictions P1-P5 (reported, not rules).

Definitions (PREREG.md):
  total = linear_algebra.stats.mulmods + field_ops.index_calculus.mul
  wall  = factor_base.seconds + relations.seconds + linear_algebra.seconds
  rho model total = rho.prediction.expected_group_ops * field_ops.c_j.add_mul   (rhop, rhopa runs)
  rho model wall  = rho.prediction.predicted_seconds                            (rhop, rhopa runs)
  S_w (sensitivity; the rules use w = 0 and no relation charge):
      decomposition arms  total + w * field_ops.index_calculus.inv + 200 * relations.total
      walk                total + w * field_ops.index_calculus.inv
      rho model           expected_group_ops * (c_j.add_mul + w * c_j.add_inv)
  Ratios to a rho model are ratios of medians over the measured seeds (the quantity the rules compare);
  per-seed ratios are reported beside them.
"""
import argparse, csv, json, math, os, random, statistics, sys
from collections import defaultdict

MASTER = 0x405B7AA8BA647AA3
FROZEN_SEEDS = [3698599408, 386856133, 1747962035]    # measured i = 1..3
SPARE_SEEDS = [3636289073, 3749334635, 223033463]     # measured i = 4..6 (no-instance replacements, in this order)
PILOT_SEEDS = [502902440, 1174646961, 530361176]      # pilot i = 1..3 (i = 2, 3 only where the pilot seed has no instance)
GRID = {"arm2f": [0.65, 0.70, 0.75, 0.80, 0.85], "arm2f14": [0.65, 0.70, 0.75, 0.80, 0.85, 0.90]}
FAMILIES = ("arm2f14", "arm2f")
FIXED = 0.75
STEP = 0.05
HEAD_NBS = (48, 52)
W_SENS = (8, 32)
REL_CHARGE = 200
N_SEEDS = 3
NO_INSTANCE_MSG = "no hyperelliptic Jacobi-sum instance"
RHO_ARMS = ("rho", "rhoa", "rhop", "rhopa")


def aname(family, alpha, l=2):
    return f"{family}_a{alpha:.2f}_L{l}"


def parse_arm(arm):
    """('arm2f14'|'arm2f', alpha) or (arm, None)."""
    for fam in ("arm2f14", "arm2f"):
        if arm.startswith(fam + "_a"):
            return fam, float(arm[len(fam) + 2:].split("_L")[0])
    return arm, None


def load(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


def _get(d, ks):
    for k in ks:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def extract(arm, d):
    g = lambda *ks: _get(d, ks)
    q = g("shape", "q")
    r = {"n": g("group", "n"), "k": g("instance", "planted_k"),
         "q": float(q) if q is not None else None, "threads": g("relations", "walk_threads")}
    if arm in RHO_ARMS:
        ops = g("rho", "prediction", "expected_group_ops")
        cj, cji = g("field_ops", "c_j", "add_mul"), g("field_ops", "c_j", "add_inv")
        r["rho_ops"], r["cj"], r["cj_inv"] = ops, cj, cji
        r["rho_class_size"] = g("rho", "prediction", "class_size")
        r["rho_auto"] = g("rho", "prediction", "automorphism")
        if arm in ("rhop", "rhopa"):
            r["rho_model"] = ops * cj if ops is not None and cj else None
            r["rho_model_wall"] = g("rho", "prediction", "predicted_seconds")
            r["sec_per_op"] = g("rho", "prediction", "seconds_per_group_op")
            r["verified"] = bool(g("status") == "predicted" and ops and ops > 0 and cj and cj > 0)
            r["model_inv"] = ops * cji if ops is not None and cji is not None else None
            r["automorphism_ok"] = (arm == "rhop") or bool(g("rho", "prediction", "class_size") == 14.0)
        else:
            r["verified"] = g("rho", "verified")
            r["rho_measured_mul"] = g("rho", "field_ops", "mul")
            r["rho_measured_inv"] = g("rho", "field_ops", "inv")
            r["rho_seconds"] = g("rho", "seconds")
            r["rho_group_ops"] = g("rho", "group_ops")
            r["automorphism_ok"] = (arm == "rho") or bool(_get(d, ("rho", "automorphism", "class_size")) == 14)
        return r
    la = g("linear_algebra", "stats", "mulmods")
    icm = g("field_ops", "index_calculus", "mul")
    r["verified"] = g("index_calculus", "verified")
    r["la"], r["icmul"] = la, icm
    r["icinv"] = g("field_ops", "index_calculus", "inv")
    r["total"] = la + icm if la is not None and icm is not None else None
    fb, rel, lar = (g("factor_base", "seconds"), g("relations", "seconds"), g("linear_algebra", "seconds"))
    r["wall"] = fb + rel + lar if None not in (fb, rel, lar) else None
    r["fb_s"], r["rel_s"], r["la_s"] = fb, rel, lar
    r["relations"] = g("relations", "total")
    r["recovered"] = g("index_calculus", "recovered")
    r["fb_reduced"] = g("decomposition", "factor_base_reduced")
    r["fold_order"] = g("decomposition", "fold_order")
    r["fold14"] = g("decomposition", "fold14")
    r["fold"] = g("decomposition", "fold")
    r["columns"] = g("linear_algebra", "stats", "columns_in")
    dec_arm = arm.startswith("arm2f")
    r["decomposition_arm"] = dec_arm
    # S_w charges (PREREG "Metrics"): relation-side integer work of the decomposition arms.
    rels = r["relations"] if dec_arm and r["relations"] is not None else 0
    r["rel_charge"] = REL_CHARGE * rels
    if arm.startswith("arm2f14"):
        r["fold_ok"] = bool(r["fold_order"] == 14 and isinstance(r["fold14"], dict) and r["fold14"].get("order") == 14)
    elif arm.startswith("arm2f"):
        r["fold_ok"] = bool(r["fold"] is True and r["fold_order"] == 2 and r["fold14"] is None)
    else:
        r["fold_ok"] = True
    return r


def read_dir(path):
    runs = {}  # (pass, nb, seed, arm) -> dict
    with open(os.path.join(path, "runs.tsv")) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (int(row["pass"]), int(row["nb"]), int(row["seed"]), row["arm"])
            code = int(row["exit"])
            jpath = row["json"]
            if not os.path.exists(jpath):  # archive extracted elsewhere: the file sits next to runs.tsv
                jpath = os.path.join(path, os.path.basename(jpath))
            js = load(jpath) if code == 0 else None
            status = "not_measured" if code == 124 else ("failed_run" if js is None else "ok")
            rec = {"exit": code, "wall_clock": float(row["wall_s"]), "status": status}
            if code not in (0, 124):
                ej = load(jpath)
                rec["no_instance"] = bool(isinstance(ej, dict) and NO_INSTANCE_MSG in str(ej.get("message", "")))
                if not rec["no_instance"]:
                    try:
                        with open(jpath + ".err") as ef:
                            rec["no_instance"] = NO_INSTANCE_MSG in ef.read()
                    except Exception:
                        pass
            if js is not None:
                rec.update(extract(row["arm"], js))
            runs[key] = rec
    return runs


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def boot_slope(points_by_nb, B=2000):
    """OLS slope of log(y) on log(q); seeds are resampled within each nb."""
    def slope(pts):
        xs = [math.log(q) for q, t in pts]
        ys = [math.log(t) for q, t in pts]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        sxx = sum((x - mx) ** 2 for x in xs)
        if sxx == 0:
            return None
        return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    allpts = [p for v in points_by_nb.values() for p in v]
    if len(allpts) < 3 or len({round(math.log(q), 9) for q, _ in allpts}) < 3:
        return None
    rng = random.Random(MASTER)
    est = slope(allpts)
    sims = []
    for _ in range(B):
        pts = []
        for v in points_by_nb.values():
            pts += [v[rng.randrange(len(v))] for _ in v]
        s = slope(pts)
        if s is not None:
            sims.append(s)
    sims.sort()
    out = {"slope": est, "n_points": len(allpts), "sizes": sorted(points_by_nb)}
    if sims:
        out["lo"], out["hi"] = sims[int(0.025 * len(sims))], sims[int(0.975 * len(sims)) - 1]
    return out


# ------------------------------------------------------------------ pilot
def pilot_seed_for(pilot, nb):
    """The first pilot seed (manifest order) with any finished run at this nb (no-instance rule of the PREREG)."""
    for s in PILOT_SEEDS:
        if any(k[0] == 1 and k[1] == nb and k[2] == s and r["status"] == "ok" for k, r in pilot.items()):
            return s
    return None


def headline(pilot, nb, family):
    """(arm, alpha) argmin of wall (ties: total) over verified, finished pilot runs of the family at nb."""
    ps = pilot_seed_for(pilot, nb)
    best = None
    for (p, n, s, arm), r in pilot.items():
        if p != 1 or n != nb or s != ps:
            continue
        fam, alpha = parse_arm(arm)
        if fam != family or r["status"] != "ok" or r.get("verified") is not True or not r.get("fold_ok", True):
            continue
        if r.get("wall") is None or r.get("total") is None:
            continue
        key = (r["wall"], r["total"])
        if best is None or key < best[0]:
            best = (key, arm, alpha)
    return (best[1], best[2]) if best else (None, None)


def pilot_mode(a):
    pilot = read_dir(a.dir)
    nbs = sorted({k[1] for k in pilot})
    ext, plan_a, plan_b = [], [], []
    for nb in nbs:
        ps = pilot_seed_for(pilot, nb)
        print(f"nb={nb}: pilot seed {ps}")
        for fam in FAMILIES:
            arm, alpha = headline(pilot, nb, fam)
            grid = GRID[fam]
            tried = sorted({parse_arm(k[3])[1] for k in pilot
                            if k[0] == 1 and k[1] == nb and k[2] == ps and parse_arm(k[3])[0] == fam})
            line = f"  {fam}: headline={arm} tried={tried}"
            if alpha is not None:
                lo, hi = min(grid), max(grid)
                if abs(alpha - lo) < 1e-9 and round(lo - STEP, 2) not in tried:
                    ext.append((nb, aname(fam, round(lo - STEP, 2)))); line += "  [edge: extend down]"
                if abs(alpha - hi) < 1e-9 and round(hi + STEP, 2) not in tried:
                    ext.append((nb, aname(fam, round(hi + STEP, 2)))); line += "  [edge: extend up]"
            print(line)
            if arm:
                plan_a.append((nb, arm))
        plan_a += [(nb, aname("arm2f", FIXED)), (nb, aname("arm2f14", FIXED)), (nb, "rhop"), (nb, "rhopa"), (nb, "rhoa")]
        plan_b += [(nb, "walk"), (nb, "rho")]
    if a.ext_plan:
        with open(a.ext_plan, "w") as f:
            for nb, arm in ext:
                f.write(f"{nb}\t{arm}\n")
        print(f"extension runs still to make: {len(ext)} -> {a.ext_plan}")
    for path, plan, name in ((a.plan_a, plan_a, "A"), (a.plan_b, plan_b, "B")):
        if path:
            seen, rows = set(), []
            for nb, arm in plan:
                if (nb, arm) not in seen:
                    seen.add((nb, arm)); rows.append((nb, arm))
            with open(path, "w") as f:
                for nb, arm in rows:
                    f.write(f"{nb}\t{arm}\n")
            print(f"measured plan {name}: {len(rows)} (nb, arm) pairs -> {path}")


# ------------------------------------------------------------------ measured
def outcome(tl, wl):
    return "both lower" if tl and wl else "mixed: total lower only" if tl else "mixed: wall lower only" if wl else "neither lower"


def measured_mode(a):
    frozen = [int(x) for x in a.test_seeds.split(",")] if a.test_seeds else FROZEN_SEEDS
    runs = read_dir(a.dir)
    pilot = read_dir(a.pilot) if a.pilot else {}
    nbs = sorted({k[1] for k in runs})
    arms = sorted({k[3] for k in runs})

    # No-instance rule: a (nb, seed) whose every run reports the generator error has no instance at that nb;
    # the next unused measured seed of the manifest (i = 4, 5, 6) stands in. --as-frozen applies the Gate literally.
    no_instance = []
    for nb in nbs:
        for s in frozen + SPARE_SEEDS:
            rs_ = [r for k, r in runs.items() if k[0] == 1 and k[1] == nb and k[2] == s]
            if rs_ and all(r.get("no_instance") for r in rs_):
                no_instance.append([nb, s])
    seeds_nb = {}
    for nb in nbs:
        if a.as_frozen:
            seeds_nb[nb] = list(frozen)
        else:
            pool = [s for s in frozen + SPARE_SEEDS
                    if [nb, s] not in no_instance and any(k[0] == 1 and k[1] == nb and k[2] == s for k in runs)]
            seeds_nb[nb] = pool[:N_SEEDS]
    out = {"mode": "as_frozen" if a.as_frozen else "rule", "nbs": nbs, "seeds_by_nb": {str(k): v for k, v in seeds_nb.items()},
           "no_instance": no_instance, "arms": arms, "cells": {}, "gates": {}, "per_nb": {}}

    head = {nb: {fam: headline(pilot, nb, fam)[0] for fam in FAMILIES} for nb in nbs}
    out["headline"] = {str(k): v for k, v in head.items()}

    # ---- gates per (nb, seed): paired instance, single thread, fold/automorphism fields present.
    for nb in nbs:
        for s in seeds_nb[nb]:
            cs = [r for k, r in runs.items() if k[0] == 1 and k[1] == nb and k[2] == s and r["status"] == "ok"]
            ns, ks = {c.get("n") for c in cs}, {c.get("k") for c in cs}
            th = {c.get("threads") for c in cs if c.get("threads") is not None}
            ok = len(ns) <= 1 and len(ks) <= 1 and th <= {1}
            out["gates"][f"{nb}/{s}"] = {"paired_instance": len(ns) <= 1 and len(ks) <= 1, "single_thread": th <= {1}, "ok": ok}

    # ---- cells: per (nb, arm) over the seeds in use at nb, pass 1.
    cell = {}
    for nb in nbs:
        for arm in arms:
            rs = [runs.get((1, nb, s, arm)) for s in seeds_nb[nb]]
            have = [r for r in rs if r is not None]
            if not have:
                continue
            nm = sum(1 for r in have if r["status"] == "not_measured")
            bad = [r for r in have if r["status"] != "ok" or r.get("verified") is not True
                   or not r.get("fold_ok", True) or not r.get("automorphism_ok", True)]
            gate_bad = any(not out["gates"].get(f"{nb}/{s}", {"ok": True})["ok"] for s in seeds_nb[nb])
            st = ("incomplete" if len(have) < len(rs) or len(rs) < N_SEEDS else "not measured" if nm
                  else "FAILED" if (bad or gate_bad) else "ok")
            cell[(nb, arm)] = {"status": st, "runs": rs}
            out["cells"][f"{nb}/{arm}"] = {
                "status": st, "failed_seeds": len(bad),
                "per_seed": {str(s): {k: r.get(k) for k in ("total", "wall", "la", "icmul", "icinv", "relations", "columns",
                                                            "rho_model", "rho_model_wall", "sec_per_op", "rho_measured_mul",
                                                            "rho_seconds", "rho_group_ops", "q", "fb_reduced", "fb_s", "rel_s", "la_s")
                                      if r.get(k) is not None}
                             for s, r in zip(seeds_nb[nb], rs) if r}}

    def vals(nb, arm, key):
        c = cell.get((nb, arm))
        return [r.get(key) for r in c["runs"]] if c and c["status"] == "ok" else None

    def sens(nb, arm, w):
        """S_w per seed for an IC arm (None where a field is missing)."""
        t, inv, ch = vals(nb, arm, "total"), vals(nb, arm, "icinv"), vals(nb, arm, "rel_charge")
        if None in (t, inv, ch) or any(x is None for x in t + inv + ch):
            return None
        return [x + w * y + z for x, y, z in zip(t, inv, ch)]

    def model_sens(nb, arm, w):
        ops, cj, cji = vals(nb, arm, "rho_ops"), vals(nb, arm, "cj"), vals(nb, arm, "cj_inv")
        if None in (ops, cj, cji) or any(x is None for x in ops + cj + cji):
            return None
        return [o * (c + w * ci) for o, c, ci in zip(ops, cj, cji)]

    def improves(nb, x, y):
        tx, wx, ty, wy = vals(nb, x, "total"), vals(nb, x, "wall"), vals(nb, y, "total"), vals(nb, y, "wall")
        if None in (tx, wx, ty, wy):
            return None
        both = sum(1 for p, q_, u, v in zip(tx, ty, wx, wy) if p < q_ and u < v)
        return {"improves": bool(med(tx) < med(ty) and med(wx) < med(wy) and both >= 2),
                "seeds_both_lower": both, "total_ratio_median": med([p / q_ for p, q_ in zip(tx, ty)]),
                "wall_ratio_median": med([u / v for u, v in zip(wx, wy)])}

    def vs_model(nb, arm, model_arm):
        """Both-lower / mixed / neither against a rho model (medians over the seeds), with the sensitivity."""
        t, w = vals(nb, arm, "total"), vals(nb, arm, "wall")
        mt, mw = vals(nb, model_arm, "rho_model"), vals(nb, model_arm, "rho_model_wall")
        if None in (t, w, mt, mw):
            return {"outcome": f"not computed: {arm} {cell.get((nb, arm), {}).get('status', 'absent')}, "
                               f"{model_arm} {cell.get((nb, model_arm), {}).get('status', 'absent')}"}
        res = {"arm": arm, "model": model_arm, "total_over_model": med(t) / med(mt), "wall_over_model": med(w) / med(mw),
               "total_over_model_per_seed": [x / y for x, y in zip(t, mt)], "wall_over_model_per_seed": [x / y for x, y in zip(w, mw)],
               "seeds_total_lower": sum(1 for x, y in zip(t, mt) if x < y), "seeds_wall_lower": sum(1 for x, y in zip(w, mw) if x < y)}
        tl, wl = med(t) < med(mt), med(w) < med(mw)
        res["outcome"] = outcome(tl, wl)
        sw = {}
        for wt in W_SENS:
            s_ic, s_m = sens(nb, arm, wt), model_sens(nb, model_arm, wt)
            if s_ic and s_m:
                sw[f"w{wt}"] = {"total_over_model": med(s_ic) / med(s_m), "total_lower": med(s_ic) < med(s_m)}
        res["sensitivity"] = sw
        res["robust"] = bool(tl and wl and sw and all(v["total_lower"] for v in sw.values()))
        return res

    def vs_measured(nb, arm, rho_arm):
        """Secondary: against the measured walk of the same instance (rho field_ops.mul and rho.seconds)."""
        t, w = vals(nb, arm, "total"), vals(nb, arm, "wall")
        mt, mw = vals(nb, rho_arm, "rho_measured_mul"), vals(nb, rho_arm, "rho_seconds")
        if None in (t, w, mt, mw) or any(x is None for x in mt + mw):
            return {"outcome": f"not computed: {rho_arm} {cell.get((nb, rho_arm), {}).get('status', 'absent')}"}
        tl, wl = med(t) < med(mt), med(w) < med(mw)
        return {"arm": arm, "rho_arm": rho_arm, "total_over_rho": med(t) / med(mt), "wall_over_rho": med(w) / med(mw),
                "total_over_rho_per_seed": [x / y for x, y in zip(t, mt)], "wall_over_rho_per_seed": [x / y for x, y in zip(w, mw)],
                "rho_group_ops_over_model_per_seed": [x / y for x, y in zip(vals(nb, rho_arm, "rho_group_ops"), vals(nb, rho_arm, "rho_ops"))
                                                     if vals(nb, rho_arm, "rho_ops") and y] if vals(nb, rho_arm, "rho_group_ops") else None,
                "outcome": outcome(tl, wl)}

    for nb in nbs:
        h14, h2 = head[nb]["arm2f14"], head[nb]["arm2f"]
        f14, f2 = aname("arm2f14", FIXED), aname("arm2f", FIXED)
        row = {"rhop_total_median": med(vals(nb, "rhop", "rho_model") or []), "rhop_wall_median": med(vals(nb, "rhop", "rho_model_wall") or []),
               "rhopa_total_median": med(vals(nb, "rhopa", "rho_model") or []), "rhopa_wall_median": med(vals(nb, "rhopa", "rho_model_wall") or []),
               "rho_measured_mul_median": med(vals(nb, "rho", "rho_measured_mul") or []),
               "rho_measured_seconds_median": med(vals(nb, "rho", "rho_seconds") or []),
               "rhoa_measured_mul_median": med(vals(nb, "rhoa", "rho_measured_mul") or []),
               "rhoa_measured_seconds_median": med(vals(nb, "rhoa", "rho_seconds") or []), "arms": {}}
        for arm in arms:
            if arm in RHO_ARMS:
                continue
            t, w = vals(nb, arm, "total"), vals(nb, arm, "wall")
            if t is None:
                c = cell.get((nb, arm))
                if c:
                    row["arms"][arm] = {"status": c["status"]}
                continue
            e = {"status": "ok", "total_median": med(t), "wall_median": med(w), "la_median": med(vals(nb, arm, "la")),
                 "icmul_median": med(vals(nb, arm, "icmul")), "icinv_median": med(vals(nb, arm, "icinv")),
                 "relations_median": med(vals(nb, arm, "relations")), "columns_median": med(vals(nb, arm, "columns")),
                 "la_share_of_total_median": med([x / y for x, y in zip(vals(nb, arm, "la"), t) if y]),
                 "fb_s_median": med(vals(nb, arm, "fb_s")), "rel_s_median": med(vals(nb, arm, "rel_s")), "la_s_median": med(vals(nb, arm, "la_s"))}
            for m in ("rhop", "rhopa"):
                mt, mw = vals(nb, m, "rho_model"), vals(nb, m, "rho_model_wall")
                if mt and row[f"{m}_total_median"]:
                    e[f"total_over_{m}"] = e["total_median"] / row[f"{m}_total_median"]
                    e[f"total_over_{m}_per_seed"] = [x / y for x, y in zip(t, mt) if y]
                if mw and row[f"{m}_wall_median"]:
                    e[f"wall_over_{m}"] = e["wall_median"] / row[f"{m}_wall_median"]
                    e[f"wall_over_{m}_per_seed"] = [x / y for x, y in zip(w, mw) if y]
            row["arms"][arm] = e
        row["F1_fold14_vs_fold2"] = {"fold14": h14, "fold2": h2, **((improves(nb, h14, h2) if h14 and h2 else None) or {"improves": None})}
        row["F2_fold14_vs_walk"] = {"fold14": h14, "walk": "walk", **((improves(nb, h14, "walk") if h14 else None) or {"improves": None})}
        row["F3_vs_rhop"] = vs_model(nb, h14, "rhop") if h14 else {"outcome": "no headline arm"}
        row["F4_vs_rhopa"] = vs_model(nb, h14, "rhopa") if h14 else {"outcome": "no headline arm"}
        row["F3m_vs_measured_rho"] = vs_measured(nb, h14, "rho") if h14 else {"outcome": "no headline arm"}
        row["F4m_vs_measured_rhoa"] = vs_measured(nb, h14, "rhoa") if h14 else {"outcome": "no headline arm"}
        row["F4_fixed_a0.75_vs_rhopa"] = vs_model(nb, f14, "rhopa")
        row["C_fold2_a0.75_vs_rhop"] = vs_model(nb, f2, "rhop")
        row["C_fold2_a0.75_vs_rhop"]["scope_nb_40_48"] = nb <= 48
        out["per_nb"][str(nb)] = row
    out["headline_nbs"] = {str(nb): {"F4_vs_rhopa": out["per_nb"].get(str(nb), {}).get("F4_vs_rhopa", {"outcome": "nb not run"}),
                                     "F3_vs_rhop": out["per_nb"].get(str(nb), {}).get("F3_vs_rhop", {"outcome": "nb not run"})}
                           for nb in HEAD_NBS}

    # ---- F5 slopes against realized q.
    def series(arm_for_nb, key):
        pts = defaultdict(list)
        for nb in nbs:
            arm = arm_for_nb(nb)
            c = cell.get((nb, arm)) if arm else None
            if c and c["status"] == "ok":
                for r in c["runs"]:
                    if r.get("q") and r.get(key):
                        pts[nb].append((r["q"], float(r[key])))
        return boot_slope(dict(pts))

    f5 = {}
    for key in ("total", "wall"):
        f5[f"headline_arm2f14.{key}"] = series(lambda nb: head[nb]["arm2f14"], key)
        f5[f"headline_arm2f.{key}"] = series(lambda nb: head[nb]["arm2f"], key)
        f5[f"walk.{key}"] = series(lambda nb: "walk", key)
        for fam in ("arm2f14", "arm2f"):
            f5[f"{aname(fam, FIXED)}.{key}"] = series(lambda nb, fam=fam: aname(fam, FIXED), key)
    for m in ("rhop", "rhopa"):
        f5[f"{m}.total"] = series(lambda nb, m=m: m, "rho_model")
        f5[f"{m}.wall"] = series(lambda nb, m=m: m, "rho_model_wall")
    for key in ("total", "wall"):
        for fam in ("headline_arm2f14", "headline_arm2f", f"{aname('arm2f14', FIXED)}", f"{aname('arm2f', FIXED)}"):
            s = f5.get(f"{fam}.{key}")
            for m in ("rhop", "rhopa"):
                mm = f5.get(f"{m}.{key}")
                if s and mm and s.get("hi") is not None and mm.get("lo") is not None:
                    s[f"slower_growth_than_{m}"] = bool(s["hi"] < mm["lo"])
    out["F5"] = f5

    # ---- predictions P1-P5 (reported, not decision rules).
    p1, p2, p4 = [], [], []
    for nb in nbs:
        f2c, f14c = vals(nb, aname("arm2f", FIXED), "fb_reduced"), vals(nb, aname("arm2f14", FIXED), "fb_reduced")
        if f2c and f14c and med(f14c):
            p1.append({"nb": nb, "fold2_over_fold14_columns": med(f2c) / med(f14c)})
        t2, t14 = vals(nb, aname("arm2f", FIXED), "total"), vals(nb, aname("arm2f14", FIXED), "total")
        if t2 and t14:
            p2.append({"nb": nb, "fold14_over_fold2_total_a0.75": med(t14) / med(t2)})
        h14 = head[nb]["arm2f14"]
        e = out["per_nb"][str(nb)]["arms"].get(h14 or "", {})
        if e.get("status") == "ok":
            p4.append({"nb": nb, "la_share": e["la_share_of_total_median"]})
    out["P1"] = {"ratios": p1, "holds": bool(p1) and all(6.0 <= x["fold2_over_fold14_columns"] <= 8.0 for x in p1)}
    out["P2"] = {"ratios": p2, "holds": bool(p2) and all(0.08 <= x["fold14_over_fold2_total_a0.75"] <= 0.30 for x in p2)}
    p3 = {str(nb): out["per_nb"].get(str(nb), {}).get("F4_vs_rhopa", {}).get("total_over_model") for nb in HEAD_NBS}
    out["P3"] = {"headline_total_over_rhopa": p3, "holds": all(v is not None and v <= 0.5 for v in p3.values())}
    out["P4"] = {"la_share": p4, "holds": bool(p4) and all(x["la_share"] <= 0.15 for x in p4)}
    s14, sm = f5.get("headline_arm2f14.total"), f5.get("rhopa.total")
    out["P5"] = {"slope_fold14_headline_total": s14 and s14["slope"], "slope_rhopa_total": sm and sm["slope"],
                 "holds": bool(s14 and sm and s14["slope"] < sm["slope"])}

    # ---- replay (pass 2) vs pass 1 and the A/A wall noise.
    rep = []
    for (p, nb, s, arm), r in sorted(runs.items()):
        if p != 2:
            continue
        r1 = runs.get((1, nb, s, arm))
        if not r1 or r["status"] != "ok" or r1["status"] != "ok":
            rep.append({"nb": nb, "arm": arm, "replay": "not comparable"}); continue
        if arm in ("rhop", "rhopa"):
            same = r.get("rho_ops") == r1.get("rho_ops") and r.get("cj") == r1.get("cj")
            spread = (r["sec_per_op"] / r1["sec_per_op"]) if r.get("sec_per_op") and r1.get("sec_per_op") else None
            rep.append({"nb": nb, "arm": arm, "deterministic_fields_equal": same, "sec_per_op_p2_over_p1": spread})
        elif arm in ("rho", "rhoa"):
            rep.append({"nb": nb, "arm": arm, "deterministic_fields_equal": r.get("rho_measured_mul") == r1.get("rho_measured_mul"),
                        "wall_p2_over_p1": (r["rho_seconds"] / r1["rho_seconds"]) if r.get("rho_seconds") and r1.get("rho_seconds") else None})
        else:
            same = all(r.get(k) == r1.get(k) for k in ("recovered", "relations", "la", "icmul"))
            rep.append({"nb": nb, "arm": arm, "deterministic_fields_equal": same,
                        "wall_p2_over_p1": (r["wall"] / r1["wall"]) if r.get("wall") and r1.get("wall") else None})
    out["replay"] = rep
    aa = [x["wall_p2_over_p1"] for x in rep if x.get("wall_p2_over_p1")]
    out["replay_summary"] = {"n": len(rep),
                             "all_deterministic": all(x.get("deterministic_fields_equal") is True for x in rep if "deterministic_fields_equal" in x),
                             "aa_wall_ratio_median": med(aa), "aa_wall_ratio_min": min(aa) if aa else None, "aa_wall_ratio_max": max(aa) if aa else None}

    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1, default=str)

    # ---- print
    print(f"mode: {out['mode']}; seeds by nb: {out['seeds_by_nb']}; no instance: {no_instance}; sizes: {nbs}; headline arms: {out['headline']}")
    for nb in nbs:
        v = out["per_nb"][str(nb)]
        print(f"-- nb={nb}  rhop total={v['rhop_total_median']} wall={v['rhop_wall_median']}  rhopa total={v['rhopa_total_median']} wall={v['rhopa_wall_median']}"
              f"  measured rho mul={v['rho_measured_mul_median']} s={v['rho_measured_seconds_median']}  measured rhoa mul={v['rhoa_measured_mul_median']} s={v['rhoa_measured_seconds_median']}")
        for arm, e in v["arms"].items():
            if e.get("status") != "ok":
                print(f"   {arm}: {e.get('status')}"); continue
            nan = float("nan")
            print(f"   {arm}: total={e['total_median']:.3e} wall={e['wall_median']:.2f}s la_share={e['la_share_of_total_median']:.3f} "
                  f"total/rhop={e.get('total_over_rhop', nan):.3f} wall/rhop={e.get('wall_over_rhop', nan):.3f} "
                  f"total/rhopa={e.get('total_over_rhopa', nan):.3f} wall/rhopa={e.get('wall_over_rhopa', nan):.3f}")
        for k in ("F1_fold14_vs_fold2", "F2_fold14_vs_walk", "F3_vs_rhop", "F4_vs_rhopa", "F3m_vs_measured_rho", "F4m_vs_measured_rhoa",
                  "F4_fixed_a0.75_vs_rhopa", "C_fold2_a0.75_vs_rhop"):
            print(f"   {k}:", {kk: vv for kk, vv in v[k].items() if not kk.endswith("per_seed")})
    print("\nheadline sizes:", json.dumps(out["headline_nbs"], default=str))
    print("F5:", json.dumps(out["F5"], default=str))
    for k in ("P1", "P2", "P3", "P4", "P5"):
        print(k, json.dumps(out[k], default=str))
    print("cells not ok:", {k: v for k, v in out["cells"].items() if v["status"] != "ok"})
    print("replay summary:", out["replay_summary"])


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("pilot")
    p.add_argument("dir"); p.add_argument("--plan-a"); p.add_argument("--plan-b"); p.add_argument("--ext-plan")
    m = sub.add_parser("measured")
    m.add_argument("dir"); m.add_argument("--pilot"); m.add_argument("--json")
    m.add_argument("--as-frozen", action="store_true", help="apply the Gate literally to the three manifest seeds (no replacement)")
    m.add_argument("--test-seeds", help="comma list that replaces the manifest seeds: for testing the script on non-study data only")
    a = ap.parse_args()
    (pilot_mode if a.mode == "pilot" else measured_mode)(a)


if __name__ == "__main__":
    sys.exit(main())
