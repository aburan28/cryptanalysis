#!/usr/bin/env python3
"""Summarise a decomp_fold_ab.sh output directory under PREREG.md (study hec-decomp-fold-20261207).

Computes nothing the pre-registration does not define. Standard library only.

    decomp_fold_summary.py pilot PILOT_DIR --plan PLAN.tsv [--ext-plan EXT.tsv]
    decomp_fold_summary.py measured MEASURED_DIR --pilot PILOT_DIR [--json OUT.json] [--as-frozen]

`pilot` reads the pilot runs (pilot seed only), applies the headline rule (argmin of wall,
ties by total, over the verified runs that finished) per family and nb, and writes
  --ext-plan  the grid-edge extension runs still to be made (the edge rule, once), and
  --plan      the measured plan: per nb the walk, the two headline arms, the fixed folded
              configurations 0.70/0.75/0.80, rhop and rho (the runner skips rho above nb 44).
`measured` applies the gates and the decision rules E1-E5 and checks the predictions P1-P3.
  Amendment 1 (PREREG.md): a (nb, seed) whose every run reports "no hyperelliptic Jacobi-sum instance" has no
  instance and is dropped at that nb (the next derived measured seed stands in); `--as-frozen` applies the
  Gate literally to the three manifest seeds at every nb instead.

Definitions (PREREG.md):
  total = linear_algebra.stats.mulmods + field_ops.index_calculus.mul
  wall  = factor_base.seconds + relations.seconds + linear_algebra.seconds
  rho model total = rho.prediction.expected_group_ops * field_ops.c_j.add_mul   (rhop run)
  rho model wall  = rho.prediction.predicted_seconds                            (rhop run)
  Ratios to the rho model are ratios of medians over the measured seeds (the quantity E3
  compares); per-seed ratios are reported beside them.
"""
import argparse, csv, json, math, os, random, statistics, sys
from collections import defaultdict

MASTER = 0x4D5AD3177E597D1B
GRID = {"arm2f": [0.65, 0.70, 0.75, 0.80, 0.85], "arm2": [0.70, 0.75, 0.80]}
FIXED_FOLDED = [0.70, 0.75, 0.80]
STEP = 0.05
RHO_MAX_NB = 44
E3_NB = 48
FROZEN_SEEDS = [2111440244, 3962677002, 3607513024]   # PREREG seed manifest, measured i = 1..3
N_SEEDS = 3
NO_INSTANCE_MSG = "no hyperelliptic Jacobi-sum instance"


def aname(family, alpha, l=2):
    return f"{family}_a{alpha:.2f}_L{l}"


def parse_arm(arm):
    """('arm2f'|'arm2', alpha) or (arm, None)."""
    for fam in ("arm2f", "arm2"):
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
    r = {"n": g("group", "n"), "k": g("instance", "planted_k"),
         "q": float(g("shape", "q")) if g("shape", "q") is not None else None,
         "threads": g("relations", "walk_threads")}
    if arm in ("rho", "rhop"):
        ops = g("rho", "prediction", "expected_group_ops")
        cj = g("field_ops", "c_j", "add_mul")
        r["rho_ops"] = ops
        r["rho_model"] = ops * cj if ops is not None and cj else None
        r["rho_model_wall"] = g("rho", "prediction", "predicted_seconds")
        r["sec_per_op"] = g("rho", "prediction", "seconds_per_group_op")
        r["cj"] = cj
        if arm == "rhop":
            r["verified"] = bool(g("status") == "predicted" and ops and ops > 0 and cj and cj > 0)
        else:
            r["verified"] = g("rho", "verified")
            r["rho_measured_mul"] = g("rho", "field_ops", "mul")
            r["rho_seconds"] = g("rho", "seconds")
        return r
    la = g("linear_algebra", "stats", "mulmods")
    icm = g("field_ops", "index_calculus", "mul")
    r["verified"] = g("index_calculus", "verified")
    r["la"], r["icmul"] = la, icm
    r["icinv"] = g("field_ops", "index_calculus", "inv")
    r["total"] = la + icm if la is not None and icm is not None else None
    fb, rel, lar = (g("factor_base", "seconds"), g("relations", "seconds"), g("linear_algebra", "seconds"))
    r["wall"] = fb + rel + lar if None not in (fb, rel, lar) else None
    r["relations"] = g("relations", "total")
    r["recovered"] = g("index_calculus", "recovered")
    r["fold"] = g("decomposition", "fold")
    r["fb_reduced"] = g("decomposition", "factor_base_reduced")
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
def headline(pilot, nb, pilot_seed, family):
    """(arm, alpha) argmin of wall (ties: total) over verified, finished pilot runs of the family."""
    best = None
    for (p, n, s, arm), r in pilot.items():
        if p != 1 or n != nb or s != pilot_seed:
            continue
        fam, alpha = parse_arm(arm)
        if fam != family or r["status"] != "ok" or r.get("verified") is not True:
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
    ext, plan = [], []
    print(f"pilot seed {a.pilot_seed}; sizes {nbs}")
    for nb in nbs:
        for fam in ("arm2f", "arm2"):
            arm, alpha = headline(pilot, nb, a.pilot_seed, fam)
            grid = GRID[fam]
            tried = sorted({parse_arm(k[3])[1] for k in pilot
                            if k[0] == 1 and k[1] == nb and k[2] == a.pilot_seed and parse_arm(k[3])[0] == fam})
            line = f"nb={nb} {fam}: headline={arm} tried={tried}"
            if alpha is not None:
                lo, hi = min(grid), max(grid)
                if abs(alpha - lo) < 1e-9 and round(lo - STEP, 2) not in tried:
                    ext.append((nb, aname(fam, round(lo - STEP, 2)))); line += "  [edge: extend down]"
                if abs(alpha - hi) < 1e-9 and round(hi + STEP, 2) not in tried:
                    ext.append((nb, aname(fam, round(hi + STEP, 2)))); line += "  [edge: extend up]"
            print(line)
            if arm:
                plan.append((nb, arm))
        plan += [(nb, "walk"), (nb, "rhop"), (nb, "rho")] + [(nb, aname("arm2f", al)) for al in FIXED_FOLDED]
    if a.ext_plan:
        with open(a.ext_plan, "w") as f:
            for nb, arm in ext:
                f.write(f"{nb}\t{arm}\n")
        print(f"extension runs still to make: {len(ext)} -> {a.ext_plan}")
    if a.plan:
        seen, rows = set(), []
        for nb, arm in plan:
            if (nb, arm) not in seen:
                seen.add((nb, arm)); rows.append((nb, arm))
        with open(a.plan, "w") as f:
            for nb, arm in rows:
                f.write(f"{nb}\t{arm}\n")
        print(f"measured plan: {len(rows)} (nb, arm) pairs -> {a.plan}")


# ------------------------------------------------------------------ measured
def measured_mode(a):
    runs = read_dir(a.dir)
    pilot = read_dir(a.pilot) if a.pilot else {}
    nbs = sorted({k[1] for k in runs})
    all_seeds = sorted({k[2] for k in runs if k[0] == 1})
    arms = sorted({k[3] for k in runs})

    # Amendment 1: (nb, seed) pairs with no instance (every run reports the generator error).
    no_instance = []
    for nb in nbs:
        for s in all_seeds:
            rs_ = [r for k, r in runs.items() if k[0] == 1 and k[1] == nb and k[2] == s]
            if rs_ and all(r.get("no_instance") for r in rs_):
                no_instance.append([nb, s])
    if a.as_frozen:
        seeds_nb = {nb: list(FROZEN_SEEDS) for nb in nbs}
        seeds = list(FROZEN_SEEDS)
    else:
        dropped = {(nb, s) for nb, s in no_instance}
        seeds_nb = {nb: [s for s in all_seeds if (nb, s) not in dropped and any(k[0] == 1 and k[1] == nb and k[2] == s for k in runs)]
                    for nb in nbs}
        seeds = all_seeds
    out = {"mode": "as_frozen" if a.as_frozen else "amended", "nbs": nbs, "seeds": seeds,
           "seeds_by_nb": {str(nb): v for nb, v in seeds_nb.items()}, "no_instance": no_instance,
           "arms": arms, "cells": {}, "gates": {}, "per_nb": {}}

    head = {}
    for nb in nbs:
        head[nb] = {fam: headline(pilot, nb, a.pilot_seed, fam)[0] for fam in ("arm2f", "arm2")}
    out["headline"] = {str(k): v for k, v in head.items()}

    # ---- gates per (nb, seed): paired instance, single thread.
    for nb in nbs:
        for s in seeds_nb[nb]:
            cs = [r for k, r in runs.items() if k[0] == 1 and k[1] == nb and k[2] == s and r["status"] == "ok"]
            ns, ks = {c.get("n") for c in cs}, {c.get("k") for c in cs}
            th = {c.get("threads") for c in cs if c.get("threads") is not None}
            ok = len(ns) <= 1 and len(ks) <= 1 and th <= {1}
            out["gates"][f"{nb}/{s}"] = {"paired_instance": len(ns) <= 1 and len(ks) <= 1,
                                         "single_thread": th <= {1}, "ok": ok}

    # ---- cells: per (nb, arm) over the measured seeds, pass 1.
    cell = {}
    for nb in nbs:
        for arm in arms:
            rs = [runs.get((1, nb, s, arm)) for s in seeds_nb[nb]]
            have = [r for r in rs if r is not None]
            if not have:
                if arm == "rho" and nb > RHO_MAX_NB:
                    out["cells"][f"{nb}/rho"] = {"status": "not run (budget)", "failed_seeds": 0}
                continue
            nm = sum(1 for r in have if r["status"] == "not_measured")
            bad = [r for r in have if r["status"] != "ok" or r.get("verified") is not True]
            gate_bad = any(not out["gates"].get(f"{nb}/{s}", {"ok": True})["ok"] for s in seeds_nb[nb])
            st = ("incomplete" if len(have) < len(rs) or len(rs) < N_SEEDS else "not measured" if nm
                  else "FAILED" if (bad or gate_bad) else "ok")
            cell[(nb, arm)] = {"status": st, "runs": rs}
            out["cells"][f"{nb}/{arm}"] = {
                "status": st, "failed_seeds": len(bad),
                "per_seed": {str(s): {k: r.get(k) for k in ("total", "wall", "la", "icmul", "icinv", "relations",
                                                            "rho_model", "rho_model_wall", "sec_per_op",
                                                            "rho_measured_mul", "rho_seconds", "q", "fb_reduced")
                                      if r.get(k) is not None}
                             for s, r in zip(seeds_nb[nb], rs) if r}}

    def vals(nb, arm, key):
        c = cell.get((nb, arm))
        return [r.get(key) for r in c["runs"]] if c and c["status"] == "ok" else None

    def improves(nb, x, y):
        tx, wx, ty, wy = vals(nb, x, "total"), vals(nb, x, "wall"), vals(nb, y, "total"), vals(nb, y, "wall")
        if None in (tx, wx, ty, wy):
            return None
        both = sum(1 for p, q_, u, v in zip(tx, ty, wx, wy) if p < q_ and u < v)
        return {"improves": bool(med(tx) < med(ty) and med(wx) < med(wy) and both >= 2),
                "seeds_both_lower": both, "total_ratio_median": med([p / q_ for p, q_ in zip(tx, ty)]),
                "wall_ratio_median": med([u / v for u, v in zip(wx, wy)])}

    # ---- per nb: medians, rho model, E1, E2, E3, E5.
    for nb in nbs:
        rt, rw = vals(nb, "rhop", "rho_model"), vals(nb, "rhop", "rho_model_wall")
        row = {"rho_model_total_median": med(rt) if rt else None, "rho_model_wall_median": med(rw) if rw else None,
               "rho_measured_mul_median": med(vals(nb, "rho", "rho_measured_mul") or []),
               "rho_measured_seconds_median": med(vals(nb, "rho", "rho_seconds") or []), "arms": {}}
        for arm in arms:
            if arm in ("rho", "rhop"):
                continue
            t, w = vals(nb, arm, "total"), vals(nb, arm, "wall")
            if t is None:
                c = cell.get((nb, arm))
                if c:
                    row["arms"][arm] = {"status": c["status"]}
                continue
            e = {"status": "ok", "total_median": med(t), "wall_median": med(w), "la_median": med(vals(nb, arm, "la")),
                 "icmul_median": med(vals(nb, arm, "icmul")), "icinv_median": med(vals(nb, arm, "icinv")),
                 "relations_median": med(vals(nb, arm, "relations"))}
            if rt and row["rho_model_total_median"]:
                e["total_over_rho_model"] = e["total_median"] / row["rho_model_total_median"]
                e["total_over_rho_model_per_seed"] = [x / y for x, y in zip(t, rt) if y]
            if rw and row["rho_model_wall_median"]:
                e["wall_over_rho_model"] = e["wall_median"] / row["rho_model_wall_median"]
                e["wall_over_rho_model_per_seed"] = [x / y for x, y in zip(w, rw) if y]
            row["arms"][arm] = e
        h2f, h2 = head[nb]["arm2f"], head[nb]["arm2"]
        e1 = improves(nb, h2f, h2) if h2f and h2 else None
        e2 = improves(nb, h2f, "walk") if h2f else None
        row["E1_folded_vs_unfolded"] = {"folded": h2f, "unfolded": h2, **(e1 or {"improves": None})}
        row["E2_folded_vs_walk"] = {"folded": h2f, "walk": "walk", **(e2 or {"improves": None})}
        e = row["arms"].get(h2f, {}) if h2f else {}
        if e.get("status") == "ok" and "total_over_rho_model" in e and "wall_over_rho_model" in e:
            tl, wl = e["total_over_rho_model"] < 1, e["wall_over_rho_model"] < 1
            row["E3"] = {"arm": h2f, "total_lower": tl, "wall_lower": wl,
                         "outcome": ("both lower" if tl and wl else "mixed: total lower only" if tl
                                     else "mixed: wall lower only" if wl else "neither lower")}
        else:
            why = (f"rho model unavailable (rhop cell: {cell[(nb, 'rhop')]['status'] if (nb, 'rhop') in cell else 'absent'})"
                   if e.get("status") == "ok" else f"headline folded arm {e.get('status', 'absent')}")
            row["E3"] = {"arm": h2f, "outcome": "not computed: " + why}
        out["per_nb"][str(nb)] = row
    out["E3_at_registered_nb"] = {"nb": E3_NB, **out["per_nb"].get(str(E3_NB), {}).get("E3", {"outcome": "nb not run"})}

    # ---- E4 slopes against realized q.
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

    e4 = {}
    for key in ("total", "wall"):
        e4[f"headline_arm2f.{key}"] = series(lambda nb: head[nb]["arm2f"], key)
        e4[f"headline_arm2.{key}"] = series(lambda nb: head[nb]["arm2"], key)
        e4[f"walk.{key}"] = series(lambda nb: "walk", key)
        for al in FIXED_FOLDED:
            e4[f"{aname('arm2f', al)}.{key}"] = series(lambda nb, al=al: aname("arm2f", al), key)
    e4["rho_model.total"] = series(lambda nb: "rhop", "rho_model")
    e4["rho_model.wall"] = series(lambda nb: "rhop", "rho_model_wall")
    for key in ("total", "wall"):
        for fam in ("headline_arm2f", "headline_arm2"):
            s, m = e4.get(f"{fam}.{key}"), e4.get(f"rho_model.{key}")
            if s and m and s.get("hi") is not None and m.get("lo") is not None:
                s["slower_than_rho_model"] = bool(s["hi"] < m["lo"])
    out["E4"] = e4

    # ---- predictions P1-P3 (reported, not decision rules).
    p1 = []
    for nb in nbs:
        for al in sorted({parse_arm(x)[1] for x in arms if parse_arm(x)[0] == "arm2"}):
            u, f = vals(nb, aname("arm2", al), "total"), vals(nb, aname("arm2f", al), "total")
            if u and f:
                p1.append({"nb": nb, "alpha": al, "folded_over_unfolded_total": med(f) / med(u)})
    out["P1"] = {"ratios": p1, "all_in_0.45_0.60": bool(p1) and all(0.45 <= x["folded_over_unfolded_total"] <= 0.60 for x in p1)}
    r44 = out["per_nb"].get("44", {}).get("arms", {}).get(head.get(44, {}).get("arm2f") or "", {})
    out["P2"] = {"total_over_rho_model_nb44": r44.get("total_over_rho_model"),
                 "wall_over_rho_model_nb44": r44.get("wall_over_rho_model"),
                 "holds": bool(r44.get("total_over_rho_model") is not None and 0.5 <= r44["total_over_rho_model"] <= 0.8
                               and r44.get("wall_over_rho_model") is not None and 0.8 <= r44["wall_over_rho_model"] <= 1.4)}
    def tr(nb):
        arm = head.get(nb, {}).get("arm2f")
        return out["per_nb"].get(str(nb), {}).get("arms", {}).get(arm or "", {}).get("total_over_rho_model")
    base = tr(44)
    out["P3"] = {"ratio_nb44": base, "ratio_nb46": tr(46), "ratio_nb48": tr(48),
                 "holds": bool(base and all(tr(n) is not None and tr(n) <= 1.25 * base for n in (46, 48)))}

    # ---- replay (pass 2) vs pass 1 and the A/A wall noise.
    rep = []
    for (p, nb, s, arm), r in sorted(runs.items()):
        if p != 2:
            continue
        r1 = runs.get((1, nb, s, arm))
        if not r1 or r["status"] != "ok" or r1["status"] != "ok":
            rep.append({"nb": nb, "arm": arm, "replay": "not comparable"}); continue
        if arm == "rhop":
            same = r.get("rho_ops") == r1.get("rho_ops") and r.get("cj") == r1.get("cj")
            spread = (r["sec_per_op"] / r1["sec_per_op"]) if r.get("sec_per_op") and r1.get("sec_per_op") else None
            rep.append({"nb": nb, "arm": arm, "deterministic_fields_equal": same, "sec_per_op_p2_over_p1": spread})
        elif arm == "rho":
            rep.append({"nb": nb, "arm": arm, "deterministic_fields_equal": r.get("rho_measured_mul") == r1.get("rho_measured_mul")})
        else:
            same = all(r.get(k) == r1.get(k) for k in ("recovered", "relations", "la", "icmul"))
            rep.append({"nb": nb, "arm": arm, "deterministic_fields_equal": same,
                        "wall_p2_over_p1": (r["wall"] / r1["wall"]) if r.get("wall") and r1.get("wall") else None})
    out["replay"] = rep
    aa = [x["wall_p2_over_p1"] for x in rep if x.get("wall_p2_over_p1")]
    out["replay_summary"] = {"n": len(rep), "all_deterministic": all(x.get("deterministic_fields_equal") is True for x in rep if "deterministic_fields_equal" in x),
                             "aa_wall_ratio_median": med(aa), "aa_wall_ratio_min": min(aa) if aa else None, "aa_wall_ratio_max": max(aa) if aa else None}

    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1, default=str)

    # ---- print
    print(f"mode: {out['mode']}; measured seeds: {seeds}; seeds by nb: {out['seeds_by_nb']}; no instance: {no_instance}; "
          f"sizes: {nbs}; headline arms: {out['headline']}")
    for nb in nbs:
        v = out["per_nb"][str(nb)]
        print(f"-- nb={nb}  rho model total={v['rho_model_total_median']}  rho model wall={v['rho_model_wall_median']}  "
              f"measured rho mul={v['rho_measured_mul_median']} s={v['rho_measured_seconds_median']}")
        for arm, e in v["arms"].items():
            if e.get("status") != "ok":
                print(f"   {arm}: {e.get('status')}"); continue
            print(f"   {arm}: total={e['total_median']:.3e} wall={e['wall_median']:.2f}s "
                  f"total/rho={e.get('total_over_rho_model', float('nan')):.2f} wall/rho={e.get('wall_over_rho_model', float('nan')):.2f}")
        print("   E1:", v["E1_folded_vs_unfolded"])
        print("   E2:", v["E2_folded_vs_walk"])
        print("   E3:", v["E3"])
    print("\nE3 at the registered size:", out["E3_at_registered_nb"])
    print("E4:", json.dumps(out["E4"], default=str))
    print("P1:", out["P1"]["all_in_0.45_0.60"], "P2:", out["P2"], "P3:", out["P3"])
    print("cells not ok:", {k: v for k, v in out["cells"].items() if v["status"] != "ok"})
    print("replay summary:", out["replay_summary"])


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("pilot")
    p.add_argument("dir"); p.add_argument("--plan"); p.add_argument("--ext-plan")
    p.add_argument("--pilot-seed", type=int, default=3624140556)
    m = sub.add_parser("measured")
    m.add_argument("dir"); m.add_argument("--pilot"); m.add_argument("--json")
    m.add_argument("--as-frozen", action="store_true", help="apply the Gate literally to the three manifest seeds (PREREG Amendment 1, item b)")
    m.add_argument("--pilot-seed", type=int, default=3624140556)
    a = ap.parse_args()
    (pilot_mode if a.mode == "pilot" else measured_mode)(a)


if __name__ == "__main__":
    sys.exit(main())
