#!/usr/bin/env python3
"""Summarise a decomp_ab.sh output directory under PREREG-addendum.md (+ Amendment 1).

Reads runs.tsv and the per-run JSON; computes nothing that the pre-registration
does not define. Standard library only. Usage:

    decomp_ab_summary.py MEASURED_DIR [--pilot PILOT_DIR] [--json OUT.json]

Rules applied (see the addendum):
  * Gate: a (nb, arm) cell is reported only if every measured seed verified; any
    unverified seed makes the cell FAILED and it contributes no timing anywhere.
    A run that timed out (exit 124) or has no JSON is "not measured".
  * Extra gates: group.n and instance.planted_k identical across arms for a
    (nb, seed); relations.walk_threads == 1.
  * total = linear_algebra.stats.mulmods + field_ops.index_calculus.mul
    wall  = factor_base.seconds + relations.seconds + linear_algebra.seconds
    matched rho (model) = rho.prediction.expected_group_ops * field_ops.c_j.add_mul
    of the `hec rho` run on the same instance; measured rho = rho.field_ops.mul.
  * Arm 2 headline configuration per nb = argmin total over the six configs on the
    pilot seed (pilot directory), failed/timed-out configs dropped.
  * D1/D2: median total AND median wall below the walk's, and both below in at
    least 2 of 3 seeds (paired by seed).  D3: at nb = 44 only, median total <
    median matched-rho model, every seed verified.  D4: slope of log(total) vs
    log(q) for Arm 2 with a seed-bootstrap 95% interval; 4/3 is supported only if
    the upper end <= 1.40.  D5: total / rho for every arm and size.
"""
import argparse, csv, json, math, os, random, statistics, sys
from collections import defaultdict

MASTER = 0x7A3E91C4D2058B6F
ARM2_CONFIGS = ["arm2_a0.6_L1", "arm2_a0.6_L2", "arm2_a0.667_L1",
                "arm2_a0.667_L2", "arm2_a0.7_L1", "arm2_a0.7_L2",
                "arm2_a0.75_L2", "arm2_a0.8_L2"]  # last two: Amendment 1c


def load(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


def extract(arm, d):
    """Pull the pre-registered fields out of one run's JSON (None if absent)."""
    g = lambda *ks: _get(d, ks)
    r = {"n": g("group", "n"), "k": g("instance", "planted_k"), "q": g("shape", "q"),
         "threads": g("relations", "walk_threads")}
    if arm == "rho":
        r["verified"] = g("rho", "verified")
        ops = g("rho", "prediction", "expected_group_ops")
        cj = g("field_ops", "c_j", "add_mul")
        r["rho_model"] = ops * cj if ops is not None and cj else None
        r["rho_measured_mul"] = g("rho", "field_ops", "mul")
        r["cj"] = cj
        return r
    la = g("linear_algebra", "stats", "mulmods")
    icm = g("field_ops", "index_calculus", "mul")
    r["verified"] = g("index_calculus", "verified")
    r["la"], r["icmul"] = la, icm
    r["icinv"] = g("field_ops", "index_calculus", "inv")
    r["total"] = la + icm if la is not None and icm is not None else None
    fb, rel, lar = (g("factor_base", "seconds"), g("relations", "seconds"),
                    g("linear_algebra", "seconds"))
    r["wall"] = fb + rel + lar if None not in (fb, rel, lar) else None
    r["relations"] = g("relations", "total")
    r["recovered"] = g("index_calculus", "recovered")
    r["dense_cols"] = g("linear_algebra", "stats", "dense_columns")
    return r


def _get(d, ks):
    for k in ks:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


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
            if code == 124:
                status = "not_measured"
            elif js is None:
                status = "failed_run"
            else:
                status = "ok"
            rec = {"exit": code, "wall_clock": float(row["wall_s"]), "status": status}
            if js is not None:
                rec.update(extract(row["arm"], js))
            runs[key] = rec
    return runs


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def boot_slope(points_by_nb, rng, B=2000):
    """OLS slope of log(total) on log(q), resampling seeds within each nb."""
    def slope(pts):
        xs = [math.log(q) for q, t in pts]
        ys = [math.log(t) for q, t in pts]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        sxx = sum((x - mx) ** 2 for x in xs)
        if sxx == 0:
            return None
        return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    allpts = [p for v in points_by_nb.values() for p in v]
    if len(allpts) < 3 or len({round(math.log(q), 9) for q, _ in allpts}) < 2:
        return None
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
    if not sims:
        return {"slope": est, "lo": None, "hi": None, "n_points": len(allpts)}
    return {"slope": est, "lo": sims[int(0.025 * len(sims))],
            "hi": sims[int(0.975 * len(sims)) - 1], "n_points": len(allpts)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("measured")
    ap.add_argument("--pilot")
    ap.add_argument("--json")
    ap.add_argument("--pilot-seed", type=int, default=2774241562)
    a = ap.parse_args()
    runs = read_dir(a.measured)
    pilot = read_dir(a.pilot) if a.pilot else {}
    nbs = sorted({k[1] for k in runs})
    seeds = sorted({k[2] for k in runs if k[0] == 1})
    out = {"nbs": nbs, "seeds": seeds, "cells": {}, "verdicts": {}, "gates": {}}

    # ---- Arm 2 headline configuration per nb, from the pilot seed only.
    chosen = {}
    for nb in nbs:
        best = None
        for cfg in ARM2_CONFIGS:
            r = pilot.get((1, nb, a.pilot_seed, cfg))
            if r and r["status"] == "ok" and r.get("verified") is True and r.get("total") is not None:
                if best is None or r["total"] < best[1]:
                    best = (cfg, r["total"])
        chosen[nb] = best[0] if best else None
    out["arm2_chosen"] = chosen

    # ---- Paired-instance and thread gates, per (nb, seed).
    for nb in nbs:
        for s in seeds:
            cells = [runs[k] for k in runs if k[0] == 1 and k[1] == nb and k[2] == s
                     and runs[k]["status"] == "ok"]
            ns = {c.get("n") for c in cells}
            ks = {c.get("k") for c in cells}
            th = {c.get("threads") for c in cells if c.get("threads") is not None}
            ok = len(ns) <= 1 and len(ks) <= 1 and th <= {1}
            out["gates"][f"{nb}/{s}"] = {"paired_instance": len(ns) <= 1 and len(ks) <= 1,
                                         "single_thread": th <= {1}, "ok": ok}

    # ---- Cells: per (nb, arm) over the measured seeds, pass 1.
    arms = ["walk", "arm1"] + ARM2_CONFIGS
    cell = {}
    for nb in nbs:
        for arm in arms + ["rho"]:
            rs = [runs.get((1, nb, s, arm)) for s in seeds]
            have = [r for r in rs if r is not None]
            if not have:
                continue
            nm = sum(1 for r in have if r["status"] == "not_measured")
            incomplete = len(have) < len(rs)
            bad = [r for r in have if r["status"] != "ok" or (arm != "rho" and r.get("verified") is not True)
                   or (arm == "rho" and r.get("verified") is not True)]
            gate_bad = any(not out["gates"].get(f"{nb}/{s}", {"ok": True})["ok"] for s in seeds)
            if incomplete:
                st = "incomplete"
            elif nm:
                st = "not measured"
            elif bad or gate_bad:
                st = "FAILED"
            else:
                st = "ok"
            cell[(nb, arm)] = {"status": st, "failed_seeds": len(bad), "runs": rs}
            out["cells"][f"{nb}/{arm}"] = {"status": st, "failed_seeds": len(bad)}

    def vals(nb, arm, key):
        c = cell.get((nb, arm))
        if not c or c["status"] != "ok":
            return None
        return [r.get(key) for r in c["runs"]]

    # ---- D1/D2/D5 per nb and D3.
    for nb in nbs:
        rho_model = vals(nb, "rho", "rho_model")
        rho_meas = vals(nb, "rho", "rho_measured_mul")
        row = {"rho_model_median": med(rho_model) if rho_model else None,
               "rho_measured_median": med(rho_meas) if rho_meas else None}
        a2 = chosen.get(nb)
        for label, arm in [("walk", "walk"), ("arm1", "arm1"), ("arm2", a2)]:
            if arm is None:
                row[label] = {"status": "no pilot config"}
                continue
            t, w = vals(nb, arm, "total"), vals(nb, arm, "wall")
            if t is None:
                row[label] = {"status": cell.get((nb, arm), {"status": "absent"})["status"], "config": arm}
                continue
            e = {"status": "ok", "config": arm, "total_median": med(t), "wall_median": med(w),
                 "la_median": med(vals(nb, arm, "la")), "icmul_median": med(vals(nb, arm, "icmul")),
                 "icinv_median": med(vals(nb, arm, "icinv")),
                 "relations_median": med(vals(nb, arm, "relations"))}
            if rho_model and row["rho_model_median"]:
                ratios = [x / y for x, y in zip(t, rho_model) if y]
                e["total_over_rho_model_median"] = med(ratios)
                e["total_over_rho_model_per_seed"] = ratios
            row[label] = e
        for label in ("arm1", "arm2"):
            e, wk = row.get(label, {}), row.get("walk", {})
            if e.get("status") == "ok" and wk.get("status") == "ok":
                tw, ww = vals(nb, wk["config"], "total"), vals(nb, wk["config"], "wall")
                ta, wa = vals(nb, e["config"], "total"), vals(nb, e["config"], "wall")
                both = sum(1 for x, y, u, v in zip(ta, tw, wa, ww) if x < y and u < v)
                e["improves_over_walk"] = bool(e["total_median"] < wk["total_median"]
                                               and e["wall_median"] < wk["wall_median"]
                                               and both >= 2)
                e["seeds_both_lower"] = both
                e["total_over_walk_median"] = med([x / y for x, y in zip(ta, tw)])
                e["wall_over_walk_median"] = med([x / y for x, y in zip(wa, ww)])
        out["verdicts"][str(nb)] = row

    d3 = None
    if 44 in nbs:
        e = out["verdicts"]["44"].get("arm2", {})
        rm = out["verdicts"]["44"].get("rho_model_median")
        if e.get("status") == "ok" and rm:
            d3 = {"holds": bool(e["total_median"] < rm), "total_median": e["total_median"],
                  "rho_model_median": rm, "ratio": e["total_median"] / rm}
        else:
            d3 = {"holds": None, "reason": "nb=44 Arm 2 cell " + str(e.get("status", "absent"))}
    out["D3"] = d3

    # ---- D4 slope for Arm 2 over verified sizes.
    pts = defaultdict(list)
    for nb in nbs:
        arm = chosen.get(nb)
        c = cell.get((nb, arm)) if arm else None
        if c and c["status"] == "ok":
            for r in c["runs"]:
                if r.get("q") and r.get("total"):
                    pts[nb].append((float(r["q"]), float(r["total"])))
    out["D4"] = boot_slope(dict(pts), random.Random(MASTER))
    if out["D4"] and out["D4"].get("hi") is not None:
        out["D4"]["supports_4_3"] = out["D4"]["hi"] <= 1.40

    # ---- Replay (pass 2) vs pass 1 and A/A wall noise.
    rep = []
    for (p, nb, s, arm), r in sorted(runs.items()):
        if p != 2:
            continue
        r1 = runs.get((1, nb, s, arm))
        if not r1 or r["status"] != "ok" or r1["status"] != "ok":
            rep.append({"nb": nb, "arm": arm, "replay": "not comparable"})
            continue
        if arm == "rho":
            same = (r.get("rho_measured_mul") == r1.get("rho_measured_mul"))
        else:
            same = all(r.get(k) == r1.get(k) for k in ("recovered", "relations", "la", "icmul"))
        rep.append({"nb": nb, "arm": arm, "deterministic_fields_equal": same,
                    "wall_p2_over_p1": (r["wall"] / r1["wall"]) if r.get("wall") and r1.get("wall") else None})
    out["replay"] = rep

    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1, default=str)

    # ---- Print.
    print(f"measured seeds: {seeds}; sizes: {nbs}")
    print("Arm 2 headline config per nb (pilot argmin):", chosen)
    print("\nnb | arm | status | total (LA + F_q muls) | wall s | total/rho_model | total/walk | wall/walk | improves-over-walk")
    for nb in nbs:
        v = out["verdicts"][str(nb)]
        print(f"-- nb={nb}  rho_model={v['rho_model_median']}  rho_measured_mul={v['rho_measured_median']}")
        for label in ("walk", "arm1", "arm2"):
            e = v.get(label, {})
            if e.get("status") != "ok":
                print(f"   {label:5} {e.get('config','')}: {e.get('status')}")
                continue
            print(f"   {label:5} {e['config']}: total={e['total_median']:.3e} (LA {e['la_median']:.2e}, Fq {e['icmul_median']:.2e}) "
                  f"wall={e['wall_median']:.2f}s total/rho={e.get('total_over_rho_model_median', float('nan')):.2f} "
                  f"total/walk={e.get('total_over_walk_median', float('nan')):.2f} wall/walk={e.get('wall_over_walk_median', float('nan')):.2f} "
                  f"improves={e.get('improves_over_walk')}")
    print("\nD3 (Arm 2 beats model rho at nb=44):", out["D3"])
    print("D4 (Arm 2 slope vs log q):", out["D4"])
    bad = {k: v for k, v in out["cells"].items() if v["status"] != "ok"}
    print("cells not ok:", bad)
    print("replay:", [x for x in out["replay"]][:12])


if __name__ == "__main__":
    sys.exit(main())
