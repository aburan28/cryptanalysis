#!/usr/bin/env python3
"""Summary and decision rules of the study hec-explicitadd-20261208 (PREREG.md, same directory). Standard library only.

  explicitadd_summary.py measured DIR [--json OUT] [--md OUT] [--as-frozen] [--test-seeds a,b,c]

`measured`: the identity gate E0 per (nb, seed, family) pair, the run Gate, the decision rules H1-H5 and the predictions P1-P7 of the
PREREG, medians over the seeds in use per nb. Nothing here chooses anything after the data except what the PREREG fixes in advance.
The harness check on the pilot seed uses `--test-seeds <pilot seed>` (one seed: the 'seeds both lower' counts read n/1 there).
Arms: <family>_ea0 (--restart-comb 8 --fast-places) and <family>_ea1 (the same plus --explicit-add); rhop and rhopa are the rho models.
[pcc:unverified]
"""
import argparse, csv, json, math, os, random, statistics, sys

MASTER = 0x50102F6B9EEFE1ED
FROZEN_SEEDS = [1643126333, 1602744998, 1116207130]   # measured i = 1..3
SPARE_SEEDS = [4185237885, 1927200262, 3414707118]    # measured i = 4..6 (no-instance replacements, in this order)
PILOT_SEEDS = [91964091, 820884747, 2062821381]       # pilot i = 1..3
NBS = (40, 44, 48, 52)
WALK_NBS = (40, 44)
FAMILIES = ("f14", "f2", "walk")
W_SENS = (8, 32)
REL_CHARGE = 200
NO_INSTANCE_MSG = "no hyperelliptic Jacobi-sum instance"
MODELS = ("rhop", "rhopa")
# E0 drops (PREREG Gate 2): timings, the software block, the derived `index_calculus_in_additions`, the flag's own echo
# (explicit_add) and its fallback tally (explicit_fallbacks), fast_places (equal, true in both arms, dropped per PREREG), and
# every field-operation block the lever changes (the group law is counted in field_ops.relations and field_ops.index_calculus,
# the setup calibration in field_ops.c_j, and both feed replay). Group operations, relations.total, the linear_algebra block
# (bar its seconds), group and instance must be equal.
DROP = {"index_calculus_in_additions", "software", "fast_places", "explicit_add", "explicit_fallbacks"}
FO_DROP = ("factor_base", "index_calculus", "relations", "replay", "c_j")


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def _get(d, ks):
    for k in ks:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def load(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


def parse_arm(arm):
    """('f14'|'f2'|'walk', 0|1) or (arm, None) for a model."""
    for fam in FAMILIES:
        if arm.startswith(fam + "_ea"):
            return fam, int(arm[len(fam) + 3:])
    return arm, None


def _strip(o):
    if isinstance(o, dict):
        return {k: _strip(v) for k, v in o.items()
                if not (k in DROP or k == "seconds" or k.startswith("seconds_") or k.endswith("_seconds")
                        or (k == "predicted" and isinstance(v, str)))}   # PREREG Gate 2: plan.predicted.predicted is a formatted timing
    if isinstance(o, list):
        return [_strip(v) for v in o]
    return o


def strip(d):
    r = _strip(d)
    fo = r.get("field_ops") if isinstance(r, dict) else None
    if isinstance(fo, dict):
        for k in FO_DROP:
            fo.pop(k, None)
    return r


def diff_paths(a, b, path=""):
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k} (one side only)")
            else:
                out += diff_paths(a[k], b[k], f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            out += diff_paths(x, y, f"{path}[{i}]")
    elif a != b:
        out.append(path)
    return out


def extract(arm, d):
    g = lambda *ks: _get(d, ks)
    fam, k = parse_arm(arm)
    q = g("shape", "q")
    r = {"fam": fam, "k": k, "n": g("group", "n"), "planted": g("instance", "planted_k"),
         "q": float(q) if q is not None else None, "threads": g("relations", "walk_threads")}
    if k is None:   # rho model
        ops = g("rho", "prediction", "expected_group_ops")
        cj, cji = g("field_ops", "c_j", "add_mul"), g("field_ops", "c_j", "add_inv")
        r["model_total"] = ops * cj if ops is not None and cj else None
        r["model_wall"] = g("rho", "prediction", "predicted_seconds")
        r["model_inv"] = ops * cji if ops is not None and cji is not None else None
        r["model_ops"], r["cj"], r["cji"] = ops, cj, cji
        r["verified"] = bool(g("status") == "predicted" and ops and ops > 0 and cj and cj > 0)
        r["class_ok"] = (arm == "rhop") or bool(g("rho", "prediction", "class_size") == 14.0)
        return r
    la, icm = g("linear_algebra", "stats", "mulmods"), g("field_ops", "index_calculus", "mul")
    icinv = g("field_ops", "index_calculus", "inv")
    fb, rel, lar = g("factor_base", "seconds"), g("relations", "seconds"), g("linear_algebra", "seconds")
    e2e = d.get("seconds_total") if isinstance(d, dict) else None
    rels = g("relations", "total")
    dec = fam in ("f14", "f2")
    wall = fb + rel + lar if None not in (fb, rel, lar) else None
    r.update({
        "verified": bool(g("index_calculus", "verified") and g("index_calculus", "matches_planted")),
        "total": la + icm if None not in (la, icm) else None,
        "wall": wall, "e2e": e2e, "outside": e2e - wall if None not in (e2e, wall) else None,
        "icinv": icinv, "relations": rels, "rel_charge": REL_CHARGE * rels if dec and rels is not None else 0,
        "fbmul": g("field_ops", "factor_base", "mul"), "fbinv": g("field_ops", "factor_base", "inv"),
        "relops": g("relations", "group_ops"), "relmul": g("field_ops", "relations", "mul"), "relinv": g("field_ops", "relations", "inv"),
        "rel_s": rel, "fb_s": fb, "la_s": lar,
        "spa": g("field_ops", "c_j", "seconds_per_add"), "restart_comb": g("relations", "restart_comb"),
        "fast_places": g("relations", "fast_places"),
        "explicit_add": g("relations", "explicit_add"), "explicit_fallbacks": g("relations", "explicit_fallbacks"),
        "recovered": g("index_calculus", "recovered"), "columns": g("linear_algebra", "stats", "columns_in"),
    })
    fo, f14 = g("decomposition", "fold_order"), g("decomposition", "fold14")
    if fam == "f14":
        r["fold_ok"] = bool(fo == 14 and isinstance(f14, dict) and f14.get("order") == 14)
    elif fam == "f2":
        r["fold_ok"] = bool(fo == 2 and f14 is None)
    else:
        r["fold_ok"] = True
    r["raw"] = strip(d)
    return r


def read_dir(path):
    runs = {}   # (pass, nb, seed, arm) -> dict
    with open(os.path.join(path, "runs.tsv")) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (int(row["pass"]), int(row["nb"]), int(row["seed"]), row["arm"])
            code = int(row["exit"])
            jpath = row["json"]
            if not os.path.exists(jpath):
                jpath = os.path.join(path, os.path.basename(jpath))
            js = load(jpath) if code == 0 else None
            rec = {"exit": code, "wall_clock": float(row["wall_s"]),
                   "status": "not_measured" if code == 124 else ("failed_run" if js is None else "ok")}
            if code not in (0, 124):
                try:
                    with open(jpath + ".err") as ef:
                        rec["no_instance"] = NO_INSTANCE_MSG in ef.read()
                except Exception:
                    rec["no_instance"] = False
            if js is not None:
                rec.update(extract(row["arm"], js))
            runs[key] = rec
    return runs


def boot_slope(points_by_nb, B=2000):
    def slope(pts):
        xs = [math.log(q) for q, t in pts]
        ys = [math.log(t) for q, t in pts]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        sxx = sum((x - mx) ** 2 for x in xs)
        return None if sxx == 0 else sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    allpts = [p for v in points_by_nb.values() for p in v]
    if len(allpts) < 3 or len({round(math.log(q), 9) for q, _ in allpts}) < 3:
        return None
    rng = random.Random(MASTER)
    est, sims = slope(allpts), []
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


def outcome(tl, wl):
    return "both lower" if tl and wl else ("mixed (total only)" if tl else ("mixed (time only)" if wl else "neither"))


def measured_mode(a):
    runs = read_dir(a.dir)
    fixed = [int(x) for x in a.test_seeds.split(",")] if a.test_seeds else FROZEN_SEEDS
    arms_fam = {fam: (f"{fam}_ea0", f"{fam}_ea1") for fam in FAMILIES}
    all_arms = [x for v in arms_fam.values() for x in v] + list(MODELS)
    gate_fail = []

    def ok(nb, s, arm, p=1):
        r = runs.get((p, nb, s, arm))
        return r if r and r["status"] == "ok" else None

    def no_instance(nb, s):
        rs = [runs.get((1, nb, s, x)) for x in all_arms if (1, nb, s, x) in runs]
        return bool(rs) and all(r["status"] == "failed_run" and r.get("no_instance") for r in rs)

    seeds_by_nb, dropped = {}, []
    for nb in NBS:
        use, spare = [], list(SPARE_SEEDS)
        for s in fixed:
            if no_instance(nb, s) and not a.as_frozen and spare and not a.test_seeds:
                dropped.append({"nb": nb, "seed": s})
                use.append(spare.pop(0))
            else:
                use.append(s)
        seeds_by_nb[nb] = use

    def arm_ok(nb, s, arm):
        """The run Gate (PREREG Gate 1)."""
        r = ok(nb, s, arm)
        if r is None:
            return None
        if not r["verified"] or (r["k"] is not None and r["threads"] not in (1, None)):
            return None
        if r["k"] is not None and (not r["fold_ok"] or r["restart_comb"] != 8
                                   or not bool(r["fast_places"]) or bool(r["explicit_add"]) != bool(r["k"])):
            return None
        if r["k"] is None and not r["class_ok"]:
            return None
        return r

    # --- E0 per pair, and cell consistency
    e0 = {}
    for nb in NBS:
        for fam in FAMILIES:
            if fam == "walk" and nb not in WALK_NBS:
                continue
            for s in seeds_by_nb[nb]:
                x, y = arm_ok(nb, s, arms_fam[fam][0]), arm_ok(nb, s, arms_fam[fam][1])
                if x is None or y is None:
                    e0[(nb, fam, s)] = {"status": "missing"}
                    continue
                d = diff_paths(x["raw"], y["raw"])
                e0[(nb, fam, s)] = {"status": "ok" if not d else "FAILED", "differing": d[:20]}
        for s in seeds_by_nb[nb]:
            ns = {(r["n"], r["planted"]) for arm in all_arms if (r := ok(nb, s, arm))}
            if len(ns) > 1:
                gate_fail.append({"nb": nb, "seed": s, "why": "group.n or planted_k differ between arms"})

    def vals(nb, arm, key):
        return [arm_ok(nb, s, arm)[key] if arm_ok(nb, s, arm) else None for s in seeds_by_nb[nb]]

    def sens(nb, arm, w):
        out = []
        for s in seeds_by_nb[nb]:
            r = arm_ok(nb, s, arm)
            out.append(None if r is None else r["total"] + w * r["icinv"] + r["rel_charge"])
        return out

    def msens(nb, model, w):
        out = []
        for s in seeds_by_nb[nb]:
            r = arm_ok(nb, s, model)
            out.append(None if r is None or r["model_ops"] is None else r["model_ops"] * (r["cj"] + w * r["cji"]))
        return out

    def improves(nb, xarm, yarm):
        """x improves on y (PREREG H1): total AND end-to-end seconds lower in the median and in >= 2 of 3 seeds (a seed counts when both are
        lower in it); robust when S_8 and S_32 medians are lower too. The registered wall is reported, not part of the rule."""
        tx, ty, ex, ey = vals(nb, xarm, "total"), vals(nb, yarm, "total"), vals(nb, xarm, "e2e"), vals(nb, yarm, "e2e")
        wx, wy = vals(nb, xarm, "wall"), vals(nb, yarm, "wall")
        if None in tx + ty + ex + ey + wx + wy or len(tx) < 1:
            return {"status": "missing"}
        both = [(a1 < b1 and c1 < d1) for a1, b1, c1, d1 in zip(tx, ty, ex, ey)]
        tl, el = med(tx) < med(ty), med(ex) < med(ey)
        need = 2 if len(tx) >= 3 else len(tx)
        robust = all(med(sens(nb, xarm, w)) < med(sens(nb, yarm, w)) for w in W_SENS)
        return {"status": "ok", "total_ratio": med(tx) / med(ty), "e2e_ratio": med(ex) / med(ey), "wall_ratio": med(wx) / med(wy),
                "per_seed_total": [a1 / b1 for a1, b1 in zip(tx, ty)], "per_seed_e2e": [c1 / d1 for c1, d1 in zip(ex, ey)],
                "per_seed_wall": [c1 / d1 for c1, d1 in zip(wx, wy)],
                "S8_ratio": med(sens(nb, xarm, 8)) / med(sens(nb, yarm, 8)), "S32_ratio": med(sens(nb, xarm, 32)) / med(sens(nb, yarm, 32)),
                "seeds_both_lower": sum(both), "median_total_lower": tl, "median_e2e_lower": el,
                "improves": bool(tl and el and sum(both) >= need), "robust": bool(tl and el and sum(both) >= need and robust)}

    def vs_model(nb, arm, model):
        t, e, w_ = med(vals(nb, arm, "total")), med(vals(nb, arm, "e2e")), med(vals(nb, arm, "wall"))
        mt, mw = med(vals(nb, model, "model_total")), med(vals(nb, model, "model_wall"))
        if None in (t, e, w_, mt, mw):
            return {"status": "missing"}
        tl, el = t < mt, e < mw
        rob = all(med(sens(nb, arm, w)) < med(msens(nb, model, w)) for w in W_SENS)
        return {"status": "ok", "total_over_model": t / mt, "e2e_over_model": e / mw, "wall_over_model": w_ / mw,
                "S8_over_model": med(sens(nb, arm, 8)) / med(msens(nb, model, 8)), "S32_over_model": med(sens(nb, arm, 32)) / med(msens(nb, model, 32)),
                "outcome": outcome(tl, el), "robust": bool(tl and el and rob),
                "per_seed_total": [x / y for x, y in zip(vals(nb, arm, "total"), vals(nb, model, "model_total"))],
                "per_seed_e2e": [x / y for x, y in zip(vals(nb, arm, "e2e"), vals(nb, model, "model_wall"))]}

    res = {"study": "hec-explicitadd-20261208", "seeds_by_nb": {str(k): v for k, v in seeds_by_nb.items()},
           "dropped_no_instance": dropped, "gate_failures": gate_fail, "as_frozen": bool(a.as_frozen), "nbs": list(NBS)}
    res["e0"] = {f"{nb}|{fam}|{s}": v for (nb, fam, s), v in e0.items()}
    res["e0_all_hold"] = all(v["status"] == "ok" for v in e0.values()) and bool(e0)
    res["e0_failed"] = [k for k, v in res["e0"].items() if v["status"] == "FAILED"]
    res["e0_missing"] = [k for k, v in res["e0"].items() if v["status"] == "missing"]

    res["H1"], res["H2"], res["H3"], res["H5"] = {}, {}, {}, {}
    for nb in NBS:
        for fam in FAMILIES:
            if fam == "walk" and nb not in WALK_NBS:
                continue
            off, on = arms_fam[fam]
            e0ok = all(e0[(nb, fam, s)]["status"] == "ok" for s in seeds_by_nb[nb])
            h = improves(nb, on, off)
            h["e0_all_seeds"] = e0ok
            h["claim"] = bool(e0ok and h.get("robust"))
            res["H1"][f"{nb}|{fam}"] = h
            ratios = {}
            for key in ("fbmul", "fbinv", "relops", "relmul", "relinv", "rel_s", "outside", "wall", "e2e", "total"):
                xs, ys = vals(nb, on, key), vals(nb, off, key)
                ratios[key] = med([x / y for x, y in zip(xs, ys) if x is not None and y not in (None, 0)])
            ratios["outside_share_of_e2e_off"] = med([r["outside"] / r["e2e"] for s in seeds_by_nb[nb] if (r := arm_ok(nb, s, off))])
            ratios["outside_share_of_e2e_on"] = med([r["outside"] / r["e2e"] for s in seeds_by_nb[nb] if (r := arm_ok(nb, s, on))])
            ratios["fb_inv_share_of_inv_off"] = med([r["fbinv"] / r["icinv"] for s in seeds_by_nb[nb] if (r := arm_ok(nb, s, off)) and r["icinv"]])
            res["H5"][f"{nb}|{fam}"] = ratios
        if nb in WALK_NBS:
            res["H2"][str(nb)] = {"f14_ea1_vs_walk_ea0": improves(nb, arms_fam["f14"][1], "walk_ea0"),
                                  "f14_ea1_vs_walk_ea1": improves(nb, arms_fam["f14"][1], arms_fam["walk"][1]),
                                  "f14_ea0_vs_walk_ea0": improves(nb, "f14_ea0", "walk_ea0")}
        for fam in ("f14", "f2"):
            for arm in arms_fam[fam]:
                for m in MODELS:
                    res["H3"][f"{nb}|{arm}|{m}"] = vs_model(nb, arm, m)

    res["H4"] = {}
    for arm in (*arms_fam["f14"], *arms_fam["f2"], *MODELS):
        for key, mkey in (("total", "model_total"), ("e2e", "model_wall")):
            kk = mkey if arm in MODELS else key
            pbn = {}
            for nb in NBS:
                pts = []
                for s in seeds_by_nb[nb]:
                    r = arm_ok(nb, s, arm)
                    if r and r["q"] and r.get(kk):
                        pts.append((r["q"], r[kk]))
                if pts:
                    pbn[nb] = pts
            res["H4"][f"{arm}|{key}"] = boot_slope(pbn)

    def ratio52(key, nb=52):
        on, off = arms_fam["f14"][1], arms_fam["f14"][0]
        xs, ys = vals(nb, on, key), vals(nb, off, key)
        return med([x / y for x, y in zip(xs, ys) if x is not None and y]) if any(x is not None for x in xs) else None

    def s_ratio52(w):
        on, off = arms_fam["f14"][1], arms_fam["f14"][0]
        a1, b1 = med(sens(52, on, w)), med(sens(52, off, w))
        return a1 / b1 if a1 is not None and b1 else None

    def fallback_rate52(nb=52):
        on = arms_fam["f14"][1]
        vs = []
        for s in seeds_by_nb[nb]:
            r = arm_ok(nb, s, on)
            if r and r.get("relops") and r.get("explicit_fallbacks") is not None:
                vs.append(r["explicit_fallbacks"] / r["relops"])
        return med(vs)
    res["predictions"] = {
        "P1_every_pair_passes_E0": res["e0_all_hold"],
        "P2_ic_inv_ratio_nb52": {"value": ratio52("icinv"), "range": [0.20, 0.45]},
        "P3_rel_mul_ratio_nb52": {"value": ratio52("relmul"), "range": [0.80, 0.95]},
        "P4_total_ratio_nb52": {"value": ratio52("total"), "range": [0.88, 0.99]},
        "P5_S32_ratio_nb52": {"value": s_ratio52(32), "range": [0.55, 0.90]},
        "P6_e2e_ratio_nb52": {"value": ratio52("e2e"), "range": [0.70, 0.95]},
        "P7_fallback_rate_nb52": {"value": fallback_rate52(), "bound": 0.05},
    }
    for k, v in res["predictions"].items():
        if isinstance(v, dict) and v.get("value") is not None:
            v["holds"] = (v["range"][0] <= v["value"] <= v["range"][1]) if "range" in v else v["value"] <= v["bound"]
    keys = ("total", "e2e", "wall", "outside", "icinv", "relops", "relmul", "relinv", "rel_s", "explicit_fallbacks")
    res["medians"] = {f"{nb}|{arm}": {k: med(vals(nb, arm, k)) for k in keys}
                      for nb in NBS for arm in (*arms_fam["f14"], *arms_fam["f2"], *arms_fam["walk"]) if any(v is not None for v in vals(nb, arm, "total"))}
    res["models"] = {f"{nb}|{m}": {"total": med(vals(nb, m, "model_total")), "wall": med(vals(nb, m, "model_wall"))} for nb in NBS for m in MODELS}
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)
    md = tables(res)
    if a.md:
        open(a.md, "w").write(md)
    print(md)


def fmt(x, p=3):
    return "-" if x is None else (f"{x:.{p}f}" if abs(x) < 1000 else f"{x:.3g}")


def tables(res):
    o = [f"## hec-explicitadd-20261208: seeds in use {res['seeds_by_nb']}, E0 holds in every pair: {res['e0_all_hold']}",
         f"E0 failed: {res['e0_failed'] or 'none'}; E0 missing: {res['e0_missing'] or 'none'}; run-gate failures: {res['gate_failures'] or 'none'}; dropped no-instance pairs: {res['dropped_no_instance'] or 'none'}\n",
         "### H1: explicit add on / off, same family (ratios of medians; per-seed ratios beside; the registered wall is reported, not part of the rule)",
         "| nb | family | total on/off | end-to-end s on/off | registered wall on/off | per-seed total | per-seed end-to-end | S8 | S32 | seeds both lower | improves | robust | E0 | claim |",
         "|---:|:--|---:|---:|---:|:--|:--|---:|---:|---:|:--|:--|:--|:--|"]
    for k, h in res["H1"].items():
        nb, fam = k.split("|")
        if h.get("status") != "ok":
            o.append(f"| {nb} | {fam} | missing | | | | | | | | | | | |")
            continue
        o.append(f"| {nb} | {fam} | {fmt(h['total_ratio'])} | {fmt(h['e2e_ratio'])} | {fmt(h['wall_ratio'])} | {', '.join(fmt(x) for x in h['per_seed_total'])} | "
                 f"{', '.join(fmt(x) for x in h['per_seed_e2e'])} | {fmt(h['S8_ratio'])} | {fmt(h['S32_ratio'])} | {h['seeds_both_lower']} | {h['improves']} | {h['robust']} | {h['e0_all_seeds']} | {h['claim']} |")
    o += ["\n### H5: where the saving comes from (median of per-seed on/off ratios; shares of the off arm)",
          "| nb | family | FB products | FB inversions | relation products | relation seconds | outside-wall seconds | wall | end-to-end | total | outside share of end-to-end (off) | (on) | FB share of inversions (off) |",
          "|---:|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k, r in res["H5"].items():
        nb, fam = k.split("|")
        o.append(f"| {nb} | {fam} | " + " | ".join(fmt(r[x]) for x in ("fbmul", "fbinv", "relmul", "rel_s", "outside", "wall", "e2e", "total", "outside_share_of_e2e_off", "outside_share_of_e2e_on", "fb_inv_share_of_inv_off")) + " |")
    o += ["\n### H2: order-14 fold against the walk (nb <= 44)",
          "| nb | comparison | total ratio | end-to-end ratio | seeds both lower | improves | robust |", "|---:|:--|---:|---:|---:|:--|:--|"]
    for nb, d in res["H2"].items():
        for name, h in d.items():
            if h.get("status") == "ok":
                o.append(f"| {nb} | {name} | {fmt(h['total_ratio'])} | {fmt(h['e2e_ratio'])} | {h['seeds_both_lower']} | {h['improves']} | {h['robust']} |")
    o += ["\n### H3: distance to the matched rho models (ratios of medians; the model's time is its own `predicted_seconds`)",
          "| nb | arm | model | total/model | S8/model | S32/model | end-to-end/model | registered wall/model | outcome | robust | per-seed total | per-seed end-to-end |",
          "|---:|:--|:--|---:|---:|---:|---:|---:|:--|:--|:--|:--|"]
    for k, v in res["H3"].items():
        nb, arm, m = k.split("|")
        if v.get("status") == "ok":
            o.append(f"| {nb} | {arm} | {m} | {fmt(v['total_over_model'])} | {fmt(v['S8_over_model'])} | {fmt(v['S32_over_model'])} | {fmt(v['e2e_over_model'])} | {fmt(v['wall_over_model'])} | "
                     f"{v['outcome']} | {v['robust']} | {', '.join(fmt(x) for x in v['per_seed_total'])} | {', '.join(fmt(x) for x in v['per_seed_e2e'])} |")
    o += ["\n### H4: log-log slopes against log q (95 % seed-bootstrap interval)", "| arm | metric | slope | low | high | points |", "|:--|:--|---:|---:|---:|---:|"]
    for k, s in res["H4"].items():
        arm, key = k.split("|")
        o.append(f"| {arm} | {key} | " + (f"{s['slope']:.3f} | {fmt(s.get('lo'))} | {fmt(s.get('hi'))} | {s['n_points']} |" if s else "- | - | - | - |"))
    o += ["\n### Predictions (not blind; reported, none is a decision rule)", "| prediction | value | registered | holds |", "|:--|---:|:--|:--|"]
    for k, v in res["predictions"].items():
        if isinstance(v, dict):
            o.append(f"| {k} | {fmt(v.get('value'), 4)} | {v.get('range') or ('<= ' + str(v.get('bound')))} | {v.get('holds')} |")
        else:
            o.append(f"| {k} | {v} | all pairs | {v} |")
    return "\n".join(o) + "\n"


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    m = sub.add_parser("measured")
    m.add_argument("dir")
    m.add_argument("--json"); m.add_argument("--md")
    m.add_argument("--as-frozen", action="store_true", help="apply the Gate literally to the three manifest seeds (no replacement)")
    m.add_argument("--test-seeds", help="comma list that replaces the manifest seeds: for the harness check on the pilot seed and for non-study data only")
    a = ap.parse_args()
    measured_mode(a)


if __name__ == "__main__":
    main()
