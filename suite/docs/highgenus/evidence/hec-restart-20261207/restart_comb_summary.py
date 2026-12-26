#!/usr/bin/env python3
"""Summary and decision rules of the study hec-restart-20261207 (PREREG.md, same directory). Standard library only.

  restart_comb_summary.py pilot DIR [--json OUT]                    prints the window W chosen by the pilot rule
  restart_comb_summary.py measured DIR --window W [--pilot DIR] [--json OUT] [--md OUT] [--as-frozen] [--test-seeds a,b,c]

`pilot`: for w in the pilot grid, the sum over NB 40, 48, 52 of relations.group_ops of the f14 arm (a deterministic count) on the
first pilot seed that has a finished run at that NB; W = the w >= 2 with the smallest sum (ties: the smaller w). Wall is shown, never used.
`measured`: the identity gate E0 per (nb, seed, family) pair, the Gate, the decision rules H1-H5 and predictions P1-P5 of the PREREG,
medians over the seeds in use per nb. Nothing here chooses anything after the data except what the PREREG fixes in advance.
[pcc:unverified]
"""
import argparse, csv, json, math, os, random, statistics, sys

MASTER = 0xD968D16D50670682
FROZEN_SEEDS = [1481574727, 3853519789, 2939532753]   # measured i = 1..3
SPARE_SEEDS = [2502019268, 3478586356, 1483313707]    # measured i = 4..6 (no-instance replacements, in this order)
PILOT_SEEDS = [964465301, 965511587, 1742937189]      # pilot i = 1..3
PILOT_NBS = (40, 48, 52)
PILOT_GRID = (0, 2, 3, 4, 5, 6, 8)
NBS = (40, 44, 48, 52)
WALK_NBS = (40, 44)
FAMILIES = ("f14", "f2", "walk")
HEAD_NBS = (48, 52)
W_SENS = (8, 32)
REL_CHARGE = 200
NO_INSTANCE_MSG = "no hyperelliptic Jacobi-sum instance"
MODELS = ("rhop", "rhopa")
DROP = {"restart_comb", "group_ops", "walk_group_ops", "setup_group_ops", "collection_group_ops", "replay_group_ops",
        "index_calculus_in_additions", "field_ops", "software"}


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
    """('f14'|'f2'|'walk', k) or (arm, None) for a model."""
    for fam in FAMILIES:
        if arm.startswith(fam + "_w"):
            return fam, int(arm[len(fam) + 2:])
    return arm, None


def strip(o):
    if isinstance(o, dict):
        # Amendment 1 of PREREG.md: a string-valued key "predicted" (plan.predicted.predicted, human_seconds of the run's own timing) is dropped too.
        return {k: strip(v) for k, v in o.items()
                if not (k in DROP or k == "seconds" or k.startswith("seconds_") or k.endswith("_seconds")
                        or (k == "predicted" and isinstance(v, str)))}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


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
    rels = g("relations", "total")
    dec = fam in ("f14", "f2")
    r.update({
        "verified": bool(g("index_calculus", "verified") and g("index_calculus", "matches_planted")),
        "total": la + icm if None not in (la, icm) else None,
        "wall": fb + rel + lar if None not in (fb, rel, lar) else None,
        "icinv": icinv, "relations": rels, "rel_charge": REL_CHARGE * rels if dec and rels is not None else 0,
        "relops": g("relations", "group_ops"), "relmul": g("field_ops", "relations", "mul"), "relinv": g("field_ops", "relations", "inv"),
        "rel_s": rel, "fb_s": fb, "la_s": lar, "setup_ops": g("relations", "walk", "setup_group_ops"),
        "spa": g("field_ops", "c_j", "seconds_per_add"), "restart_comb": g("relations", "restart_comb"),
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


# ------------------------------------------------------------------ pilot
def pilot_mode(a):
    runs = read_dir(a.dir)
    res = {"grid": list(PILOT_GRID), "nbs": list(PILOT_NBS), "rows": {}, "seed_for_nb": {}}
    for nb in PILOT_NBS:
        for s in PILOT_SEEDS:
            if any(k[0] == 1 and k[1] == nb and k[2] == s and r["status"] == "ok" for k, r in runs.items()):
                res["seed_for_nb"][str(nb)] = s
                break
    for w in PILOT_GRID:
        row = {}
        for nb in PILOT_NBS:
            s = res["seed_for_nb"].get(str(nb))
            r = runs.get((1, nb, s, f"f14_w{w}")) if s is not None else None
            if r and r["status"] == "ok" and r["verified"] and r["fold_ok"] and r["restart_comb"] == w:
                row[str(nb)] = {"relops": r["relops"], "wall": r["wall"], "rel_s": r["rel_s"], "setup_ops": r["setup_ops"]}
        res["rows"][str(w)] = row
    # the same relations at every w (E0 against w = 0, informational)
    res["e0_vs_w0"] = {}
    for w in PILOT_GRID[1:]:
        bad = []
        for nb in PILOT_NBS:
            s = res["seed_for_nb"].get(str(nb))
            x, y = runs.get((1, nb, s, "f14_w0")), runs.get((1, nb, s, f"f14_w{w}"))
            if x and y and x["status"] == "ok" and y["status"] == "ok" and diff_paths(x["raw"], y["raw"]):
                bad.append(nb)
        res["e0_vs_w0"][str(w)] = bad
    cand = {w: sum(res["rows"][str(w)][str(nb)]["relops"] for nb in PILOT_NBS)
            for w in PILOT_GRID if w >= 2 and all(str(nb) in res["rows"][str(w)] for nb in PILOT_NBS)}
    res["sum_relops_by_w"] = {str(w): v for w, v in cand.items()}
    res["W"] = min(cand, key=lambda w: (cand[w], w)) if cand else None
    print(json.dumps(res, indent=1))
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)
    print(f"\nPILOT RULE: W = {res['W']}", file=sys.stderr)


# ------------------------------------------------------------------ measured
def outcome(tl, wl):
    return "both lower" if tl and wl else ("mixed (total only)" if tl else ("mixed (wall only)" if wl else "neither"))


def measured_mode(a):
    runs = read_dir(a.dir)
    W = a.window
    fixed = [int(x) for x in a.test_seeds.split(",")] if a.test_seeds else FROZEN_SEEDS
    arms_fam = {fam: (f"{fam}_w0", f"{fam}_w{W}") for fam in FAMILIES}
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
            if no_instance(nb, s) and not a.as_frozen and spare:
                dropped.append({"nb": nb, "seed": s})
                use.append(spare.pop(0))
            else:
                use.append(s)
        seeds_by_nb[nb] = use

    def arm_ok(nb, s, arm):
        r = ok(nb, s, arm)
        if r is None:
            return None
        if not r["verified"] or r["threads"] not in (1, None) and r["k"] is not None:
            return None
        if r["k"] is not None and (not r["fold_ok"] or r["restart_comb"] != r["k"]):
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

    def lower_pairs(xs, ys):
        flags = [(x < y) if x is not None and y is not None else None for x, y in zip(xs, ys)]
        return flags

    def improves(nb, xarm, yarm):
        """x improves on y: total and wall lower in the median and in >= 2 of 3 seeds (a seed counts when both are lower in it)."""
        tx, ty, wx, wy = vals(nb, xarm, "total"), vals(nb, yarm, "total"), vals(nb, xarm, "wall"), vals(nb, yarm, "wall")
        if None in tx + ty + wx + wy or len(tx) < 3:
            return {"status": "missing"}
        both = [(a1 < b1 and c1 < d1) for a1, b1, c1, d1 in zip(tx, ty, wx, wy)]
        tl, wl = med(tx) < med(ty), med(wx) < med(wy)
        robust = all(med(sens(nb, xarm, w)) < med(sens(nb, yarm, w)) for w in W_SENS)
        return {"status": "ok", "total_ratio": med(tx) / med(ty), "wall_ratio": med(wx) / med(wy),
                "per_seed_total": [a1 / b1 for a1, b1 in zip(tx, ty)], "per_seed_wall": [c1 / d1 for c1, d1 in zip(wx, wy)],
                "S8_ratio": med(sens(nb, xarm, 8)) / med(sens(nb, yarm, 8)), "S32_ratio": med(sens(nb, xarm, 32)) / med(sens(nb, yarm, 32)),
                "seeds_both_lower": sum(both), "median_total_lower": tl, "median_wall_lower": wl,
                "improves": bool(tl and wl and sum(both) >= 2), "robust": bool(tl and wl and sum(both) >= 2 and robust)}

    def vs_model(nb, arm, model):
        t, w_ = med(vals(nb, arm, "total")), med(vals(nb, arm, "wall"))
        mt, mw = med(vals(nb, model, "model_total")), med(vals(nb, model, "model_wall"))
        if None in (t, w_, mt, mw):
            return {"status": "missing"}
        tl, wl = t < mt, w_ < mw
        rob = all(med(sens(nb, arm, w)) < med(msens(nb, model, w)) for w in W_SENS)
        return {"status": "ok", "total_over_model": t / mt, "wall_over_model": w_ / mw, "outcome": outcome(tl, wl),
                "robust": bool(tl and wl and rob),
                "per_seed_total": [x / y for x, y in zip(vals(nb, arm, "total"), vals(nb, model, "model_total"))],
                "per_seed_wall": [x / y for x, y in zip(vals(nb, arm, "wall"), vals(nb, model, "model_wall"))]}

    res = {"study": "hec-restart-20261207", "window": W, "seeds_by_nb": {str(k): v for k, v in seeds_by_nb.items()},
           "dropped_no_instance": dropped, "gate_failures": gate_fail, "as_frozen": bool(a.as_frozen), "nbs": list(NBS)}
    res["e0"] = {f"{nb}|{fam}|{s}": v for (nb, fam, s), v in e0.items()}
    res["e0_all_hold"] = all(v["status"] == "ok" for v in e0.values()) and bool(e0)
    res["e0_failed"] = [k for k, v in res["e0"].items() if v["status"] == "FAILED"]
    res["e0_missing"] = [k for k, v in res["e0"].items() if v["status"] == "missing"]

    # --- H1: comb vs old restart, per family and nb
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
            # H5 descriptive
            ratios = {}
            for key in ("relops", "relmul", "relinv", "rel_s", "setup_ops", "wall", "total"):
                xs, ys = vals(nb, on, key), vals(nb, off, key)
                ratios[key] = med([x / y for x, y in zip(xs, ys) if x is not None and y not in (None, 0)])
            share = [r["spa"] * r["relops"] / r["rel_s"] for s in seeds_by_nb[nb] if (r := arm_ok(nb, s, off)) and r["spa"] and r["rel_s"]]
            ratios["group_op_share_of_relation_wall_off"] = med(share)
            ratios["relation_share_of_wall_off"] = med([r["rel_s"] / r["wall"] for s in seeds_by_nb[nb] if (r := arm_ok(nb, s, off))])
            res["H5"][f"{nb}|{fam}"] = ratios
        # H2: f14 on vs walk (nb <= 44)
        if nb in WALK_NBS:
            res["H2"][str(nb)] = {"vs_walk_w0": improves(nb, arms_fam["f14"][1], "walk_w0"),
                                  "vs_walk_wW": improves(nb, arms_fam["f14"][1], arms_fam["walk"][1]),
                                  "f14_w0_vs_walk_w0": improves(nb, "f14_w0", "walk_w0")}
        # H3: distance to rho
        for fam in ("f14", "f2"):
            for arm in arms_fam[fam]:
                for m in MODELS:
                    res["H3"][f"{nb}|{arm}|{m}"] = vs_model(nb, arm, m)

    # --- H4 slopes
    res["H4"] = {}
    for arm in (*arms_fam["f14"], *arms_fam["f2"], *MODELS):
        for key, mkey in (("total", "model_total"), ("wall", "model_wall")):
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

    # --- predictions at nb 52, f14
    def ratio52(key):
        on, off = arms_fam["f14"][1], arms_fam["f14"][0]
        xs, ys = vals(52, on, key), vals(52, off, key)
        return med([x / y for x, y in zip(xs, ys) if x is not None and y]) if any(xs) else None
    p4 = None
    on52, off52 = arms_fam["f14"][1], arms_fam["f14"][0]
    v_on, v_off = res["H3"].get(f"52|{on52}|rhopa", {}), res["H3"].get(f"52|{off52}|rhopa", {})
    if v_on.get("status") == "ok" and v_off.get("status") == "ok":
        p4 = v_on["total_over_model"] / v_off["total_over_model"]
    res["predictions"] = {
        "P1_relops_ratio_nb52": {"value": ratio52("relops"), "range": [0.30, 0.45]},
        "P2_relmul_ratio_nb52": {"value": ratio52("relmul"), "range": [0.55, 0.75]},
        "P3_wall_ratio_nb52": {"value": ratio52("wall"), "range": [0.55, 0.80]},
        "P4_total_over_rhopa_change_nb52": {"value": p4, "bound": 0.85},
        "P5_every_pair_passes_E0": res["e0_all_hold"],
    }
    for k, v in res["predictions"].items():
        if isinstance(v, dict) and v.get("value") is not None:
            v["holds"] = (v["range"][0] <= v["value"] <= v["range"][1]) if "range" in v else v["value"] <= v["bound"]
    res["medians"] = {f"{nb}|{arm}": {k: med(vals(nb, arm, k)) for k in ("total", "wall", "relops", "relmul", "relinv", "rel_s", "setup_ops")}
                      for nb in NBS for arm in (*arms_fam["f14"], *arms_fam["f2"], *arms_fam["walk"]) if any(v is not None for v in vals(nb, arm, "total"))}
    res["models"] = {f"{nb}|{m}": {"total": med(vals(nb, m, "model_total")), "wall": med(vals(nb, m, "model_wall"))} for nb in NBS for m in MODELS}
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)
    md = tables(res, arms_fam)
    if a.md:
        open(a.md, "w").write(md)
    print(md)


def fmt(x, p=3):
    return "-" if x is None else (f"{x:.{p}f}" if abs(x) < 1000 else f"{x:.3g}")


def tables(res, arms_fam):
    o = [f"## hec-restart-20261207: comb window {res['window']}, seeds in use {res['seeds_by_nb']}, E0 holds in every pair: {res['e0_all_hold']}",
         f"E0 failed: {res['e0_failed'] or 'none'}; E0 missing: {res['e0_missing'] or 'none'}; run-gate failures: {res['gate_failures'] or 'none'}; dropped no-instance pairs: {res['dropped_no_instance'] or 'none'}\n",
         "### H1: comb on / comb off, same family (ratios of medians; per-seed total and wall ratios beside)",
         "| nb | family | total on/off | wall on/off | per-seed total | per-seed wall | S8 | S32 | seeds both lower | improves | robust | E0 | claim |",
         "|---:|:--|---:|---:|:--|:--|---:|---:|---:|:--|:--|:--|:--|"]
    for k, h in res["H1"].items():
        nb, fam = k.split("|")
        if h.get("status") != "ok":
            o.append(f"| {nb} | {fam} | missing | | | | | | | | | | |")
            continue
        o.append(f"| {nb} | {fam} | {fmt(h['total_ratio'])} | {fmt(h['wall_ratio'])} | {', '.join(fmt(x) for x in h['per_seed_total'])} | {', '.join(fmt(x) for x in h['per_seed_wall'])} | "
                 f"{fmt(h['S8_ratio'])} | {fmt(h['S32_ratio'])} | {h['seeds_both_lower']}/3 | {h['improves']} | {h['robust']} | {h['e0_all_seeds']} | {h['claim']} |")
    o += ["\n### H5: where the saving comes from (median of per-seed on/off ratios; shares of the comb-off arm)",
          "| nb | family | rel group ops | rel products | rel inversions | rel seconds | setup ops | wall | total | group-op share of relation wall | relation share of wall |",
          "|---:|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k, r in res["H5"].items():
        nb, fam = k.split("|")
        o.append(f"| {nb} | {fam} | " + " | ".join(fmt(r[x]) for x in ("relops", "relmul", "relinv", "rel_s", "setup_ops", "wall", "total", "group_op_share_of_relation_wall_off", "relation_share_of_wall_off")) + " |")
    o += ["\n### H2: order-14 fold with the comb against the walk (nb <= 44)",
          "| nb | comparison | total ratio | wall ratio | seeds both lower | improves | robust |", "|---:|:--|---:|---:|---:|:--|:--|"]
    for nb, d in res["H2"].items():
        for name, h in d.items():
            if h.get("status") == "ok":
                o.append(f"| {nb} | {name} | {fmt(h['total_ratio'])} | {fmt(h['wall_ratio'])} | {h['seeds_both_lower']}/3 | {h['improves']} | {h['robust']} |")
    o += ["\n### H3: distance to the matched rho models (ratios of medians; per-seed beside)",
          "| nb | arm | model | total/model | wall/model | outcome | robust | per-seed total | per-seed wall |", "|---:|:--|:--|---:|---:|:--|:--|:--|:--|"]
    for k, v in res["H3"].items():
        nb, arm, m = k.split("|")
        if v.get("status") == "ok":
            o.append(f"| {nb} | {arm} | {m} | {fmt(v['total_over_model'])} | {fmt(v['wall_over_model'])} | {v['outcome']} | {v['robust']} | "
                     f"{', '.join(fmt(x) for x in v['per_seed_total'])} | {', '.join(fmt(x) for x in v['per_seed_wall'])} |")
    o += ["\n### H4: log-log slopes against log q (95 % seed-bootstrap interval)", "| arm | metric | slope | low | high | points |", "|:--|:--|---:|---:|---:|---:|"]
    for k, s in res["H4"].items():
        arm, key = k.split("|")
        o.append(f"| {arm} | {key} | " + (f"{s['slope']:.3f} | {fmt(s.get('lo'))} | {fmt(s.get('hi'))} | {s['n_points']} |" if s else "- | - | - | - |"))
    o += ["\n### Predictions (not blind; reported, none is a decision rule)", "| prediction | value | registered | holds |", "|:--|---:|:--|:--|"]
    for k, v in res["predictions"].items():
        if isinstance(v, dict):
            o.append(f"| {k} | {fmt(v.get('value'))} | {v.get('range') or ('<= ' + str(v.get('bound')))} | {v.get('holds')} |")
        else:
            o.append(f"| {k} | {v} | all pairs | {v} |")
    return "\n".join(o) + "\n"


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("pilot")
    p.add_argument("dir"); p.add_argument("--json")
    m = sub.add_parser("measured")
    m.add_argument("dir"); m.add_argument("--window", type=int, required=True); m.add_argument("--pilot")
    m.add_argument("--json"); m.add_argument("--md")
    m.add_argument("--as-frozen", action="store_true", help="apply the Gate literally to the three manifest seeds (no replacement)")
    m.add_argument("--test-seeds", help="comma list that replaces the manifest seeds: for testing the script on non-study data only")
    a = ap.parse_args()
    (pilot_mode if a.mode == "pilot" else measured_mode)(a)


if __name__ == "__main__":
    main()
