#!/usr/bin/env python3
"""Summarizer and frozen decision rules for study pq-gttd-20261215
(reduced-base double-large-prime / Diem-GTTD on the plane-quartic line path).

Recomputes every table from the raw run JSONs under OUTDIR so an independent
fact-check can reproduce it. Reads only the run JSON fields the PREREG and its
Amendments 1-3 name; computes no engine quantity itself. [pcc:unverified] until
a bench record says otherwise.

Usage:
  gttd_summary.py measured OUTDIR [--pins pin_seeds.tsv] [--json summary.json]
                                  [--md tables.md] [--as-frozen]

Metrics (PREREG "Metrics"):
  total           = linear_algebra.stats.mulmods + field_ops.index_calculus.mul
  S_w             = total + w * field_ops.index_calculus.inv , w in {8, 32}
  seconds         = seconds_total                (end to end)
  wall            = factor_base.seconds + relations.seconds + linear_algebra.seconds
  outside         = seconds_total - wall
  group_ops       = index_calculus.group_ops
  realized nb     = group.n .bit_length()
  rho model total = rho.prediction.expected_group_ops * field_ops.c_j.add_mul
                    (c_j taken from the same cell's base arm, as in both predecessors)

Gates:
  run gate  per PREREG 1.
  G0        VACUOUS by Amendment 2: this study writes no engine code, so there is
            nothing that could disturb the default path. Reported as vacuous, never
            as a gate that passed.
  E0        per PREREG 3: index_calculus.recovered and group.n equal across the
            solving arms. THOSE TWO FIELDS ONLY -- the reduced base is designed to
            change factor_base.*, relations.*, linear_algebra.* and field_ops.*.
"""
import argparse, glob, json, math, os, random, statistics, sys
from collections import defaultdict

STUDY = "pq-gttd-20261215"
MASTER = 0x5968A5A9D200330E
SOLVE_ARMS = ("base", "dlp", "dlp1", "dlpg")
ALL_ARMS = ("base", "dlp", "dlp1", "dlpg", "rhop", "rho")
NB_BAND = (30, 33)


def g(d, path, default=None):
    x = d
    for k in path.split("."):
        if isinstance(x, dict) and k in x:
            x = x[k]
        else:
            return default
    return x


def load_runs(outdir):
    runs = defaultdict(dict)
    for path in sorted(glob.glob(os.path.join(outdir, "gttd_*_p*.json"))):
        base = os.path.basename(path)
        if base.endswith(".err"):
            continue
        stem = base[len("gttd_"):-len(".json")]
        try:
            rest, pw = stem.rsplit("_p", 1)
            P, seed, arm = rest.split("_", 2)
            passn, P, seed = int(pw), int(P), int(seed)
        except ValueError:
            continue
        try:
            with open(path) as fh:
                d = json.load(fh)
        except Exception:
            d = {"status": "unreadable"}
        runs[(passn, P, seed)][arm] = d
    return runs


def load_pins(path):
    """pin_seeds.tsv: P \t i \t seed \t status \t places \t nb \t draws"""
    pins = defaultdict(list)
    if not path or not os.path.exists(path):
        return pins
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            pins[int(f[0])].append({"i": int(f[1]), "seed": int(f[2]), "status": f[3],
                                    "places": int(f[4]) if f[4] else None,
                                    "nb": int(f[5]) if f[5] else None,
                                    "draws": int(f[6]) if f[6] else None})
    return pins


def run_gate(arm, d):
    if not isinstance(d, dict) or d.get("status") in ("error", "unreadable"):
        return False, "error/unreadable"
    if arm in SOLVE_ARMS:
        if not g(d, "index_calculus.verified"):
            return False, "index_calculus.verified != true"
        if not g(d, "index_calculus.matches_planted"):
            return False, "matches_planted != true"
        wt = g(d, "relations.walk_threads")
        if wt not in (1, None):
            return False, f"walk_threads={wt}"
        return True, "ok"
    if arm == "rhop":
        if (g(d, "rho.prediction.expected_group_ops") or 0) > 0 and (g(d, "field_ops.c_j.add_mul") or 0) > 0:
            return True, "predicted"
        return False, "no expected_group_ops / c_j.add_mul"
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
    fs, rs, ls = g(d, "factor_base.seconds"), g(d, "relations.seconds"), g(d, "linear_algebra.seconds")
    wall = fs + rs + ls if None not in (fs, rs, ls) else None
    n = g(d, "group.n")
    fb = g(d, "factor_base.size")
    lpc = g(d, "large_primes.columns")
    cols = g(d, "linear_algebra.stats.columns_in")
    return {
        "total": total, "mul": mul, "inv": inv, "mulmods": mm,
        "S8": (total + 8 * inv) if (total is not None and inv is not None) else None,
        "S32": (total + 32 * inv) if (total is not None and inv is not None) else None,
        "seconds_total": st, "wall": wall,
        "outside": (st - wall) if (st is not None and wall is not None) else None,
        "group_ops": g(d, "index_calculus.group_ops"),
        "nb": (int(n).bit_length() if n else None), "n": n,
        "recovered": g(d, "index_calculus.recovered"),
        "cj_add_mul": g(d, "field_ops.c_j.add_mul"),
        # the reduced base and the large-prime block (PREREG "Metrics", new to this study)
        "fb_size": fb,
        "fb_before": g(d, "factor_base.size_before_limit"),
        "fb_limit": g(d, "factor_base.limit"),
        "lp_columns": lpc,
        "lp_accepted": g(d, "large_primes.accepted_by_count"),
        "lp_max": g(d, "large_primes.max_per_relation"),
        "la_cols": cols, "la_rows": g(d, "linear_algebra.stats.rows_in"),
        # Amendment 3: did the reduced base reduce the matrix, or only move columns?
        "fb_plus_lp": (fb + lpc) if (fb is not None and lpc is not None) else fb,
        "lines_smooth": g(d, "relations.lines.smooth"),
        "fb_seconds": fs, "rel_seconds": rs, "la_seconds": ls,
        "fb_group_ops": g(d, "factor_base.group_ops"),
        "rel_group_ops": g(d, "relations.group_ops"),
        # the rho denominator question, read in advance per PREREG
        "rho_class_size": g(d, "rho.prediction.class_size"),
        "rho_automorphism": g(d, "rho.prediction.automorphism"),
        "rho_expected_group_ops": g(d, "rho.prediction.expected_group_ops"),
        "rho_predicted_seconds": g(d, "rho.prediction.predicted_seconds"),
        "rho_group_ops": g(d, "rho.group_ops"),
        "rho_seconds": g(d, "rho.seconds"),
        "fold": g(d, "fold"),
    }


def identity_e0(cell):
    """PREREG 3: recovered and group.n only, across the solving arms that passed."""
    present = [a for a in SOLVE_ARMS if a in cell]
    if len(present) < 2:
        return None, f"only {present} present"
    ref, diffs = present[0], []
    for a in present[1:]:
        for k in ("index_calculus.recovered", "group.n"):
            va, vb = g(cell[ref], k), g(cell[a], k)
            if va != vb:
                diffs.append(f"{k}: {ref}={va} {a}={vb}")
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


def bootstrap_slope(per_size, B=2000, seed=MASTER):
    """Seed bootstrap of the OLS slope: resample seeds within each size (PREREG H4)."""
    rng = random.Random(seed)
    sizes = sorted(per_size)
    if len(sizes) < 2:
        return None
    out = []
    for _ in range(B):
        xs, ys = [], []
        for P in sizes:
            vals = [v for v in per_size[P] if v]
            if not vals:
                continue
            draw = [rng.choice(vals) for _ in vals]
            xs.append(P)
            ys.append(statistics.median(draw))
        s = ols_slope(xs, ys)
        if s is not None:
            out.append(s)
    if not out:
        return None
    out.sort()
    lo = out[int(0.025 * (len(out) - 1))]
    hi = out[int(0.975 * (len(out) - 1))]
    return {"slope": ols_slope(sizes, [med([v for v in per_size[P]]) for P in sizes]),
            "lo": lo, "hi": hi, "B": B}


def improves(a_vals, b_vals, key):
    """PREREG decision rule: a improves on b at this size iff lower median AND lower in >= 2 of 3 seeds."""
    am, bm = med([v[key] for v in a_vals]), med([v[key] for v in b_vals])
    if am is None or bm is None:
        return None, None, None
    pairs = [(x[key], y[key]) for x, y in zip(a_vals, b_vals) if x[key] is not None and y[key] is not None]
    wins = sum(1 for x, y in pairs if x < y)
    return (am < bm and wins >= 2 and len(pairs) >= 2), wins, len(pairs)


def summarize(outdir, pins_path, as_frozen):
    runs = load_runs(outdir)
    pins = load_pins(pins_path)
    byP = defaultdict(dict)
    e0 = {}
    place_check = []
    for (passn, P, seed), cell in runs.items():
        if passn != 1:
            continue
        gated = {}
        for arm, d in cell.items():
            ok, why = run_gate(arm, d)
            gated[arm] = {"ok": ok, "why": why, "m": metrics(d) if ok else None}
        solving = {a: cell[a] for a in SOLVE_ARMS if a in gated and gated[a]["ok"]}
        e0[f"{P}/{seed}"] = dict(zip(("ok", "why"), identity_e0(solving)))
        byP[P][seed] = gated
        # cross-check: the place count the runner used vs what the base arm actually built
        pin = next((x for x in pins.get(P, []) if x["seed"] == seed), None)
        if pin and gated.get("base", {}).get("ok"):
            got = gated["base"]["m"]["fb_before"]
            place_check.append({"P": P, "seed": seed, "pin_places": pin["places"], "base_size_before_limit": got,
                                "match": pin["places"] == got})

    out = {"study": STUDY, "outdir": outdir, "as_frozen": as_frozen,
           "g0": {"status": "vacuous",
                  "reason": "Amendment 2: the study writes no engine code (--fb-limit and --large-primes already ship), "
                            "so no new code can disturb the default path. Reported as vacuous, not as a gate that passed."},
           "nb_band": list(NB_BAND), "pins": {str(k): v for k, v in pins.items()},
           "place_cross_check": place_check, "e0": e0, "sizes": {}, "hypotheses": {}, "aa": {}}

    for P in sorted(byP):
        seeds_here = sorted(byP[P])
        row = {"P": P, "seeds": seeds_here, "arms": {}}
        for arm in ALL_ARMS:
            vals = [byP[P][s][arm]["m"] for s in seeds_here
                    if arm in byP[P][s] and byP[P][s][arm]["ok"]]
            if not vals:
                row["arms"][arm] = {"n": 0, "note": "no gated run"}
                continue
            agg = {"n": len(vals)}
            for key in ("total", "S8", "S32", "seconds_total", "wall", "outside", "group_ops", "nb",
                        "fb_size", "fb_before", "fb_limit", "lp_columns", "fb_plus_lp",
                        "la_cols", "la_rows", "lines_smooth", "mulmods", "mul", "inv",
                        "fb_seconds", "rel_seconds", "la_seconds", "cj_add_mul",
                        "rho_class_size", "rho_expected_group_ops", "rho_predicted_seconds",
                        "rho_group_ops", "rho_seconds"):
                agg[key] = med([v[key] for v in vals])
                agg[key + "_all"] = [v[key] for v in vals]
            agg["lp_accepted_all"] = [v["lp_accepted"] for v in vals]
            agg["recovered_all"] = [v["recovered"] for v in vals]
            agg["fold_all"] = [v["fold"] for v in vals]
            # H5 shares of total, per seed then median (ratio-of-medians is NOT used for shares)
            agg["la_share"] = med([(v["mulmods"] / v["total"]) for v in vals
                                   if v["mulmods"] is not None and v["total"]])
            agg["rel_share"] = med([(v["mul"] / v["total"]) for v in vals
                                    if v["mul"] is not None and v["total"]])
            row["arms"][arm] = agg
        # the matched-rho denominator, checked rather than assumed (PREREG)
        rp = row["arms"].get("rhop", {})
        cs = rp.get("rho_class_size")
        ego = rp.get("rho_expected_group_ops")
        nb = row["arms"].get("base", {}).get("nb")
        ratio = None
        if ego and nb:
            ratio = ego / math.sqrt(math.pi * (2 ** (nb - 1)) / 2)
        row["rho_denominator"] = {"class_size": cs, "automorphism": rp.get("rho_automorphism"),
                                  "ego_over_sqrt_piN_2": ratio,
                                  "reading": ("no class walk (plain sqrt(pi N / 2)); every distance-to-rho figure is "
                                              "~sqrt(2) = 1.41x more favourable to the index calculus than a negation-map "
                                              "rho would be" if cs == 1.0 else
                                              ("negation map" if cs == 2.0 else "unread"))}
        # H3 distance to rho, per cell, against the cell's own realized nb
        dist = {}
        for arm in SOLVE_ARMS:
            a = row["arms"].get(arm, {})
            if a.get("n") and ego and rp.get("cj_add_mul"):
                model = ego * rp["cj_add_mul"]
                dist[arm] = {"total_over_rho_model": (a["total"] / model) if a.get("total") else None,
                             "rho_model_total": model}
        row["distance_to_rho"] = dist
        row["in_nb_band"] = (nb is not None and NB_BAND[0] <= nb <= NB_BAND[1])
        out["sizes"][str(P)] = row

    # H1/H2: the decision rules, per size
    for P in sorted(byP):
        seeds_here = sorted(byP[P])

        def vals_of(arm):
            return [byP[P][s][arm]["m"] for s in seeds_here
                    if arm in byP[P][s] and byP[P][s][arm]["ok"]]

        hyp = {}
        for name, (a, b) in {"H1_dlp_vs_base": ("dlp", "base"),
                             "H2_dlp1_vs_base": ("dlp1", "base"),
                             "H2_dlpg_vs_base": ("dlpg", "base"),
                             "H2_dlp_vs_dlp1": ("dlp", "dlp1")}.items():
            av, bv = vals_of(a), vals_of(b)
            if not av or not bv or len(av) != len(bv):
                hyp[name] = {"verdict": "not evaluable", "n_a": len(av), "n_b": len(bv)}
                continue
            r = {}
            for key in ("total", "seconds_total", "S8", "S32"):
                ok, wins, npair = improves(av, bv, key)
                r[key] = {"improves": ok, "wins": wins, "pairs": npair,
                          "median_a": med([v[key] for v in av]), "median_b": med([v[key] for v in bv])}
            # "improves" requires total AND seconds; "robust" additionally S_8 and S_32
            r["verdict"] = ("improves" if (r["total"]["improves"] and r["seconds_total"]["improves"]) else "no")
            r["robust"] = bool(r["verdict"] == "improves" and r["S8"]["improves"] and r["S32"]["improves"])
            hyp[name] = r
        out["hypotheses"][str(P)] = hyp

    # H4 scaling: OLS slope of log(total) on log(q), seed bootstrap
    h4 = {}
    for arm in SOLVE_ARMS:
        per_size = {}
        for P in sorted(byP):
            per_size[P] = [byP[P][s][arm]["m"]["total"] for s in sorted(byP[P])
                           if arm in byP[P][s] and byP[P][s][arm]["ok"]]
        if sum(len(v) for v in per_size.values()):
            h4[arm] = bootstrap_slope(per_size)
    out["h4_scaling"] = h4
    out["h4_separation"] = {}
    arms_with = [a for a in SOLVE_ARMS if h4.get(a)]
    for i, a in enumerate(arms_with):
        for b in arms_with[i + 1:]:
            ia, ib = h4[a], h4[b]
            sep = (ia["hi"] < ib["lo"]) or (ib["hi"] < ia["lo"])
            out["h4_separation"][f"{a}_vs_{b}"] = {
                "disjoint_95": bool(sep),
                "note": ("intervals disjoint over the measured range only; no extrapolation to the asymptotic "
                         "q^(4/3) vs q^2 separation is made" if sep else
                         "intervals overlap: no 'grows more slowly' claim")}

    # A/A replay noise floor from pass 2 (same seed, same flags, run twice)
    for (passn, P, seed), cell in runs.items():
        if passn != 2:
            continue
        base1 = runs.get((1, P, seed), {})
        for arm, d in cell.items():
            if arm not in base1:
                continue
            ok2, _ = run_gate(arm, d)
            ok1, _ = run_gate(arm, base1[arm])
            if not (ok1 and ok2):
                continue
            m1, m2 = metrics(base1[arm]), metrics(d)
            key = f"{P}/{seed}/{arm}"
            out["aa"][key] = {
                "total_identical": m1["total"] == m2["total"],
                "total_p1": m1["total"], "total_p2": m2["total"],
                "seconds_p1": m1["seconds_total"], "seconds_p2": m2["seconds_total"],
                "seconds_ratio": (m2["seconds_total"] / m1["seconds_total"])
                if m1["seconds_total"] else None,
                "recovered_identical": m1["recovered"] == m2["recovered"],
            }
    ratios = [v["seconds_ratio"] for v in out["aa"].values() if v["seconds_ratio"]]
    out["aa_floor"] = {"n": len(ratios),
                       "min": min(ratios) if ratios else None,
                       "max": max(ratios) if ratios else None,
                       "note": "no wall-clock claim is made inside this band (PREREG: counted units primary)"}
    return out


def tables_md(S):
    L = [f"# Tables -- study {S['study']}", "",
         "Recomputed from raw by `gttd_summary.py`. `[pcc:unverified]`.", "",
         f"**G0: {S['g0']['status'].upper()}.** {S['g0']['reason']}", ""]
    pc = S.get("place_cross_check") or []
    bad = [x for x in pc if not x["match"]]
    L += [f"**Place cross-check:** {len(pc) - len(bad)} of {len(pc)} cells agree between the runner's "
          f"`hec inspect` place count and the base arm's `factor_base.size_before_limit`."
          + (f" MISMATCHES: {bad}" if bad else ""), ""]
    L += ["## Per size and arm", ""]
    for P, row in sorted(S["sizes"].items(), key=lambda kv: int(kv[0])):
        L += [f"### P = {P} (seeds {row['seeds']}, realized nb "
              f"{row['arms'].get('base', {}).get('nb')}, in band: {row['in_nb_band']})", "",
              "| arm | n | fb | fb_before | limit | lp_cols | fb+lp | cols_in | total | S_8 | S_32 | seconds | LA share |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for arm in ALL_ARMS:
            a = row["arms"].get(arm, {})
            if not a.get("n"):
                continue
            def f(k, dec=0):
                v = a.get(k)
                return "-" if v is None else (f"{v:,.0f}" if dec == 0 else f"{v:,.{dec}f}")
            share = a.get("la_share")
            share_s = "-" if share is None else f"{share:.3f}"
            L.append(f"| {arm} | {a['n']} | {f('fb_size')} | {f('fb_before')} | {f('fb_limit')} | "
                     f"{f('lp_columns')} | {f('fb_plus_lp')} | {f('la_cols')} | {f('total')} | "
                     f"{f('S8')} | {f('S32')} | {f('seconds_total', 3)} | {share_s} |")
        rd = row.get("rho_denominator", {})
        L += ["", f"Matched-rho denominator: `class_size` = {rd.get('class_size')}, "
                  f"`automorphism` = {rd.get('automorphism')}, "
                  f"ego/sqrt(pi N/2) = {rd.get('ego_over_sqrt_piN_2')}. {rd.get('reading')}.", ""]
    L += ["## Decision rules (H1, H2)", "",
          "| size | comparison | total median a | total median b | wins | verdict | robust |",
          "|---|---|---|---|---|---|---|"]
    for P, hyp in sorted(S["hypotheses"].items(), key=lambda kv: int(kv[0])):
        for name, r in hyp.items():
            if r.get("verdict") == "not evaluable":
                L.append(f"| {P} | {name} | - | - | - | not evaluable | - |")
                continue
            t = r["total"]
            L.append(f"| {P} | {name} | {t['median_a']:,.0f} | {t['median_b']:,.0f} | "
                     f"{t['wins']}/{t['pairs']} | {r['verdict']} | {r['robust']} |")
    L += ["", "## H4 scaling (OLS slope of log(total) on log(q), seed bootstrap B = 2000)", "",
          "| arm | slope | 95% lo | 95% hi |", "|---|---|---|---|"]
    for arm, v in (S.get("h4_scaling") or {}).items():
        if v:
            L.append(f"| {arm} | {v['slope']:.3f} | {v['lo']:.3f} | {v['hi']:.3f} |")
    for k, v in (S.get("h4_separation") or {}).items():
        L.append(f"- {k}: disjoint_95 = {v['disjoint_95']} -- {v['note']}")
    aa = S.get("aa_floor", {})
    L += ["", "## A/A replay", "",
          f"{aa.get('n')} replayed arms; seconds ratio {aa.get('min')} to {aa.get('max')}. {aa.get('note')}.",
          f"Counted `total` identical on replay: "
          f"{sum(1 for v in S['aa'].values() if v['total_identical'])} of {len(S['aa'])}.", ""]
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["measured", "pilot"])
    ap.add_argument("outdir")
    ap.add_argument("--pins", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "pin_seeds.tsv"))
    ap.add_argument("--json")
    ap.add_argument("--md")
    ap.add_argument("--as-frozen", action="store_true")
    a = ap.parse_args()
    S = summarize(a.outdir, a.pins, a.as_frozen)
    S["stage"] = a.stage
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(S, fh, indent=1, sort_keys=True)
    if a.md:
        with open(a.md, "w") as fh:
            fh.write(tables_md(S) + "\n")
    if not a.json and not a.md:
        json.dump(S, sys.stdout, indent=1, sort_keys=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
