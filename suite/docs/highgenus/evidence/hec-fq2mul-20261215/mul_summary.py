#!/usr/bin/env python3
"""Summarizer for study hec-fq2mul-20261215 (specialised k=2 product, --fast-fq-mul).

Reads the raw hec_<P>_<seed>_<arm>_p<pass>.json runs in an output directory,
applies the PREREG's Run gate and the STRICT identity gate E0', and computes the
decision rules (H1 lever on/off against the A/A band, H2 where the saving is,
H3 distance to rho per seed, H4 scaling). It computes nothing that is not in the
raw JSON; every table regenerates from the runs alone.

  python3 -I mul_summary.py measured OUT [--json J] [--md M] [--test-seeds S...] [--as-frozen]

This lever changes NO counted quantity, so `total`, `S_8`, `S_32` and the
relation counts are IDENTITY CHECKS (any difference is a defect), and the only
outcome metric is time.
"""
import argparse
import glob
import json
import os
import re
import statistics
import sys

# ---- E0': only timings, the flag itself, and timing-bearing strings may differ ----
IGNORE_KEY_RE = re.compile(r"(^seconds$|^seconds_|_seconds$|^software$|^fast_fq_mul$)")
SEC_TOKEN_RE = re.compile(r"\d+\.\d+\s*s\b")


def _diff(a, b, path=(), out=None):
    if out is None:
        out = []
    if path and path[-1] == "predicted" and (isinstance(a, str) or isinstance(b, str)):
        return out
    if path and IGNORE_KEY_RE.search(str(path[-1])):
        return out
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                if IGNORE_KEY_RE.search(str(k)):
                    continue
                out.append(".".join(map(str, path + (k,))) + " (present in one side)")
            else:
                _diff(a[k], b[k], path + (k,), out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(".".join(map(str, path)) + f" (list len {len(a)}!={len(b)})")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                _diff(x, y, path + (i,), out)
    else:
        if isinstance(a, str) and isinstance(b, str):
            if SEC_TOKEN_RE.sub("<s>", a) != SEC_TOKEN_RE.sub("<s>", b):
                out.append(".".join(map(str, path)) + f" ({a!r}!={b!r})")
        elif a != b:
            out.append(".".join(map(str, path)) + f" ({a!r}!={b!r})")
    return out


def g(d, *ks, default=0):
    for k in ks:
        if not isinstance(d, dict) or k not in d or d[k] is None:
            return default
        d = d[k]
    return d


def is_decomp(arm):
    return arm.startswith("d2")


def metrics(j, arm):
    la = g(j, "linear_algebra", "stats", "mulmods")
    icmul = g(j, "field_ops", "index_calculus", "mul")
    icinv = g(j, "field_ops", "index_calculus", "inv")
    reltot = g(j, "relations", "total") if is_decomp(arm) else 0
    total = la + icmul
    m = {
        "seconds_total": g(j, "seconds_total"),
        "relations_seconds": g(j, "relations", "seconds"),
        "factor_base_seconds": g(j, "factor_base", "seconds"),
        "la_seconds": g(j, "linear_algebra", "seconds"),
        # identity checks (must be equal between arms)
        "total": total,
        "S_8": total + 8 * icinv + (200 * reltot if is_decomp(arm) else 0),
        "S_32": total + 32 * icinv + (200 * reltot if is_decomp(arm) else 0),
        "relations_total": reltot,
    }
    m["wall"] = m["factor_base_seconds"] + m["relations_seconds"] + m["la_seconds"]
    m["outside"] = m["seconds_total"] - m["wall"]
    return m


def rho_model(j):
    eg = g(j, "rho", "prediction", "expected_group_ops")
    addmul = g(j, "field_ops", "c_j", "add_mul")
    return {"model_total": eg * addmul,
            "model_time": g(j, "rho", "prediction", "predicted_seconds"),
            "expected_group_ops": eg, "add_mul": addmul}


def run_gate(j, arm):
    if arm == "rhop":
        if g(j, "status", default="") != "predicted":
            return False, f"status={g(j,'status',default='')}!=predicted"
        r = rho_model(j)
        if not (r["add_mul"] > 0 and r["expected_group_ops"] > 0):
            return False, "rho model nonpositive"
        return True, ""
    ic = g(j, "index_calculus", default={})
    if not (ic.get("verified") is True and ic.get("matches_planted") is True):
        return False, "not verified/matches_planted"
    if g(j, "shape", "ext_degree") != 2:
        return False, f"ext_degree={g(j,'shape','ext_degree')}!=2"
    if bool(g(j, "relations", "fast_places", default=False)) is not True:
        return False, "fast_places must be true in every arm"
    want = arm.endswith("_m1")
    if bool(g(j, "relations", "fast_fq_mul", default=False)) != want:
        return False, f"fast_fq_mul!={want}"
    if is_decomp(arm) and g(j, "decomposition", "fold_order") != 2:
        return False, f"fold_order={g(j,'decomposition','fold_order')}!=2"
    return True, ""


def load_runs(outdir, pass_n):
    runs = {}
    for f in glob.glob(os.path.join(outdir, f"hec_*_p{pass_n}.json")):
        m = re.match(r"hec_(\d+)_(\d+)_(.+)_p(\d+)\.json$", os.path.basename(f))
        if not m:
            continue
        try:
            with open(f) as fh:
                runs[(int(m.group(1)), int(m.group(2)), m.group(3))] = ("OK", json.load(fh))
        except Exception as e:
            runs[(int(m.group(1)), int(m.group(2)), m.group(3))] = ("BAD", str(e))
    return runs


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def ratio(a, b):
    return (a / b) if (a is not None and b not in (None, 0)) else None


def summarize(outdir, test_seeds=None, as_frozen=False):
    r1, r2 = load_runs(outdir, 1), load_runs(outdir, 2)
    sizes = sorted({k[0] for k in r1})
    seeds = sorted({k[1] for k in r1})
    if test_seeds is not None:
        seeds = [s for s in seeds if s in test_seeds]
    families = ["d2", "walk"]
    rep = {"study": "hec-fq2mul-20261215", "sizes": sizes, "seeds": seeds, "as_frozen": bool(as_frozen),
           "e0": [], "gate_failures": [], "H1": {}, "H2": {}, "H3": {}, "aa": {}, "hosts": []}

    hl = os.path.join(outdir, "host.log")
    if os.path.exists(hl):
        with open(hl) as fh:
            rep["hosts"] = sorted({ln.split("\t")[1] for ln in fh if "\t" in ln})

    per = {}
    for P in sizes:
        for seed in seeds:
            rho = None
            k = (P, seed, "rhop")
            if k in r1 and r1[k][0] == "OK":
                ok, why = run_gate(r1[k][1], "rhop")
                if ok:
                    rho = rho_model(r1[k][1])
                else:
                    rep["gate_failures"].append(f"P={P} seed={seed} rhop: {why}")
            for fam in families:
                a0, a1 = f"{fam}_m0", f"{fam}_m1"
                k0, k1 = (P, seed, a0), (P, seed, a1)
                if k0 not in r1 or k1 not in r1:
                    continue
                if r1[k0][0] != "OK" or r1[k1][0] != "OK":
                    rep["gate_failures"].append(f"P={P} seed={seed} {fam}: unreadable run")
                    continue
                j0, j1 = r1[k0][1], r1[k1][1]
                ok0, w0 = run_gate(j0, a0)
                ok1, w1 = run_gate(j1, a1)
                if not ok0 or not ok1:
                    rep["gate_failures"].append(f"P={P} seed={seed} {fam}: gate {w0}|{w1}")
                    continue
                if g(j0, "group", "n") != g(j1, "group", "n") or \
                   g(j0, "instance", "planted_k") != g(j1, "instance", "planted_k"):
                    rep["gate_failures"].append(f"P={P} seed={seed} {fam}: FAILED group.n/planted_k differ")
                    continue
                diffs = _diff(j0, j1)
                rep["e0"].append({"P": P, "seed": seed, "family": fam,
                                  "ok": len(diffs) == 0, "diffs": diffs[:12]})
                per[(P, fam, seed)] = {"m0": metrics(j0, a0), "m1": metrics(j1, a1),
                                       "e0_ok": len(diffs) == 0, "rho": rho,
                                       "N_bits": g(j0, "group", "n_bits"),
                                       "order_bits": g(j0, "group", "order_bits")}

    # A/A: pass1 vs pass2 per (P, seed, arm)
    aa_by_fam = {}
    for (P, seed, arm), v in sorted(r1.items()):
        if arm == "rhop" or v[0] != "OK":
            continue
        k2 = (P, seed, arm)
        if k2 in r2 and r2[k2][0] == "OK":
            s1, s2 = g(v[1], "seconds_total"), g(r2[k2][1], "seconds_total")
            rr = ratio(s2, s1)
            rep["aa"][f"{arm}@{P}:{seed}"] = {"p1": s1, "p2": s2, "ratio": rr}
            fam = arm.split("_")[0]
            if rr is not None:
                aa_by_fam.setdefault((fam, P), []).append(rr)

    for fam in families:
        for P in sizes:
            cells = [per[(P, fam, s)] for s in seeds if (P, fam, s) in per]
            if not cells:
                continue
            keys = ["seconds_total", "relations_seconds", "factor_base_seconds", "la_seconds",
                    "wall", "outside"]
            rat = {k: med([ratio(c["m1"][k], c["m0"][k]) for c in cells]) for k in keys}
            lower = sum(1 for c in cells if c["m1"]["seconds_total"] < c["m0"]["seconds_total"])
            aa = aa_by_fam.get((fam, P), [])
            aa_min = min(aa) if aa else None
            msec = rat["seconds_total"]
            clears = (msec is not None and aa_min is not None and msec < aa_min)
            improves = (msec is not None and msec < 1 and lower >= (len(cells) // 2 + 1))
            # identity checks: these must be equal, so their ratio must be exactly 1
            ident = {k: med([ratio(c["m1"][k], c["m0"][k]) for c in cells])
                     for k in ["total", "S_8", "S_32", "relations_total"]}
            rep["H1"][f"{fam}@{P}"] = {
                "n_cells": len(cells), "e0_all_ok": all(c["e0_ok"] for c in cells),
                "ratios": rat, "identity_ratios": ident,
                "seeds_lower": lower, "improves": improves,
                "aa_min_ratio": aa_min, "clears_aa_band": clears,
                "N_bits_per_seed": [c["N_bits"] for c in cells],
                "m0_median": {k: med([c["m0"][k] for c in cells]) for k in keys},
                "m1_median": {k: med([c["m1"][k] for c in cells]) for k in keys},
            }

    for P in sizes:
        rows = []
        for s in seeds:
            c = per.get((P, "d2", s))
            if not c or not c["rho"]:
                continue
            rows.append({"seed": s, "N_bits": c["N_bits"],
                         "expected_group_ops": c["rho"]["expected_group_ops"],
                         "m0_total_over_model": ratio(c["m0"]["total"], c["rho"]["model_total"]),
                         "m1_total_over_model": ratio(c["m1"]["total"], c["rho"]["model_total"]),
                         "m0_seconds_over_model_time": ratio(c["m0"]["seconds_total"], c["rho"]["model_time"]),
                         "m1_seconds_over_model_time": ratio(c["m1"]["seconds_total"], c["rho"]["model_time"])})
        if rows:
            rep["H3"][str(P)] = rows

    rep["e0_all_ok"] = all(e["ok"] for e in rep["e0"]) if rep["e0"] else None
    rep["single_host"] = (len(rep["hosts"]) <= 1)
    return rep


def fmt(x, nd=3):
    if x is None:
        return "–"
    return f"{x:.{nd}f}" if isinstance(x, float) else str(x)


def tables_md(rep):
    L = [f"# Tables — study {rep['study']} (regenerated from raw runs)\n",
         f"Sizes P = {rep['sizes']}; seeds = {rep['seeds']}. E0' all pairs OK: **{rep['e0_all_ok']}**. "
         f"Single host: **{rep['single_host']}** ({'; '.join(rep['hosts']) or 'no host.log'}).\n"]
    if rep["gate_failures"]:
        L.append("## Gate failures / not measured\n")
        L += [f"- {s}" for s in rep["gate_failures"]] + [""]
    L.append("## H1 — lever on (m1) vs off (m0): median seconds ratios, against the A/A band\n")
    L.append("| family@P | cells | E0' | seconds_total | relations_s | wall | outside | seeds lower | A/A min | clears A/A | improves |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for key, h in rep["H1"].items():
        r = h["ratios"]
        L.append(f"| {key} | {h['n_cells']} | {h['e0_all_ok']} | {fmt(r['seconds_total'])} | "
                 f"{fmt(r['relations_seconds'])} | {fmt(r['wall'])} | {fmt(r['outside'])} | "
                 f"{h['seeds_lower']}/{h['n_cells']} | {fmt(h['aa_min_ratio'])} | {h['clears_aa_band']} | {h['improves']} |")
    L.append("\n## Identity checks (must all be exactly 1.000; any other value is a defect)\n")
    L.append("| family@P | total | S_8 | S_32 | relations_total |")
    L.append("|---|---|---|---|---|")
    for key, h in rep["H1"].items():
        i = h["identity_ratios"]
        L.append(f"| {key} | {fmt(i['total'])} | {fmt(i['S_8'])} | {fmt(i['S_32'])} | {fmt(i['relations_total'])} |")
    L.append("\n## H2 — where the saving is (d2 medians, seconds)\n")
    L.append("| P | relations m0→m1 | factor_base m0→m1 | linear_algebra m0→m1 | wall m0→m1 | end-to-end m0→m1 |")
    L.append("|---|---|---|---|---|---|")
    for key, h in rep["H1"].items():
        if not key.startswith("d2@"):
            continue
        P = key.split("@")[1]
        a, b = h["m0_median"], h["m1_median"]
        L.append(f"| {P} | {fmt(a['relations_seconds'])}→{fmt(b['relations_seconds'])} | "
                 f"{fmt(a['factor_base_seconds'],4)}→{fmt(b['factor_base_seconds'],4)} | "
                 f"{fmt(a['la_seconds'])}→{fmt(b['la_seconds'])} | {fmt(a['wall'])}→{fmt(b['wall'])} | "
                 f"{fmt(a['seconds_total'])}→{fmt(b['seconds_total'])} |")
    L.append("\n## H3 — distance to matched rho (rhop), d2, PER SEED (N-dependent; no cross-seed median)\n")
    L.append("| P | seed | N_bits | rho ops | m0 total/model | m1 total/model | m0 s/model_t | m1 s/model_t |")
    L.append("|---|---|---|---|---|---|---|---|")
    for P, rows in rep["H3"].items():
        for r in rows:
            L.append(f"| {P} | {r['seed']} | {r['N_bits']} | {fmt(r['expected_group_ops'],0)} | "
                     f"{fmt(r['m0_total_over_model'])} | {fmt(r['m1_total_over_model'])} | "
                     f"{fmt(r['m0_seconds_over_model_time'])} | {fmt(r['m1_seconds_over_model_time'])} |")
    L.append("\n## A/A control (pass1 → pass2 seconds_total)\n")
    for k, v in rep["aa"].items():
        L.append(f"- {k}: {fmt(v['p1'])} → {fmt(v['p2'])} (ratio {fmt(v['ratio'])})")
    L.append("")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measured")
    m.add_argument("outdir")
    m.add_argument("--json", dest="json_out")
    m.add_argument("--md", dest="md_out")
    m.add_argument("--test-seeds", nargs="*", type=int, default=None)
    m.add_argument("--as-frozen", action="store_true")
    a = ap.parse_args()
    rep = summarize(a.outdir, test_seeds=a.test_seeds, as_frozen=a.as_frozen)
    if a.json_out:
        with open(a.json_out, "w") as f:
            json.dump(rep, f, indent=2, sort_keys=True)
    md = tables_md(rep)
    if a.md_out:
        with open(a.md_out, "w") as f:
            f.write(md)
    print(md)
    if rep["e0"] and not rep["e0_all_ok"]:
        print("\nE0' FAILED on at least one pair (see above): the fast product is not the generic product.",
              file=sys.stderr)
        sys.exit(3)


if __name__ == "__main__":
    main()
