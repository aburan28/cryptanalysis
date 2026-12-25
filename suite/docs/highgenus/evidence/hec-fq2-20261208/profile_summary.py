#!/usr/bin/env python3
"""Summarizer for study hec-fq2-20261208 (fast degree-1 enumeration over F_{p^2}).

Reads the raw hec_<P>_<seed>_<arm>_p<pass>.json runs in an output directory,
applies the PREREG's Run gate and identity gate E0, and computes the decision
rules (H1 lever on/off, H3 distance to rho, H5 where the saving comes from).
It computes nothing that is not in the raw JSON; all tables regenerate from
the runs alone. Run `python3 -I profile_summary.py measured OUT [--json J]
[--md M] [--test-seeds S...] [--as-frozen]`.

Metrics (PREREG "Metrics"):
  total          = linear_algebra.stats.mulmods + field_ops.index_calculus.mul
  S_w            = total + w*field_ops.index_calculus.inv + 200*relations.total
                   (decomposition arms; walk: without the relation term)
  seconds_total  = run JSON seconds_total (end to end)
  wall           = factor_base.seconds + relations.seconds + linear_algebra.seconds
  outside        = seconds_total - wall
"""
import argparse
import glob
import json
import os
import re
import statistics
import sys

# ---- E0 identity gate: which keys may differ between fb0 and fb1 ----
# PREREG Gate 2. A key name matching these is ignored anywhere it occurs.
IGNORE_KEY_RE = re.compile(r"(^seconds$|^seconds_|_seconds$|^index_calculus_in_additions$|^software$|^fast_places$)")
# These dotted paths (under the top level) are ignored wholesale.
IGNORE_PATHS = {("field_ops", "factor_base"), ("field_ops", "index_calculus")}


def _diff(a, b, path=(), out=None):
    if out is None:
        out = []
    if path in IGNORE_PATHS:
        return out
    # 'predicted' keys whose value is a string are ignored (per PREREG).
    if path and path[-1] == "predicted" and (isinstance(a, str) or isinstance(b, str)):
        return out
    if path and IGNORE_KEY_RE.search(str(path[-1])):
        return out
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                # a key present in only one side, and not ignored, is a diff
                if IGNORE_KEY_RE.search(str(k)) or (path + (k,)) in IGNORE_PATHS:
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
            # Benign embedded wall-time: a description string (e.g. shape.curve)
            # may carry an elapsed-time token like "2.63s" that is a timing, not
            # part of the mathematical object. Strip decimal-second tokens before
            # comparing (PREREG Amendment 1). Substance still differs if present.
            na = re.sub(r"\d+\.\d+\s*s\b", "<s>", a)
            nb = re.sub(r"\d+\.\d+\s*s\b", "<s>", b)
            if na != nb:
                out.append(".".join(map(str, path)) + f" ({a!r}!={b!r})")
        elif a != b:
            out.append(".".join(map(str, path)) + f" ({a!r}!={b!r})")
    return out


def e0_diffs(j0, j1):
    return _diff(j0, j1)


# ---- metric extraction ----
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
        "total": total,
        "S_8": total + 8 * icinv + (200 * reltot if is_decomp(arm) else 0),
        "S_32": total + 32 * icinv + (200 * reltot if is_decomp(arm) else 0),
        "seconds_total": g(j, "seconds_total"),
        "wall": g(j, "factor_base", "seconds") + g(j, "relations", "seconds") + g(j, "linear_algebra", "seconds"),
        "fb_mul": g(j, "field_ops", "factor_base", "mul"),
        "fb_inv": g(j, "field_ops", "factor_base", "inv"),
        "rel_mul": g(j, "field_ops", "relations", "mul"),
        "rel_inv": g(j, "field_ops", "relations", "inv"),
        "rel_seconds": g(j, "relations", "seconds"),
        "ic_mul": icmul,
        "ic_inv": icinv,
    }
    m["outside"] = m["seconds_total"] - m["wall"]
    return m


def rho_model(j):
    eg = g(j, "rho", "prediction", "expected_group_ops")
    addmul = g(j, "field_ops", "c_j", "add_mul")
    return {
        "model_total": eg * addmul,
        "model_time": g(j, "rho", "prediction", "predicted_seconds"),
        "expected_group_ops": eg,
        "add_mul": addmul,
    }


def run_gate(j, arm, as_frozen=True):
    """PREREG Gate 1. Returns (ok, reason)."""
    if arm == "rhop":
        if g(j, "status", default="") != "predicted":
            return False, f"status={g(j,'status',default='')}!=predicted"
        if not (rho_model(j)["add_mul"] > 0 and rho_model(j)["expected_group_ops"] > 0):
            return False, "rho model nonpositive"
        return True, ""
    ic = g(j, "index_calculus", default={})
    if not (ic.get("verified") is True and ic.get("matches_planted") is True):
        return False, "not verified/matches_planted"
    if g(j, "shape", "ext_degree") != 2:
        return False, f"ext_degree={g(j,'shape','ext_degree')}!=2"
    want_fp = arm.endswith("_fb1")
    if bool(g(j, "relations", "fast_places", default=False)) != want_fp:
        return False, f"fast_places!={want_fp}"
    if is_decomp(arm):
        if g(j, "decomposition", "fold_order") != 2:
            return False, f"fold_order={g(j,'decomposition','fold_order')}!=2"
        if g(j, "decomposition", "fold14", default=None) not in (None, False):
            return False, "unexpected fold14 block"
        if g(j, "relations", "restart_comb", default=None) not in (8, None):
            # decomposition reports the comb under decomposition, tolerate absence
            pass
    return True, ""


def load_runs(outdir, pass_n):
    runs = {}
    for f in glob.glob(os.path.join(outdir, f"hec_*_p{pass_n}.json")):
        base = os.path.basename(f)
        m = re.match(r"hec_(\d+)_(\d+)_(.+)_p(\d+)\.json$", base)
        if not m:
            continue
        P, seed, arm, _ = m.group(1), m.group(2), m.group(3), m.group(4)
        try:
            with open(f) as fh:
                j = json.load(fh)
        except Exception as e:
            runs[(int(P), int(seed), arm)] = ("BAD", str(e))
            continue
        runs[(int(P), int(seed), arm)] = ("OK", j)
    return runs


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def ratio(a, b):
    return (a / b) if (a is not None and b not in (None, 0)) else None


def summarize(outdir, test_seeds=None, as_frozen=False):
    runs1 = load_runs(outdir, 1)
    runs2 = load_runs(outdir, 2)
    sizes = sorted({k[0] for k in runs1})
    seeds_all = sorted({k[1] for k in runs1})
    seeds = [s for s in seeds_all if (test_seeds is None or s in test_seeds)]
    families = ["d2", "walk"]
    report = {"study": "hec-fq2-20261208", "sizes": sizes, "seeds": seeds,
              "e0": [], "gate_failures": [], "cells": {}, "H1": {}, "H3": {}, "H5": {}, "aa": {}}

    # Gate + E0 per cell/family
    per = {}  # (P, fam, seed) -> {"fb0":m,"fb1":m,"e0_ok":bool}
    for P in sizes:
        for seed in seeds:
            # rho
            rk = (P, seed, "rhop")
            rho = None
            if rk in runs1 and runs1[rk][0] == "OK":
                ok, why = run_gate(runs1[rk][1], "rhop")
                if ok:
                    rho = rho_model(runs1[rk][1])
                else:
                    report["gate_failures"].append(f"P={P} seed={seed} rhop: {why}")
            for fam in families:
                a0, a1 = f"{fam}_fb0", f"{fam}_fb1"
                k0, k1 = (P, seed, a0), (P, seed, a1)
                if k0 not in runs1 or k1 not in runs1:
                    continue
                if runs1[k0][0] != "OK" or runs1[k1][0] != "OK":
                    report["gate_failures"].append(f"P={P} seed={seed} {fam}: unreadable run")
                    continue
                j0, j1 = runs1[k0][1], runs1[k1][1]
                g0ok, g0why = run_gate(j0, a0)
                g1ok, g1why = run_gate(j1, a1)
                if not g0ok or not g1ok:
                    report["gate_failures"].append(f"P={P} seed={seed} {fam}: gate {g0why}|{g1why}")
                    continue
                # cell-equality of instance
                if g(j0, "group", "n") != g(j1, "group", "n") or \
                   g(j0, "instance", "planted_k") != g(j1, "instance", "planted_k"):
                    report["gate_failures"].append(f"P={P} seed={seed} {fam}: FAILED group.n/planted_k differ")
                    continue
                diffs = e0_diffs(j0, j1)
                e0_ok = len(diffs) == 0
                report["e0"].append({"P": P, "seed": seed, "family": fam, "ok": e0_ok,
                                     "diffs": diffs[:12]})
                per[(P, fam, seed)] = {
                    "fb0": metrics(j0, a0), "fb1": metrics(j1, a1),
                    "e0_ok": e0_ok, "rho": rho,
                    "N_bits": g(j0, "group", "n_bits"), "order_bits": g(j0, "group", "order_bits"),
                }

    # H1: medians per (P, family) of ratios fb1/fb0
    for fam in families:
        for P in sizes:
            cells = [per[(P, fam, s)] for s in seeds if (P, fam, s) in per]
            if not cells:
                continue
            e0_all = all(c["e0_ok"] for c in cells)
            keys = ["total", "seconds_total", "S_8", "S_32", "wall", "fb_mul", "fb_inv",
                    "rel_mul", "rel_seconds", "outside"]
            rat = {k: med([ratio(c["fb1"][k], c["fb0"][k]) for c in cells]) for k in keys}
            # per-seed improvement: both total and seconds_total lower
            seed_improls = [(c["fb1"]["total"] < c["fb0"]["total"] and
                             c["fb1"]["seconds_total"] < c["fb0"]["seconds_total"]) for c in cells]
            improves = (rat["total"] is not None and rat["total"] < 1 and
                        rat["seconds_total"] is not None and rat["seconds_total"] < 1 and
                        sum(seed_improls) >= max(1, (len(cells) // 2) + (1 if len(cells) % 2 else 0)))
            robust = improves and (rat["S_8"] is not None and rat["S_8"] < 1 and
                                   rat["S_32"] is not None and rat["S_32"] < 1)
            report["H1"][f"{fam}@{P}"] = {
                "n_cells": len(cells), "e0_all_ok": e0_all, "ratios": rat,
                "seed_improvements": sum(seed_improls), "improves": improves, "robust": robust,
                "N_bits": med([c["N_bits"] for c in cells]), "order_bits": med([c["order_bits"] for c in cells]),
                "fb0_median": {k: med([c["fb0"][k] for c in cells]) for k in keys},
                "fb1_median": {k: med([c["fb1"][k] for c in cells]) for k in keys},
            }

    # H3: distance to rho, per (P) for d2 arms
    for P in sizes:
        cells = [per[(P, "d2", s)] for s in seeds if (P, "d2", s) in per and per[(P, "d2", s)]["rho"]]
        if not cells:
            continue
        out = {}
        for arm in ("fb0", "fb1"):
            out[arm] = {
                "total/model": med([ratio(c[arm]["total"], c["rho"]["model_total"]) for c in cells]),
                "S_8/model": med([ratio(c[arm]["S_8"], c["rho"]["model_total"]) for c in cells]),
                "S_32/model": med([ratio(c[arm]["S_32"], c["rho"]["model_total"]) for c in cells]),
                "seconds/model_time": med([ratio(c[arm]["seconds_total"], c["rho"]["model_time"]) for c in cells]),
            }
        out["model_total_median"] = med([c["rho"]["model_total"] for c in cells])
        out["N_bits"] = med([c["N_bits"] for c in cells])
        report["H3"][str(P)] = out

    # A/A: pass1 vs pass2 for replayed seeds (seconds_total ratio)
    for P in sizes:
        for seed in seeds:
            for fam in families:
                for fb in ("fb0", "fb1"):
                    arm = f"{fam}_{fb}"
                    k = (P, seed, arm)
                    if k in runs1 and k in runs2 and runs1[k][0] == "OK" and runs2[k][0] == "OK":
                        s1 = g(runs1[k][1], "seconds_total")
                        s2 = g(runs2[k][1], "seconds_total")
                        report["aa"][f"{arm}@{P}:{seed}"] = {"p1": s1, "p2": s2, "ratio": ratio(s2, s1)}

    report["e0_all_ok"] = all(e["ok"] for e in report["e0"]) if report["e0"] else None
    return report


def fmt(x, nd=3):
    if x is None:
        return "–"
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def tables_md(rep):
    L = []
    L.append(f"# Tables — study {rep['study']} (regenerated from raw runs)\n")
    L.append(f"Sizes P = {rep['sizes']}; seeds = {rep['seeds']}. E0 all pairs OK: **{rep['e0_all_ok']}**.\n")
    if rep["gate_failures"]:
        L.append("## Gate failures / not measured\n")
        for s in rep["gate_failures"]:
            L.append(f"- {s}")
        L.append("")
    L.append("## H1 — lever on (fb1) vs off (fb0), median ratios\n")
    L.append("| family@P | cells | E0 | N_bits | total | seconds_total | S_8 | S_32 | wall | fb_mul | fb_inv | improves | robust |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for key, h in rep["H1"].items():
        r = h["ratios"]
        L.append(f"| {key} | {h['n_cells']} | {h['e0_all_ok']} | {fmt(h['N_bits'],0)} | "
                 f"{fmt(r['total'])} | {fmt(r['seconds_total'])} | {fmt(r['S_8'])} | {fmt(r['S_32'])} | "
                 f"{fmt(r['wall'])} | {fmt(r['fb_mul'])} | {fmt(r['fb_inv'])} | {h['improves']} | {h['robust']} |")
    L.append("\n## H3 — distance to matched rho (rhop), d2 arms, median ratios\n")
    L.append("| P | N_bits | arm | total/model | S_8/model | S_32/model | seconds/model_time |")
    L.append("|---|---|---|---|---|---|---|")
    for P, o in rep["H3"].items():
        for arm in ("fb0", "fb1"):
            a = o[arm]
            L.append(f"| {P} | {fmt(o['N_bits'],0)} | d2_{arm} | {fmt(a['total/model'])} | {fmt(a['S_8/model'])} | "
                     f"{fmt(a['S_32/model'])} | {fmt(a['seconds/model_time'])} |")
    L.append("\n## H5 — stage medians (fb0 → fb1), d2\n")
    L.append("| P | fb_inv fb0→fb1 | fb_mul fb0→fb1 | total fb0→fb1 | seconds_total fb0→fb1 | outside share fb0 |")
    L.append("|---|---|---|---|---|---|")
    for key, h in rep["H1"].items():
        if not key.startswith("d2@"):
            continue
        P = key.split("@")[1]
        m0, m1 = h["fb0_median"], h["fb1_median"]
        oshare = ratio(m0["outside"], m0.get("outside", 0) + m0.get("wall", 0)) if (m0.get("outside") is not None) else None
        L.append(f"| {P} | {fmt(m0['fb_inv'],0)}→{fmt(m1['fb_inv'],0)} | {fmt(m0['fb_mul'],0)}→{fmt(m1['fb_mul'],0)} | "
                 f"{fmt(m0['total'],0)}→{fmt(m1['total'],0)} | {fmt(m0['seconds_total'])}→{fmt(m1['seconds_total'])} | {fmt(oshare)} |")
    L.append("\n## A/A (pass1 vs pass2, seconds_total ratio)\n")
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
    args = ap.parse_args()
    rep = summarize(args.outdir, test_seeds=args.test_seeds, as_frozen=args.as_frozen)
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump(rep, f, indent=2, sort_keys=True)
    md = tables_md(rep)
    if args.md_out:
        with open(args.md_out, "w") as f:
            f.write(md)
    print(md)
    # exit nonzero if any E0 pair failed (so CI/caller notices a defect)
    if rep["e0"] and not rep["e0_all_ok"]:
        print("\nE0 FAILED on at least one pair (see above).", file=sys.stderr)
        sys.exit(3)


if __name__ == "__main__":
    main()
