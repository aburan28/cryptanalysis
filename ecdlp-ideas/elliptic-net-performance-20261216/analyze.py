#!/usr/bin/env python3
"""Lay out the recorded values of the elliptic-net performance run.

Reads the JSONL the Rust runners wrote and prints the metric table and the
least-squares fits of PROTOCOL.md section 3. It computes no research
quantity: every input is a count or a duration a runner recorded.

    python3 -I analyze.py results/arm_a_primary.jsonl results/arm_a_aa.jsonl \
            --eds results/arm_b_eds.jsonl --rho results/arm_r_rho.json --out metrics.json
"""
import argparse, json, math, statistics, sys


def fit(xs, ys):
    """Least-squares slope, intercept, slope standard error and R^2."""
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return None
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    intercept = my - slope * mx
    resid = [y - (intercept + slope * x) for x, y in zip(xs, ys)]
    sse = sum(r * r for r in resid)
    sst = sum((y - my) ** 2 for y in ys)
    se = math.sqrt(sse / (n - 2) / sxx) if n > 2 else float("nan")
    r2 = 1 - sse / sst if sst > 0 else float("nan")
    return {"slope": slope, "intercept": intercept, "slope_se": se, "r2": r2, "n": n}


def load_a(paths):
    rows = []
    for p in paths:
        for line in open(p, encoding="utf-8"):
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            if d.get("kind") not in ("koblitz", "fp"):
                continue
            p2 = d["p2"]
            p1_evals = sum(b["omega_evals"] for b in d["p1"])
            p1_wall = sum(b["wall_s"] for b in d["p1"])
            rows.append({
                "label": d["label"], "family": d["label"].split("|")[0],
                "bits": d["bits"], "order": d["m"], "blocks": d["blocks"],
                "path": p2["path"],
                "p1_omega_evals": p1_evals, "p1_wall_s": p1_wall,
                "p2_omega_evals": p2["omega_evals"], "p2_queries": p2["queries"],
                "p2_wall_s": p2["wall_s"], "wall_s": d["wall_s"],
                "order_matches": p2["order_matches"], "log_matches": p2["log_matches"],
                "control_log": (d.get("control") or {}).get("log", "absent"),
                "source": p,
            })
    return rows


def agg(rows, key):
    vals = [r[key] for r in rows]
    return {"min": min(vals), "median": statistics.median(vals), "max": max(vals), "n": len(vals)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("arm_a", nargs="+")
    ap.add_argument("--aa", default=None, help="A/A results file (excluded from the primary fits)")
    ap.add_argument("--eds", default=None)
    ap.add_argument("--rho", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    rows = load_a(a.arm_a)
    aa_rows = load_a([a.aa]) if a.aa else []
    out = {"study": "elliptic-net-performance-20261216"}

    sphere = [r for r in rows if r["path"] == ["sphere"]]
    skipped = [r for r in rows if r["path"] != ["sphere"]]
    out["cells_total"] = len(rows)
    out["cells_sphere"] = len(sphere)
    out["cells_excluded"] = [{"label": r["label"], "path": r["path"], "order": r["order"],
                              "blocks": r["blocks"], "reason": "enumerated path: no sphere search (Amendment 1)"}
                             for r in skipped]
    out["controls"] = {
        "positive_order_and_log_match": all(r["order_matches"] and r["log_matches"] for r in rows),
        "negative_control_returned_a_log_on_sphere_cells":
            [r["label"] for r in sphere if r["control_log"] not in (None, "absent")],
        "negative_control_returned_a_log_on_excluded_cells":
            [r["label"] for r in skipped if r["control_log"] not in (None, "absent")],
    }

    # M1, M2 per cell and aggregated by family
    for r in rows:
        r["us_per_p1_omega"] = 1e6 * r["p1_wall_s"] / r["p1_omega_evals"] if r["p1_omega_evals"] else None
        r["us_per_query"] = 1e6 * r["p2_wall_s"] / r["p2_queries"] if r["p2_queries"] else None
        r["us_per_p2_omega"] = 1e6 * r["p2_wall_s"] / r["p2_omega_evals"] if r["p2_omega_evals"] else None
    out["cells"] = rows

    fams = {}
    for fam in sorted({r["family"] for r in sphere}):
        fr = [r for r in sphere if r["family"] == fam]
        sizes = sorted({r["order"] for r in fr})
        f = {
            "sizes": sizes,
            "m1_us_per_p1_omega": agg([r for r in fr if r["us_per_p1_omega"]], "us_per_p1_omega"),
            "m2_us_per_query": agg([r for r in fr if r["us_per_query"]], "us_per_query"),
            "m3_e_C": fit([math.log2(r["order"]) for r in fr], [math.log2(r["p2_omega_evals"]) for r in fr]),
            "m4_e_W": fit([math.log2(r["order"]) for r in fr], [math.log2(r["p2_wall_s"]) for r in fr]),
            "queries_fit": fit([math.log2(r["order"]) for r in fr], [math.log2(r["p2_queries"]) for r in fr]),
            "m1_fit_vs_bits": fit([math.log2(r["bits"]) for r in fr],
                                  [math.log2(r["us_per_p1_omega"]) for r in fr if True] if all(r["us_per_p1_omega"] for r in fr) else []),
        }
        fams[fam] = f
    out["families"] = fams

    if aa_rows:
        aa_sphere = [r for r in aa_rows if r["path"] == ["sphere"]]
        for r in aa_sphere:
            r["us_per_p1_omega"] = 1e6 * r["p1_wall_s"] / r["p1_omega_evals"] if r["p1_omega_evals"] else None
            r["us_per_query"] = 1e6 * r["p2_wall_s"] / r["p2_queries"] if r["p2_queries"] else None
        out["aa"] = {
            "cells": aa_sphere,
            "m1_by_family": {fam: agg([r for r in aa_sphere if r["family"] == fam and r["us_per_p1_omega"]], "us_per_p1_omega")
                             for fam in sorted({r["family"] for r in aa_sphere})},
            "fp_e_C": fit([math.log2(r["order"]) for r in aa_sphere if r["family"] == "fp"],
                          [math.log2(r["p2_omega_evals"]) for r in aa_sphere if r["family"] == "fp"]),
            "m1_us_per_p1_omega": agg([r for r in aa_sphere if r["us_per_p1_omega"]], "us_per_p1_omega"),
        }
        # Noise floor on the fitted exponents, A/A against the primary run
        # restricted to the sizes the A/A panel actually covers.  The full
        # primary fit spans a wider range, so comparing it with the A/A fit
        # directly would read a range effect as seed noise.
        aa_bits = sorted({r["bits"] for r in aa_sphere if r["family"] == "fp"})
        matched = {}
        for name, rs in (("primary", [r for r in sphere if r["family"] == "fp" and r["bits"] in aa_bits]),
                         ("aa", [r for r in aa_sphere if r["family"] == "fp"])):
            matched[name] = {
                "bits": aa_bits, "n": len(rs),
                "e_C": fit([math.log2(r["order"]) for r in rs],
                           [math.log2(r["p2_omega_evals"]) for r in rs]),
                "e_W": fit([math.log2(r["order"]) for r in rs],
                           [math.log2(r["p2_wall_s"]) for r in rs]),
                "us_per_p1_omega": agg([r for r in rs if r["us_per_p1_omega"]], "us_per_p1_omega"),
            }
        for k in ("e_C", "e_W"):
            matched[f"abs_difference_{k}"] = abs(matched["primary"][k]["slope"] - matched["aa"][k]["slope"])
        out["aa"]["matched_range"] = matched

    if a.eds:
        eds = [json.loads(l) for l in open(a.eds, encoding="utf-8") if l.strip()]
        eds = [d for d in eds if "error" not in d]
        out["arm_b"] = {
            "cells": eds,
            "analyze_fit_vs_p": fit([math.log2(d["p"]) for d in eds], [math.log2(d["analyze_s"]) for d in eds]),
            "sequence_fit_vs_terms": fit([math.log2(d["eds_terms"]) for d in eds], [math.log2(d["eds_sequence_s"]) for d in eds]),
            "ns_per_eds_term": agg([{"v": 1e9 * d["eds_sequence_s"] / d["eds_terms"]} for d in eds], "v"),
            "apparition_consistent": all(d["apparition_consistent"] for d in eds),
            "mult_law_holds": all(d["mult_law_holds"] for d in eds),
        }

    if a.rho:
        rho = json.load(open(a.rho, encoding="utf-8"))
        insts = []
        for inst in rho.get("instances", []):
            row = {"regime": inst["regime"], "instance": inst["instance"], "r": inst["r"],
                   "log2_r": inst["log2_r"], "cofactor": inst.get("cofactor")}
            for w in inst.get("walks", []):
                row[w["walk"]] = {"mean_gae": w.get("mean_gae"), "mean_s": w.get("mean_s"),
                                  "mean_wall_ms": w.get("mean_wall_ms"), "runs": w.get("runs"),
                                  "all_verified": w.get("all_verified")}
            insts.append(row)
        out["arm_r"] = {"source": a.rho, "config": rho.get("config"), "fits": rho.get("fits"),
                        "all_verified": rho.get("all_verified"), "instances": insts}

    print(json.dumps(out, indent=1, default=str))
    if a.out:
        json.dump(out, open(a.out, "w", encoding="utf-8"), indent=1, default=str)


if __name__ == "__main__":
    main()
