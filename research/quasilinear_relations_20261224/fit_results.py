#!/usr/bin/env python3
"""Fit only preregistered complete cells and emit the exact requested result tuple."""

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path


def fit(points):
    points = [(b, w) for b, w in points if b > 1 and w > 0]
    if len({b for b, _ in points}) < 2:
        return None
    xs = [math.log(b) for b, _ in points]
    ys = [math.log(w) for _, w in points]
    mean_x = sum(xs) / len(xs)
    mean_y = sum(ys) / len(ys)
    denominator = sum((x - mean_x) ** 2 for x in xs)
    if denominator == 0:
        return None
    slope = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys)) / denominator
    intercept = mean_y - slope * mean_x
    residual = sum((y - intercept - slope * x) ** 2 for x, y in zip(xs, ys))
    return {"exponent": slope, "intercept": intercept, "samples": len(points), "rss": residual}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    records = []
    with (args.run / "rows.jsonl").open() as handle:
        for line in handle:
            raw = json.loads(line)
            run = raw["runs"][0]
            report = run.get("report")
            if report is None:
                report = {
                    **raw["cell"],
                    "complete": False,
                    "status": "timeout" if run["timed_out"] else "no_report",
                }
            report["timed_out"] = run["timed_out"]
            report["mathematical_json_equal"] = raw.get("mathematical_json_equal")
            report["replay_json_equal"] = raw.get("replay_json_equal")
            records.append(report)
    pair = {(r["bits"], r["seed"], r["beta"]): r for r in records if r.get("arm") == "pair"}
    partial = {(r["bits"], r["seed"], r["beta"]): r for r in records if r.get("arm") == "partial"}
    fit_points = defaultdict(list)
    la_points = defaultdict(list)
    for row in records:
        if not row.get("complete") or not row.get("eligible_sub_rho") or row.get("bits") != 24:
            continue
        if row.get("beta") not in (0.25, 1 / 3):
            continue
        fit_points[row["arm"]].append((row["b"], row["collection_work"]))
        if row.get("la_work", 0) > 0:
            la_points[row["arm"]].append((row["b"], row["la_work"]))
    relation_fits = {arm: fit(points) for arm, points in fit_points.items()}
    la_fits = {arm: fit(points) for arm, points in la_points.items()}
    output_rows = []
    for row in sorted(records, key=lambda r: (r["bits"], r["seed"], r["beta"], r.get("arm", ""))):
        arm = row.get("arm")
        baseline = pair.get((row["bits"], row["seed"], row["beta"]))
        walk_partial = partial.get((row["bits"], row["seed"], row["beta"]))
        ratio_pair = None
        ratio_partial = None
        if row.get("complete") and baseline and baseline.get("complete") and baseline.get("total_work", 0) > 0:
            ratio_pair = row["total_work"] / baseline["total_work"]
        if row.get("complete") and walk_partial and walk_partial.get("complete") and walk_partial.get("total_work", 0) > 0:
            ratio_partial = row["total_work"] / walk_partial["total_work"]
        relation_fit = relation_fits.get(arm)
        la_fit = la_fits.get(arm)
        exact = {
            "bits": row["bits"],
            "seed": row.get("seed"),
            "beta": row.get("beta"),
            "arm": arm,
            "B": row.get("b"),
            "d_solv": row.get("d_solv", 2),
            "trace_muls_per_trial": row.get("trace_muls_per_trial"),
            "indep_rank": row.get("indep_rank", row.get("rank", 0)),
            "complete": row.get("complete", False),
            "eligible_sub_rho": row.get("eligible_sub_rho", False),
            "rel_eta": relation_fit["exponent"] - 1 if relation_fit else None,
            "la_kappa": la_fit["exponent"] if la_fit else None,
            "collection_work": row.get("collection_work"),
            "la_work": row.get("la_work"),
            "total_work": row.get("total_work"),
            "ratio_vs_pair": ratio_pair,
            "ratio_vs_walk_partial": ratio_partial,
            "ratio_vs_rho": row.get("ratio_vs_rho") if row.get("complete") and row.get("rho_correct") else None,
            "rho_correct": row.get("rho_correct"),
            "witness_failures": row.get("failed_replay"),
            "repeatable": row.get("mathematical_json_equal"),
            "quadratics": row.get("quadratics"),
            "raw_hits": row.get("raw_hits"),
            "observed_acceptance": (
                row.get("raw_hits", 0) / row["quadratics"]
                if row.get("quadratics", 0) > 0
                else None
            ),
        }
        output_rows.append(exact)
    semaev_fit = relation_fits.get("semaev")
    complete_semaev = [r for r in output_rows if r["arm"] == "semaev" and r["complete"] and r["eligible_sub_rho"]]
    wins = [r for r in complete_semaev if r["ratio_vs_pair"] is not None and r["ratio_vs_pair"] < 1]
    if wins and semaev_fit and semaev_fit["exponent"] < 2:
        decision = "fixed-degree trace replay beats the paired incumbent at the measured eligible scope"
    elif complete_semaev:
        decision = "fixed-degree trace replay does not clear the incumbent/subquadratic gate; the p/B^m splitting-density wall is observed at the measured scope"
    else:
        decision = "no eligible Semaev cell completed rank B+1; scaling and ratio claims remain censored"
    result = {
        "schema": "quasilinear-relations-fit/v1",
        "eligibility": "complete == true and B <= r^(3/8); fixed-p 24-bit beta in {0.25,1/3} for exponent fits",
        "relation_fits": relation_fits,
        "la_fits": la_fits,
        "decision": decision,
        "claim_status": "[pcc:unverified]",
        "rows": output_rows,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True))
    lines = [
        "# Quasilinear relation ladder results",
        "",
        "All outcomes are `[pcc:unverified]`. Exponents use only complete eligible fixed-24-bit cells.",
        "",
        f"Decision: {decision}.",
        "",
        "| bits | seed | beta | arm | B | d_solv | trace muls/trial | rank | rel_eta | la_kappa | ratio pair | ratio partial | ratio rho | complete |",
        "|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in output_rows:
        def fmt(value):
            return "null" if value is None else (f"{value:.6g}" if isinstance(value, float) else str(value))
        lines.append(
            f"| {row['bits']} | {row['seed']} | {fmt(row['beta'])} | {row['arm']} | {fmt(row['B'])} | "
            f"{row['d_solv']} | {fmt(row['trace_muls_per_trial'])} | {row['indep_rank']} | "
            f"{fmt(row['rel_eta'])} | {fmt(row['la_kappa'])} | {fmt(row['ratio_vs_pair'])} | "
            f"{fmt(row['ratio_vs_walk_partial'])} | {fmt(row['ratio_vs_rho'])} | {row['complete']} |"
        )
    args.out.with_suffix(".md").write_text("\n".join(lines) + "\n")
    print(json.dumps({"decision": decision, "relation_fits": relation_fits, "la_fits": la_fits}, indent=2))


if __name__ == "__main__":
    main()
