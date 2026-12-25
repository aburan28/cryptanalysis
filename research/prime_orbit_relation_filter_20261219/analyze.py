#!/usr/bin/env python3
import argparse
import json
import math
from pathlib import Path
import statistics

TIMING_FIELDS = {"label", "relation_wall_s", "e2e_wall_s"}


def semantic(payload):
    return {k: v for k, v in payload.items() if k not in TIMING_FIELDS}


def geometric_mean(values):
    return math.exp(statistics.fmean(math.log(x) for x in values))


def t_critical_975(df):
    table = [12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262,
             2.228, 2.201, 2.179, 2.160, 2.145, 2.131, 2.120, 2.110, 2.101,
             2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052,
             2.048, 2.045, 2.042]
    if df <= len(table):
        return table[df - 1]
    return 2.042 - (df - 30) * 0.0024


def main():
    p = argparse.ArgumentParser()
    p.add_argument("rows")
    p.add_argument("--out", required=True)
    args = p.parse_args()
    records = [json.loads(line) for line in Path(args.rows).read_text().splitlines() if line]
    by_cell = {}
    failures = []
    for r in records:
        by_cell.setdefault(r["cell_index"], {})[(r["cycle"], r["position"], r["arm"])] = r
        if r["exit_status"] != 0 or "payload" not in r:
            failures.append({"reason": "invocation", "cell": r["cell_index"], "cycle": r["cycle"],
                             "position": r["position"], "arm": r["arm"],
                             "exit_status": r["exit_status"]})
    cell_results = []
    for cell_index, rows in sorted(by_cell.items()):
        cell = next(iter(rows.values()))["cell"]
        ratios = []
        for cycle in range(3):
            try:
                a0 = rows[(cycle, 0, "A")]
                b1 = rows[(cycle, 1, "B")]
                b2 = rows[(cycle, 2, "B")]
                a3 = rows[(cycle, 3, "A")]
            except KeyError:
                failures.append({"reason": "missing-row", "cell": cell_index, "cycle": cycle})
                continue
            for a, b in [(a0, b1), (a3, b2)]:
                if "payload" not in a or "payload" not in b:
                    continue
                if semantic(a["payload"]) != semantic(b["payload"]):
                    failures.append({"reason": "semantic-mismatch", "cell": cell_index,
                                     "cycle": cycle, "a_position": a["position"],
                                     "b_position": b["position"]})
                av = a["payload"]["relation_wall_s"]
                bv = b["payload"]["relation_wall_s"]
                ratios.append(bv / av)
        result = {"cell_index": cell_index, "cell": cell, "ratios": ratios}
        if ratios:
            result["median_ratio"] = statistics.median(ratios)
            result["geometric_mean_ratio"] = geometric_mean(ratios)
            cell_results.append(result)
    medians = [r["median_ratio"] for r in cell_results if "median_ratio" in r]
    summary = {"cells": len(cell_results), "failures": failures}
    if medians:
        logs = [math.log(x) for x in medians]
        mean = statistics.fmean(logs)
        sd = statistics.stdev(logs) if len(logs) > 1 else 0.0
        se = sd / math.sqrt(len(logs))
        t = t_critical_975(len(logs) - 1)
        summary.update({
            "pooled_geometric_mean": math.exp(mean),
            "log_ratio_mean": mean,
            "log_ratio_sd": sd,
            "ci95_ratio": [math.exp(mean - t * se), math.exp(mean + t * se)],
            "t_critical_975": t,
            "cells_below_one": sum(x < 1 for x in medians),
        })
        subgroups = {}
        for r in cell_results:
            if "median_ratio" not in r:
                continue
            key = f"{r['cell']['kind']}/{r['cell']['mode']}"
            subgroups.setdefault(key, []).append(r["median_ratio"])
        summary["subgroups"] = {
            key: {"n": len(v), "geometric_mean": geometric_mean(v),
                  "min": min(v), "max": max(v)}
            for key, v in sorted(subgroups.items())
        }
        upper = summary["ci95_ratio"][1]
        subgroup_values = [v["geometric_mean"] for v in summary["subgroups"].values()]
        if failures:
            decision = "inconclusive-correctness-or-censored"
        elif upper < 1 and summary["pooled_geometric_mean"] <= 0.90 and max(subgroup_values) <= 1:
            decision = "positive-engineering"
        elif summary["pooled_geometric_mean"] >= 1 or max(subgroup_values) > 1.05:
            decision = "negative-for-this-protocol"
        else:
            decision = "inconclusive"
        summary["decision"] = decision
    out = {"schema": "prime-orbit-relation-filter-analysis/v1", "summary": summary,
           "cell_results": cell_results}
    Path(args.out).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
