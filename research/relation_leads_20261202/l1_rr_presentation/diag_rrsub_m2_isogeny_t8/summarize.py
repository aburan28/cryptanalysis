#!/usr/bin/env python3
"""Summarise the post-hoc rrsub memory diagnostic (not a gate input).

Checks the diagnostic's raw rows against the phase-1 raw rows (same seed and
per-cell seed derivation, so max_cols, n_vars, solving_degree_max and x_r
must agree exactly), then lists rrsub's rows with the paired raw/rrsub
max_cols on the rows both completed, and each arm's wall time and peak RSS.
Writes summary.json next to this script.
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PHASE1 = HERE.parent / "runs/LEAD-pkm-rrsub-presentation-20261202/20261202T090559Z-phase1/cells/pkm-m2/baseline.jsonl"
KEYS = ("max_cols", "n_vars", "solving_degree_max", "x_r", "planted_ok", "timed_out")


def rows(path):
    out = {}
    for line in open(path):
        r = json.loads(line)
        if "summary" in r or r.get("control") != "tower":
            continue
        if r.get("kind") == "isogeny" and r.get("t") == 8:
            out[(r.get("target"), r.get("target_index"))] = r
    return out


def main():
    p1 = rows(PHASE1)
    raw = rows(HERE / "raw.jsonl")
    sub = rows(HERE / "rrsub.jsonl")
    status = {a: json.load(open(HERE / f"{a}.status.json")) for a in ("raw", "rrsub")}
    mism = [[list(k), x, p1[k].get(x), raw[k].get(x)] for k in sorted(raw) if k in p1
            for x in KEYS if x != "timed_out" and p1[k].get(x) != raw[k].get(x)]
    table, logs = [], []
    for k in sorted(set(raw) | set(sub)):
        r, s = raw.get(k, {}), sub.get(k, {})
        row = {"target": k[0], "target_index": k[1],
               "raw_max_cols": r.get("max_cols"), "raw_timed_out": r.get("timed_out"),
               "rrsub_max_cols": s.get("max_cols"), "rrsub_timed_out": s.get("timed_out"),
               "rrsub_present": bool(s), "rrsub_planted_ok": s.get("planted_ok"),
               "rrsub_solving_degree_max": s.get("solving_degree_max"), "rrsub_n_vars": s.get("n_vars")}
        if r and s and not r.get("timed_out") and not s.get("timed_out") and r.get("max_cols") and s.get("max_cols"):
            row["raw_over_rrsub"] = r["max_cols"] / s["max_cols"]
            logs.append(math.log(row["raw_over_rrsub"]))
        table.append(row)
    summary = {
        "schema": "rel-leads-l1-diag/v1",
        "what": "post-hoc, not a gate input: m = 2 isogeny t = 8 rows rerun one job at a time, 11 GiB ceiling",
        "replay_vs_phase1_raw": {"compared": sum(1 for k in raw if k in p1), "mismatches": mism},
        "status": {a: {x: status[a][x] for x in ("status", "wall_seconds", "peak_rss_gib", "killed_by",
                                                 "memory_ceiling_gib")} for a in status},
        "rows": table,
        "completed_both": len(logs),
        "raw_over_rrsub_geomean_completed": math.exp(sum(logs) / len(logs)) if logs else None,
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps({k: summary[k] for k in ("replay_vs_phase1_raw", "status", "completed_both",
                                              "raw_over_rrsub_geomean_completed")}, indent=1))
    for row in table:
        print(row)


if __name__ == "__main__":
    main()
