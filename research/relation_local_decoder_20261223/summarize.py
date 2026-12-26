#!/usr/bin/env python3
"""Tabulate and validate frozen RLD rows; mathematical work is in Rust."""

import argparse
import collections
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("raw", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("tables", type=Path)
    args = parser.parse_args()
    rows = [json.loads(line) for line in args.raw.read_text().splitlines() if line]
    by_arm = collections.Counter(row["arm"] for row in rows)
    statuses = collections.Counter((row["arm"], row["status"]) for row in rows)
    actual = [row for row in rows if row["arm"] == "actual_candidate"]
    direct = [row for row in rows if row["arm"] == "direct_join"]
    planted = [row for row in rows if row["arm"] == "planted_positive"]
    null_acceptances = [row["case_id"] + "/" + str(row["replicate"]) for row in rows if row["arm"] in {"wrong_d_null", "random_permutation_null"} and row["exact"]]
    planted_failures = [row["case_id"] + "/" + str(row["replicate"]) for row in planted if not row["exact"]]
    direct_failures = [row["case_id"] + "/" + str(row["replicate"]) for row in direct if not row["exact"]]
    candidate_query_violations = [row["case_id"] + "/" + str(row["replicate"]) for row in actual if row["cost"]["queries"] > 6]
    enumeration_violations = [row["case_id"] + "/" + str(row["replicate"]) for row in actual if row["full_enumeration_reference"]]
    gate_rows = [row for row in actual if row["instance"] and row["instance"]["r"] > 6]
    escalation_rows = [row for row in rows if row["arm"] == "escalation_decision"]
    escalation_admitted = any(row["case_id"].startswith("p") and row["arm"] == "actual_candidate" and int(row["case_id"][1:]) in {47, 71, 107} for row in rows)
    expected_admission = bool(gate_rows) and all(row["gate"] and row["gate"]["below_gate"] for row in gate_rows)
    summary = {
        "schema": "rld.summary/v1",
        "study_id": rows[0]["study_id"] if rows else "RLD-20261223-v1",
        "claim_status": "pcc:unverified",
        "rows": len(rows),
        "by_arm": dict(sorted(by_arm.items())),
        "statuses": {arm + "/" + status: count for (arm, status), count in sorted(statuses.items())},
        "actual_exact": sum(row["exact"] for row in actual),
        "actual_below_gate": sum(bool(row["gate"] and row["gate"]["below_gate"]) for row in actual),
        "direct_exact": sum(row["exact"] for row in direct),
        "planted_exact": sum(row["exact"] for row in planted),
        "null_acceptances": null_acceptances,
        "planted_failures": planted_failures,
        "direct_failures": direct_failures,
        "candidate_query_violations": candidate_query_violations,
        "candidate_enumeration_violations": enumeration_violations,
        "escalation_admitted": escalation_admitted,
        "escalation_rows": [row["status"] for row in escalation_rows],
        "validation": {
            "nulls_rejected": not null_acceptances,
            "planted_controls_exact": bool(planted) and not planted_failures,
            "direct_join_exact": bool(direct) and not direct_failures,
            "candidate_query_cap": not candidate_query_violations,
            "candidate_no_enumeration": not enumeration_violations,
            "escalation_rule": escalation_admitted == expected_admission,
        },
    }
    args.summary.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    lines = [
        "# RLD-20261223-v1 tables",
        "",
        "All rows and derived summaries are `[pcc:unverified]`. Units are the frozen accounting units, not wall time.",
        "",
        "## Actual coordinate-only targets",
        "",
        "| p | r | replicate | status | exact | queries | scalar muls | candidate units | direct units | below gate |",
        "|---:|---:|---:|---|:---:|---:|---:|---:|---:|:---:|",
    ]
    for row in sorted(actual, key=lambda row: (row["instance"]["p"], row["replicate"])):
        instance = row["instance"]
        gate = row["gate"] or {}
        lines.append(
            f"| {instance['p']} | {instance['r']} | {row['replicate']} | {row['status']} | {str(row['exact']).lower()} | "
            f"{row['cost']['queries']} | {row['cost']['scalar_muls']} | {row['total_units']} | {row['direct_join_units']} | {str(gate.get('below_gate', False)).lower()} |"
        )
    lines += [
        "",
        "## Synthetic planted positive controls",
        "",
        "| r | replicate | status | queries | scalar muls | units | model direct units | below synthetic gate |",
        "|---:|---:|---|---:|---:|---:|---:|:---:|",
    ]
    for row in sorted(planted, key=lambda row: (int(row["case_id"].removeprefix("synthetic_r")), row["replicate"])):
        gate = row["gate"] or {}
        lines.append(
            f"| {row['case_id'].removeprefix('synthetic_r')} | {row['replicate']} | {row['status']} | "
            f"{row['cost']['queries']} | {row['cost']['scalar_muls']} | {row['total_units']} | {row['direct_join_units']} | {str(gate.get('below_gate', False)).lower()} |"
        )
    lines += ["", "## Validation", "", "```json", json.dumps(summary["validation"], indent=2, sort_keys=True), "```", ""]
    args.tables.write_text("\n".join(lines))
    if not all(summary["validation"].values()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
