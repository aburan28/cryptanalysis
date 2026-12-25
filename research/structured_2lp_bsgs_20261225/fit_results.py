#!/usr/bin/env python3
"""Admission-controlled analysis for the frozen structured 2LP BSGS panel."""

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path


def admitted(row):
    replay = row.get("replay") or {}
    return bool(
        row.get("complete")
        and row.get("correct") is True
        and row.get("rank") == row.get("b", 0) + 1
        and row.get("repeatable") is True
        and row.get("replay_repeatable") is True
        and not row.get("timed_out")
        and 0 < row.get("complete_work", 0) <= 100_000_000
        and row.get("failed_replay") == 0
        and row.get("failed_partial_replay") == 0
        and replay.get("failed") == 0
        and replay.get("partials_failed") == 0
        and replay.get("target_replayed") is True
        and replay.get("replayed") == replay.get("relations")
        and replay.get("partials_replayed") == replay.get("partials")
    )


def fit(points):
    points = [(b, w) for b, w in points if b > 1 and w > 0]
    if len({b for b, _ in points}) < 2:
        return None
    xs = [math.log(b) for b, _ in points]
    ys = [math.log(w) for _, w in points]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    denominator = sum((x - mx) ** 2 for x in xs)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denominator
    intercept = my - slope * mx
    rss = sum((y - intercept - slope * x) ** 2 for x, y in zip(xs, ys))
    return {"exponent": slope, "intercept": intercept, "rss": rss, "samples": len(points), "distinct_b": len({b for b, _ in points})}


def median(values):
    values = sorted(values)
    if not values:
        return None
    n = len(values)
    return values[n // 2] if n % 2 else (values[n // 2 - 1] + values[n // 2]) / 2


def paired_summary(pairs):
    pairs = [(candidate, reference) for candidate, reference in pairs if candidate > 0 and reference > 0]
    ratios = [candidate / reference for candidate, reference in pairs]
    wins = sum(candidate < reference for candidate, reference in pairs)
    losses = sum(candidate > reference for candidate, reference in pairs)
    ties = sum(candidate == reference for candidate, reference in pairs)
    n = wins + losses
    k = min(wins, losses)
    p = min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2**n) if n else None
    return {"pairs": len(pairs), "candidate_lower": wins, "candidate_higher": losses, "ties": ties, "median_ratio": median(ratios), "min_ratio": min(ratios) if ratios else None, "max_ratio": max(ratios) if ratios else None, "two_sided_sign_p": p}


def fmt(value):
    if value is None:
        return "null"
    return f"{value:.8g}" if isinstance(value, float) else str(value)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    with (args.run / "rows.jsonl").open() as handle:
        for line in handle:
            raw = json.loads(line)
            run = raw["runs"][0]
            row = run.get("report") or {**raw["cell"], "complete": False}
            row["timed_out"] = run["timed_out"]
            row["repeatable"] = raw.get("mathematical_json_equal")
            row["replay_repeatable"] = raw.get("replay_json_equal")
            row["admitted"] = admitted(row)
            rows.append(row)
    complete_points = defaultdict(list)
    reporter_points = defaultdict(list)
    for row in rows:
        if not row["admitted"]:
            continue
        complete_points[row["arm"]].append((row["b"], row["complete_work"]))
        if row.get("reporter_work", 0) > 0:
            reporter_points[row["arm"]].append((row["b"], row["reporter_work"]))
    d1 = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "d1" and row["admitted"]}
    c = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "c" and row["admitted"]}
    keys = sorted(set(d1) & set(c))
    complete_pairs = [(c[key]["complete_work"], d1[key]["complete_work"]) for key in keys]
    reporter_pairs = [(c[key]["reporter_work"], d1[key]["reporter_work"]) for key in keys if c[key].get("reporter_work", 0) > 0 and d1[key].get("reporter_work", 0) > 0]
    compression_rungs = sorted({row["bits"] for row in rows if row["arm"] == "c" and (row.get("reporter_preflight") or {}).get("m", 10**18) <= (row.get("reporter_preflight") or {}).get("s", 0) / 2})
    result = {
        "schema": "structured-2lp-bsgs-fit/v1",
        "claim_status": "[pcc:unverified]",
        "admission": "rank B+1, correct target, complete replay, within cap, repeat and replay equality",
        "complete_fits": {arm: fit(points) for arm, points in complete_points.items()},
        "reporter_fits": {arm: fit(points) for arm, points in reporter_points.items()},
        "c_vs_d1_complete": paired_summary(complete_pairs),
        "c_vs_d1_reporter": paired_summary(reporter_pairs),
        "compression_rungs_m_at_most_half_s": compression_rungs,
        "compression_eligible": len(compression_rungs) >= 3,
        "lower_bound": "Omega(sqrt(rB))=Omega(B^2) for r=Theta(B^3); no strict-subquadratic or sub-rho claim",
        "rows": rows,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    lines = [
        "# Structured 2LP BSGS results",
        "",
        "All outcomes are `[pcc:unverified]`. Only admitted cells enter fits or paired ratios.",
        "",
        f"Compression eligibility (at least three M<=S/2 rungs): {result['compression_eligible']}; rungs {compression_rungs}.",
        "",
        "## Fits",
        "",
        "```json",
        json.dumps({"complete": result["complete_fits"], "reporter": result["reporter_fits"], "c_vs_d1_complete": result["c_vs_d1_complete"], "c_vs_d1_reporter": result["c_vs_d1_reporter"]}, indent=2),
        "```",
        "",
        "| bits | seed | arm | B | L | M | S | G | Q0 | rank | reporter work | complete work | admitted |",
        "|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in sorted(rows, key=lambda item: (item["bits"], item["seed"], item["arm"])):
        pre = row.get("reporter_preflight") or {}
        lines.append(f"| {row['bits']} | {row['seed']} | {row['arm']} | {row.get('b')} | {row.get('pool_size')} | {fmt(pre.get('m'))} | {fmt(pre.get('s'))} | {fmt(pre.get('g'))} | {fmt(pre.get('q0'))} | {fmt(row.get('rank'))} | {fmt(row.get('reporter_work'))} | {fmt(row.get('complete_work'))} | {row['admitted']} |")
    args.out.with_suffix(".md").write_text("\n".join(lines) + "\n")
    print(json.dumps({key: result[key] for key in ["complete_fits", "reporter_fits", "c_vs_d1_complete", "c_vs_d1_reporter", "compression_rungs_m_at_most_half_s"]}, indent=2))


if __name__ == "__main__":
    main()
