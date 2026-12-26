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


def write_visuals(result, output):
    arms = ["d0", "d1", "c"]
    counts = {arm: sum(row["admitted"] for row in result["rows"] if row["arm"] == arm) for arm in arms}
    bars = []
    maximum = max(counts.values()) or 1
    for index, arm in enumerate(arms):
        height = 180 * counts[arm] / maximum
        x = 90 + index * 240
        bars.append(f'<rect x="{x}" y="{240-height}" width="100" height="{height}" fill="#3568a8"/>')
        bars.append(f'<text x="{x+50}" y="265" text-anchor="middle">{arm}</text>')
        bars.append(f'<text x="{x+50}" y="{230-height}" text-anchor="middle">{counts[arm]}</text>')
    output.with_suffix(".svg").write_text(f'''<svg xmlns="http://www.w3.org/2000/svg" width="850" height="340" viewBox="0 0 850 340">
<rect width="100%" height="100%" fill="white"/><text x="30" y="35" font-family="sans-serif" font-size="20">Structured 2LP: admitted complete cells</text>
<line x1="50" y1="240" x2="800" y2="240" stroke="black"/>{''.join(bars)}
<text x="30" y="305" font-family="sans-serif" font-size="12">Source: results.json and frozen rows; [pcc:unverified]</text></svg>''')
    lines = ["Structured two-lane 2LP BSGS", "[pcc:unverified]", f"Admitted D0/D1/C: {counts['d0']}/{counts['d1']}/{counts['c']}", f"Compression eligible: {result['compression_eligible']}"]
    for arm, fitted in sorted(result["complete_fits"].items()):
        if fitted:
            lines.append(f"{arm} complete exponent {fitted['exponent']:.6f}, n={fitted['samples']}")
    for arm, fitted in sorted(result["reporter_fits"].items()):
        if fitted:
            lines.append(f"{arm} reporter exponent {fitted['exponent']:.6f}, n={fitted['samples']}")
    lines.append("No strict-subquadratic or sub-rho claim; see REPORT.md and results.json.")
    stream_lines = ["BT", "/F1 10 Tf", "45 800 Td", "14 TL"]
    for line in lines:
        escaped = line.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        stream_lines.append(f"({escaped}) Tj T*")
    stream_lines.append("ET")
    stream_lines.append("0.2 0.2 0.2 RG 45 120 m 550 120 l S")
    for index, arm in enumerate(arms):
        height = 120 * counts[arm] / maximum
        x = 90 + index * 160
        stream_lines.append(f"0.21 0.41 0.66 rg {x} 120 70 {height:.2f} re f")
        stream_lines.append(f"BT /F1 9 Tf 0 0 0 rg {x} 105 Td ({arm}) Tj ET")
    stream = "\n".join(stream_lines).encode("latin-1", "replace")
    objects = [b"<< /Type /Catalog /Pages 2 0 R >>", b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>", b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 842] /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>", b"<< /Length " + str(len(stream)).encode() + b" >>\nstream\n" + stream + b"\nendstream", b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>"]
    data = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for index, obj in enumerate(objects, 1):
        offsets.append(len(data))
        data.extend(f"{index} 0 obj\n".encode())
        data.extend(obj)
        data.extend(b"\nendobj\n")
    xref = len(data)
    data.extend(f"xref\n0 {len(objects)+1}\n".encode())
    data.extend(b"0000000000 65535 f \n")
    for offset in offsets[1:]:
        data.extend(f"{offset:010d} 00000 n \n".encode())
    data.extend(f"trailer << /Size {len(objects)+1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode())
    output.with_suffix(".pdf").write_bytes(data)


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
            row["source_shard"] = raw["source_shard"]
            row["repeatable"] = raw.get("mathematical_json_equal")
            row["replay_repeatable"] = raw.get("replay_json_equal")
            row["admitted"] = admitted(row)
            rows.append(row)
    d1_all = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "d1"}
    prefix_checks = []
    for c_row in rows:
        if c_row["arm"] != "c":
            continue
        key = (c_row["bits"], c_row["seed"])
        d1_row = d1_all[key]
        shard = Path(c_row["source_shard"])
        stem = f"b{key[0]}-s{key[1]}"
        c_doc = json.loads((shard / f"{stem}-c.replay.json").read_text())
        d1_doc = json.loads((shard / f"{stem}-d1.replay.json").read_text())
        comparable = len(d1_doc["partials"]) >= len(c_doc["partials"]) and len(d1_doc["relations"]) >= len(c_doc["relations"])
        checks = {
            "bits": key[0],
            "seed": key[1],
            "status": "checked" if comparable else "reference_censored",
            "public_inputs_equal": all(c_doc[field] == d1_doc[field] for field in ["p", "a", "b", "r", "g", "q", "factor_base", "pool"]),
            "partial_prefix": (c_doc["partials"] == d1_doc["partials"][:len(c_doc["partials"])]) if comparable else None,
            "relation_prefix": (c_doc["relations"] == d1_doc["relations"][:len(c_doc["relations"])]) if comparable else None,
        }
        checks["pass"] = checks["public_inputs_equal"] and (not comparable or (checks["partial_prefix"] and checks["relation_prefix"]))
        prefix_checks.append(checks)
    if not all(check["pass"] for check in prefix_checks):
        result = {"schema": "structured-2lp-bsgs-fit/v1", "correctness": "FAILED_D1_C_PREFIX", "prefix_checks": prefix_checks, "claim_status": "[pcc:unverified]"}
        args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        raise SystemExit("D1/C mathematical prefix mismatch; correctness killed")
    complete_points = defaultdict(list)
    reporter_points = defaultdict(list)
    for row in rows:
        if not row["admitted"]:
            continue
        complete_points[row["arm"]].append((row["b"], row["complete_work"]))
        if (row.get("reporter_work") or 0) > 0:
            reporter_points[row["arm"]].append((row["b"], row["reporter_work"]))
    complete_fits = {arm: fit(points) for arm, points in complete_points.items()}
    reporter_fits = {arm: fit(points) for arm, points in reporter_points.items()}
    admitted_rungs = {arm: {row["bits"] for row in rows if row["arm"] == arm and row["admitted"]} for arm in ["d0", "d1", "c"]}
    for arm, rungs in admitted_rungs.items():
        if len(rungs) < 2:
            complete_fits[arm] = None
            reporter_fits[arm] = None
    d0 = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "d0" and row["admitted"]}
    d1 = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "d1" and row["admitted"]}
    c = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "c" and row["admitted"]}
    keys = sorted(set(d1) & set(c))
    d1_d0_keys = sorted(set(d0) & set(d1))
    c_d0_keys = sorted(set(d0) & set(c))
    complete_pairs = [(c[key]["complete_work"], d1[key]["complete_work"]) for key in keys]
    reporter_pairs = [(c[key]["reporter_work"], d1[key]["reporter_work"]) for key in keys if c[key].get("reporter_work", 0) > 0 and d1[key].get("reporter_work", 0) > 0]
    compression_rungs = sorted({row["bits"] for row in rows if row["arm"] == "c" and (row.get("reporter_preflight") or {}).get("m", 10**18) <= (row.get("reporter_preflight") or {}).get("s", 0) / 2})
    result = {
        "schema": "structured-2lp-bsgs-fit/v1",
        "claim_status": "[pcc:unverified]",
        "d1_c_prefix_checks": prefix_checks,
        "correctness": "all comparable D1/C public inputs and C prefixes match; setup-censored references are explicit",
        "admission": "rank B+1, correct target, complete replay, within cap, repeat and replay equality",
        "complete_fits": complete_fits,
        "reporter_fits": reporter_fits,
        "c_vs_d1_complete": paired_summary(complete_pairs),
        "c_vs_d1_reporter": paired_summary(reporter_pairs),
        "d1_vs_d0_complete": paired_summary([(d1[key]["complete_work"], d0[key]["complete_work"]) for key in d1_d0_keys]),
        "c_vs_d0_complete": paired_summary([(c[key]["complete_work"], d0[key]["complete_work"]) for key in c_d0_keys]),
        "compression_rungs_m_at_most_half_s": compression_rungs,
        "admitted_c_rungs": sorted(admitted_rungs["c"]),
        "compression_eligible": len(compression_rungs) >= 3 and len(admitted_rungs["c"]) >= 3,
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
        f"Compression eligibility (at least three admitted M<=S/2 rungs): {result['compression_eligible']}; preflight rungs {compression_rungs}; admitted C rungs {result['admitted_c_rungs']}.",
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
    write_visuals(result, args.out)
    print(json.dumps({key: result[key] for key in ["complete_fits", "reporter_fits", "c_vs_d1_complete", "c_vs_d1_reporter", "d1_vs_d0_complete", "c_vs_d0_complete", "compression_rungs_m_at_most_half_s"]}, indent=2))


if __name__ == "__main__":
    main()
