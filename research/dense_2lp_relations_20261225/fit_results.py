#!/usr/bin/env python3
"""Analyze only complete frozen dense-2LP cells and emit source-linked reports."""

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path


WORK_CAP = 100_000_000


def admitted(row):
    replay = row.get("replay") or {}
    work = row.get("complete_work")
    return (
        row.get("complete") is True
        and row.get("repeatable") is True
        and row.get("replay_repeatable") is True
        and row.get("timed_out") is False
        and type(work) is int
        and 0 < work <= WORK_CAP
        and row.get("rank") == row.get("b", 0) + 1
        and row.get("correct") is True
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
    return {"exponent": slope, "intercept": intercept, "samples": len(points), "distinct_b": len(set(xs)), "rss": rss, "subquadratic": slope < 2}


def fmt(value):
    if value is None:
        return "null"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def write_svg(path, rows):
    arms = ["pair", "1lp", "dense2lp"]
    width, height = 900, 390
    bars = []
    maximum = max((sum(1 for row in rows if row["arm"] == arm and admitted(row)) for arm in arms), default=1) or 1
    for index, arm in enumerate(arms):
        count = sum(1 for row in rows if row["arm"] == arm and admitted(row))
        x = 100 + index * 250
        bar_height = int(190 * count / maximum)
        bars.append(f'<rect x="{x}" y="{245 - bar_height}" width="110" height="{bar_height}" fill="#3568a8"/>')
        bars.append(f'<text x="{x + 55}" y="272" text-anchor="middle">{arm}</text>')
        bars.append(f'<text x="{x + 55}" y="{235 - bar_height}" text-anchor="middle">{count}</text>')
    path.write_text(f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<rect width="100%" height="100%" fill="white"/><text x="30" y="35" font-family="sans-serif" font-size="20">Dense 2LP: complete rank B+1 cells</text>
<line x1="50" y1="245" x2="850" y2="245" stroke="black"/>{''.join(bars)}
<text x="30" y="315" font-family="sans-serif" font-size="12">Source: rows.jsonl and results.json; rows failing clean admission are excluded.</text>
<text x="30" y="340" font-family="sans-serif" font-size="12">[pcc:unverified]</text></svg>''')


def write_pdf(path, result):
    lines = ["Dense two-large-prime relation collection", "[pcc:unverified]", result["decision"]]
    for arm, fitted in sorted(result["fits"].items()):
        if fitted:
            lines.append(f"{arm}: exponent {fitted['exponent']:.6f}, n={fitted['samples']}, subquadratic={fitted['subquadratic']}")
    lines.append("See results.json and REPORT.md for all rows, controls, ratios, and limits.")
    stream_lines = ["BT", "/F1 10 Tf", "45 800 Td", "14 TL"]
    for line in lines:
        escaped = line.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        stream_lines.append(f"({escaped}) Tj T*")
    stream_lines.append("ET")
    counts = {
        arm: sum(1 for row in result["rows"] if row["arm"] == arm and admitted(row))
        for arm in ["pair", "1lp", "dense2lp"]
    }
    maximum = max(counts.values(), default=1) or 1
    stream_lines.append("0.2 0.2 0.2 RG 45 120 m 550 120 l S")
    for index, arm in enumerate(["pair", "1lp", "dense2lp"]):
        height = 120 * counts[arm] / maximum
        x = 90 + index * 160
        stream_lines.append(f"0.21 0.41 0.66 rg {x} 120 70 {height:.2f} re f")
        stream_lines.append(f"BT /F1 9 Tf 0 0 0 rg {x} 105 Td ({arm}) Tj ET")
        stream_lines.append(f"BT /F1 9 Tf 0 0 0 rg {x + 25} {125 + height:.2f} Td ({counts[arm]}) Tj ET")
    stream = "\n".join(stream_lines).encode("latin-1", "replace")
    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 842] /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>",
        b"<< /Length " + str(len(stream)).encode() + b" >>\nstream\n" + stream + b"\nendstream",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    ]
    data = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for index, obj in enumerate(objects, 1):
        offsets.append(len(data))
        data.extend(f"{index} 0 obj\n".encode())
        data.extend(obj)
        data.extend(b"\nendobj\n")
    xref = len(data)
    data.extend(f"xref\n0 {len(objects) + 1}\n".encode())
    data.extend(b"0000000000 65535 f \n")
    for offset in offsets[1:]:
        data.extend(f"{offset:010d} 00000 n \n".encode())
    data.extend(f"trailer << /Size {len(objects) + 1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode())
    path.write_bytes(data)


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
            report = run.get("report") or {**raw["cell"], "complete": False, "status": "timeout" if run["timed_out"] else "no_report"}
            if report.get("arm") == "one_lp":
                report["arm"] = "1lp"
            report["timed_out"] = run["timed_out"]
            report["repeatable"] = raw.get("mathematical_json_equal")
            report["replay_repeatable"] = raw.get("replay_json_equal")
            rows.append(report)
    points = defaultdict(list)
    for row in rows:
        if admitted(row):
            points[row["arm"]].append((row["b"], row["complete_work"]))
    fits = {arm: fit(values) for arm, values in points.items()}
    pair = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "pair"}
    one = {(row["bits"], row["seed"]): row for row in rows if row["arm"] == "1lp"}
    for row in rows:
        row["ratio_vs_pair"] = None
        row["ratio_vs_1lp"] = None
        if row["arm"] == "dense2lp" and admitted(row):
            for key, reference, name in [(pair, "pair", "ratio_vs_pair"), (one, "1lp", "ratio_vs_1lp")]:
                baseline = key.get((row["bits"], row["seed"]))
                if baseline and admitted(baseline) and baseline["complete_work"] > 0:
                    row[name] = row["complete_work"] / baseline["complete_work"]
    dense_fit = fits.get("dense2lp")
    dense_complete = [row for row in rows if row["arm"] == "dense2lp" and admitted(row)]
    if not dense_complete:
        decision = "no dense cell completed; scaling and incumbent ratios are censored"
    elif dense_fit is None:
        decision = "dense cells completed at only one B; no exponent is identifiable"
    elif dense_fit["exponent"] < 2:
        decision = "dense complete-work exponent passes the strict subquadratic screen at the measured toy scope"
    else:
        decision = "dense complete-work exponent fails the strict subquadratic screen at the measured toy scope"
    result = {
        "schema": "dense-2lp-relations-fit/v1",
        "source_run": str(args.run),
        "eligibility": "complete rank B+1, correct held-out target, both repeatability checks, zero replay failures, no timeout, and complete_work within cap",
        "ratio_definition": "dense complete_work / reference complete_work; above 1 is worse",
        "fits": fits,
        "decision": decision,
        "claim_status": "[pcc:unverified]",
        "rows": rows,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True))
    lines = [
        "# Dense two-large-prime relation results",
        "",
        "All outcomes are `[pcc:unverified]`. Only clean, repeatable, replayed, cap-compliant complete cells enter fits or paired complete-work ratios.",
        "",
        f"Decision: {decision}.",
        "",
        "| bits | seed | arm | B | L | rank | edges | 2-core | giant | cycle rank | delta | work | vs pair | vs 1LP | complete |",
        "|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in sorted(rows, key=lambda item: (item["bits"], item["seed"], item["arm"])):
        graph = row.get("graph") or {}
        lines.append(
            f"| {row['bits']} | {row['seed']} | {row['arm']} | {fmt(row.get('b'))} | {fmt(row.get('pool_size'))} | "
            f"{fmt(row.get('rank'))} | {fmt(row.get('accepted_edges'))} | {fmt(graph.get('two_core_vertices'))} | "
            f"{fmt(graph.get('giant_component'))} | {fmt(graph.get('cycle_rank'))} | {fmt(graph.get('delta'))} | "
            f"{fmt(row.get('complete_work'))} | {fmt(row.get('ratio_vs_pair'))} | {fmt(row.get('ratio_vs_1lp'))} | {row.get('complete')} |"
        )
    args.out.with_suffix(".md").write_text("\n".join(lines) + "\n")
    write_svg(args.out.with_suffix(".svg"), rows)
    write_pdf(args.out.with_suffix(".pdf"), result)
    print(json.dumps({"decision": decision, "fits": fits}, indent=2))


if __name__ == "__main__":
    main()
