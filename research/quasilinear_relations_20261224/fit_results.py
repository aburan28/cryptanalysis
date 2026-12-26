#!/usr/bin/env python3
"""Admit clean corrected v3 rows and analyze total charged work only from those rows."""

import argparse
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from combine_runs import ALIASES, ROW_SCHEMA, RUN_SCHEMA, TRACE, WORK_CAP, clean_report


def t_critical(df):
    table = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447,
             7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179,
             13: 2.160, 14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101,
             19: 2.093, 20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064,
             25: 2.060, 26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042}
    return table.get(df, 1.96)


def fit(points):
    points = [(b, w) for b, w in points if b > 1 and w > 0]
    distinct_b = len({b for b, _ in points})
    if len(points) < 2 or distinct_b < 2:
        return {"fit": None, "samples": len(points), "distinct_b": distinct_b,
                "reason": "requires at least two admitted points with distinct B values"}
    xs = [math.log(b) for b, _ in points]
    ys = [math.log(w) for _, w in points]
    mean_x = sum(xs) / len(xs)
    mean_y = sum(ys) / len(ys)
    denominator = sum((x - mean_x) ** 2 for x in xs)
    slope = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys)) / denominator
    intercept = mean_y - slope * mean_x
    residuals = [y - intercept - slope * x for x, y in zip(xs, ys)]
    rss = sum(value * value for value in residuals)
    standard_error = None
    ci = None
    if len(points) > 2 and denominator > 0:
        standard_error = math.sqrt((rss / (len(points) - 2)) / denominator)
        delta = t_critical(len(points) - 2) * standard_error
        ci = [slope - delta, slope + delta]
    return {
        "exponent": slope,
        "intercept": intercept,
        "samples": len(points),
        "distinct_b": distinct_b,
        "rss": rss,
        "slope_standard_error": standard_error,
        "exponent_ci95": ci,
        "uncertainty_status": "estimated" if ci is not None else "undefined_with_fewer_than_three_points",
        "bits": sorted({point[2] for point in points}) if len(points[0]) > 2 else None,
    }


def fixed_p_fit(points):
    distinct_b = len({b for b, _ in points})
    if len(points) < 3 or distinct_b <= 2:
        return {"fit": None, "samples": len(points), "distinct_b": distinct_b,
                "reason": "fixed-p fits require within-instance more than two distinct admitted B values"}
    return fit(points)


def fit_ladder(points):
    clean = [(b, w, bits) for b, w, bits in points if b > 1 and w > 0]
    result = fit([(b, w) for b, w, _ in clean])
    result["bits"] = sorted({bits for _, _, bits in clean})
    result["censoring_label"] = (
        "censored_16_24_complete_cell_subset"
        if result["bits"] and max(result["bits"]) < 28
        else "complete_cell_subset_with_28_bit_evidence" if result["bits"] else "no_admitted_fit"
    )
    return result


def median_range(values):
    values = sorted(values)
    if not values:
        return {"samples": 0, "median": None, "min": None, "max": None}
    return {"samples": len(values), "median": statistics.median(values),
            "min": values[0], "max": values[-1]}


def sign_test_p(wins, losses):
    n = wins + losses
    if n == 0:
        return None
    return sum(math.comb(n, k) for k in range(wins, n + 1)) / (2 ** n)


def paired_aggregate(records):
    pair = {(r["bits"], r["seed"], r["beta"]): r for r in records
            if r["arm"] == "pair" and r["admitted"]}
    pairs = []
    for row in records:
        if row["arm"] != "semaev" or not row["admitted"]:
            continue
        baseline = pair.get((row["bits"], row["seed"], row["beta"]))
        if baseline is None or baseline["cap"] != row["cap"]:
            continue
        ratio = row["total_work"] / baseline["total_work"]
        pairs.append({"bits": row["bits"], "seed": row["seed"], "beta": row["beta"],
                      "ratio": ratio, "candidate_work": row["total_work"],
                      "pair_work": baseline["total_work"]})
    ratios = [p["ratio"] for p in pairs]
    wins = sum(ratio < 1 for ratio in ratios)
    losses = sum(ratio > 1 for ratio in ratios)
    ties = len(ratios) - wins - losses
    p_value = sign_test_p(wins, losses)
    aggregate = median_range(ratios)
    aggregate.update({
        "label": "whole_pipeline_A3_vs_A0_total_charged_work",
        "wins": wins,
        "losses": losses,
        "ties": ties,
        "one_sided_exact_sign_test_p": p_value,
        "aggregate_improvement_gate": bool(
            len(ratios) >= 5 and aggregate["median"] is not None and aggregate["median"] < 1
            and wins * 3 >= 2 * len(ratios) and p_value is not None and p_value < 0.05
        ),
        "rule": "both arms clean/admitted on identical bits/seed/beta/cap; no positive-any-cell decision",
        "pairs": pairs,
    })
    return aggregate


def fill_missing_cell_metadata(records):
    metadata = {}
    for row in records:
        if type(row.get("b")) is int and type(row.get("r")) is int:
            key = (row["bits"], row["seed"], row["beta"])
            metadata[key] = {
                "b": row["b"],
                "r": row["r"],
                "eligible_sub_rho": row.get("eligible_sub_rho"),
            }
    for row in records:
        key = (row["bits"], row["seed"], row["beta"])
        if key in metadata and row.get("b") is None:
            for field, value in metadata[key].items():
                row[field] = value


def report_is_clean(report, binary, protocol_hashes, seed_hashes):
    manifest = {
        "binary_sha256": binary,
        "protocol_sha256": report.get("protocol_sha256"),
        "seeds_sha256": report.get("seeds_sha256"),
        "work_cap": WORK_CAP,
    }
    return (
        report.get("protocol_sha256") in protocol_hashes
        and report.get("seeds_sha256") in seed_hashes
        and clean_report(report, manifest)
    )


def write_svg(path, records, decision):
    arms = sorted(TRACE)
    counts = {arm: sum(r["arm"] == arm and r["admitted"] for r in records) for arm in arms}
    maximum = max(counts.values(), default=1) or 1
    bars = []
    for index, arm in enumerate(arms):
        x = 80 + index * 190
        height = int(180 * counts[arm] / maximum)
        bars.append(f'<rect x="{x}" y="{230-height}" width="100" height="{height}" fill="#3568a8"/>')
        bars.append(f'<text x="{x+50}" y="255" text-anchor="middle">{arm}</text>')
        bars.append(f'<text x="{x+50}" y="{220-height}" text-anchor="middle">{counts[arm]}</text>')
    text = decision.replace("&", "&amp;").replace("<", "&lt;")
    path.write_text(f'''<svg xmlns="http://www.w3.org/2000/svg" width="900" height="360" viewBox="0 0 900 360">
<rect width="900" height="360" fill="white"/><text x="30" y="35" font-family="sans-serif" font-size="20">Clean admitted rank B+1 cells by arm</text>
<line x1="50" y1="230" x2="850" y2="230" stroke="black"/>{''.join(bars)}
<text x="30" y="300" font-family="sans-serif" font-size="12">Source: corrected v3 results.json; [pcc:unverified]</text>
<text x="30" y="325" font-family="sans-serif" font-size="12">{text[:130]}</text></svg>''')


def write_pdf(path, result):
    lines = ["Corrected quasilinear relation panel v3", "[pcc:unverified]", result["decision"]]
    for arm, fitted in sorted(result["total_work_ladder_fits"].items()):
        if fitted.get("exponent") is not None:
            lines.append(f"{arm}: total-work exponent {fitted['exponent']:.6f}, n={fitted['samples']}, CI95={fitted['exponent_ci95']}")
            lines.append(f"  {fitted['censoring_label']}")
    paired = result["whole_pipeline_paired"]
    lines.append(f"Paired A3/A0: n={paired['samples']}, median={paired['median']}, range={paired['min']}..{paired['max']}")
    lines.append("See companion JSON and Markdown for all rows, censors, and exact ratios.")
    stream_lines = ["BT", "/F1 10 Tf", "40 800 Td", "13 TL"]
    for line in lines:
        escaped = line.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        stream_lines.append(f"({escaped}) Tj T*")
    stream_lines.append("ET")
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
    data.extend(f"xref\n0 {len(objects)+1}\n".encode())
    data.extend(b"0000000000 65535 f \n")
    for offset in offsets[1:]:
        data.extend(f"{offset:010d} 00000 n \n".encode())
    data.extend(f"trailer << /Size {len(objects)+1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode())
    path.write_bytes(data)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    combined = json.loads((args.run / "manifest.json").read_text())
    if combined.get("schema") != "quasilinear-relations-combined/v3":
        raise SystemExit("fitter admits only corrected combined/v3")
    if combined.get("missing") or combined.get("extra") or combined.get("expected_cells") != 200:
        raise SystemExit("fitter requires exactly the corrected 200-cell panel")
    sources = combined["baseline_sources"] + combined["semaev_sources"]
    protocol_hashes = {source["protocol_sha256"] for source in sources}
    seed_hashes = {source["seeds_sha256"] for source in sources}
    if len(protocol_hashes) != 1 or len(seed_hashes) != 1:
        raise SystemExit("protocol/seed mixing")
    records = []
    status_counts = Counter()
    with (args.run / "rows.jsonl").open() as handle:
        for line in handle:
            raw = json.loads(line)
            cell = raw["cell"]
            arm = cell["arm"]
            if arm not in TRACE or len(raw.get("runs", [])) != 2:
                raise SystemExit(f"invalid arm/repeats: {cell}")
            binary = combined["binary_by_arm"][arm]
            clean_runs = []
            for index, run in enumerate(raw["runs"]):
                if run.get("repeat_index") != index:
                    raise SystemExit(f"repeat index mismatch: {cell}")
                report = run.get("report")
                if report is None:
                    clean_runs.append(False)
                    continue
                if ALIASES.get(report.get("arm"), report.get("arm")) != arm:
                    raise SystemExit(f"arm mismatch: {cell}")
                if report.get("schema") != ROW_SCHEMA or report.get("run_schema") != RUN_SCHEMA:
                    raise SystemExit(f"schema mismatch: {cell}")
                if report.get("trace_variant") != TRACE[arm] or report.get("binary_sha256") != binary:
                    raise SystemExit(f"trace/binary mismatch: {cell}")
                if any(report.get(key) != cell[key] for key in ("bits", "seed", "beta")):
                    raise SystemExit(f"cell mismatch: {cell}")
                if report.get("cap") != WORK_CAP:
                    raise SystemExit(f"cap mismatch: {cell}")
                if report.get("total_work", 0) > WORK_CAP and report.get("status") != "cap_exceeded":
                    raise SystemExit(f"over-cap status mismatch: {cell}")
                clean_runs.append(
                    run.get("exit_code") == 0 and not run.get("timed_out")
                    and report_is_clean(report, binary, protocol_hashes, seed_hashes)
                )
            report = raw["runs"][0].get("report")
            admitted = all(clean_runs) and raw.get("mathematical_json_equal") is True and raw.get("replay_json_equal") is True
            if report is None:
                report = {**cell, "status": "timeout" if raw["runs"][0]["timed_out"] else "no_report",
                          "complete": False, "b": None, "rank": 0}
            report["arm"] = arm
            report["pool_semantics"] = "single_large_prime_1lp" if arm in ("partial", "semaev") else "none"
            quadratics = report.get("quadratics", 0)
            pool_accepted = report.get("pool_accepted", 0)
            report["split_identity_fraction"] = (
                report.get("split_discriminants", 0) / quadratics if quadratics else None
            )
            report["root_base_membership_rate"] = (
                report.get("root_base_memberships", 0) / report["root_tests"]
                if report.get("root_tests", 0) else None
            )
            report["full_relation_yield_per_quadratic"] = (
                report.get("full_relations", 0) / quadratics if quadratics else None
            )
            report["full_independent_rank_yield_per_quadratic"] = (
                report.get("full_independent", 0) / quadratics if quadratics else None
            )
            report["pool_cycle_yield_per_accepted_partial"] = (
                report.get("pool_cycle_relations", 0) / pool_accepted if pool_accepted else None
            )
            report["pool_independent_rank_yield_per_accepted_partial"] = (
                report.get("pool_cycle_independent", 0) / pool_accepted if pool_accepted else None
            )
            report["admitted"] = admitted
            report["mathematical_json_equal"] = raw.get("mathematical_json_equal")
            report["replay_json_equal"] = raw.get("replay_json_equal")
            report["repeatability_status"] = raw.get("repeatability_status")
            report["rejection_reason"] = None if admitted else (
                "censored" if report.get("status") in ("cap_exceeded", "timeout", "no_report")
                else "repeatability" if not admitted and report.get("status") == "complete"
                else report.get("status", "invalid")
            )
            status_counts[report.get("status", "no_report")] += 1
            records.append(report)
    if len(records) != 200:
        raise SystemExit(f"expected 200 records, got {len(records)}")
    fill_missing_cell_metadata(records)

    total_points = defaultdict(list)
    collection_points = defaultdict(list)
    la_points = defaultdict(list)
    fixed_points = defaultdict(list)
    for row in records:
        if not row["admitted"]:
            continue
        if row.get("beta") == 1 / 3 and row.get("eligible_sub_rho"):
            total_points[row["arm"]].append((row["b"], row["total_work"], row["bits"]))
            collection_points[row["arm"]].append((row["b"], row["collection_work"], row["bits"]))
            if row.get("la_work", 0) > 0:
                la_points[row["arm"]].append((row["b"], row["la_work"], row["bits"]))
        if row.get("bits") == 24:
            fixed_points[(row["arm"], row["seed"])].append((row["b"], row["total_work"]))
    total_fits = {arm: fit_ladder(total_points.get(arm, [])) for arm in TRACE}
    collection_fits = {arm: fit_ladder(collection_points.get(arm, [])) for arm in TRACE}
    la_fits = {arm: fit_ladder(la_points.get(arm, [])) for arm in TRACE}
    fixed_fits = {f"{arm}:seed{seed}": fixed_p_fit(points) for (arm, seed), points in sorted(fixed_points.items())}
    paired = paired_aggregate(records)
    eligible_paired = paired_aggregate([r for r in records if r.get("beta") == 1 / 3 and r.get("eligible_sub_rho")])
    pair_lookup = {(r["bits"], r["seed"], r["beta"]): r for r in records if r["arm"] == "pair" and r["admitted"]}
    partial_lookup = {(r["bits"], r["seed"], r["beta"]): r for r in records if r["arm"] == "partial" and r["admitted"]}
    pair_ratios = defaultdict(list)
    rho_ratios = defaultdict(list)
    for row in records:
        row["ratio_vs_pair"] = None
        row["ratio_vs_walk_partial"] = None
        if not row["admitted"]:
            row["ratio_vs_rho"] = None
            continue
        baseline = pair_lookup.get((row["bits"], row["seed"], row["beta"]))
        if baseline:
            row["ratio_vs_pair"] = row["total_work"] / baseline["total_work"]
            pair_ratios[row["arm"]].append(row["ratio_vs_pair"])
        partial = partial_lookup.get((row["bits"], row["seed"], row["beta"]))
        if partial:
            row["ratio_vs_walk_partial"] = row["total_work"] / partial["total_work"]
        if row.get("rho_correct") and row.get("rho_work", 0) > 0:
            row["ratio_vs_rho"] = row["total_work"] / row["rho_work"]
            rho_ratios[row["arm"]].append(row["ratio_vs_rho"])
    ratio_vs_pair = {arm: median_range(values) for arm, values in pair_ratios.items()}
    ratio_vs_rho = {arm: median_range(values) for arm, values in rho_ratios.items()}
    admitted_counts = {arm: sum(r["arm"] == arm and r["admitted"] for r in records) for arm in TRACE}
    censoring = {}
    for arm in TRACE:
        by_bits = {}
        for bits in (16, 20, 24, 28):
            eligible = [r for r in records if r["arm"] == arm and r["bits"] == bits
                        and r.get("beta") == 1 / 3 and r.get("eligible_sub_rho")]
            by_bits[str(bits)] = {"eligible_cells": len(eligible),
                                  "admitted": sum(r["admitted"] for r in eligible),
                                  "censored_or_invalid": sum(not r["admitted"] for r in eligible)}
        censoring[arm] = by_bits
    paired_label = "aggregate gate met" if paired["aggregate_improvement_gate"] else "aggregate gate not met"
    decision = (f"whole-pipeline paired total-work comparison over {paired['samples']} clean pairs: {paired_label}; "
                "growing-r fits remain complete-cell censored and do not establish an asymptotic splitting wall")
    trace_summary = {"samples": 0, "control_pass": False, "total_work_factored_over_generic": median_range([])}
    trace_path = args.run / "trace_controls.jsonl"
    if trace_path.exists():
        trace_rows = [json.loads(line) for line in trace_path.open()]
        for trace in trace_rows:
            if trace.get("schema") != "quasilinear-relations-trace-ablation/v3":
                raise SystemExit("trace schema mismatch")
            if trace.get("protocol_sha256") not in protocol_hashes or trace.get("seeds_sha256") not in seed_hashes:
                raise SystemExit("trace custody mismatch")
            if not trace.get("identical_queries_and_results") or trace.get("collector") != "full_base_no_hub_no_pool":
                raise SystemExit("trace control mismatch")
        ratios = [trace["factored_over_generic_total_work"] for trace in trace_rows]
        trace_summary = {
            "samples": len(trace_rows),
            "control_pass": all(trace["identical_queries_and_results"] for trace in trace_rows),
            "label": "isolated_same_collector_full_base_no_hub_no_pool_stage_diagnostic",
            "total_work_factored_over_generic": median_range(ratios),
        }
    result = {
        "schema": "quasilinear-relations-fit/v3",
        "source_rows_sha256": __import__("hashlib").sha256((args.run / "rows.jsonl").read_bytes()).hexdigest(),
        "admission": "both repeats clean; exact schema/trace/binary/protocol/seed; cap/replay/repeatability/no-defect guards",
        "primary_metric": "total_charged_work",
        "admitted_counts": admitted_counts,
        "status_counts": dict(sorted(status_counts.items())),
        "censoring": censoring,
        "total_work_ladder_fits": total_fits,
        "supplementary_collection_fits": collection_fits,
        "supplementary_la_fits": la_fits,
        "fixed_p_within_instance_total_work_fits": fixed_fits,
        "whole_pipeline_paired": paired,
        "eligible_whole_pipeline_paired": eligible_paired,
        "total_work_ratio_vs_pair": ratio_vs_pair,
        "uncensored_total_work_ratio_vs_rho": ratio_vs_rho,
        "isolated_trace_ablation": trace_summary,
        "decision": decision,
        "claim_status": "[pcc:unverified]",
        "independent_replicates": 0,
        "rows": records,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    lines = [
        "# Corrected quasilinear relation panel v3", "",
        "All outcomes are `[pcc:unverified]`. Primary fits use total charged work and clean admitted cells only.", "",
        f"Decision: {decision}.", "",
        f"Admitted counts: `{json.dumps(admitted_counts, sort_keys=True)}`.", "",
        f"Whole-pipeline A3/A0 pairs: {paired['samples']}; median={paired['median']}; range={paired['min']}..{paired['max']}; wins/losses/ties={paired['wins']}/{paired['losses']}/{paired['ties']}.", "",
        "Repeated runs are repeatability checks; independent replicates: 0.", "",
        "| bits | seed | beta | arm | B | rank | status | admitted | total work | LA work | replay work | ratio rho | failed replay | pool cycles |",
        "|---:|---:|---:|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in sorted(records, key=lambda r: (r["bits"], r["seed"], r["beta"], r["arm"])):
        def fmt(value):
            return "null" if value is None else (f"{value:.6g}" if isinstance(value, float) else str(value))
        lines.append(f"| {row['bits']} | {row['seed']} | {fmt(row.get('beta'))} | {row['arm']} | {fmt(row.get('b'))} | {fmt(row.get('rank'))} | {row.get('status')} | {row['admitted']} | {fmt(row.get('total_work'))} | {fmt(row.get('la_work'))} | {fmt(row.get('independent_replay_work'))} | {fmt(row.get('ratio_vs_rho'))} | {fmt(row.get('failed_replay'))} | {fmt(row.get('pool_nontrivial_collisions'))} |")
    args.out.with_suffix(".md").write_text("\n".join(lines) + "\n")
    write_svg(args.out.with_suffix(".svg"), records, decision)
    write_pdf(args.out.with_suffix(".pdf"), result)
    print(json.dumps({"decision": decision, "admitted_counts": admitted_counts,
                      "total_work_ladder_fits": total_fits,
                      "whole_pipeline_paired": {k: v for k, v in paired.items() if k != "pairs"},
                      "uncensored_total_work_ratio_vs_rho": ratio_vs_rho}, indent=2))


if __name__ == "__main__":
    main()
