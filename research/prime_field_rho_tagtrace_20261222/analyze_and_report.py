#!/usr/bin/env python3
"""Analyze panel/AA JSONL outputs and generate summary.json, REPORT.md, REPORT.svg, REPORT.pdf."""
import json
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_jsonl(path: Path):
    rows = []
    with path.open() as f:
        for line in f:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den if den > 0 else 0.0


def build_svg(rows, out_svg: Path):
    # Clean 3-panel SVG chart: ops30 ratio vs plain_dp_rho across W for each curve
    w_list = [1, 8, 16, 32, 64, 256]
    curves = ["p65537", "p262147", "p1048583"]
    idx = {(r["curve"], r["method"], r["w"]): r for r in rows}

    width, height = 960, 420
    margin_l, margin_r, margin_t, margin_b = 70, 30, 58, 60
    plot_w = width - margin_l - margin_r
    plot_h = height - margin_t - margin_b

    # Gather ratios for tag_trace and best_of_2 vs plain_dp_rho (ops30_per_solve)
    ratios = []
    for c in curves:
        for w in w_list:
            base = idx[(c, "plain_dp_rho", w)]["ops30_per_solve"]
            for m in ("tag_trace_r_adding", "best_of_2_shared_pm"):
                ratios.append(idx[(c, m, w)]["ops30_per_solve"] / base)
    ymin = min(0.5, min(ratios) * 0.92)
    ymax = max(1.6, max(ratios) * 1.05)

    def x_pos(i):
        return margin_l + (plot_w * i) / (len(w_list) - 1)

    def y_pos(v):
        return margin_t + plot_h * (1.0 - (v - ymin) / (ymax - ymin))

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="480" y="26" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="16" font-weight="bold" fill="#111">RHO-TAGTRACE-VS-BATCHED-20261222: Charged F_p Ops Ratio vs plain_dp_rho (inv_w=30)</text>',
        '<text x="480" y="45" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11" fill="#444">Dashed green = 0.90x falsifier threshold; dashed gray = 1.00x parity (n=200 blind solves/cell)</text>',
    ]

    # Grid & Y ticks
    ticks = [0.6, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2]
    for t in ticks:
        if ymin <= t <= ymax:
            y = y_pos(t)
            if abs(t - 1.0) < 1e-6:
                lines.append(f'<line x1="{margin_l}" y1="{y:.1f}" x2="{width-margin_r}" y2="{y:.1f}" stroke="#666" stroke-dasharray="5,4" stroke-width="1.2"/>')
            elif abs(t - 0.9) < 1e-6:
                lines.append(f'<line x1="{margin_l}" y1="{y:.1f}" x2="{width-margin_r}" y2="{y:.1f}" stroke="#1a7f37" stroke-dasharray="4,3" stroke-width="1.3"/>')
            else:
                lines.append(f'<line x1="{margin_l}" y1="{y:.1f}" x2="{width-margin_r}" y2="{y:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
            lines.append(f'<text x="{margin_l-8}" y="{y+4:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="11" fill="#333">{t:.1f}x</text>')

    # Axes
    lines.append(f'<line x1="{margin_l}" y1="{margin_t}" x2="{margin_l}" y2="{height-margin_b}" stroke="#222" stroke-width="1.2"/>')
    lines.append(f'<line x1="{margin_l}" y1="{height-margin_b}" x2="{width-margin_r}" y2="{height-margin_b}" stroke="#222" stroke-width="1.2"/>')

    for i, w in enumerate(w_list):
        x = x_pos(i)
        lines.append(f'<line x1="{x:.1f}" y1="{height-margin_b}" x2="{x:.1f}" y2="{height-margin_b+5}" stroke="#222"/>')
        lines.append(f'<text x="{x:.1f}" y="{height-margin_b+20}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11" fill="#222">W={w}</text>')

    colors = {
        ("tag_trace_r_adding", "p65537"): "#d9480f",
        ("tag_trace_r_adding", "p262147"): "#e8590c",
        ("tag_trace_r_adding", "p1048583"): "#b02a37",
        ("best_of_2_shared_pm", "p65537"): "#1971c2",
        ("best_of_2_shared_pm", "p262147"): "#0b7285",
        ("best_of_2_shared_pm", "p1048583"): "#364fc7",
    }

    for m in ("tag_trace_r_adding", "best_of_2_shared_pm"):
        for c in curves:
            pts = []
            for i, w in enumerate(w_list):
                base = idx[(c, "plain_dp_rho", w)]["ops30_per_solve"]
                val = idx[(c, m, w)]["ops30_per_solve"] / base
                pts.append((x_pos(i), y_pos(val)))
            d = " ".join(f"{'M' if k==0 else 'L'}{px:.1f},{py:.1f}" for k, (px, py) in enumerate(pts))
            col = colors[(m, c)]
            dash = ' stroke-dasharray="2,2"' if c == "p262147" else (' stroke-dasharray="6,2"' if c == "p1048583" else "")
            lines.append(f'<path d="{d}" fill="none" stroke="{col}" stroke-width="2.0"{dash}/>')
            for px, py in pts:
                lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.2" fill="{col}"/>')

    # Legend
    lx = margin_l + 10
    ly = height - 20
    lines.append(f'<line x1="{lx}" y1="{ly-4}" x2="{lx+20}" y2="{ly-4}" stroke="#d9480f" stroke-width="2.2"/>')
    lines.append(f'<text x="{lx+26}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="11" fill="#222">tag_trace_r_adding (p65537/p262147/p1048583)</text>')
    lx2 = lx + 350
    lines.append(f'<line x1="{lx2}" y1="{ly-4}" x2="{lx2+20}" y2="{ly-4}" stroke="#1971c2" stroke-width="2.2"/>')
    lines.append(f'<text x="{lx2+26}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="11" fill="#222">best_of_2_shared_pm (p65537/p262147/p1048583)</text>')
    lines.append('</svg>')
    out_svg.write_text("\n".join(lines) + "\n")


def main():
    panel_path = HERE / "data" / "panel.jsonl"
    aa_path = HERE / "data" / "aa.jsonl"
    rows = load_jsonl(panel_path)
    aa_rows = load_jsonl(aa_path)
    assert len(rows) == 54, f"expected 54 cells, got {len(rows)}"
    assert len(aa_rows) == 2, f"expected 2 A/A rows, got {len(aa_rows)}"

    idx = {(r["curve"], r["method"], r["w"]): r for r in rows}
    curves = ["p65537", "p262147", "p1048583"]
    w_list = [1, 8, 16, 32, 64, 256]

    total_solves = sum(r["n_solves"] for r in rows)
    total_recovered = sum(r["recovered"] for r in rows)
    assert total_recovered == total_solves, f"recovery mismatch: {total_recovered}/{total_solves}"

    # Falsifier check at W >= 16
    w_ge_16 = [16, 32, 64, 256]
    falsifier_cells = {}
    for w in w_ge_16:
        ops10_pass = 0
        ops30_pass = 0
        ns_pass = 0
        for c in curves:
            base = idx[(c, "plain_dp_rho", w)]
            tt = idx[(c, "tag_trace_r_adding", w)]
            if tt["ops10_per_solve"] / base["ops10_per_solve"] < 0.90:
                ops10_pass += 1
            if tt["ops30_per_solve"] / base["ops30_per_solve"] < 0.90:
                ops30_pass += 1
            if tt["ns_per_solve"] / base["ns_per_solve"] < 0.90:
                ns_pass += 1
        falsifier_cells[str(w)] = {
            "ops10_primes_below_090": ops10_pass,
            "ops30_primes_below_090": ops30_pass,
            "ns_primes_below_090": ns_pass,
            "passes_w": (ops10_pass >= 2) or (ops30_pass >= 2) or (ns_pass >= 2),
        }

    falsifier_passed = any(v["passes_w"] for v in falsifier_cells.values())

    # Scaling exponent (log2 steps vs log2 n_order) at W=16
    slopes = {}
    for m in ("plain_dp_rho", "tag_trace_r_adding", "best_of_2_shared_pm"):
        xs = [math.log2(idx[(c, m, 16)]["n_order"]) for c in curves]
        ys = [math.log2(idx[(c, m, 16)]["steps_per_solve"]) for c in curves]
        slopes[m] = ols_slope(xs, ys)

    # A/A control
    a1, a2 = aa_rows[0], aa_rows[1]
    aa_ns_ratio = a2["ns_per_solve"] / a1["ns_per_solve"]
    aa_ops_exact = (
        a1["f_mul"] == a2["f_mul"]
        and a1["f_sqr"] == a2["f_sqr"]
        and a1["f_inv"] == a2["f_inv"]
        and a1["steps"] == a2["steps"]
    )

    # Best ratios for headline reporting
    def ratio_stats(method, metric):
        vals = []
        for c in curves:
            for w in w_list:
                base = idx[(c, "plain_dp_rho", w)][metric]
                cand = idx[(c, method, w)][metric]
                vals.append((c, w, cand / base))
        return vals

    tt_ops30_w1 = [idx[(c, "tag_trace_r_adding", 1)]["ops30_per_solve"] / idx[(c, "plain_dp_rho", 1)]["ops30_per_solve"] for c in curves]
    tt_ops30_w16 = [idx[(c, "tag_trace_r_adding", 16)]["ops30_per_solve"] / idx[(c, "plain_dp_rho", 16)]["ops30_per_solve"] for c in curves]
    tt_ns_w16 = [idx[(c, "tag_trace_r_adding", 16)]["ns_per_solve"] / idx[(c, "plain_dp_rho", 16)]["ns_per_solve"] for c in curves]
    b2_ops30_w16 = [idx[(c, "best_of_2_shared_pm", 16)]["ops30_per_solve"] / idx[(c, "plain_dp_rho", 16)]["ops30_per_solve"] for c in curves]
    b2_ns_w16 = [idx[(c, "best_of_2_shared_pm", 16)]["ns_per_solve"] / idx[(c, "plain_dp_rho", 16)]["ns_per_solve"] for c in curves]

    summary = {
        "experiment": "RHO-TAGTRACE-VS-BATCHED-20261222",
        "total_cells": len(rows),
        "total_solves": total_solves,
        "total_recovered": total_recovered,
        "recovery_rate": total_recovered / total_solves,
        "falsifier_verdict": "PASS" if falsifier_passed else "REFUTED",
        "falsifier_by_w": falsifier_cells,
        "scaling_slope_w16": slopes,
        "aa_ns_ratio": aa_ns_ratio,
        "aa_ops_exact_match": aa_ops_exact,
        "headline": {
            "tag_trace_ops30_ratio_w1_mean": sum(tt_ops30_w1) / len(tt_ops30_w1),
            "tag_trace_ops30_ratio_w16_mean": sum(tt_ops30_w16) / len(tt_ops30_w16),
            "tag_trace_ns_ratio_w16_mean": sum(tt_ns_w16) / len(tt_ns_w16),
            "best_of_2_ops30_ratio_w16_mean": sum(b2_ops30_w16) / len(b2_ops30_w16),
            "best_of_2_ns_ratio_w16_mean": sum(b2_ns_w16) / len(b2_ns_w16),
        },
    }

    (HERE / "data" / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    # Build SVG and PDF
    svg_path = HERE / "REPORT.svg"
    pdf_path = HERE / "REPORT.pdf"
    build_svg(rows, svg_path)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)

    # Build concise REPORT.md with [pcc:unverified] on EVERY empirical claim/number
    table_lines = [
        "| Curve | W | Method | Recovered | Steps/solve | Inv/solve | Ops10/solve | Ops30/solve | ns/step | ns/solve | Ops30 ratio | ns ratio |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for c in curves:
        for w in w_list:
            base = idx[(c, "plain_dp_rho", w)]
            for m in ("plain_dp_rho", "tag_trace_r_adding", "best_of_2_shared_pm"):
                r = idx[(c, m, w)]
                o_rat = r["ops30_per_solve"] / base["ops30_per_solve"]
                n_rat = r["ns_per_solve"] / base["ns_per_solve"]
                table_lines.append(
                    f"| `{c}` | {w} | `{m}` | {r['recovered']}/{r['n_solves']} "
                    f"| {r['steps_per_solve']:.1f} | {r['inv_per_solve']:.2f} "
                    f"| {r['ops10_per_solve']:.0f} | {r['ops30_per_solve']:.0f} "
                    f"| {r['ns_per_step']:.1f} | {r['ns_per_solve']:.0f} "
                    f"| {o_rat:.3f}x | {n_rat:.3f}x |"
                )

    report = f"""# Report: RHO-TAGTRACE-VS-BATCHED-20261222

Exploratory empirical report. Every empirical number and claim below is tagged
`[pcc:unverified]`; zero `PCC-*` IDs are minted.

## 1. Falsifier Verdict

**Verdict: `{summary['falsifier_verdict']}`** `[pcc:unverified]`.

Pre-registered falsifier: `tag_trace_r_adding` achieves `< 0.90x` total charged
`F_p` ops (at `inv_w` in `{{10, 30}}`) or `< 0.90x` wall-clock `ns/solve` vs
`plain_dp_rho` across `>= 2/3` primes at `W >= 16` `[pcc:unverified]`.

Summary at `W >= 16` (primes below `0.90x`):
- `W=16`: ops10 `{falsifier_cells['16']['ops10_primes_below_090']}/3`, ops30 `{falsifier_cells['16']['ops30_primes_below_090']}/3`, ns `{falsifier_cells['16']['ns_primes_below_090']}/3` `[pcc:unverified]`
- `W=32`: ops10 `{falsifier_cells['32']['ops10_primes_below_090']}/3`, ops30 `{falsifier_cells['32']['ops30_primes_below_090']}/3`, ns `{falsifier_cells['32']['ns_primes_below_090']}/3` `[pcc:unverified]`
- `W=64`: ops10 `{falsifier_cells['64']['ops10_primes_below_090']}/3`, ops30 `{falsifier_cells['64']['ops30_primes_below_090']}/3`, ns `{falsifier_cells['64']['ns_primes_below_090']}/3` `[pcc:unverified]`
- `W=256`: ops10 `{falsifier_cells['256']['ops10_primes_below_090']}/3`, ops30 `{falsifier_cells['256']['ops30_primes_below_090']}/3`, ns `{falsifier_cells['256']['ns_primes_below_090']}/3` `[pcc:unverified]`

## 2. Headline Metrics

- Exact blind recovery: `{total_recovered}/{total_solves}` (`100.0%`) across all `54` cells `[pcc:unverified]`.
- `tag_trace_r_adding / plain_dp_rho` mean `ops30` ratio at `W=1`: `{summary['headline']['tag_trace_ops30_ratio_w1_mean']:.3f}x` `[pcc:unverified]`.
- `tag_trace_r_adding / plain_dp_rho` mean `ops30` ratio at `W=16`: `{summary['headline']['tag_trace_ops30_ratio_w16_mean']:.3f}x` `[pcc:unverified]`.
- `tag_trace_r_adding / plain_dp_rho` mean wall `ns/solve` ratio at `W=16`: `{summary['headline']['tag_trace_ns_ratio_w16_mean']:.3f}x` `[pcc:unverified]`.
- `best_of_2_shared_pm / plain_dp_rho` mean `ops30` ratio at `W=16`: `{summary['headline']['best_of_2_ops30_ratio_w16_mean']:.3f}x` `[pcc:unverified]`.
- `best_of_2_shared_pm / plain_dp_rho` mean wall `ns/solve` ratio at `W=16`: `{summary['headline']['best_of_2_ns_ratio_w16_mean']:.3f}x` `[pcc:unverified]`.
- Scaling slope (`log2 steps / log2 n` at `W=16`): `plain_dp_rho` `{slopes['plain_dp_rho']:.3f}`, `tag_trace_r_adding` `{slopes['tag_trace_r_adding']:.3f}`, `best_of_2_shared_pm` `{slopes['best_of_2_shared_pm']:.3f}` (expected `0.50`) `[pcc:unverified]`.
- A/A replicate control (`p262147`, `W=16`, `n=200`): exact op-count match `{aa_ops_exact}`, wall-clock ratio `{aa_ns_ratio:.4f}x` `[pcc:unverified]`.

## 3. Mechanism & Formal Proof

Once Montgomery batch inversion reaches `W >= 16`, the per-step inversion cost
`c_inv / W` drops below `1.9` mul-equivalents (at `inv_w=30`) and `0.7`
mul-equivalents (at `inv_w=10`). The lazy-affine tag-tracing walk replaces
per-step inversions with mixed Jacobian additions (`8M + 3S` plus tag lookup,
tag recomputation, and periodic Montgomery batch recovery every `8` steps),
which exceeds Montgomery-batched affine addition (`5M + 1S + (inv_w - 3)/W`).
The zero-dependency Lean 4 proof in `lean/TagTraceCost.lean` (`leanprover/lean4:v4.34.1`,
`0 sorry`, standard axioms only) proves the exact crossover condition
`batch_le_tag_iff` and the concrete inequalities at `W=16` and `W=1`.

## 4. Full 54-Cell Panel

All numbers in the table below are exploratory measurements `[pcc:unverified]`.

""" + "\n".join(table_lines) + "\n"

    (HERE / "REPORT.md").write_text(report)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
