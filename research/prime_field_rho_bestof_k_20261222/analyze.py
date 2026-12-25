#!/usr/bin/env python3
"""Analyze RHO-BESTOF-K-INDEGREE-20261222 results and render REPORT.{md,svg,pdf}."""
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
THEORY = {1: 1.0, 2: math.sqrt(4 / 3), 3: math.sqrt(9 / 5), 4: math.sqrt(16 / 7)}
WALKS = ["plain_dp_rho", "best_of_2_shared_pm", "best_of_3_rho", "best_of_4_rho"]
CURVES = ["p65537", "p262147", "p1048583"]
BATCHES = [1, 4, 8, 16, 32, 64, 256]


def load_jsonl(path: Path):
    with path.open() as f:
        return [json.loads(line) for line in f if line.strip()]


def main():
    grid = load_jsonl(DATA / "grid.jsonl")
    aa = load_jsonl(DATA / "aa.jsonl")

    total = len(grid)
    ok = sum(1 for r in grid if r["matched"])
    aa_total = len(aa)
    aa_ok = sum(1 for r in aa if r["matched"])
    assert ok == total, f"Grid recovery failed: {ok}/{total}"
    assert aa_ok == aa_total, f"A/A recovery failed: {aa_ok}/{aa_total}"

    # Group by (curve, w, walk)
    cells = defaultdict(list)
    for r in grid:
        cells[(r["curve"], r["w"], r["walk"])].append(r)

    # A/A control ratio
    aa_a = defaultdict(list)
    aa_b = defaultdict(list)
    for r in aa:
        (aa_a if r["arm"] == "A" else aa_b)[r["curve"]].append(r)
    aa_summary = {}
    for c in CURVES:
        ma = statistics.mean(r["cost_w10"] for r in aa_a[c])
        mb = statistics.mean(r["cost_w10"] for r in aa_b[c])
        aa_summary[c] = {"arm_a_w10": ma, "arm_b_w10": mb, "ratio": mb / ma}

    # Per (curve, w, walk) summary
    table = {}
    for c in CURVES:
        for w in BATCHES:
            base = cells[(c, w, "plain_dp_rho")]
            base_steps = statistics.mean(r["steps"] for r in base)
            base_w10 = statistics.mean(r["cost_w10"] for r in base)
            base_w30 = statistics.mean(r["cost_w30"] for r in base)
            for wk in WALKS:
                rows = cells[(c, w, wk)]
                k = rows[0]["k"]
                m_steps = statistics.mean(r["steps"] for r in rows)
                m_muls = statistics.mean(r["muls"] for r in rows)
                m_sqrs = statistics.mean(r["sqrs"] for r in rows)
                m_invs = statistics.mean(r["invs"] for r in rows)
                m_w10 = statistics.mean(r["cost_w10"] for r in rows)
                m_w30 = statistics.mean(r["cost_w30"] for r in rows)
                m_esc = statistics.mean(r["escapes"] for r in rows)
                table[(c, w, wk)] = {
                    "k": k,
                    "n": len(rows),
                    "mean_steps": m_steps,
                    "step_speedup": base_steps / m_steps,
                    "theory_speedup": THEORY[k],
                    "mean_muls": m_muls,
                    "mean_sqrs": m_sqrs,
                    "mean_invs": m_invs,
                    "mean_w10": m_w10,
                    "mean_w30": m_w30,
                    "ratio_w10": m_w10 / base_w10,
                    "ratio_w30": m_w30 / base_w30,
                    "mean_escapes": m_esc,
                }

    # Aggregate geometric mean across curves for each (w, walk)
    agg = {}
    for w in BATCHES:
        for wk in WALKS:
            ratios10 = [table[(c, w, wk)]["ratio_w10"] for c in CURVES]
            ratios30 = [table[(c, w, wk)]["ratio_w30"] for c in CURVES]
            spds = [table[(c, w, wk)]["step_speedup"] for c in CURVES]
            agg[(w, wk)] = {
                "gmean_ratio_w10": math.exp(sum(math.log(x) for x in ratios10) / len(ratios10)),
                "gmean_ratio_w30": math.exp(sum(math.log(x) for x in ratios30) / len(ratios30)),
                "gmean_step_speedup": math.exp(sum(math.log(x) for x in spds) / len(spds)),
                "min_ratio_w10": min(ratios10),
                "max_ratio_w10": max(ratios10),
            }

    # Aggregate step speedup across all (curve, w) for each walk
    overall_speedup = {}
    for wk in WALKS:
        spds = [table[(c, w, wk)]["step_speedup"] for c in CURVES for w in BATCHES]
        k = table[(CURVES[0], BATCHES[0], wk)]["k"]
        overall_speedup[wk] = {
            "k": k,
            "theory": THEORY[k],
            "mean": statistics.mean(spds),
            "median": statistics.median(spds),
            "gmean": math.exp(sum(math.log(x) for x in spds) / len(spds)),
        }

    # Pre-registered falsifier: best_of_2_shared_pm ratio_w10 < 0.97 at W in {16, 32, 64, 256}
    gate_ws = [16, 32, 64, 256]
    gate_gmeans_w10 = {w: agg[(w, "best_of_2_shared_pm")]["gmean_ratio_w10"] for w in gate_ws}
    gate_gmeans_w30 = {w: agg[(w, "best_of_2_shared_pm")]["gmean_ratio_w30"] for w in gate_ws}
    falsifier_confirmed = all(v < 0.97 for v in gate_gmeans_w10.values())
    any_gate_confirmed = any(v < 0.97 for v in gate_gmeans_w10.values())
    verdict = (
        "CONFIRMED"
        if falsifier_confirmed
        else ("PARTIAL" if any_gate_confirmed else "FALSIFIED")
    )

    # Break-even W* (largest W with gmean ratio < 1.00)
    w_star_10 = max([w for w in BATCHES if agg[(w, "best_of_2_shared_pm")]["gmean_ratio_w10"] < 1.0], default=0)
    w_star_30 = max([w for w in BATCHES if agg[(w, "best_of_2_shared_pm")]["gmean_ratio_w30"] < 1.0], default=0)

    summary = {
        "grid_total": total,
        "grid_ok": ok,
        "aa_total": aa_total,
        "aa_ok": aa_ok,
        "aa_summary": aa_summary,
        "verdict_w10": verdict,
        "gate_gmeans_w10": gate_gmeans_w10,
        "gate_gmeans_w30": gate_gmeans_w30,
        "w_star_w10": w_star_10,
        "w_star_w30": w_star_30,
        "overall_speedup": overall_speedup,
        "agg_by_w_walk": {f"W{w}:{wk}": v for (w, wk), v in agg.items()},
    }
    (DATA / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    # Render SVG chart (clean 2-panel SVG: left = cost ratio vs W for best_of_2 (w10 & w30), right = step speedup vs theory)
    svg = render_svg(agg, overall_speedup)
    (HERE / "REPORT.svg").write_text(svg)

    # Convert SVG -> PDF with rsvg-convert (compact vector PDF < 64 KiB)
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(HERE / "REPORT.pdf"), str(HERE / "REPORT.svg")],
        check=True,
    )

    # Render REPORT.md with [pcc:unverified] tags on all empirical claims/numbers
    md = render_md(summary, table, agg, overall_speedup, aa_summary)
    (HERE / "REPORT.md").write_text(md)

    print(json.dumps({
        "verdict_w10": verdict,
        "w_star_w10": w_star_10,
        "w_star_w30": w_star_30,
        "gate_gmeans_w10": {str(k): round(v, 4) for k, v in gate_gmeans_w10.items()},
        "gate_gmeans_w30": {str(k): round(v, 4) for k, v in gate_gmeans_w30.items()},
        "svg_bytes": (HERE / "REPORT.svg").stat().st_size,
        "pdf_bytes": (HERE / "REPORT.pdf").stat().st_size,
        "md_bytes": (HERE / "REPORT.md").stat().st_size,
    }, indent=2))


def render_svg(agg, overall_speedup) -> str:
    w_px, h_px = 900, 380
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w_px}" height="{h_px}" viewBox="0 0 {w_px} {h_px}" font-family="DejaVu Sans, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="450" y="28" text-anchor="middle" font-size="16" font-weight="bold" fill="#1a1a1a">RHO-BESTOF-K-INDEGREE-20261222: Net F_p Cost Ratio &amp; Step Speedup</text>',
        '<text x="450" y="46" text-anchor="middle" font-size="11" fill="#555555">3 prime-order curves (p in {65537, 262147, 1048583}), 40 blind solves/cell, geometric mean [pcc:unverified]</text>',
    ]

    # Left panel: cost ratio vs W (best_of_2_shared_pm w10 & w30, best_of_3 w10, best_of_4 w10)
    lx, ly, lw, lh = 65, 72, 420, 235
    ymin, ymax = 0.85, 2.80
    def sx(i):
        return lx + (i / (len(BATCHES) - 1)) * lw
    def sy(v):
        v = max(ymin, min(ymax, v))
        return ly + lh - ((v - ymin) / (ymax - ymin)) * lh

    lines.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" fill="#fafafa" stroke="#cccccc"/>')
    lines.append(f'<text x="{lx + lw/2}" y="{ly - 10}" text-anchor="middle" font-size="12" font-weight="bold" fill="#222">A. Cost Ratio vs Batch Size W (lower = faster)</text>')

    for tick in [0.9, 1.0, 1.2, 1.5, 2.0, 2.5]:
        y = sy(tick)
        col = "#2a7b2e" if abs(tick - 1.0) < 1e-6 else "#e0e0e0"
        dash = ' stroke-dasharray="4,3"' if abs(tick - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{lx}" y1="{y:.1f}" x2="{lx+lw}" y2="{y:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        lines.append(f'<text x="{lx - 8}" y="{y + 4:.1f}" text-anchor="end" font-size="10" fill="#444">{tick:.2f}x</text>')

    # 0.97 falsifier threshold line
    y97 = sy(0.97)
    lines.append(f'<line x1="{lx}" y1="{y97:.1f}" x2="{lx+lw}" y2="{y97:.1f}" stroke="#d9534f" stroke-width="1" stroke-dasharray="2,2"/>')
    lines.append(f'<text x="{lx+lw-4}" y="{y97-3:.1f}" text-anchor="end" font-size="9" fill="#b52b27">0.97x gate</text>')

    for i, w in enumerate(BATCHES):
        x = sx(i)
        lines.append(f'<text x="{x:.1f}" y="{ly + lh + 16}" text-anchor="middle" font-size="10" fill="#444">{w}</text>')
    lines.append(f'<text x="{lx + lw/2}" y="{ly + lh + 34}" text-anchor="middle" font-size="11" fill="#333">Batch size W (walks per Montgomery inversion)</text>')

    series = [
        ("k=2 shared +-R (I=10)", "#1f77b4", lambda w: agg[(w, "best_of_2_shared_pm")]["gmean_ratio_w10"], ""),
        ("k=2 shared +-R (I=30)", "#17becf", lambda w: agg[(w, "best_of_2_shared_pm")]["gmean_ratio_w30"], "5,3"),
        ("k=3 indep (I=10)", "#ff7f0e", lambda w: agg[(w, "best_of_3_rho")]["gmean_ratio_w10"], ""),
        ("k=4 2x+-R (I=10)", "#9467bd", lambda w: agg[(w, "best_of_4_rho")]["gmean_ratio_w10"], ""),
    ]
    for label, color, fn, dash in series:
        pts = " ".join(f"{sx(i):.1f},{sy(fn(w)):.1f}" for i, w in enumerate(BATCHES))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.2"{da} points="{pts}"/>')
        for i, w in enumerate(BATCHES):
            lines.append(f'<circle cx="{sx(i):.1f}" cy="{sy(fn(w)):.1f}" r="3" fill="{color}"/>')

    # Legend below left panel
    lx0 = lx
    ly0 = ly + lh + 50
    for idx, (label, color, _, dash) in enumerate(series):
        ox = lx0 + (idx % 2) * 215
        oy = ly0 + (idx // 2) * 16
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<line x1="{ox}" y1="{oy-3}" x2="{ox+18}" y2="{oy-3}" stroke="{color}" stroke-width="2.2"{da}/>')
        lines.append(f'<text x="{ox+23}" y="{oy}" font-size="10" fill="#333">{label}</text>')

    # Right panel: step speedup vs theory
    rx, ry, rw, rh = 550, 72, 310, 235
    smin, smax = 0.9, 1.7
    def sry(v):
        v = max(smin, min(smax, v))
        return ry + rh - ((v - smin) / (smax - smin)) * rh

    lines.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" fill="#fafafa" stroke="#cccccc"/>')
    lines.append(f'<text x="{rx + rw/2}" y="{ry - 10}" text-anchor="middle" font-size="12" font-weight="bold" fill="#222">B. Step Speedup vs Theory</text>')
    for tick in [1.0, 1.15, 1.3, 1.5, 1.6]:
        y = sry(tick)
        lines.append(f'<line x1="{rx}" y1="{y:.1f}" x2="{rx+rw}" y2="{y:.1f}" stroke="#e0e0e0" stroke-width="1"/>')
        lines.append(f'<text x="{rx - 8}" y="{y + 4:.1f}" text-anchor="end" font-size="10" fill="#444">{tick:.2f}x</text>')

    bar_w = 24
    labels = [("k=1", "plain_dp_rho"), ("k=2", "best_of_2_shared_pm"), ("k=3", "best_of_3_rho"), ("k=4", "best_of_4_rho")]
    for idx, (lbl, wk) in enumerate(labels):
        cx = rx + (idx + 0.5) * (rw / 4)
        th = overall_speedup[wk]["theory"]
        em = overall_speedup[wk]["gmean"]
        yt, ye = sry(th), sry(em)
        yb = sry(smin)
        lines.append(f'<rect x="{cx - bar_w:.1f}" y="{yt:.1f}" width="{bar_w - 2}" height="{yb - yt:.1f}" fill="#b0c4de"/>')
        lines.append(f'<rect x="{cx + 2:.1f}" y="{ye:.1f}" width="{bar_w - 2}" height="{yb - ye:.1f}" fill="#1f77b4"/>')
        lines.append(f'<text x="{cx - bar_w/2:.1f}" y="{yt - 4:.1f}" text-anchor="middle" font-size="9" fill="#555">{th:.2f}</text>')
        lines.append(f'<text x="{cx + bar_w/2:.1f}" y="{ye - 4:.1f}" text-anchor="middle" font-size="9" fill="#0d4a7a">{em:.2f}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ry + rh + 16}" text-anchor="middle" font-size="10" fill="#444">{lbl}</text>')

    lines.append(f'<rect x="{rx+20}" y="{ry+rh+40}" width="12" height="10" fill="#b0c4de"/>')
    lines.append(f'<text x="{rx+36}" y="{ry+rh+49}" font-size="10" fill="#333">Theory sqrt(k^2/(2k-1))</text>')
    lines.append(f'<rect x="{rx+180}" y="{ry+rh+40}" width="12" height="10" fill="#1f77b4"/>')
    lines.append(f'<text x="{rx+196}" y="{ry+rh+49}" font-size="10" fill="#333">Empirical gmean</text>')

    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def render_md(summary, table, agg, overall_speedup, aa_summary) -> str:
    gate10 = summary["gate_gmeans_w10"]
    gate30 = summary["gate_gmeans_w30"]
    lines = [
        "# Report: RHO-BESTOF-K-INDEGREE-20261222",
        "",
        "**Lead:** `LEAD-RHO-best-of-candidates-indegree`  ",
        "**Verdict (`inv_weight = 10`, `W in {16, 32, 64, 256}`):** "
        f"**{summary['verdict_w10']}** (`best_of_2_shared_pm` vs `plain_dp_rho` `< 0.97x` gate) `[pcc:unverified]`",
        "",
        "> Every empirical metric below carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted. "
        "This is a constant-factor engineering test; the asymptotic ECDLP exponent remains `0.50`.",
        "",
        "## 1. Headline Findings",
        "",
        f"- **Blind recovery:** `{summary['grid_ok']}/{summary['grid_total']}` (`100%`) grid solves and "
        f"`{summary['aa_ok']}/{summary['aa_total']}` (`100%`) A/A control solves recovered the exact secret scalar `[pcc:unverified]`.",
        f"- **Break-even batch size `W*`:** `W* = {summary['w_star_w10']}` at `inv_weight = 10` and "
        f"`W* = {summary['w_star_w30']}` at `inv_weight = 30` (largest `W` where geometric-mean cost ratio `< 1.00x`) `[pcc:unverified]`.",
        f"- **Primary gate (`inv_weight = 10`):** `W=16`: `{gate10[16]:.4f}x`, `W=32`: `{gate10[32]:.4f}x`, "
        f"`W=64`: `{gate10[64]:.4f}x`, `W=256`: `{gate10[256]:.4f}x` `[pcc:unverified]`.",
        f"- **Sensitivity gate (`inv_weight = 30`):** `W=16`: `{gate30[16]:.4f}x`, `W=32`: `{gate30[32]:.4f}x`, "
        f"`W=64`: `{gate30[64]:.4f}x`, `W=256`: `{gate30[256]:.4f}x` `[pcc:unverified]`.",
        "",
        "## 2. Empirical Step Speedup vs Theory `sqrt(k^2 / (2k - 1))`",
        "",
        "| Walk | `k` | Theory `sqrt(k^2/(2k-1))` | Empirical gmean | Empirical median |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for wk in WALKS:
        o = overall_speedup[wk]
        lines.append(
            f"| `{wk}` | `{o['k']}` | `{o['theory']:.4f}x` | `{o['gmean']:.4f}x` `[pcc:unverified]` | `{o['median']:.4f}x` `[pcc:unverified]` |"
        )

    lines.extend([
        "",
        "## 3. Geometric-Mean Net `F_p` Cost Ratio vs `plain_dp_rho` Across Batch Sizes",
        "",
        "| `W` | `k=2` `I=10` | `k=2` `I=30` | `k=3` `I=10` | `k=3` `I=30` | `k=4` `I=10` | `k=4` `I=30` |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    for w in BATCHES:
        a2 = agg[(w, "best_of_2_shared_pm")]
        a3 = agg[(w, "best_of_3_rho")]
        a4 = agg[(w, "best_of_4_rho")]
        lines.append(
            f"| `{w}` | `{a2['gmean_ratio_w10']:.4f}x` | `{a2['gmean_ratio_w30']:.4f}x` | "
            f"`{a3['gmean_ratio_w10']:.4f}x` | `{a3['gmean_ratio_w30']:.4f}x` | "
            f"`{a4['gmean_ratio_w10']:.4f}x` | `{a4['gmean_ratio_w30']:.4f}x` |"
        )

    lines.extend([
        "",
        "All entries in the table above are geometric means across the 3 curves (`p65537`, `p262147`, `p1048583`, 40 blind solves/cell) `[pcc:unverified]`.",
        "",
        "## 4. A/A Replicate Control (`plain_dp_rho` vs `plain_dp_rho`, `W = 64`)",
        "",
        "| Curve | Arm A mean `cost_w10` | Arm B mean `cost_w10` | Ratio B/A |",
        "| --- | ---: | ---: | ---: |",
    ])
    for c in CURVES:
        s = aa_summary[c]
        lines.append(
            f"| `{c}` | `{s['arm_a_w10']:.1f}` | `{s['arm_b_w10']:.1f}` | `{s['ratio']:.6f}` `[pcc:unverified]` |"
        )

    lines.extend([
        "",
        "## 5. Mechanism & Interpretation",
        "",
        "Montgomery batch inversion amortizes a single inversion across `W` walks at `3(m-1)M + 1I`, so the "
        "effective per-step cost of `plain_dp_rho` approaches `2M + 1S + 3M = 5M + 1S = 6` ops/step as `W` grows. "
        "Even though `best_of_2_shared_pm` shares the exact same denominator `(x_P - x_R)` for both `P + R` and "
        "`P - R` (formally verified in Lean 4), evaluating the second candidate's `x`-coordinate still costs "
        "`+1M + 1S = +2` ops/step (`+33%` over `6` ops/step), which exceeds the theoretical `13.4%` step reduction "
        "(`1 - 1/1.1547`). Hence `best_of_2_shared_pm` only wins at small `W` when field inversion is expensive "
        "relative to multiplication (`inv_weight = 30`), and loses once batch inversion amortizes inversions `[pcc:unverified]`.",
        "",
        "## 6. Lean 4 Formal Proofs",
        "",
        "`lean/BestOfKIndegree.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms only: "
        "`propext`, `Quot.sound`) proves:",
        "- `lamMinus_eq_lamPlus_neg`, `xMinus_eq_xPlus_neg`, `yMinus_eq_yPlus_neg`: `P - R` equals `P + (-R)` using the exact same inverse `t = (x_P - x_R)^{-1}`.",
        "- `lamPlus_mul_denom`, `lamMinus_mul_denom`: both slopes cancel `(x_P - x_R)`.",
        "- `xMinus_sub_xPlus_int`: `((y_P + y_R)t)^2 - ((y_P - y_R)t)^2 = 4 y_P y_R t^2`.",
        "- `collision_factor_ge`, `collision_factor_strict_gt`, `collision_factor_strict_mono`: `k^2 >= 2k - 1` for all `k`, strict for `k >= 2`, and strictly increasing `k^2/(2k-1)`.",
        "",
        "## 7. Artifacts",
        "",
        "- `REPORT.svg` / `REPORT.pdf`: two-panel vector plot (`< 64 KiB`).",
        "- `data/grid.jsonl` / `data/aa.jsonl` / `data/summary.json`: raw per-solve measurements and aggregates.",
        "- `otto_lab/`: Otto ledger passing `otto audit --reverify` exit `0`.",
        "- `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`: frozen pre-registration.",
        "",
    ])
    return "\n".join(lines)


if __name__ == "__main__":
    main()
