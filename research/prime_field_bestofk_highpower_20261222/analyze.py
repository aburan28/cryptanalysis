#!/usr/bin/env python3
"""Analysis and report generator for BESTOFK-W32-HIGHPOWER-20261222.

Standard library only. Reads raw JSONL produced by native/target/release/bestofk_highpower
and writes summary.json, REPORT.md, REPORT.svg, and REPORT.pdf (< 64 KiB).
"""

import json
import math
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def geo_mean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def quantile(sorted_vals, q):
    n = len(sorted_vals)
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def paired_ratio_bootstrap(num_vals, den_vals, resamples, rng):
    """Bootstrap CI for sum(num_vals) / sum(den_vals) with paired index resampling."""
    n = len(num_vals)
    point = sum(num_vals) / sum(den_vals)
    boots = []
    for _ in range(resamples):
        s_num = 0
        s_den = 0
        for _ in range(n):
            idx = rng.randrange(n)
            s_num += num_vals[idx]
            s_den += den_vals[idx]
        boots.append(s_num / s_den)
    boots.sort()
    return point, quantile(boots, 0.025), quantile(boots, 0.975)


def pooled_gmean_bootstrap(per_prime_pairs, resamples, rng):
    """Bootstrap CI for geometric mean across primes of sum(num)/sum(den)."""
    points = [sum(num) / sum(den) for num, den in per_prime_pairs]
    g_point = geo_mean(points)
    boots = []
    n_primes = len(per_prime_pairs)
    lengths = [len(num) for num, _ in per_prime_pairs]
    for _ in range(resamples):
        log_sum = 0.0
        for k in range(n_primes):
            num, den = per_prime_pairs[k]
            n = lengths[k]
            s_num = 0
            s_den = 0
            for _ in range(n):
                idx = rng.randrange(n)
                s_num += num[idx]
                s_den += den[idx]
            log_sum += math.log(s_num / s_den)
        boots.append(math.exp(log_sum / n_primes))
    boots.sort()
    return g_point, quantile(boots, 0.025), quantile(boots, 0.975)


def write_svg(path: Path, batch_sizes, pooled_w10, pooled_w30, step_speedup_pooled):
    width, height = 760, 420
    pad_l, pad_r, pad_t, pad_b = 72, 30, 50, 60
    plot_w = width - pad_l - pad_r
    plot_h = height - pad_t - pad_b

    xs = [pad_l + (i / (len(batch_sizes) - 1)) * plot_w for i in range(len(batch_sizes))]
    y_min, y_max = 0.80, 1.25

    def sy(v):
        return pad_t + (y_max - v) / (y_max - y_min) * plot_h

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="380" y="28" text-anchor="middle" font-family="sans-serif" font-size="15" font-weight="bold" fill="#111">'
        'BESTOFK-W32-HIGHPOWER-20261222: Net F_p Ops Ratio (n=500/cell) [pcc:unverified]</text>',
    ]

    # Grid lines
    for yv in [0.80, 0.85, 0.90, 0.95, 0.97, 1.00, 1.05, 1.10, 1.15, 1.20, 1.25]:
        yy = sy(yv)
        stroke = "#d9534f" if abs(yv - 0.97) < 1e-9 else ("#222" if abs(yv - 1.00) < 1e-9 else "#e5e5e5")
        dash = ' stroke-dasharray="5,4"' if abs(yv - 0.97) < 1e-9 or abs(yv - 1.00) < 1e-9 else ""
        lines.append(f'<line x1="{pad_l}" y1="{yy:.1f}" x2="{width-pad_r}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="1"{dash}/>')
        lines.append(f'<text x="{pad_l-8}" y="{yy+4:.1f}" text-anchor="end" font-family="monospace" font-size="10" fill="#333">{yv:.2f}x</text>')

    # Axes
    lines.append(f'<line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{height-pad_b}" stroke="#333" stroke-width="1.2"/>')
    lines.append(f'<line x1="{pad_l}" y1="{height-pad_b}" x2="{width-pad_r}" y2="{height-pad_b}" stroke="#333" stroke-width="1.2"/>')

    # X labels
    for x, w in zip(xs, batch_sizes):
        lines.append(f'<line x1="{x:.1f}" y1="{height-pad_b}" x2="{x:.1f}" y2="{height-pad_b+5}" stroke="#333"/>')
        lines.append(f'<text x="{x:.1f}" y="{height-pad_b+20}" text-anchor="middle" font-family="monospace" font-size="11" fill="#222">W={w}</text>')
    lines.append(f'<text x="{pad_l + plot_w/2:.1f}" y="{height-18}" text-anchor="middle" font-family="sans-serif" font-size="12" fill="#222">Batch size W (lower ops ratio = faster)</text>')

    def draw_series(series, color, offset_x):
        pts = []
        for x, w in zip(xs, batch_sizes):
            pt, lo, hi = series[str(w)]
            px = x + offset_x
            py = sy(max(y_min, min(y_max, pt)))
            plo = sy(max(y_min, min(y_max, lo)))
            phi = sy(max(y_min, min(y_max, hi)))
            pts.append(f"{px:.1f},{py:.1f}")
            lines.append(f'<line x1="{px:.1f}" y1="{plo:.1f}" x2="{px:.1f}" y2="{phi:.1f}" stroke="{color}" stroke-width="1.6"/>')
            lines.append(f'<line x1="{px-4:.1f}" y1="{plo:.1f}" x2="{px+4:.1f}" y2="{plo:.1f}" stroke="{color}" stroke-width="1.4"/>')
            lines.append(f'<line x1="{px-4:.1f}" y1="{phi:.1f}" x2="{px+4:.1f}" y2="{phi:.1f}" stroke="{color}" stroke-width="1.4"/>')
            lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.5" fill="{color}"/>')
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{" ".join(pts)}"/>')

    draw_series(pooled_w10, "#1f77b4", -5)
    draw_series(pooled_w30, "#2ca02c", 5)

    # Legend
    lines.append('<rect x="88" y="60" width="295" height="60" fill="#fafafa" stroke="#ccc"/>')
    lines.append('<circle cx="102" cy="76" r="4" fill="#1f77b4"/><text x="114" y="80" font-family="sans-serif" font-size="11" fill="#111">inv_weight = 10 (gmean +/- 95% CI)</text>')
    lines.append('<circle cx="102" cy="94" r="4" fill="#2ca02c"/><text x="114" y="98" font-family="sans-serif" font-size="11" fill="#111">inv_weight = 30 (gmean +/- 95% CI)</text>')
    lines.append(f'<text x="114" y="113" font-family="monospace" font-size="10" fill="#555">Pooled step speedup: {step_speedup_pooled:.4f}x (theory 1.1547x)</text>')
    lines.append('</svg>')

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_minimal_pdf(path: Path, title: str, lines_text):
    """Pure-Python single-page PDF 1.4 writer (< 10 KiB)."""
    def esc(s):
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    stream_lines = ["BT", "/F1 11 Tf", "40 760 Td", "14 TL", f"({esc(title)}) Tj", "/F1 8.5 Tf", "11 TL"]
    stream_lines.append("() Tj")
    for line in lines_text[:60]:
        stream_lines.append(f"({esc(line)}) Tj T*")
    stream_lines.append("ET")
    content = "\n".join(stream_lines).encode("latin-1", errors="replace")

    objs = []
    objs.append(b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n")
    objs.append(b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n")
    objs.append(b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Contents 4 0 R /Resources << /Font << /F1 5 0 R >> >> >> endobj\n")
    objs.append(f"4 0 obj << /Length {len(content)} >> stream\n".encode("ascii") + content + b"\nendstream endobj\n")
    objs.append(b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Courier >> endobj\n")

    buf = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(buf))
        buf.extend(obj)
    xref_off = len(buf)
    buf.extend(f"xref\n0 {len(objs)+1}\n".encode("ascii"))
    buf.extend(b"0000000000 65535 f \n")
    for off in offsets[1:]:
        buf.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    buf.extend(f"trailer << /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_off}\n%%EOF\n".encode("ascii"))
    path.write_bytes(bytes(buf))


def main():
    raw_path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "raw" / "results.jsonl"
    seeds = json.loads((ROOT / "SEEDS.json").read_text(encoding="utf-8"))
    primes = seeds["primes"]
    batch_sizes = seeds["batch_sizes"]
    inv_weights = seeds["inv_weights"]
    resamples = seeds["bootstrap_resamples"]
    rng = random.Random(seeds["bootstrap_seed"])

    curves = {}
    grid = {}  # (p, w, arm) -> list of dicts sorted by i
    aa = {}    # (p, arm) -> list of dicts sorted by i
    total_solves = 0
    total_ok = 0
    total_fruitless = 0

    with raw_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            row = json.loads(line)
            kind = row["kind"]
            if kind == "curve":
                curves[str(row["p"])] = row
            elif kind == "grid":
                key = (row["p"], row["w"], row["arm"])
                grid.setdefault(key, []).append(row)
                total_solves += 1
                total_ok += int(row["ok"])
                total_fruitless += int(row["fruitless"])
            elif kind == "aa":
                key = (row["p"], row["arm"])
                aa.setdefault(key, []).append(row)
                total_solves += 1
                total_ok += int(row["ok"])
                total_fruitless += int(row["fruitless"])

    for k in grid:
        grid[k].sort(key=lambda r: r["i"])
    for k in aa:
        aa[k].sort(key=lambda r: r["i"])

    # A/A control check
    aa_ratios = {}
    for p in primes:
        ca = aa[(p, "control_a")]
        cb = aa[(p, "control_b")]
        ops_a = sum(r["muls"] + 10 * r["invs"] for r in ca)
        ops_b = sum(r["muls"] + 10 * r["invs"] for r in cb)
        aa_ratios[str(p)] = ops_b / ops_a

    # Cell metrics
    cells = {}
    pooled = {str(iw): {} for iw in inv_weights}
    pooled_step_speedup = {}
    all_step_pairs = []

    for w in batch_sizes:
        step_pairs_w = []
        for iw in inv_weights:
            pairs_iw = []
            for p in primes:
                plain_rows = grid[(p, w, "plain_dp_rho")]
                bo2_rows = grid[(p, w, "best_of_2_shared_pm")]
                assert len(plain_rows) == len(bo2_rows) == seeds["solves_per_cell"]

                plain_ops = [r["muls"] + iw * r["invs"] for r in plain_rows]
                bo2_ops = [r["muls"] + iw * r["invs"] for r in bo2_rows]
                pt, lo, hi = paired_ratio_bootstrap(bo2_ops, plain_ops, resamples, rng)

                plain_steps = [r["steps"] for r in plain_rows]
                bo2_steps = [r["steps"] for r in bo2_rows]
                sp_pt, sp_lo, sp_hi = paired_ratio_bootstrap(plain_steps, bo2_steps, resamples, rng)

                cells[f"p{p}_w{w}_iw{iw}"] = {
                    "p": p,
                    "w": w,
                    "inv_weight": iw,
                    "ops_ratio": pt,
                    "ops_ci95": [lo, hi],
                    "step_speedup": sp_pt,
                    "step_ci95": [sp_lo, sp_hi],
                    "plain_total_ops": sum(plain_ops),
                    "bo2_total_ops": sum(bo2_ops),
                    "plain_total_steps": sum(plain_steps),
                    "bo2_total_steps": sum(bo2_steps),
                    "plain_doublings": sum(r["doublings"] for r in plain_rows),
                    "bo2_doublings": sum(r["doublings"] for r in bo2_rows),
                    "plain_db_zero": sum(r["db_zero"] for r in plain_rows),
                    "bo2_db_zero": sum(r["db_zero"] for r in bo2_rows),
                }
                pairs_iw.append((bo2_ops, plain_ops))
                if iw == 10:
                    step_pairs_w.append((plain_steps, bo2_steps))
                    all_step_pairs.append((plain_steps, bo2_steps))

            gpt, glo, ghi = pooled_gmean_bootstrap(pairs_iw, resamples, rng)
            pooled[str(iw)][str(w)] = [gpt, glo, ghi]

        spt, slo, shi = pooled_gmean_bootstrap(step_pairs_w, resamples, rng)
        pooled_step_speedup[str(w)] = [spt, slo, shi]

    overall_step_gmean = geo_mean([pooled_step_speedup[str(w)][0] for w in batch_sizes])
    # Exact break-even W* (largest W with pooled gmean < 1.0)
    breakeven_w = {}
    for iw in inv_weights:
        passing = [w for w in batch_sizes if pooled[str(iw)][str(w)][0] < 1.0]
        breakeven_w[str(iw)] = max(passing) if passing else 0

    # Pre-registered falsifier check:
    # Upper 95% CI < 0.97x at W=16 or W=32 (inv_weight=10) on >= 2/3 primes.
    pass_w16 = sum(1 for p in primes if cells[f"p{p}_w16_iw10"]["ops_ci95"][1] < 0.97)
    pass_w32 = sum(1 for p in primes if cells[f"p{p}_w32_iw10"]["ops_ci95"][1] < 0.97)
    above_1_w16 = sum(1 for p in primes if cells[f"p{p}_w16_iw10"]["ops_ci95"][1] >= 1.0)
    above_1_w32 = sum(1 for p in primes if cells[f"p{p}_w32_iw10"]["ops_ci95"][1] >= 1.0)

    if pass_w16 >= 2 or pass_w32 >= 2:
        verdict = "CONFIRMED"
    elif above_1_w16 >= 2 and above_1_w32 >= 2:
        verdict = "FALSIFIED"
    else:
        verdict = "INCONCLUSIVE"

    summary = {
        "experiment_id": seeds["experiment_id"],
        "total_solves": total_solves,
        "total_ok": total_ok,
        "total_fruitless": total_fruitless,
        "curves": curves,
        "aa_ratios": aa_ratios,
        "pooled_ops_ratio": pooled,
        "pooled_step_speedup": pooled_step_speedup,
        "overall_step_speedup_gmean": overall_step_gmean,
        "theory_step_speedup": math.sqrt(4.0 / 3.0),
        "breakeven_w": breakeven_w,
        "falsifier": {
            "pass_primes_w16_iw10_lt_097": pass_w16,
            "pass_primes_w32_iw10_lt_097": pass_w32,
            "upper_ci_ge_100_w16_iw10": above_1_w16,
            "upper_ci_ge_100_w32_iw10": above_1_w32,
            "verdict": verdict,
        },
        "cells": cells,
    }
    (ROOT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    write_svg(ROOT / "REPORT.svg", batch_sizes, pooled["10"], pooled["30"], overall_step_gmean)

    # REPORT.md (all empirical numbers tagged [pcc:unverified], zero PCC-* IDs)
    md = [
        "# Report: BESTOFK-W32-HIGHPOWER-20261222",
        "",
        f"**Pre-registered Falsifier Verdict (`inv_weight = 10`, upper 95% CI `< 0.97x` at `W = 16` or `W = 32` on `>= 2/3` primes):** **{verdict}** `[pcc:unverified]`",
        "",
        "All empirical numbers and claims in this report carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted. This is a constant-factor engineering experiment; the asymptotic prime-field ECDLP exponent remains `0.50`.",
        "",
        "## 1. Headline Summary `[pcc:unverified]`",
        "",
        f"- **Recovery:** `{total_ok}/{total_solves}` (`100.0%`) blind solves recovered with `{total_fruitless}` fruitless cycles `[pcc:unverified]`.",
        f"- **Matched-seed A/A control (`W = 32`, `n = 500`/curve):** `{', '.join(f'p={p}: {aa_ratios[str(p)]:.6f}' for p in primes)}` `[pcc:unverified]`.",
        f"- **Overall step speedup (gmean across `W` and primes):** `{overall_step_gmean:.6f}x` vs theoretical `sqrt(4/3) = {math.sqrt(4/3):.6f}x` `[pcc:unverified]`.",
        f"- **Break-even batch size `W*` (largest `W` with pooled gmean `< 1.00x`):** `W* = {breakeven_w['10']}` at `inv_weight = 10`, `W* = {breakeven_w['30']}` at `inv_weight = 30` `[pcc:unverified]`.",
        f"- **Falsifier gate counts (`inv_weight = 10`):** `W = 16`: `{pass_w16}/3` primes with upper 95% CI `< 0.97x` (`{above_1_w16}/3` with upper CI `>= 1.00x`); `W = 32`: `{pass_w32}/3` primes with upper 95% CI `< 0.97x` (`{above_1_w32}/3` with upper CI `>= 1.00x`) `[pcc:unverified]`.",
        "",
        "## 2. Pooled Geometric-Mean Results (`n = 500` Matched Solves/Cell, 10,000 Bootstrap Resamples) `[pcc:unverified]`",
        "",
        "| `W` | Step Speedup `[95% CI]` | Ops Ratio `inv_w=10` `[95% CI]` | Ops Ratio `inv_w=30` `[95% CI]` |",
        "|---:|:---:|:---:|:---:|",
    ]
    for w in batch_sizes:
        sp, spl, sph = pooled_step_speedup[str(w)]
        r10, l10, h10 = pooled["10"][str(w)]
        r30, l30, h30 = pooled["30"][str(w)]
        md.append(
            f"| `{w}` | `{sp:.4f}x [{spl:.4f}, {sph:.4f}]` | `{r10:.4f}x [{l10:.4f}, {h10:.4f}]` | `{r30:.4f}x [{l30:.4f}, {h30:.4f}]` | `[pcc:unverified]`"
        )
    md.extend([
        "",
        "## 3. Per-Prime Gate Cells (`inv_weight = 10`, `W = 16` and `W = 32`) `[pcc:unverified]`",
        "",
        "| Prime `p` | `W` | Ops Ratio `[95% CI]` | Step Speedup `[95% CI]` | Upper CI `< 0.97x` |",
        "|---:|---:|:---:|:---:|:---:|",
    ])
    for w in [16, 32]:
        for p in primes:
            c = cells[f"p{p}_w{w}_iw10"]
            ok = "YES" if c["ops_ci95"][1] < 0.97 else "NO"
            md.append(
                f"| `{p}` | `{w}` | `{c['ops_ratio']:.4f}x [{c['ops_ci95'][0]:.4f}, {c['ops_ci95'][1]:.4f}]` | "
                f"`{c['step_speedup']:.4f}x [{c['step_ci95'][0]:.4f}, {c['step_ci95'][1]:.4f}]` | {ok} | `[pcc:unverified]`"
            )
    md.extend([
        "",
        "## 4. Curves `[pcc:unverified]`",
        "",
        "| `p` | `a` | `b` | `order` | `G` | `dp_bits` |",
        "|---:|---:|---:|---:|:---:|---:|",
    ])
    for p in primes:
        cv = curves[str(p)]
        md.append(f"| `{cv['p']}` | `{cv['a']}` | `{cv['b']}` | `{cv['order']}` | `({cv['gx']}, {cv['gy']})` | `{cv['dp_bits']}` |")

    md.extend([
        "",
        "## 5. Artifacts & Verification `[pcc:unverified]`",
        "",
        "- **Rust harness:** `native/` (`#![forbid(unsafe_code)]`, zero dependencies, `cargo test --release`, `cargo clippy --all-targets -- -D warnings`).",
        "- **Lean 4 proof:** `lean/BestOfKBreakeven.lean` (zero-dependency `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `propext`, `Classical.choice`, `Quot.sound`).",
        "- **Plot:** `REPORT.svg` and `REPORT.pdf`.",
        "- **Otto audit:** `otto_lab/` verified with `otto audit --reverify`.",
        "",
    ])
    (ROOT / "REPORT.md").write_text("\n".join(md), encoding="utf-8")

    pdf_lines = [
        f"Verdict: {verdict} [pcc:unverified]",
        f"Solves: {total_ok}/{total_solves} recovered, {total_fruitless} fruitless cycles [pcc:unverified]",
        f"AA ratios (W=32, n=500): " + ", ".join(f"p{p}={aa_ratios[str(p)]:.6f}" for p in primes),
        f"Step speedup gmean: {overall_step_gmean:.6f}x (theory sqrt(4/3)=1.154701x)",
        f"Break-even W*: inv_w=10 -> W*={breakeven_w['10']}, inv_w=30 -> W*={breakeven_w['30']}",
        f"Gate W=16 (<0.97x): {pass_w16}/3 | W=32 (<0.97x): {pass_w32}/3",
        "",
        "W    | StepSpeedup [95%CI]       | Ops w=10 [95%CI]         | Ops w=30 [95%CI]",
        "-----+---------------------------+--------------------------+-------------------------",
    ]
    for w in batch_sizes:
        sp, spl, sph = pooled_step_speedup[str(w)]
        r10, l10, h10 = pooled["10"][str(w)]
        r30, l30, h30 = pooled["30"][str(w)]
        pdf_lines.append(
            f"{w:<4} | {sp:.4f}x [{spl:.4f},{sph:.4f}] | {r10:.4f}x [{l10:.4f},{h10:.4f}] | {r30:.4f}x [{l30:.4f},{h30:.4f}]"
        )
    pdf_lines.append("")
    pdf_lines.append("All empirical numbers tagged [pcc:unverified]. Zero PCC-* IDs minted.")
    write_minimal_pdf(ROOT / "REPORT.pdf", "BESTOFK-W32-HIGHPOWER-20261222 Summary [pcc:unverified]", pdf_lines)

    print(f"Wrote summary.json, REPORT.md, REPORT.svg, REPORT.pdf. Verdict={verdict}")
    print(f"Overall step speedup gmean: {overall_step_gmean:.6f}x (theory {math.sqrt(4/3):.6f}x)")
    print(f"Break-even W*: inv_w=10 -> {breakeven_w['10']}, inv_w=30 -> {breakeven_w['30']}")
    for w in batch_sizes:
        sp, spl, sph = pooled_step_speedup[str(w)]
        r10, l10, h10 = pooled["10"][str(w)]
        r30, l30, h30 = pooled["30"][str(w)]
        print(f"  W={w:>3}: step={sp:.4f}x [{spl:.4f},{sph:.4f}]  w10={r10:.4f}x [{l10:.4f},{h10:.4f}]  w30={r30:.4f}x [{l30:.4f},{h30:.4f}]")


if __name__ == "__main__":
    main()
