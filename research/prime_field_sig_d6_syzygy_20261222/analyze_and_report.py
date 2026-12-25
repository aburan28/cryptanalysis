#!/usr/bin/env python3
"""Analyze SIG-D6-SYZYGY-CASCADE-20261222 JSONL results and emit summary JSON,
REPORT.svg (< 64 KiB), and minimal vector REPORT.pdf (< 64 KiB). Stdlib only."""

import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def var(xs):
    if len(xs) < 2:
        return 0.0
    return statistics.variance(xs)


def std(xs):
    return math.sqrt(var(xs))


def linear_slope(xs, ys):
    mx, my = mean(xs), mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den if den else 0.0


def write_svg(out_path: Path, n_vals, s3_d6, null_d6, s3_d5, null_d5, planted_slope_d2, planted_slope_d3):
    w, h = 760, 320
    pad_l, pad_r, pad_t, pad_b = 70, 30, 45, 55
    pw = w - pad_l - pad_r
    ph = h - pad_t - pad_b

    all_y = list(s3_d6) + list(null_d6) + list(s3_d5) + list(null_d5) + [1.0]
    ymax = max(all_y) * 1.15
    ymin = 0.0

    def tx(idx):
        return pad_l + (idx / max(len(n_vals) - 1, 1)) * pw

    def ty(val):
        return pad_t + ph - ((val - ymin) / max(ymax - ymin, 1e-9)) * ph

    def polyline(vals, color, dash=""):
        pts = " ".join(f"{tx(i):.1f},{ty(v):.1f}" for i, v in enumerate(vals))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        return f'<polyline fill="none" stroke="{color}" stroke-width="2.2"{da} points="{pts}"/>'

    def dots(vals, color):
        return "".join(
            f'<circle cx="{tx(i):.1f}" cy="{ty(v):.1f}" r="4" fill="{color}"/>'
            for i, v in enumerate(vals)
        )

    grid = []
    for g in range(5):
        gv = ymin + (ymax - ymin) * g / 4.0
        yy = ty(gv)
        grid.append(f'<line x1="{pad_l}" y1="{yy:.1f}" x2="{w - pad_r}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        grid.append(f'<text x="{pad_l - 8}" y="{yy + 4:.1f}" text-anchor="end" font-size="11" fill="#475569">{gv:.0f}</text>')

    xlabels = "".join(
        f'<text x="{tx(i):.1f}" y="{h - pad_b + 18}" text-anchor="middle" font-size="12" fill="#334155">n={n}</text>'
        for i, n in enumerate(n_vals)
    )

    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
  <rect width="{w}" height="{h}" fill="#ffffff"/>
  <text x="{w / 2:.0f}" y="24" text-anchor="middle" font-family="sans-serif" font-size="14" font-weight="bold" fill="#0f172a">SIG-D6-SYZYGY-CASCADE-20261222: Non-Rewritable Syzygies N_syz(D) vs n</text>
  <text x="{w / 2:.0f}" y="39" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#475569">Planted unit-slope control: d2={planted_slope_d2:.4f}, d3={planted_slope_d3:.4f} (exact +1.0000 expected)</text>
  {"".join(grid)}
  <line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{h - pad_b}" stroke="#334155" stroke-width="1.2"/>
  <line x1="{pad_l}" y1="{h - pad_b}" x2="{w - pad_r}" y2="{h - pad_b}" stroke="#334155" stroke-width="1.2"/>
  {xlabels}
  {polyline(s3_d6, "#b91c1c")}
  {dots(s3_d6, "#b91c1c")}
  {polyline(null_d6, "#1d4ed8", "6,4")}
  {dots(null_d6, "#1d4ed8")}
  {polyline(s3_d5, "#ea580c")}
  {dots(s3_d5, "#ea580c")}
  {polyline(null_d5, "#0f766e", "4,4")}
  {dots(null_d5, "#0f766e")}
  <g font-family="sans-serif" font-size="11" fill="#0f172a">
    <line x1="90" y1="{h - 18}" x2="112" y2="{h - 18}" stroke="#b91c1c" stroke-width="2.2"/>
    <text x="116" y="{h - 14}">S3 D=6</text>
    <line x1="190" y1="{h - 18}" x2="212" y2="{h - 18}" stroke="#1d4ed8" stroke-width="2.2" stroke-dasharray="6,4"/>
    <text x="216" y="{h - 14}">Null D=6</text>
    <line x1="290" y1="{h - 18}" x2="312" y2="{h - 18}" stroke="#ea580c" stroke-width="2.2"/>
    <text x="316" y="{h - 14}">S3 D=5</text>
    <line x1="390" y1="{h - 18}" x2="412" y2="{h - 18}" stroke="#0f766e" stroke-width="2.2" stroke-dasharray="4,4"/>
    <text x="416" y="{h - 14}">Null D=5</text>
  </g>
</svg>
'''
    out_path.write_text(svg, encoding="utf-8")


def write_minimal_pdf(out_path: Path, lines):
    """Write a clean, valid, tiny single-page PDF using Helvetica (stdlib only)."""
    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    content_parts = ["BT", "/F1 9 Tf", "40 755 Td", "12 TL"]
    for i, line in enumerate(lines[:58]):
        if i == 0:
            content_parts.append(f"({esc(line)}) Tj")
        else:
            content_parts.append(f"T* ({esc(line)}) Tj")
    content_parts.append("ET")
    stream = "\n".join(content_parts).encode("latin-1", errors="replace")

    objs = []
    objs.append(b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n")
    objs.append(b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n")
    objs.append(
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
        b"/Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >> endobj\n"
    )
    objs.append(b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n")
    objs.append(
        f"5 0 obj << /Length {len(stream)} >> stream\n".encode("ascii")
        + stream
        + b"\nendstream endobj\n"
    )

    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs) + 1}\n".encode("ascii"))
    out.extend(b"0000000000 65535 f \n")
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer << /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode(
            "ascii"
        )
    )
    out_path.write_bytes(bytes(out))


def main():
    raw_path = Path(sys.argv[1])
    out_dir = Path(sys.argv[2])
    records = [json.loads(line) for line in raw_path.read_text().splitlines() if line.strip()]

    by_key = defaultdict(list)
    total_violations = 0
    for r in records:
        total_violations += r["soundness_violations"]
        key = (r["arm"], r["n"], r["degree"])
        by_key[key].append(r)

    n_vals = sorted({r["n"] for r in records if r["arm"] == "chained_s3"})
    d_vals = sorted({r["degree"] for r in records if r["arm"] == "chained_s3"})

    # Planted syzygy unit slope check (d=2 for d2, d=3 for d3)
    def compute_planted_slope(arm, lead_d):
        by_mult = defaultdict(list)
        for r in records:
            if r["arm"] == arm and r["degree"] == lead_d:
                by_mult[r["planted_mult"]].append(r["n_syz"])
        base = mean(by_mult[0])
        xs = sorted(by_mult.keys())
        ys = [mean(by_mult[m]) - base for m in xs]
        return linear_slope(xs, ys), {m: mean(by_mult[m]) - base for m in xs}

    slope_d2, excess_d2 = compute_planted_slope("planted_syzygy_d2", 2)
    slope_d3, excess_d3 = compute_planted_slope("planted_syzygy_d3", 3)

    # Cell summary table
    cells = []
    for n in n_vals:
        for d in d_vals:
            s3 = by_key[("chained_s3", n, d)]
            nl = by_key[("shape_matched_null", n, d)]
            aa_a = by_key[("aa_a", n, d)]
            aa_b = by_key[("aa_b", n, d)]
            s3_nsyz = [r["n_syz"] for r in s3]
            nl_nsyz = [r["n_syz"] for r in nl]
            diff = mean(s3_nsyz) - mean(nl_nsyz)
            nl_var = var(nl_nsyz)
            nl_std = std(nl_nsyz)
            cells.append({
                "n": n,
                "degree": d,
                "cols": s3[0]["cols"],
                "rows": s3[0]["rows"],
                "s3_rank_mean": round(mean([r["rank"] for r in s3]), 3),
                "null_rank_mean": round(mean([r["rank"] for r in nl]), 3),
                "s3_triv_rank_mean": round(mean([r["trivial_rank"] for r in s3]), 3),
                "null_triv_rank_mean": round(mean([r["trivial_rank"] for r in nl]), 3),
                "s3_nsyz_mean": round(mean(s3_nsyz), 3),
                "null_nsyz_mean": round(mean(nl_nsyz), 3),
                "nsyz_diff": round(diff, 3),
                "null_nsyz_var": round(nl_var, 3),
                "null_nsyz_std": round(nl_std, 3),
                "s3_hilbert_mean": round(mean([r["hilbert_dim"] for r in s3]), 3),
                "null_hilbert_mean": round(mean([r["hilbert_dim"] for r in nl]), 3),
                "bool_semireg_series": s3[0]["bool_semireg_series"],
                "froberg_poly_series": s3[0]["froberg_poly_series"],
                "bool_dreg_theory": s3[0]["bool_dreg_theory"],
                "froberg_dreg_theory": s3[0]["froberg_dreg_theory"],
                "aa_diff_nsyz": round(mean([r["n_syz"] for r in aa_a]) - mean([r["n_syz"] for r in aa_b]), 3),
            })

    # Effective d_reg(n): smallest D where Hilbert dim <= 0 or series <= 0?
    # Better: smallest D where measured rank >= cols - 1 (or rank saturates with hilbert_dim == 0 / min)
    dreg_summary = []
    for n in n_vals:
        s3_dreg = next((c["degree"] for c in cells if c["n"] == n and c["s3_hilbert_mean"] <= 1.0), None)
        nl_dreg = next((c["degree"] for c in cells if c["n"] == n and c["null_hilbert_mean"] <= 1.0), None)
        dreg_summary.append({
            "n": n,
            "s3_dreg_eff": s3_dreg,
            "null_dreg_eff": nl_dreg,
            "bool_dreg_theory": next(c["bool_dreg_theory"] for c in cells if c["n"] == n),
            "froberg_dreg_theory": next(c["froberg_dreg_theory"] for c in cells if c["n"] == n),
        })

    # Falsifier check for D=6 across n
    d6_diffs = [c["nsyz_diff"] for c in cells if c["degree"] == 6]
    d6_n15 = next(c for c in cells if c["n"] == 15 and c["degree"] == 6)
    monotonic_d6 = all(d6_diffs[i] < d6_diffs[i + 1] for i in range(len(d6_diffs) - 1))
    exceeds_2x_var = d6_n15["nsyz_diff"] >= 2.0 * d6_n15["null_nsyz_var"] and d6_n15["nsyz_diff"] > 0
    dreg_deficit_n15 = (
        (dreg_summary[-1]["null_dreg_eff"] - dreg_summary[-1]["s3_dreg_eff"])
        if (dreg_summary[-1]["null_dreg_eff"] is not None and dreg_summary[-1]["s3_dreg_eff"] is not None)
        else 0
    )

    summary = {
        "experiment_id": "SIG-D6-SYZYGY-CASCADE-20261222",
        "total_records": len(records),
        "soundness_violations": total_violations,
        "planted_slope_d2": slope_d2,
        "planted_excess_d2": excess_d2,
        "planted_slope_d3": slope_d3,
        "planted_excess_d3": excess_d3,
        "monotonic_d6_excess": monotonic_d6,
        "d6_n15_diff": d6_n15["nsyz_diff"],
        "d6_n15_null_var": d6_n15["null_nsyz_var"],
        "d6_n15_null_std": d6_n15["null_nsyz_std"],
        "d6_n15_exceeds_2x_var": exceeds_2x_var,
        "dreg_deficit_n15": dreg_deficit_n15,
        "dreg_summary": dreg_summary,
        "falsifier_triggered": bool((monotonic_d6 and exceeds_2x_var) or dreg_deficit_n15 >= 1),
        "cells": cells,
    }

    (out_dir / "SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    s3_d6 = [next(c["s3_nsyz_mean"] for c in cells if c["n"] == n and c["degree"] == 6) for n in n_vals]
    null_d6 = [next(c["null_nsyz_mean"] for c in cells if c["n"] == n and c["degree"] == 6) for n in n_vals]
    s3_d5 = [next(c["s3_nsyz_mean"] for c in cells if c["n"] == n and c["degree"] == 5) for n in n_vals]
    null_d5 = [next(c["null_nsyz_mean"] for c in cells if c["n"] == n and c["degree"] == 5) for n in n_vals]

    write_svg(out_dir / "REPORT.svg", n_vals, s3_d6, null_d6, s3_d5, null_d5, slope_d2, slope_d3)

    pdf_lines = [
        "SIG-D6-SYZYGY-CASCADE-20261222 -- Summary Report (All empirical values [pcc:unverified])",
        f"Records: {len(records)} | Soundness violations: {total_violations}",
        f"Planted positive control slope: d2={slope_d2:.6f}, d3={slope_d3:.6f} (expected +1.000000)",
        f"Falsifier triggered: {summary['falsifier_triggered']} (monotonic_d6={monotonic_d6}, exceeds_2x_var={exceeds_2x_var}, dreg_deficit_n15={dreg_deficit_n15})",
        "",
        "n   D  cols  rows   S3_rk  Null_rk  S3_triv  S3_Nsyz  Null_Nsyz    diff   null_var  S3_H  Null_H",
    ]
    for c in cells:
        pdf_lines.append(
            f"{c['n']:2d}  {c['degree']}  {c['cols']:4d}  {c['rows']:5d}  "
            f"{c['s3_rank_mean']:6.1f}  {c['null_rank_mean']:7.1f}  {c['s3_triv_rank_mean']:7.1f}  "
            f"{c['s3_nsyz_mean']:7.1f}  {c['null_nsyz_mean']:9.1f}  {c['nsyz_diff']:+6.1f}  "
            f"{c['null_nsyz_var']:8.2f}  {c['s3_hilbert_mean']:4.1f}  {c['null_hilbert_mean']:6.1f}"
        )
    write_minimal_pdf(out_dir / "REPORT.pdf", pdf_lines)
    print(json.dumps({
        "soundness_violations": total_violations,
        "planted_slope_d2": slope_d2,
        "planted_slope_d3": slope_d3,
        "monotonic_d6_excess": monotonic_d6,
        "d6_n15_diff": d6_n15["nsyz_diff"],
        "d6_n15_null_var": d6_n15["null_nsyz_var"],
        "d6_n15_exceeds_2x_var": exceeds_2x_var,
        "dreg_deficit_n15": dreg_deficit_n15,
        "falsifier_triggered": summary["falsifier_triggered"],
    }, indent=2))


if __name__ == "__main__":
    main()
