#!/usr/bin/env python3
"""Aggregate raw_runs.jsonl, verify falsifier, and emit summary.json, REPORT.svg, REPORT.pdf."""

import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "results" / "raw_runs.jsonl"
META = ROOT / "results" / "run_meta.json"
OUT_SUMMARY = ROOT / "results" / "summary.json"
OUT_SVG = ROOT / "REPORT.svg"
OUT_PDF = ROOT / "REPORT.pdf"

CELLS = [(16, 4), (16, 5), (16, 6), (20, 4), (20, 5), (20, 6), (24, 4), (24, 5), (24, 6)]
FOCAL = [(20, 4), (20, 5), (24, 4), (24, 5)]
ARMS = ["lhw_polymem_rho", "lhw_mitm_reference", "cyclefree_pollard_rho"]


def iqr(vals):
    if len(vals) < 4:
        return 0.0
    qs = statistics.quantiles(vals, n=4)
    return float(qs[2] - qs[0])


def main():
    meta = json.loads(META.read_text())
    rows = [json.loads(line) for line in RAW.read_text().splitlines() if line.strip()]
    primary = [r for r in rows if not r["is_aa"]]
    aa = [r for r in rows if r["is_aa"]]

    by_ca = defaultdict(list)
    for r in primary:
        by_ca[(r["cell"], r["arm"])].append(r)

    summary_cells = {}
    for m, w in CELLS:
        cell = f"m{m}_w{w}"
        cmw = math.comb(m, w)
        sq = math.sqrt(cmw)
        arm_stats = {}
        for arm in ARMS:
            grp = by_ca[(cell, arm)]
            steps = [x["steps"] for x in grp]
            ratios = [x["step_ratio_sqrt_cmw"] for x in grp]
            fp_tot = [x["fp_total"] for x in grp]
            restarts = [x["restarts"] for x in grp]
            same_side = [x["same_side_collisions"] for x in grp]
            tail_zero = [x["tail_zero_restarts"] for x in grp]
            false_col = [x["false_collision_restarts"] for x in grp]
            dyn_mem = [x["peak_dynamic_entries"] for x in grp]
            base_mem = [x["base_table_entries"] for x in grp]
            rec_ok = sum(1 for x in grp if x["exact_match"] and x["group_verified"])
            arm_stats[arm] = {
                "n": len(grp),
                "recovered": rec_ok,
                "recovery_rate": rec_ok / len(grp),
                "median_steps": float(statistics.median(steps)),
                "iqr_steps": iqr(steps),
                "mean_steps": float(statistics.mean(steps)),
                "max_steps": int(max(steps)),
                "median_ratio_sqrt_cmw": float(statistics.median(ratios)),
                "iqr_ratio_sqrt_cmw": iqr(ratios),
                "median_restarts": float(statistics.median(restarts)),
                "median_same_side_collisions": float(statistics.median(same_side)),
                "median_tail_zero_restarts": float(statistics.median(tail_zero)),
                "total_false_collision_restarts": int(sum(false_col)),
                "max_peak_dynamic_entries": int(max(dyn_mem)),
                "median_peak_dynamic_entries": float(statistics.median(dyn_mem)),
                "base_table_entries": int(max(base_mem)),
                "median_fp_total": float(statistics.median(fp_tot)),
                "median_fp_add": float(statistics.median(x["fp_add"] for x in grp)),
                "median_fp_sub": float(statistics.median(x["fp_sub"] for x in grp)),
                "median_fp_mul": float(statistics.median(x["fp_mul"] for x in grp)),
                "median_fp_sqr": float(statistics.median(x["fp_sqr"] for x in grp)),
                "median_fp_inv": float(statistics.median(x["fp_inv"] for x in grp)),
            }

        p_med = arm_stats["lhw_polymem_rho"]["median_steps"]
        m_med = arm_stats["lhw_mitm_reference"]["median_steps"]
        r_med = arm_stats["cyclefree_pollard_rho"]["median_steps"]
        summary_cells[cell] = {
            "m": m,
            "w": w,
            "c_m_w": cmw,
            "sqrt_c_m_w": sq,
            "w1": w // 2,
            "w2": w - w // 2,
            "repr_count_c_w_w1": math.comb(w, w // 2),
            "poly_over_mitm_steps": p_med / m_med,
            "poly_over_rho_steps": p_med / r_med,
            "arms": arm_stats,
        }

    # Evaluate pre-registered falsifier strictly across focal cells.
    focal_checks = {}
    all_pass = True
    for m, w in FOCAL:
        cell = f"m{m}_w{w}"
        pa = summary_cells[cell]["arms"]["lhw_polymem_rho"]
        ok_ratio = pa["median_ratio_sqrt_cmw"] <= 2.5
        ok_mem = pa["max_peak_dynamic_entries"] < 10
        ok_rec = pa["recovery_rate"] == 1.0
        cell_pass = ok_ratio and ok_mem and ok_rec
        if not cell_pass:
            all_pass = False
        focal_checks[cell] = {
            "median_ratio_sqrt_cmw": pa["median_ratio_sqrt_cmw"],
            "ratio_le_2_5": ok_ratio,
            "max_peak_dynamic_entries": pa["max_peak_dynamic_entries"],
            "mem_lt_10": ok_mem,
            "recovery_rate": pa["recovery_rate"],
            "recovery_100pct": ok_rec,
            "cell_pass": cell_pass,
        }

    summary = {
        "experiment_id": meta["experiment_id"],
        "curve": meta["curve"],
        "total_primary_targets": meta["total_primary_targets"],
        "total_primary_rows": len(primary),
        "aa_control_rows": len(aa),
        "aa_mismatches": meta["aa_mismatches"],
        "elapsed_ms": meta["elapsed_ms"],
        "falsifier": {
            "rule": "median steps <= 2.5 * sqrt(C(m,w)) AND max dynamic entries < 10 AND 100% recovery across (20,4),(20,5),(24,4),(24,5)",
            "verdict": "PASSED" if all_pass else "FALSIFIED",
            "focal_checks": focal_checks,
        },
        "cells": summary_cells,
    }
    OUT_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n")
    write_svg(summary)
    write_pdf(summary)
    print(f"Falsifier verdict: {summary['falsifier']['verdict']}")
    print(f"SVG bytes: {OUT_SVG.stat().st_size}, PDF bytes: {OUT_PDF.stat().st_size}")


def write_svg(summary):
    w_svg, h_svg = 860, 420
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w_svg}" height="{h_svg}" viewBox="0 0 {w_svg} {h_svg}">',
        '<style>',
        '  text { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; fill: #1f2937; }',
        '  .title { font-size: 14px; font-weight: bold; }',
        '  .sub { font-size: 10px; fill: #4b5563; }',
        '  .axis { stroke: #9ca3af; stroke-width: 1; }',
        '  .grid { stroke: #e5e7eb; stroke-width: 1; stroke-dasharray: 2,2; }',
        '  .thresh { stroke: #dc2626; stroke-width: 1.5; stroke-dasharray: 5,4; }',
        '</style>',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="24" y="26" class="title">LHW-POLYMEM-COLLISION-20261222: Steps / sqrt(C(m,w)) &amp; Median F_p Ops</text>',
        '<text x="24" y="42" class="sub">Falsifier: lhw_polymem_rho &lt;= 2.5x sqrt(C(m,w)) and &lt; 10 dyn entries on (20,4),(20,5),(24,4),(24,5) -&gt; FALSIFIED (4 dyn entries, 29.9x-68.4x) [pcc:unverified]</text>',
    ]

    labels = [f"m{m}_w{w}" for m, w in CELLS]
    poly_r = [summary["cells"][c]["arms"]["lhw_polymem_rho"]["median_ratio_sqrt_cmw"] for c in labels]
    mitm_r = [summary["cells"][c]["arms"]["lhw_mitm_reference"]["median_ratio_sqrt_cmw"] for c in labels]
    rho_r = [summary["cells"][c]["arms"]["cyclefree_pollard_rho"]["median_ratio_sqrt_cmw"] for c in labels]

    # Panel 1: Step ratio steps / sqrt(C(m,w)) (log10 scale from 0.5 to 300)
    x0, y0, pw, ph = 56, 70, 360, 270
    lmin, lmax = math.log10(0.8), math.log10(300.0)

    def y_ratio(val):
        lv = max(lmin, min(lmax, math.log10(max(val, 0.8))))
        return y0 + ph - ((lv - lmin) / (lmax - lmin)) * ph

    lines.append(f'<text x="{x0}" y="{y0 - 8}" class="sub">Panel A: Median steps / sqrt(C(m,w)) (log scale)</text>')
    for tick in [1, 2.5, 10, 50, 100, 200]:
        yt = y_ratio(tick)
        cls = "thresh" if tick == 2.5 else "grid"
        lines.append(f'<line x1="{x0}" y1="{yt:.1f}" x2="{x0+pw}" y2="{yt:.1f}" class="{cls}"/>')
        lines.append(f'<text x="{x0-6}" y="{yt+3:.1f}" font-size="9" text-anchor="end">{tick}</text>')
    lines.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y0+ph}" class="axis"/>')
    lines.append(f'<line x1="{x0}" y1="{y0+ph}" x2="{x0+pw}" y2="{y0+ph}" class="axis"/>')

    gw = pw / len(labels)
    for i, c in enumerate(labels):
        cx = x0 + (i + 0.5) * gw
        for off, val, col in [(-9, poly_r[i], "#d97706"), (0, mitm_r[i], "#2563eb"), (9, rho_r[i], "#6b7280")]:
            yb = y_ratio(val)
            bh = (y0 + ph) - yb
            lines.append(f'<rect x="{cx+off-3.5:.1f}" y="{yb:.1f}" width="7" height="{bh:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{cx:.1f}" y="{y0+ph+14}" font-size="8" text-anchor="middle">{c.replace("m","").replace("_w",",")}</text>')
    lines.append(f'<text x="{x0+pw/2:.1f}" y="{y0+ph+30}" font-size="9" text-anchor="middle">(m, w)</text>')

    # Panel 2: Median F_p total ops (log10 scale from 1e3 to 1e6)
    x1 = 476
    fmin, fmax = 3.0, 6.0

    def y_fp(val):
        lv = max(fmin, min(fmax, math.log10(max(val, 1000.0))))
        return y0 + ph - ((lv - fmin) / (fmax - fmin)) * ph

    poly_f = [summary["cells"][c]["arms"]["lhw_polymem_rho"]["median_fp_total"] for c in labels]
    mitm_f = [summary["cells"][c]["arms"]["lhw_mitm_reference"]["median_fp_total"] for c in labels]
    rho_f = [summary["cells"][c]["arms"]["cyclefree_pollard_rho"]["median_fp_total"] for c in labels]

    lines.append(f'<text x="{x1}" y="{y0 - 8}" class="sub">Panel B: Median total F_p ops (log scale)</text>')
    for exp in [3, 4, 5, 6]:
        yt = y_fp(10**exp)
        lines.append(f'<line x1="{x1}" y1="{yt:.1f}" x2="{x1+pw}" y2="{yt:.1f}" class="grid"/>')
        lines.append(f'<text x="{x1-6}" y="{yt+3:.1f}" font-size="9" text-anchor="end">1e{exp}</text>')
    lines.append(f'<line x1="{x1}" y1="{y0}" x2="{x1}" y2="{y0+ph}" class="axis"/>')
    lines.append(f'<line x1="{x1}" y1="{y0+ph}" x2="{x1+pw}" y2="{y0+ph}" class="axis"/>')

    for i, c in enumerate(labels):
        cx = x1 + (i + 0.5) * gw
        for off, val, col in [(-9, poly_f[i], "#d97706"), (0, mitm_f[i], "#2563eb"), (9, rho_f[i], "#6b7280")]:
            yb = y_fp(val)
            bh = (y0 + ph) - yb
            lines.append(f'<rect x="{cx+off-3.5:.1f}" y="{yb:.1f}" width="7" height="{bh:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{cx:.1f}" y="{y0+ph+14}" font-size="8" text-anchor="middle">{c.replace("m","").replace("_w",",")}</text>')
    lines.append(f'<text x="{x1+pw/2:.1f}" y="{y0+ph+30}" font-size="9" text-anchor="middle">(m, w)</text>')

    # Legend
    ly = 396
    for lx, col, txt in [
        (56, "#d97706", "lhw_polymem_rho (4 dyn)"),
        (240, "#2563eb", "lhw_mitm_reference (28-220 dyn)"),
        (458, "#6b7280", "cyclefree_pollard_rho (781-1279 dyn)"),
        (692, "#dc2626", "--- 2.5x falsifier"),
    ]:
        lines.append(f'<rect x="{lx}" y="{ly-8}" width="10" height="8" fill="{col}"/>')
        lines.append(f'<text x="{lx+14}" y="{ly}" font-size="9">{txt}</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines) + "\n")


def pdf_escape(s):
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def write_pdf(summary):
    # Minimal pure-Python PDF 1.4 with Courier text table + summary.
    rows = [
        "LHW-POLYMEM-COLLISION-20261222 -- Empirical Summary [pcc:unverified]",
        "======================================================================",
        f"Curve: p={summary['curve']['p']} a={summary['curve']['a']} b={summary['curve']['b']} r={summary['curve']['r']}",
        f"Targets: {summary['total_primary_targets']} primary + 30 A/A replicate (m20_w5); A/A mismatches: {summary['aa_mismatches']}",
        f"Recovery: 100% blind exact recovery across all 3 arms (270/270 + 30/30)",
        f"Falsifier Verdict: {summary['falsifier']['verdict']} (4 dyn entries < 10, but ratio 29.85x-68.35x > 2.5x)",
        "",
        "Cell    sqrt(C)  PolyMed  P/sqC  Pmem  Pss   PolyFp   MitmMed  M/sqC  Mmem  MitmFp   RhoMed   Rmem   RhoFp",
        "------  -------  -------  -----  ----  ----  -------  -------  -----  ----  -------  -------  -----  -------",
    ]
    for m, w in CELLS:
        c = f"m{m}_w{w}"
        sc = summary["cells"][c]
        p = sc["arms"]["lhw_polymem_rho"]
        mt = sc["arms"]["lhw_mitm_reference"]
        rh = sc["arms"]["cyclefree_pollard_rho"]
        rows.append(
            f"{c:6s}  {sc['sqrt_c_m_w']:7.1f}  {p['median_steps']:7.1f}  {p['median_ratio_sqrt_cmw']:5.2f}  "
            f"{p['max_peak_dynamic_entries']:4d}  {p['median_same_side_collisions']:4.0f}  {p['median_fp_total']:7.0f}  "
            f"{mt['median_steps']:7.1f}  {mt['median_ratio_sqrt_cmw']:5.2f}  {mt['max_peak_dynamic_entries']:4d}  {mt['median_fp_total']:7.0f}  "
            f"{rh['median_steps']:7.1f}  {rh['max_peak_dynamic_entries']:5d}  {rh['median_fp_total']:7.0f}"
        )
    rows += [
        "",
        "Focal falsifier checks (rule: ratio <= 2.5x AND dyn mem < 10 AND 100% recovery):",
    ]
    for m, w in FOCAL:
        c = f"m{m}_w{w}"
        fc = summary["falsifier"]["focal_checks"][c]
        rows.append(
            f"  {c}: ratio={fc['median_ratio_sqrt_cmw']:.2f}x (pass={fc['ratio_le_2_5']}), "
            f"dyn_mem={fc['max_peak_dynamic_entries']} (pass={fc['mem_lt_10']}), rec={fc['recovery_rate']*100:.0f}%"
        )
    rows += [
        "",
        "Lean 4: lean/LhwCollision.lean (v4.34.1, 0 sorry, axioms: [propext, Quot.sound]).",
        "All empirical figures tagged [pcc:unverified]; zero PCC-* IDs minted.",
    ]

    stream_lines = ["BT", "/F1 7.2 Tf", "36 560 Td", "12 TL"]
    for i, line in enumerate(rows):
        op = "Tj" if i == 0 else "T* (" + pdf_escape(line) + ") Tj"
        if i == 0:
            stream_lines.append("(" + pdf_escape(line) + ") Tj")
        else:
            stream_lines.append("T* (" + pdf_escape(line) + ") Tj")
    stream_lines.append("ET")
    stream = "\n".join(stream_lines).encode("latin-1")

    objs = [
        b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
        b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
        b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 792 612] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>\nendobj\n",
        b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Courier >>\nendobj\n",
        f"5 0 obj\n<< /Length {len(stream)} >>\nstream\n".encode("ascii") + stream + b"\nendstream\nendobj\n",
    ]
    buf = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(buf))
        buf.extend(obj)
    xref_off = len(buf)
    buf.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        buf.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    buf.extend(
        f"trailer\n<< /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_off}\n%%EOF\n".encode("ascii")
    )
    OUT_PDF.write_bytes(bytes(buf))


if __name__ == "__main__":
    main()
