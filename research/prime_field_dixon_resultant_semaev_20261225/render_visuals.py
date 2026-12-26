#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-dixon-resultant-semaev/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-dixon-resultant-semaev" / "results.json").read_text()
    )

    pos_sum = data["panel1_pos_summary"]
    m2_sum = data["panel1_m2_summary"]
    m3_sum = data["panel2_m3_summary"]
    rho_sum = data["panel2_rho_summary"]
    m2_rows = data["panel1_m2_rows"]
    m3_rows = data["panel2_m3_rows"]
    rho_bits = data["panel2_rho_by_bits"]

    # Aggregate Panel 1B (m=2) by B
    m2_by_b = defaultdict(list)
    for r in m2_rows:
        m2_by_b[r["B"]].append(r)
    b2_list = sorted(m2_by_b.keys())
    m2_agg = []
    for b in b2_list:
        rs = m2_by_b[b]
        m2_agg.append({
            "B": b,
            "dixon_cells": b * b,
            "syl_cells": (b + 2) * (b + 2),
            "msolve_cells": sum(x["msolve_peak_cells"] for x in rs) / len(rs),
            "dixon_fmul": sum(x["dixon_fmuls"] for x in rs) / len(rs),
            "mitm_fmul": sum(x["mitm_fmuls"] for x in rs) / len(rs),
        })

    # Aggregate Panel 2A (m=3) by B
    m3_by_b = defaultdict(list)
    for r in m3_rows:
        m3_by_b[r["B"]].append(r)
    b3_list = sorted(m3_by_b.keys())
    m3_agg = []
    for b in b3_list:
        rs = m3_by_b[b]
        m3_agg.append({
            "B": b,
            "raw_dixon_fmul": sum(x["raw_dixon_fmuls"] for x in rs) / len(rs),
            "sym_dixon_fmul": sum(x["sym_dixon_fmuls"] for x in rs) / len(rs),
            "mitm_fmul": sum(x["mitm_fmuls"] for x in rs) / len(rs),
            "raw_dixon_cells": rs[0]["raw_dixon_dim"] ** 2,
            "sym_dixon_cells": rs[0]["sym_dixon_rows"] * rs[0]["sym_dixon_cols"],
            "msolve_raw_cells": sum(x["msolve_raw_peak_cells"] for x in rs) / len(rs),
            "msolve_sym_cells": sum(x["msolve_sym_peak_cells"] for x in rs) / len(rs),
        })

    W, H = 1140, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.3px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="27" class="title">Wave 55A: Dixon / Cayley-Bezout Resultant Matrices vs msolve 0.11.0 F4, MITM, &amp; Pollard Rho</text>',
        (
            f'<text x="22" y="44" class="subtitle">'
            f'PRIME-DIXON-RESULTANT-SEMAEV-20261225 | PosCtrl 8/8 ({pos_sum["mean_wall_speedup_vs_msolve"]:.0f}x wall), '
            f'm=2 40/40 (100% parity), m=3 18/18 (raw+sym 100% parity, {m3_sum["b8_sym_cell_compression_vs_raw_msolve"]:.0f}x cell cut), '
            f'Rho {rho_sum["total_verified"]}/{rho_sum["total_solves"]}, 60 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 540, 330),
        (580, 58, 540, 330),
        (20, 408, 540, 340),
        (580, 408, 540, 340),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def polyline(pts, color, width=2.2, dash=""):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        d = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{d} points="{pstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{color}" stroke="#ffffff" stroke-width="0.9"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Matrix Peak Cells Compression (m=2: Dixon vs Sylvester vs msolve F4)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. m=2 Semaev Peak Matrix Cells: Dixon |B|x|B| vs msolve F4</text>')
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 94
    ymin_a, ymax_a = 1.0, 3.8  # log10(cells) from 10 to ~6300

    def map_a(b: float, cells: float):
        xx = gx0 + (b - 3.2) / (16.8 - 3.2) * gw
        lv = math.log10(max(cells, 1.0))
        yy = gy0 + gh - (lv - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for exp in [1, 2, 3]:
        _, yy = map_a(4, 10 ** exp)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{exp}</text>')
    for b in b2_list:
        xx, _ = map_a(b, 10)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    polyline([map_a(r["B"], r["msolve_cells"]) for r in m2_agg], "#dc2626")
    polyline([map_a(r["B"], r["syl_cells"]) for r in m2_agg], "#d97706", dash="5,3")
    polyline([map_a(r["B"], r["dixon_cells"]) for r in m2_agg], "#2563eb")

    x16_m, y16_m = map_a(16, m2_agg[-1]["msolve_cells"])
    x16_d, y16_d = map_a(16, m2_agg[-1]["dixon_cells"])
    svg.append(f'<text x="{x16_m-4:.1f}" y="{y16_m-9:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">3,567 cells (41x87)</text>')
    svg.append(f'<text x="{x16_d-2:.1f}" y="{y16_d+30:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">256 cells (16x16, 13.9x smaller)</text>')

    # Legend + PosCtrl callout
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, dash, lbl) in enumerate([
        ("#dc2626", "", "msolve 0.11.0 F4 peak matrix cells"),
        ("#d97706", "5,3", "Sylvester (|B|+2)^2 cells"),
        ("#2563eb", "", "Cayley-Bezout/Dixon |B|^2 cells"),
    ]):
        ly = gy0 + 18 + idx * 16
        d = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+16}" y1="{ly}" x2="{gx0+34}" y2="{ly}" stroke="{col}" stroke-width="2.2"{d}/>')
        svg.append(f'<text x="{gx0+40}" y="{ly+3}" class="note">{lbl}</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="fill:#047857;font-weight:600">PosCtrl (2,2): 2x2 vs 90 cells, 2,816x wall speedup</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor base size |B|</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Peak matrix cells (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: m=2 Semaev Exact fmul Scaling (Dixon vs O(|B|) Direct MITM)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. m=2 Semaev fmul Scaling: Dixon/Bezout vs O(|B|) MITM</text>')
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 94
    lx_min, lx_max = math.log10(3.5), math.log10(18.5)
    ly_min, ly_max = 2.4, 5.2

    def map_b(b: float, fm: float):
        xx = gx0 + (math.log10(b) - lx_min) / (lx_max - lx_min) * gw
        yy = gy0 + gh - (math.log10(max(fm, 1.0)) - ly_min) / (ly_max - ly_min) * gh
        return xx, yy

    for exp in [3, 4, 5]:
        _, yy = map_b(4, 10 ** exp)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{exp}</text>')
    for b in b2_list:
        xx, _ = map_b(b, 1000)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    polyline([map_b(r["B"], r["dixon_fmul"]) for r in m2_agg], "#2563eb")
    polyline([map_b(r["B"], r["mitm_fmul"]) for r in m2_agg], "#059669")

    xd16, yd16 = map_b(16, m2_agg[-1]["dixon_fmul"])
    xm16, ym16 = map_b(16, m2_agg[-1]["mitm_fmul"])
    svg.append(f'<text x="{xd16-2:.1f}" y="{yd16+34:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">84.4k fmul (45.7x MITM)</text>')
    svg.append(f'<text x="{xm16-2:.1f}" y="{ym16+22:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">1.85k fmul (exact O(|B|))</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+23}" class="note">Dixon/Bezout interp: slope = {m2_sum["dixon_fmul_ols_slope"]:.2f} (B=12-&gt;16: 3.10)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+39}" class="note">Direct S_3-quadratic MITM: slope = {m2_sum["mitm_fmul_ols_slope"]:.2f} (R^2=1.00)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor base size |B| (log scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean exact F_p multiplications (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: m=3 Semaev (S_4 + f_B) Raw vs Symmetric Dixon vs O(|B|^2) MITM
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. m=3 Semaev (S_4): Raw &amp; Symmetric Dixon vs O(|B|^2) MITM</text>')
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 98
    lx_min3, lx_max3 = math.log10(3.6), math.log10(8.8)
    ly_min3, ly_max3 = 3.0, 8.2

    def map_c(b: float, fm: float):
        xx = gx0 + (math.log10(b) - lx_min3) / (lx_max3 - lx_min3) * gw
        yy = gy0 + gh - (math.log10(max(fm, 1.0)) - ly_min3) / (ly_max3 - ly_min3) * gh
        return xx, yy

    for exp in [3, 4, 5, 6, 7, 8]:
        _, yy = map_c(4, 10 ** exp)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{exp}</text>')
    for b in b3_list:
        xx, _ = map_c(b, 10000)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    polyline([map_c(r["B"], r["raw_dixon_fmul"]) for r in m3_agg], "#dc2626")
    polyline([map_c(r["B"], r["sym_dixon_fmul"]) for r in m3_agg], "#7c3aed")
    polyline([map_c(r["B"], r["mitm_fmul"]) for r in m3_agg], "#059669")

    xr8, yr8 = map_c(8, m3_agg[-1]["raw_dixon_fmul"])
    xs8, ys8 = map_c(8, m3_agg[-1]["sym_dixon_fmul"])
    xm8, ym8 = map_c(8, m3_agg[-1]["mitm_fmul"])
    svg.append(f'<text x="{xr8-2:.1f}" y="{yr8+48:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">52.3M (6,097x MITM, 80x80)</text>')
    svg.append(f'<text x="{xs8-2:.1f}" y="{ys8+34:.1f}" text-anchor="end" class="note" style="fill:#6d28d9;font-weight:700">737k (85.9x MITM, 16x18)</text>')
    svg.append(f'<text x="{xm8-4:.1f}" y="{ym8-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">8.57k (O(|B|^2))</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="302" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, lbl) in enumerate([
        ("#dc2626", f'Raw Dixon (|B|^2+16): slope = {m3_sum["raw_dixon_fmul_ols_slope"]:.2f}, deg 4|B|^2+64'),
        ("#7c3aed", f'Sym (e_1,e_2,e_3) Dixon: slope = {m3_sum["sym_dixon_fmul_ols_slope"]:.2f} (980x cell cut)'),
        ("#059669", f'Direct pair-table MITM: slope = {m3_sum["mitm_fmul_ols_slope"]:.2f}'),
    ]):
        ly = gy0 + 18 + idx * 16
        svg.append(f'<line x1="{gx0+16}" y1="{ly}" x2="{gx0+34}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+40}" y="{ly+3}" class="note">{lbl}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor base size |B| (log scale; p in {{307, 1009, 4099}})</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean exact F_p multiplications (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: End-to-End 12..18b Comparison vs Matched W=16 Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Cost S = ops / sqrt(N) (12..18b): Rho vs Dixon</text>')
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 98
    ly_min4, ly_max4 = 0.0, 9.8

    def map_d(bits: float, s_val: float):
        xx = gx0 + (bits - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (math.log10(max(s_val, 1.0)) - ly_min4) / (ly_max4 - ly_min4) * gh
        return xx, yy

    for exp in [0, 2, 4, 6, 8]:
        _, yy = map_d(12, 10 ** exp)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{exp}</text>')
    for b in range(12, 19):
        xx, _ = map_d(b, 1.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    polyline([map_d(r["bits"], r["e2e_dixon_m3_s"]) for r in rho_bits], "#dc2626")
    polyline([map_d(r["bits"], r["e2e_dixon_m2_s"]) for r in rho_bits], "#2563eb")
    polyline([map_d(r["bits"], r["e2e_mitm_m2_s"]) for r in rho_bits], "#d97706", dash="5,3")
    polyline([map_d(r["bits"], r["mean_s_rho"]) for r in rho_bits], "#059669")

    last = rho_bits[-1]
    x3, y3 = map_d(last["bits"], last["e2e_dixon_m3_s"])
    x2, y2 = map_d(last["bits"], last["e2e_dixon_m2_s"])
    xm, ym = map_d(last["bits"], last["e2e_mitm_m2_s"])
    xr, yr = map_d(last["bits"], last["mean_s_rho"])
    svg.append(f'<text x="{x3-4:.1f}" y="{y3-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">1.65e9 (m=3 Dixon)</text>')
    svg.append(f'<text x="{x2-4:.1f}" y="{y2-7:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">3.20e6 (m=2 Dixon)</text>')
    svg.append(f'<text x="{xm-4:.1f}" y="{ym-7:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">466 (m=2 MITM)</text>')
    svg.append(f'<text x="{xr-4:.1f}" y="{yr-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">1.95 (W=16 Rho, 112/112)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="265" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+21}" class="note" style="font-weight:700;fill:#0f172a">Lean 4 Unconditional Barrier (60 thms, 0 sorry):</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+36}" class="note">For all m &gt;= 2, omega &gt;= 2, delta in (0, 1):</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+51}" class="note" style="fill:#b91c1c;font-weight:600">E_Dixon(m, omega, delta) &gt; 1 &gt;&gt; 1/2 (Pollard rho)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (28 prime-order curves, 112 solves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized E2E cost log10(ops / sqrt(N))</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
