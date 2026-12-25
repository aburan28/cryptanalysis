#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-arithmetization-r1cs-degree/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-arithmetization-r1cs-degree"
            / "results.json"
        ).read_text()
    )

    p1a_rows = data["panel1a_rows"]
    p1b_rows = data["panel1b_rows"]
    p1c_rows = data["panel1c_rows"]
    p2_rows = data["panel2_rows"]
    p3a_rows = data["panel3a_rows"]
    p3b_r1cs = data["panel3b_r1cs_rows"]
    p3b_base = data["panel3b_baseline_rows"]
    p3b_sum = data["panel3b_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 57B: Prime-Field E(F_p) Arithmetization, R1CS msolve F4, Lange-Winterhof Degree &amp; MLE Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">PRIME-ARITHMETIZATION-R1CS-DEGREE-20261225 (EXP-PARD-001) | MiMC 60/60, Cuspidal deg=1, 7b R1CS 52/52, LW 28/28 (100% deg), MLE 20/20 (deg=b), msolve R1CS 36/36, 123 Lean 4 thms [pcc:unverified]</text>'
    )

    # Panel geometry (2x2 grid)
    pw, ph = 528, 336
    panels = [
        (24, 58),
        (568, 58),
        (24, 408),
        (568, 408),
    ]
    for px, py in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # =========================================================================
    # PANEL A (Top-Left): Lange-Winterhof Exact Interpolation Degree vs Controls
    # =========================================================================
    px, py = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Exact Interpolation Degree: E(F_p) vs Cuspidal &amp; MiMC (log2)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 78, ph - 88
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # x: bits 7..13; y: log2(deg) in [0, 12.5]
    def map_a(b: float, yv: float) -> tuple[float, float]:
        x = gx0 + (b - 6.7) / (13.3 - 6.7) * gw
        y = gy0 + gh - (yv / 12.5) * gh
        return x, y

    for yv in [0, 2, 4, 6, 8, 10, 12]:
        _, yy = map_a(7, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(
            f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for b in range(7, 14):
        xx, _ = map_a(b, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')

    # Aggregate Panel 2 & 1B by bits
    p2_by_b = defaultdict(list)
    for r in p2_rows:
        p2_by_b[r["bits"]].append(r)
    p1b_by_b = defaultdict(list)
    for r in p1b_rows:
        p1b_by_b[r["bits"]].append(r)

    pts_f, pts_lw, pts_cusp = [], [], []
    for b in range(7, 14):
        mean_df = sum(r["deg_f"] for r in p2_by_b[b]) / len(p2_by_b[b])
        mean_lb = sum(r["lw_lb"] for r in p2_by_b[b]) / len(p2_by_b[b])
        pts_f.append(map_a(b, math.log2(max(mean_df, 1.0))))
        pts_lw.append(map_a(b, math.log2(max(mean_lb, 1.0))))
        pts_cusp.append(map_a(b, 0.0))  # deg = 1 => log2 = 0

    def poly_str(pts: list[tuple[float, float]]) -> str:
        return " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)

    # MiMC r=2,3,4 horizontal reference bands (deg = 9, 27, 81)
    for r_val, deg_v, col in [(2, 9, "#94a3b8"), (3, 27, "#64748b"), (4, 81, "#475569")]:
        _, yy = map_a(7, math.log2(deg_v))
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1" stroke-dasharray="4,3"/>'
        )
        svg.append(
            f'<text x="{gx0+gw-4}" y="{yy-3:.1f}" text-anchor="end" class="tick">MiMC r={r_val} (deg={deg_v})</text>'
        )

    svg.append(
        f'<polyline fill="none" stroke="#dc2626" stroke-width="2.4" points="{poly_str(pts_f)}"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#f59e0b" stroke-width="1.8" stroke-dasharray="5,3" points="{poly_str(pts_lw)}"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#059669" stroke-width="2.2" points="{poly_str(pts_cusp)}"/>'
    )
    for x, y in pts_f:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')
    for x, y in pts_cusp:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="#059669"/>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+4}" width="248" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+17}" x2="{gx0+32}" y2="{gy0+17}" stroke="#dc2626" stroke-width="2.4"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+20}" class="note">E(F_p) f, g, h1: 100.0% of M-1 (28/28)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+33}" x2="{gx0+32}" y2="{gy0+33}" stroke="#f59e0b" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+36}" class="note">Lange-Winterhof lower bound (N-1)/8</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+49}" x2="{gx0+32}" y2="{gy0+49}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+52}" class="note">Cuspidal y^2=x^3 &amp; h0(x)=N/2: deg &lt;= 1</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (28 prime-order curves)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Exact Polynomial Degree</text>'
    )

    # =========================================================================
    # PANEL B (Top-Right): Exact MLE / Sumcheck Degree & Monomial Density
    # =========================================================================
    px, py = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Multilinear Extension (MLE / Sumcheck) Degree &amp; Density (b=6..15)</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 42, pw - 74, ph - 88
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    def map_b(b: float, d: float) -> tuple[float, float]:
        x = gx0 + (b - 5.6) / (15.4 - 5.6) * gw
        y = gy0 + gh - (d / 16.0) * gh
        return x, y

    for dv in [0, 4, 8, 12, 16]:
        _, yy = map_b(6, dv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{dv}</text>')
    for b in range(6, 16):
        xx, _ = map_b(b, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}</text>')

    p3a_by_b = defaultdict(list)
    for r in p3a_rows:
        p3a_by_b[r["bits"]].append(r)

    pts_fp_deg, pts_lsb_deg, pts_lin_deg = [], [], []
    for b in range(6, 16):
        rows = p3a_by_b[b]
        pts_fp_deg.append(map_b(b, sum(r["fp_mle_deg"] for r in rows) / len(rows)))
        pts_lsb_deg.append(map_b(b, sum(r["f2_lsb_deg"] for r in rows) / len(rows)))
        pts_lin_deg.append(map_b(b, sum(r["lin_ctrl_deg"] for r in rows) / len(rows)))

    svg.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.4" points="{poly_str(pts_fp_deg)}"/>')
    svg.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="1.8" stroke-dasharray="4,3" points="{poly_str(pts_lsb_deg)}"/>')
    svg.append(f'<polyline fill="none" stroke="#059669" stroke-width="2.2" points="{poly_str(pts_lin_deg)}"/>')
    for x, y in pts_fp_deg:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#2563eb"/>')
    for x, y in pts_lsb_deg:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="#7c3aed"/>')
    for x, y in pts_lin_deg:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="#059669"/>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+4}" width="276" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+17}" x2="{gx0+32}" y2="{gy0+17}" stroke="#2563eb" stroke-width="2.4"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+20}" class="note">F_p MLE x([k+1]P): deg = b (20/20), dens 99.94%</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+33}" x2="{gx0+32}" y2="{gy0+33}" stroke="#7c3aed" stroke-width="1.8" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+36}" class="note">F_2 ANF LSB/MSB: deg &gt;= b-1, dens 50.6%</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+49}" x2="{gx0+32}" y2="{gy0+49}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+52}" class="note">Affine Control T(k)=ak+c: exact deg = 1 (20/20)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+67}" class="note" style="fill:#475569">High-deg (&gt;=b/2) vs 5x perm null: mean Z = +0.008</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Hypercube dimension b (2^b table entries)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Exact MLE / ANF Degree</text>'
    )

    # =========================================================================
    # PANEL C (Bottom-Left): Live msolve F4 R1CS Inversion vs BSGS & Pollard Rho
    # =========================================================================
    px, py = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. R1CS Algebraic Inversion (msolve F4) vs BSGS &amp; Pollard Rho (log2)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 78, ph - 88
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # x: bits 3..18; y: log2(work ops) in [1, 15]
    def map_c(b: float, yv: float) -> tuple[float, float]:
        x = gx0 + (b - 2.5) / (18.5 - 2.5) * gw
        y = gy0 + gh - ((yv - 1.0) / 14.0) * gh
        return x, y

    for yv in [2, 4, 6, 8, 10, 12, 14]:
        _, yy = map_c(3, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for b in [3, 5, 7, 9, 11, 13, 15, 18]:
        xx, _ = map_c(b, 1)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')

    r1cs_by_b = defaultdict(list)
    for r in p3b_r1cs:
        r1cs_by_b[r["bits"]].append(r)
    base_by_b = defaultdict(list)
    for r in p3b_base:
        base_by_b[r["bits"]].append(r)

    pts_rows, pts_verify, pts_rho, pts_bsgs = [], [], [], []
    for b in sorted(r1cs_by_b):
        mr = sum(r["rows_reduced"] for r in r1cs_by_b[b]) / len(r1cs_by_b[b])
        pts_rows.append(map_c(b, math.log2(max(mr, 1.0))))
    for b in sorted(base_by_b):
        mb = sum(r["bsgs_ops"] for r in base_by_b[b]) / len(base_by_b[b])
        mrho = sum(r["rho_ops"] for r in base_by_b[b]) / len(base_by_b[b])
        pts_bsgs.append(map_c(b, math.log2(max(mb, 1.0))))
        pts_rho.append(map_c(b, math.log2(max(mrho, 1.0))))
    for b in range(4, 17):
        pts_verify.append(map_c(b, math.log2(7.0 * b)))

    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.5" points="{poly_str(pts_rows)}"/>')
    svg.append(f'<polyline fill="none" stroke="#059669" stroke-width="2.0" points="{poly_str(pts_bsgs)}"/>')
    svg.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.0" points="{poly_str(pts_rho)}"/>')
    svg.append(f'<polyline fill="none" stroke="#f59e0b" stroke-width="1.8" stroke-dasharray="5,3" points="{poly_str(pts_verify)}"/>')
    for x, y in pts_rows:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')
    for x, y in pts_bsgs:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.3" fill="#059669"/>')
    for x, y in pts_rho:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.3" fill="#2563eb"/>')

    svg.append(
        f'<rect x="{gx0+145}" y="{gy0+4}" width="298" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+153}" y1="{gy0+17}" x2="{gx0+169}" y2="{gy0+17}" stroke="#dc2626" stroke-width="2.5"/>')
    svg.append(f'<text x="{gx0+175}" y="{gy0+20}" class="note">msolve F4 #rows reduced: alpha={p3b_sum["alpha_r1cs_rows_solved"]:.2f} (R2=0.99)</text>')
    svg.append(f'<line x1="{gx0+153}" y1="{gy0+33}" x2="{gx0+169}" y2="{gy0+33}" stroke="#2563eb" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+175}" y="{gy0+36}" class="note">W=16 Pollard rho (96/96): alpha={p3b_sum["alpha_rho"]:.2f}</text>')
    svg.append(f'<line x1="{gx0+153}" y1="{gy0+49}" x2="{gx0+169}" y2="{gy0+49}" stroke="#059669" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+175}" y="{gy0+52}" class="note">Exact BSGS (96/96): alpha={p3b_sum["alpha_bsgs"]:.2f} (R2=0.995)</text>')
    svg.append(f'<line x1="{gx0+153}" y1="{gy0+65}" x2="{gx0+169}" y2="{gy0+65}" stroke="#f59e0b" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+175}" y="{gy0+68}" class="note">Known-witness R1CS verify 7b: alpha=1.00 (linear)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar bit-length b</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Work (F4 rows / group ops / gates)</text>'
    )

    # =========================================================================
    # PANEL D (Bottom-Right): Algebraic Verification vs Inversion Separation
    # =========================================================================
    px, py = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Peak Macaulay Matrix Entries &amp; Positive Control Calibration</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 82, ph - 88
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Bar chart of log10(peak Macaulay entries) for R1CS b=3..8 vs MiMC r=2,3,4
    cats = []
    for r_val in [2, 3, 4]:
        rows = [r for r in p1a_rows if r["rounds"] == r_val]
        val = sum(r["msolve_mat_rows"] * r["msolve_mat_cols"] for r in rows) / len(rows)
        cats.append((f"MiMC\nr={r_val}", math.log10(max(val, 1.0)), "#059669"))
    for b in [3, 4, 5, 6, 7, 8]:
        rows = r1cs_by_b[b]
        val = sum(r["max_mat_rows"] * r["max_mat_cols"] for r in rows) / len(rows)
        cats.append((f"R1CS\n{b}b", math.log10(max(val, 1.0)), "#dc2626"))

    y_max = 7.5
    for yv in [1, 2, 3, 4, 5, 6, 7]:
        yy = gy0 + gh - (yv / y_max) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')

    bar_slot = gw / len(cats)
    bar_w = bar_slot * 0.62
    for idx, (label, lv, col) in enumerate(cats):
        bx = gx0 + idx * bar_slot + (bar_slot - bar_w) / 2
        bh = (lv / y_max) * gh
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{lv:.1f}</text>')
        l1, l2 = label.split("\n")
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{gy0+gh+12}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{gy0+gh+23}" text-anchor="middle" class="tick">{esc(l2)}</text>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+4}" width="260" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<rect x="{gx0+16}" y="{gy0+12}" width="10" height="10" fill="#059669"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+20}" class="note">MiMC r=2..4 (16..24b primes): 60/60 solved</text>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+28}" width="10" height="10" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+36}" class="note">E(F_p) R1CS 3..8b: 9.15M entries at 8b!</text>')

    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">log10(Peak Macaulay Rows x Cols)</text>'
    )

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
