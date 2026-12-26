#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-weil-deligne-bombieri-exp-sum-ec/results.json.
"""
import json
import math
import subprocess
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
            / "20261225-prime-weil-deligne-bombieri-exp-sum-ec"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p2_rows = data["panel2_rows"]
    p3a_rows = data["panel3a_rows"]
    p3b_rows = data["panel3b_rows"]
    p3b_sum = data["panel3b_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 104D: Weil-Deligne &amp; Bombieri-Weil Exponential-Sum Cancellation Wall on Prime-Order E(F_p)</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225 | '
        'P1: 24/24 F_p^+ resonance | P2: 12,378 Kloosterman (0 viol) | '
        'P3A: 16 curves (0 viol, Im(S_y)=0) | P3B/4: 28 curves, 112/112 rho | '
        'P5: 225 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 328),
        (570, 58, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.8", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Coherent F_p^+ O(p) Spike vs Kloosterman & Bombieri-Weil sqrt(p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Coherent F_p^+ Peak vs Bombieri-Weil Square-Root Cancellation</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = math.log10(90.0), math.log10(2200.0)
    ymin, ymax = 0.0, 48.0

    def map_a(p_val: float, ratio: float):
        xx = gx0 + (math.log10(p_val) - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ratio - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 10, 20, 30, 40]:
        _, yy = map_a(100, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [100, 200, 500, 1000, 2000]:
        xx, _ = map_a(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference ceiling lines y=2 (Weil), y=3 (BW S_x), y=4 (BW S_xy)
    _, y4 = map_a(100, 4.0)
    svg.append(f'<line x1="{gx0}" y1="{y4:.1f}" x2="{gx0+gw}" y2="{y4:.1f}" stroke="#94a3b8" stroke-width="1.0" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y4-4:.1f}" text-anchor="end" class="note">Bombieri-Weil ceiling 4*sqrt(p)</text>')

    pts_p1 = [map_a(r["p"], r["peak_over_sqrt_p"]) for r in p1_rows]
    poly_path(pts_p1, "#dc2626", "2.1")
    for x, y in pts_p1:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="#dc2626"/>')

    pts_k = [map_a(r["p"], r["max_k_over_sqrt_p"]) for r in p2_rows]
    poly_path(pts_k, "#0284c7", "1.7")
    pts_sx = [map_a(r["p"], r["sx_max_over_sqrt_p"]) for r in p3a_rows]
    poly_path(pts_sx, "#16a34a", "1.8")
    pts_sxy = [map_a(r["p"], r["sxy_max_over_sqrt_p"]) for r in p3a_rows]
    poly_path(pts_sxy, "#7c3aed", "1.7", "4,2")

    # Legend A
    lx, ly = gx0 + 10, gy0 + 14
    for idx, (col, txt) in enumerate([
        ("#dc2626", "F_p^+ linear |S(c)|/sqrt(p) = sqrt(p) (24/24)"),
        ("#7c3aed", "E(F_p) max |S_xy|/sqrt(p) <= 4 (4,096 sums)"),
        ("#16a34a", "E(F_p) max |S_x|/sqrt(p) <= 3 (4,906 sums)"),
        ("#0284c7", "Kloosterman max |K|/sqrt(p) <= 2 (12,378 sums)"),
    ]):
        yy = ly + idx * 14
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field modulus p (log scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90,{px+16},{gy0+gh/2:.1f})">Peak |S| / sqrt(p)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A Detailed Bombieri-Weil Cancellation Envelope (16 curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. E(F_p) Full-Curve &amp; Half-Orbit Character Sums (16 Curves, 101..509)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_b, xmax_b = 90.0, 530.0
    ymin_b, ymax_b = 0.0, 4.4

    def map_b(p_val: float, val: float):
        xx = gx0 + (p_val - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (val - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        _, yy = map_b(100, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')
    for xv in [100, 200, 300, 400, 500]:
        xx, _ = map_b(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines 3 and 4
    for bound, col, txt in [(4.0, "#7c3aed", "4*sqrt(p) (S_y, S_xy)"), (3.0, "#16a34a", "3*sqrt(p) (S_x)")]:
        _, yb = map_b(100, bound)
        svg.append(f'<line x1="{gx0}" y1="{yb:.1f}" x2="{gx0+gw}" y2="{yb:.1f}" stroke="{col}" stroke-width="1.0" stroke-dasharray="4,3"/>')
        svg.append(f'<text x="{gx0+gw-4}" y="{yb-4:.1f}" text-anchor="end" class="note">{txt}</text>')

    series_b = [
        ([map_b(r["p"], r["sy_max_over_sqrt_p"]) for r in p3a_rows], "#db2777", "max |S_y|/sqrt(p) (Im=0)"),
        ([map_b(r["p"], r["sxy_max_over_sqrt_p"]) for r in p3a_rows], "#7c3aed", "max |S_xy|/sqrt(p)"),
        ([map_b(r["p"], r["sx_max_over_sqrt_p"]) for r in p3a_rows], "#16a34a", "max |S_x|/sqrt(p)"),
        ([map_b(r["p"], r["half_max_over_sqrt_p"]) for r in p3a_rows], "#ea580c", "max |S_{N/2}|/sqrt(p)"),
        ([map_b(r["p"], r["sx_mean_over_sqrt_p"]) for r in p3a_rows], "#0284c7", "mean |S_x|/sqrt(p) ~ 0.89"),
    ]
    for pts, col, _ in series_b:
        poly_path(pts, col, "1.7")
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.4" fill="{col}"/>')

    lx, ly = gx0 + 8, gy0 + 135
    for idx, (_, col, txt) in enumerate(series_b):
        yy = ly + idx * 13
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+12}" y2="{yy-3}" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<text x="{lx+17}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field modulus p (16 prime-order curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90,{px+16},{gy0+gh/2:.1f})">|S| / sqrt(p)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Phase Independence (28 curves, 12..18b, max |Z|)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Consecutive-Step Phase Independence (28 Curves, 28k Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_c, xmax_c = 11.4, 18.6
    ymin_c, ymax_c = 0.0, 5.2

    def map_c(bits: float, z: float):
        xx = gx0 + (bits - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (z - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4, 5]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Bonferroni line Z=3.80
    _, ybonf = map_c(12, 3.80)
    svg.append(f'<line x1="{gx0}" y1="{ybonf:.1f}" x2="{gx0+gw}" y2="{ybonf:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{ybonf-4:.1f}" text-anchor="end" class="note" style="fill:#dc2626">Bonferroni |Z| = 3.80 (336 tests)</text>')

    # Plot per-curve max |Z| with slight horizontal jitter within each bit-length
    for r in p3b_rows:
        jitter = ((r["curve_idx"] % 4) - 1.5) * 0.11
        xx, yy = map_c(r["bits"] + jitter, r["max_abs_z"])
        col = "#dc2626" if r["leaked"] else "#0284c7"
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="{col}" fill-opacity="0.82" stroke="#ffffff" stroke-width="0.8"/>')

    svg.append(
        f'<text x="{gx0+14}" y="{gy0+18}" class="note">Grand mean AUC = {p3b_sum["grand_mean_auc"]:.5f} | '
        f'mean MI_bc = {p3b_sum["grand_mean_mi_bc"]:.5f} b | 0/28 cold solves</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+32}" class="note">LSB max |Z| = {p3b_sum["lsb_max_abs_z"]:.3f} (0/28) | '
        f'13..18b max |Z| = {p3b_sum["curves_13_18b_max_abs_z"]:.3f} (0/24)</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+46}" class="note">Single 12b MSB outlier (dx_step, N=3257): O(1/sqrt(N)) antithetic half-orbit variance</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve bit-length b (4 curves/bit, 1,000 cold targets/curve)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90,{px+16},{gy0+gh/2:.1f})">Curve max |Z| across 12 tests</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Head-to-Head ECDLP Scaling (W=16 Negation Rho vs Bombieri-Weil DFT)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Head-to-Head Scaling: W=16 Negation Rho vs Bombieri-Weil DFT (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_d, xmax_d = 11.2, 18.4
    ymin_d, ymax_d = 10.0, 24.0

    def map_d(logn: float, logops: float):
        xx = gx0 + (logn - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (logops - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18, 20, 22, 24]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Plot scatter + OLS fit lines for bw_dft, bw_scan, rho_w16_neg
    def draw_fit(ols, col, dash=""):
        p_lo = map_d(11.4, ols["intercept"] + ols["slope"] * 11.4)
        p_hi = map_d(18.1, ols["intercept"] + ols["slope"] * 18.1)
        poly_path([p_lo, p_hi], col, "2.1", dash)

    draw_fit(p4_sum["bw_dft_ols_ops30"], "#dc2626")
    draw_fit(p4_sum["bw_scan_ols_ops30"], "#ea580c", "5,3")
    draw_fit(p4_sum["rho_ols_ops30"], "#16a34a")

    for r in p4_rows:
        ln = math.log2(r["order"])
        for val, col in [
            (r["bw_dft_ops30"], "#dc2626"),
            (r["bw_scan_ops30"], "#ea580c"),
            (r["rho_mean_ops30"], "#16a34a"),
        ]:
            xx, yy = map_d(ln, math.log2(max(1.0, val)))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="{col}" fill-opacity="0.80"/>')

    lx, ly = gx0 + 10, gy0 + 16
    for idx, (col, txt) in enumerate([
        ("#dc2626", f'BW DFT S_x(1): slope {p4_sum["bw_dft_ols_ops30"]["slope"]:.4f} (0/28 solves, {p4_sum["bits18_dft_over_rho_ratio"]:.1f}x @18b)'),
        ("#ea580c", f'BW Orbit Char Scan: slope {p4_sum["bw_scan_ols_ops30"]["slope"]:.4f} (28/28, {p4_sum["bits18_scan_over_rho_ratio"]:.1f}x @18b)'),
        ("#16a34a", f'W=16 Neg Rho: slope {p4_sum["rho_ols_ops30"]["slope"]:.4f} (112/112, {p4_sum["max_rho_peak_bytes"]} B RAM)'),
    ]):
        yy = ly + idx * 14
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime group order N (log2 scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90,{px+16},{gy0+gh/2:.1f})">Field cost ops30 (log2 scale)</text>')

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
