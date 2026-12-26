#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-rho-mixing-expander-spectral/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-rho-mixing-expander-spectral"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1s = data["panel1_summary"]
    p1r = data["panel1_by_r"]
    p2s = data["panel2_summary"]
    p2a = data["panel2_algos"]
    p3s = data["panel3_summary"]
    p3c = data["panel3_configs"]
    p4s = data["panel4_summary"]
    p4a = data["panel4_algos"]
    p4b = data["panel4_by_bits"]

    W, H = 1160, 800
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="20" y="28" class="title">Wave 87C: Prime-Field Pollard-Rho Mixing, Cayley Expander Spectral Wall &amp; Cycle-Finder Hierarchy</text>'
    )
    svg.append(
        f'<text x="20" y="45" class="subtitle">'
        f'EXP-PRWM-001 | P1: {p1s["parseval_pass_cells"]}/{p1s["total_cells"]} Parseval (&lt;={p1s["max_parseval_err"]:.1e}), '
        f'{p1s["tv_collapse_r3_to_r20"]:.1f}x TV collapse | '
        f'P2: {p2s["total_verified"]}/{p2s["total_solves"]} verified, {p2s["classic_to_teske_neg_dp_speedup"]:.2f}x hierarchy speedup | '
        f'P3: {p3s["total_verified"]}/{p3s["total_solves"]} cold saturation (max|Z|={p3s["max_abs_welch_z_walk"]:.2f}) | '
        f'P4: {p4s["total_verified"]}/{p4s["total_solves"]} E2E | Lean 4: 121 thms, 0 sorry [pcc:unverified]'
        f"</text>"
    )

    # =========================================================================
    # Panel A (Top-Left): Cayley Spectral Gap & TV Mixing Time vs r
    # =========================================================================
    px, py, pw, ph = 20, 60, 550, 345
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Cayley Spectral Gap 1-|lambda_2| &amp; TV Mixing Collapse (16 primes 9b..12b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 118, ph - 92
    # Horizontal grid for gap [0, 1.0]
    for gtick in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = gy0 + gh - gtick * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{gtick:.1f}</text>')
    # Right axis labels for log10(t_mix_tv) in [0, 3.2]
    for lt in [0, 1, 2, 3]:
        yy = gy0 + gh - (lt / 3.2) * gh
        svg.append(f'<text x="{gx0+gw+7}" y="{yy+3:.1f}" text-anchor="start" class="tick" style="fill:#b91c1c">10^{lt}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0+gw}" y1="{gy0}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis" style="stroke:#b91c1c"/>')

    r_vals = [row["r"] for row in p1r]
    x_min, x_max = math.log2(3.0), math.log2(64.0)

    def rx(rv: float) -> float:
        return gx0 + ((math.log2(rv) - x_min) / (x_max - x_min)) * gw

    # Welch upper ceiling 1 - welch_lb (dashed slate)
    pts_welch = []
    pts_gap = []
    pts_tv = []
    for row in p1r:
        xx = rx(row["r"])
        y_w = gy0 + gh - (1.0 - row["mean_welch_lb"]) * gh
        y_g = gy0 + gh - row["mean_spectral_gap"] * gh
        y_t = gy0 + gh - (math.log10(max(1.0, row["mean_t_mix_tv"])) / 3.2) * gh
        pts_welch.append((xx, y_w))
        pts_gap.append((xx, y_g))
        pts_tv.append((xx, y_t))
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{row["r"]}</text>')

    svg.append(
        f'<polyline fill="none" stroke="#64748b" stroke-width="1.6" stroke-dasharray="5,3" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_welch)
        + '"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#0284c7" stroke-width="2.3" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_gap)
        + '"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#dc2626" stroke-width="2.1" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_tv)
        + '"/>'
    )
    for row, (xx, y_g), (_, y_t) in zip(p1r, pts_gap, pts_tv):
        svg.append(f'<circle cx="{xx:.1f}" cy="{y_g:.1f}" r="3.6" fill="#0284c7"/>')
        svg.append(f'<rect x="{xx-3.2:.1f}" y="{y_t-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626"/>')
        if row["r"] in (3, 20, 64):
            svg.append(
                f'<text x="{xx:.1f}" y="{y_g-8:.1f}" text-anchor="middle" class="note" style="fill:#0369a1;font-weight:700">{row["mean_spectral_gap"]:.3f}</text>'
            )
        if row["r"] in (3, 20):
            dy_t = 14 if row["r"] == 3 else -9
            svg.append(
                f'<text x="{xx+6:.1f}" y="{y_t+dy_t:.1f}" text-anchor="start" class="note" style="fill:#b91c1c;font-weight:700">{row["mean_t_mix_tv"]:.1f}</text>'
            )

    # Legend A
    lx, ly = gx0 + 118, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="248" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+14}" x2="{lx+26}" y2="{ly+14}" stroke="#0284c7" stroke-width="2.3"/>')
    svg.append(f'<text x="{lx+32}" y="{ly+17}" class="note">Exact Cayley spectral gap 1-|lambda_2|</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+30}" x2="{lx+26}" y2="{ly+30}" stroke="#64748b" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+32}" y="{ly+33}" class="note">Welch/Alon-Boppana ceiling (0 violations)</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+46}" x2="{lx+26}" y2="{ly+46}" stroke="#dc2626" stroke-width="2.1"/>')
    svg.append(f'<text x="{lx+32}" y="{ly+49}" class="note" style="fill:#b91c1c">TV t_mix(1/4): 264.1x drop (r=3 -> r=20)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">r-adding step count r (log2 scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Spectral gap 1 - |lambda_2|</text>')
    svg.append(f'<text x="{px+pw-13}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" style="fill:#b91c1c" transform="rotate(90 {px+pw-13} {gy0+gh/2:.1f})">Exact TV t_mix(1/4)</text>')

    # =========================================================================
    # Panel B (Top-Right): Live 6-Rung Engineering Hierarchy (Panel 2)
    # =========================================================================
    px, py, pw, ph = 590, 60, 550, 345
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Live Engineering Hierarchy (24 curves 12b..16b, 1,728 verified solves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 74, ph - 102
    ymax_b = 4.6
    for ytick in [0.0, 1.0, 2.0, 3.0, 4.0]:
        yy = gy0 + gh - (ytick / ymax_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{ytick:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference floors
    y_f1 = gy0 + gh - (math.sqrt(math.pi / 2.0) / ymax_b) * gh
    y_f2 = gy0 + gh - (math.sqrt(math.pi / 4.0) / ymax_b) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_f1:.1f}" x2="{gx0+gw}" y2="{y_f1:.1f}" stroke="#0284c7" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_f2:.1f}" x2="{gx0+gw}" y2="{y_f2:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="4,3"/>')

    short_b = ["Classic\n3-br Floyd", "Teske r20\nFloyd", "Teske r20\nBrent", "Teske r20\nNivasch", "Teske r20\nDP", "Teske r20\nNeg+DP"]
    slot = gw / len(p2a)
    for i, row in enumerate(p2a):
        cx = gx0 + (i + 0.5) * slot
        bw = 20
        cw = row["c_walk"]["mean"]
        ct = row["c_total"]["mean"]
        h_w = (cw / ymax_b) * gh
        h_t = (ct / ymax_b) * gh
        svg.append(f'<rect x="{cx-bw-2:.1f}" y="{gy0+gh-h_w:.1f}" width="{bw}" height="{h_w:.1f}" fill="#93c5fd" stroke="#2563eb" stroke-width="0.8"/>')
        svg.append(f'<rect x="{cx+2:.1f}" y="{gy0+gh-h_t:.1f}" width="{bw}" height="{h_t:.1f}" fill="#1d4ed8"/>')
        svg.append(f'<text x="{cx+12:.1f}" y="{gy0+gh-h_t-4:.1f}" text-anchor="middle" class="note" style="fill:#1e3a8a;font-weight:700">{ct:.2f}</text>')
        svg.append(f'<text x="{cx-12:.1f}" y="{gy0+gh-h_w-4:.1f}" text-anchor="middle" class="note" style="fill:#2563eb">{cw:.2f}</text>')
        l1, l2 = short_b[i].split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{l1}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{l2}</text>')

    lx, ly = gx0 + gw - 210, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="204" height="68" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{lx+8}" y="{ly+10}" width="11" height="9" fill="#93c5fd" stroke="#2563eb"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+18}" class="note">C_walk = E[L_coll]/sqrt(N)</text>')
    svg.append(f'<rect x="{lx+8}" y="{ly+25}" width="11" height="9" fill="#1d4ed8"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+33}" class="note">C_total = E[ops]/sqrt(N) (3.87x drop)</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+46}" x2="{lx+22}" y2="{ly+46}" stroke="#0284c7" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+49}" class="note">sqrt(pi/2) = 1.253 (full group)</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+60}" x2="{lx+22}" y2="{ly+60}" stroke="#059669" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+63}" class="note" style="fill:#047857">sqrt(pi/4) = 0.886 (&lt;-1&gt; floor)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized cost / sqrt(N)</text>')

    # =========================================================================
    # Panel C (Bottom-Left): Cold Birthday Saturation Wall (Panel 3)
    # =========================================================================
    px, py, pw, ph = 20, 425, 550, 355
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Birthday Saturation Wall (28 curves 12b..18b, 1,120 solves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 74, ph - 106
    ymin_c, ymax_c = 0.50, 2.35
    for ytick in [0.6, 0.9, 1.2, 1.5, 1.8, 2.1]:
        yy = gy0 + gh - ((ytick - ymin_c) / (ymax_c - ymin_c)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{ytick:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shaded saturation band [0.82, 0.96] and exact sqrt(pi/4) = 0.8862 line
    y_hi = gy0 + gh - ((0.96 - ymin_c) / (ymax_c - ymin_c)) * gh
    y_lo = gy0 + gh - ((0.82 - ymin_c) / (ymax_c - ymin_c)) * gh
    y_fl = gy0 + gh - ((math.sqrt(math.pi / 4.0) - ymin_c) / (ymax_c - ymin_c)) * gh
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo-y_hi:.1f}" fill="#d1fae5" fill-opacity="0.55"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_fl:.1f}" x2="{gx0+gw}" y2="{y_fl:.1f}" stroke="#047857" stroke-width="1.6" stroke-dasharray="5,3"/>')

    short_c = ["Teske r20\nNeg+DP", "Teske r64\nNeg+DP", "Teske r256\nNeg+DP", "Ramanujan\nr16 Neg+DP", "NonBacktrk\nr20 Neg+DP"]
    slot_c = gw / len(p3c)
    for i, row in enumerate(p3c):
        cx = gx0 + (i + 0.5) * slot_c
        cw = row["c_walk"]
        ct = row["c_total"]
        # C_walk with 95% CI (emerald circle)
        xw = cx - 14
        yw = gy0 + gh - ((cw["mean"] - ymin_c) / (ymax_c - ymin_c)) * gh
        yw_lo = gy0 + gh - ((cw["ci_low"] - ymin_c) / (ymax_c - ymin_c)) * gh
        yw_hi = gy0 + gh - ((cw["ci_high"] - ymin_c) / (ymax_c - ymin_c)) * gh
        svg.append(f'<line x1="{xw:.1f}" y1="{yw_lo:.1f}" x2="{xw:.1f}" y2="{yw_hi:.1f}" stroke="#059669" stroke-width="2.0"/>')
        svg.append(f'<circle cx="{xw:.1f}" cy="{yw:.1f}" r="4.2" fill="#059669"/>')
        svg.append(f'<text x="{xw:.1f}" y="{yw_hi-5:.1f}" text-anchor="middle" class="note" style="fill:#047857;font-weight:700">{cw["mean"]:.3f}</text>')

        # C_total with 95% CI (indigo square)
        xt = cx + 14
        yt = gy0 + gh - ((ct["mean"] - ymin_c) / (ymax_c - ymin_c)) * gh
        yt_lo = gy0 + gh - ((ct["ci_low"] - ymin_c) / (ymax_c - ymin_c)) * gh
        yt_hi = gy0 + gh - ((ct["ci_high"] - ymin_c) / (ymax_c - ymin_c)) * gh
        svg.append(f'<line x1="{xt:.1f}" y1="{yt_lo:.1f}" x2="{xt:.1f}" y2="{yt_hi:.1f}" stroke="#4338ca" stroke-width="2.0"/>')
        svg.append(f'<rect x="{xt-3.8:.1f}" y="{yt-3.8:.1f}" width="7.6" height="7.6" fill="#4338ca"/>')
        svg.append(f'<text x="{xt:.1f}" y="{yt_hi-5:.1f}" text-anchor="middle" class="note" style="fill:#3730a3;font-weight:700">{ct["mean"]:.3f}</text>')

        l1, l2 = short_c[i].split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{l1}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{l2}</text>')
        ztxt = "ref" if i == 0 else f'Z={row["welch_z_walk_vs_r20"]:+.2f}'
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+36}" text-anchor="middle" class="tick" style="fill:#64748b">{ztxt}</text>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{lx+14}" cy="{ly+14}" r="3.8" fill="#059669"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+17}" class="note">C_walk (95% CI): 0 sub-floor breaches</text>')
    svg.append(f'<rect x="{lx+10.5}" y="{ly+26}" width="7" height="7" fill="#4338ca"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+33}" class="note">C_total (95% CI): r=20 Pareto optimal</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+46}" x2="{lx+22}" y2="{ly+46}" stroke="#047857" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+49}" class="note" style="fill:#047857">Flajolet-Odlyzko floor sqrt(pi/4) = 0.8862</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized cost / sqrt(N)</text>')

    # =========================================================================
    # Panel D (Bottom-Right): End-to-End Log-Log Scaling (Panel 4)
    # =========================================================================
    px, py, pw, ph = 590, 425, 550, 355
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Log-Log Scaling (28 cold curves 12b..18b, 1,344 solves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 74, ph - 96
    xmin_d, xmax_d = 11.4, 18.2
    ymin_d, ymax_d = 5.0, 11.0
    for ytick in [5, 6, 7, 8, 9, 10, 11]:
        yy = gy0 + gh - ((ytick - ymin_d) / (ymax_d - ymin_d)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{ytick}</text>')
    for xtick in range(12, 19):
        xx = gx0 + ((xtick - xmin_d) / (xmax_d - xmin_d)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xtick}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Exact sqrt(pi/4)*sqrt(N) reference line
    ref_pts = []
    for row in p4b:
        xval = math.log2(row["mean_n"])
        yval = math.log2(math.sqrt(math.pi / 4.0) * row["sqrt_n"])
        xx = gx0 + ((xval - xmin_d) / (xmax_d - xmin_d)) * gw
        yy = gy0 + gh - ((yval - ymin_d) / (ymax_d - ymin_d)) * gh
        ref_pts.append((xx, yy))
    svg.append(
        '<polyline fill="none" stroke="#047857" stroke-width="1.5" stroke-dasharray="5,3" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in ref_pts)
        + '"/>'
    )

    series = [
        ("classic_3branch_floyd_ops", "classic_3branch_floyd", "#dc2626", "Classic 3-br Floyd"),
        ("teske_r20_floyd_ops", "teske_r20_floyd", "#ea580c", "Teske r20 Floyd"),
        ("teske_r20_brent_ops", "teske_r20_brent", "#ca8a04", "Teske r20 Brent"),
        ("ramanujan_opt_r16_neg_dp_ops", "ramanujan_opt_r16_neg_dp", "#7c3aed", "Ramanujan r16 Neg+DP"),
        ("teske_r20_neg_dp_ops", "teske_r20_neg_dp", "#059669", "Teske r20 Neg+DP (Pareto)"),
        ("teske_r256_neg_dp_ops", "teske_r256_neg_dp", "#0284c7", "Teske r256 Neg+DP"),
    ]
    slope_map = {a["name"]: a["ols_total"]["slope"] for a in p4a}

    for field, name, color, _ in series:
        pts = []
        for row in p4b:
            xval = math.log2(row["mean_n"])
            yval = math.log2(row[field])
            xx = gx0 + ((xval - xmin_d) / (xmax_d - xmin_d)) * gw
            yy = gy0 + gh - ((yval - ymin_d) / (ymax_d - ymin_d)) * gh
            pts.append((xx, yy))
        sw = "2.4" if name == "teske_r20_neg_dp" else "1.8"
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{sw}" points="'
            + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
            + '"/>'
        )
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="{color}"/>')

    # Legend D
    lx, ly = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="234" height="106" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, name, color, label) in enumerate(series):
        yy = ly + 14 + idx * 14.5
        svg.append(f'<line x1="{lx+8}" y1="{yy:.1f}" x2="{lx+22}" y2="{yy:.1f}" stroke="{color}" stroke-width="2.1"/>')
        svg.append(f'<text x="{lx+27}" y="{yy+3:.1f}" class="note">{label} (alpha={slope_map[name]:.3f})</text>')
    yy = ly + 14 + len(series) * 14.5
    svg.append(f'<line x1="{lx+8}" y1="{yy:.1f}" x2="{lx+22}" y2="{yy:.1f}" stroke="#047857" stroke-width="1.5" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{lx+27}" y="{yy+3:.1f}" class="note" style="fill:#047857">Exact sqrt(pi/4)*sqrt(N) (slope 0.500)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N) (12b..18b cold prime-order ladder)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(mean total EC group ops)</text>')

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
