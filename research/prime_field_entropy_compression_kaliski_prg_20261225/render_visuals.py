#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-entropy-compression-kaliski-prg/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-entropy-compression-kaliski-prg"
            / "results.json"
        ).read_text()
    )

    p1_dual = data["panel1_dual_ec"]
    p1_ctrl = data["panel1_controls"]
    p1_sum = data["panel1_summary"]
    p2_ch = data["panel2_channels"]
    p2_sum = data["panel2_summary"]
    p3_pred = data["panel3_predictors"]
    p3_ctrl = data["panel3_controls"]
    p3_rho = data["panel3_rho_by_bits"]
    p3_sum = data["panel3_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="26" class="title">Wave 67C: Prime-Field E(F_p) Universal Compression, F_2 Berlekamp-Massey &amp; Dual-EC / Kaliski PRG Audit</text>'
    )
    svg.append(
        f'<text x="24" y="43" class="subtitle">'
        f'PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225 | 24 prime-order curves (14..24b), '
        f'Dual-EC {p1_sum["dual_ec_total_recovered"]}/{p1_sum["dual_ec_total_instances"]} O(1), '
        f'Controls {p1_sum["controls_detected_over_20sigma"]}/{p1_sum["controls_total_streams"]} (&gt;2,600 sigma), '
        f'Cold 384 streams max|Z|={p2_sum["max_cold_pooled_abs_z"]:.2f}, '
        f'Rho {p3_sum["rho_total_verified"]}/{p3_sum["rho_total_trials"]} (alpha={p3_sum["rho_alpha_ols"]:.3f}), '
        f'96 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: Positive Controls vs Cold E(F_p) Peak |Pooled Z| (log10 scale)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1B vs Panel 2: Peak |Pooled Z| Detection Separation (log10)</text>'
    )
    gx0, gy0, gw, gh = px + 132, py + 40, pw - 156, ph - 82
    bars_a = [
        ("LCG mod p (h1)", p1_ctrl[0]["pooled_peak_z"], "#dc2626"),
        ("LFSR deg-16 (BM)", p1_ctrl[1]["pooled_peak_z"], "#ea580c"),
        ("Small-ord E(F_p)", p1_ctrl[2]["pooled_peak_z"], "#d97706"),
        ("Biased top-bit", p1_ctrl[3]["pooled_peak_z"], "#ca8a04"),
        ("Cold E(F_p) max", p2_sum["max_cold_pooled_abs_z"], "#059669"),
        ("Uniform F_p max", max(abs(r["unif_pooled_z"]) for r in p2_ch), "#2563eb"),
    ]
    # Map log10(1 + z) from 0..4.2
    xmax_a = 4.2
    for lv, lbl in [(0.0, "0"), (1.0, "10"), (2.0, "100"), (3.0, "1k"), (4.0, "10k")]:
        xx = gx0 + (lv / xmax_a) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
    # 20 sigma threshold
    x20 = gx0 + (math.log10(21.0) / xmax_a) * gw
    svg.append(
        f'<line x1="{x20:.1f}" y1="{gy0}" x2="{x20:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,3"/>'
    )
    svg.append(f'<text x="{x20+4:.1f}" y="{gy0+11}" class="note" fill="#dc2626">20 sigma gate</text>')

    row_h = gh / len(bars_a)
    for idx, (label, zval, col) in enumerate(bars_a):
        cy = gy0 + idx * row_h + 7
        bh = row_h - 14
        bw = (math.log10(1.0 + zval) / xmax_a) * gw
        svg.append(f'<rect x="{gx0}" y="{cy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{gx0-8}" y="{cy+bh/2+3.5:.1f}" text-anchor="end" class="tick">{label}</text>')
        val_txt = f"{zval:,.1f}s" if zval >= 20.0 else f"{zval:.2f}s"
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{cy+bh/2+3.5:.1f}" class="note">{val_txt}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Peak |Pooled Z|-score (sigma, log10 scale)</text>'
    )

    # =========================================================================
    # PANEL B: Cold E(F_p) 12-Channel Pooled Z-Scores vs Matched Uniform F_p
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2: Cold E(F_p) (384 streams) vs Uniform F_p Across All 12 Channels</text>'
    )
    gx0, gy0, gw, gh = px + 48, py + 40, pw - 68, ph - 104
    zmin, zmax = -3.2, 3.2

    def map_by(zv: float) -> float:
        return gy0 + gh - (zv - zmin) / (zmax - zmin) * gh

    # Shaded null band [-2.5, +2.5]
    y_hi = map_by(2.5)
    y_lo = map_by(-2.5)
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo-y_hi:.1f}" fill="#ecfdf5" opacity="0.65"/>')
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        yy = map_by(zv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+d}</text>')
    for zv in [-2.5, 2.5]:
        yy = map_by(zv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#059669" stroke-width="1" stroke-dasharray="4,3"/>')
    y0 = map_by(0.0)
    svg.append(f'<line x1="{gx0}" y1="{y0:.1f}" x2="{gx0+gw}" y2="{y0:.1f}" stroke="#475569" stroke-width="1"/>')

    short_ch = ["LZ77", "BWT-H0", "RLE", "H1", "H2", "H3", "BM-L", "BM-J", "Mono", "Runs", "AC16", "ApEn"]
    step_x = gw / len(p2_ch)
    for i, r in enumerate(p2_ch):
        cx = gx0 + (i + 0.5) * step_x
        yc = map_by(r["cold_pooled_z"])
        yu = map_by(r["unif_pooled_z"])
        # Bars from 0
        bw = 11.0
        svg.append(
            f'<rect x="{cx-bw-1:.1f}" y="{min(y0, yc):.1f}" width="{bw:.1f}" height="{abs(yc-y0):.1f}" fill="#059669" rx="1.5"/>'
        )
        svg.append(
            f'<rect x="{cx+1:.1f}" y="{min(y0, yu):.1f}" width="{bw:.1f}" height="{abs(yu-y0):.1f}" fill="#94a3b8" rx="1.5"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{short_ch[i]}</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    # Legend
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="265" height="22" fill="#fff" fill-opacity="0.9" stroke="#e2e8f0" rx="3"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+10}" width="10" height="10" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+18}" class="note">Cold E(F_p) (0/12 &gt;= 2.5s)</text>')
    svg.append(f'<rect x="{gx0+156}" y="{gy0+10}" width="10" height="10" fill="#94a3b8"/>')
    svg.append(f'<text x="{gx0+170}" y="{gy0+18}" class="note">Matched Uniform</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Compressor, Entropy, F_2 BM, and NIST Randomness Channels</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+14} {gy0+gh/2:.1f})">Welch Pooled Z-Score</text>'
    )

    # =========================================================================
    # PANEL C: Online Out-of-Sample Next-Bit Prediction Accuracy (Panel 3A)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3A: Strictly Out-of-Sample Next-Bit Prediction Accuracy (%)</text>'
    )
    gx0, gy0, gw, gh = px + 52, py + 42, pw - 72, ph - 108
    items_c = [
        ("PPM-1", p3_pred[0]["cold_accuracy"] * 100.0, "#059669"),
        ("PPM-2", p3_pred[1]["cold_accuracy"] * 100.0, "#059669"),
        ("PPM-3", p3_pred[2]["cold_accuracy"] * 100.0, "#059669"),
        ("PPM-4", p3_pred[3]["cold_accuracy"] * 100.0, "#059669"),
        ("PPM-5", p3_pred[4]["cold_accuracy"] * 100.0, "#059669"),
        ("PPM-6", p3_pred[5]["cold_accuracy"] * 100.0, "#059669"),
        ("LZ78", p3_pred[6]["cold_accuracy"] * 100.0, "#0d9488"),
        ("Ord-16", p3_ctrl["small_order_16_ppm6_acc"] * 100.0, "#d97706"),
        ("LCG", p3_ctrl["lcg_modp_ppm6_acc"] * 100.0, "#ea580c"),
        ("LFSR16", p3_ctrl["lfsr_deg16_bm_acc"] * 100.0, "#dc2626"),
        ("DualEC", p3_ctrl["dual_ec_trapdoor_block_acc"] * 100.0, "#991b1b"),
    ]

    def map_cy(pct: float) -> float:
        return gy0 + gh - (pct - 40.0) / 65.0 * gh

    for pv in [45, 50, 60, 70, 80, 90, 100]:
        yy = map_cy(pv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{pv}%</text>')
    y50 = map_cy(50.0)
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="5,3"/>')

    step_c = gw / len(items_c)
    for i, (lbl, pct, col) in enumerate(items_c):
        cx = gx0 + (i + 0.5) * step_c
        yy = map_cy(pct)
        bw = 24.0
        svg.append(
            f'<rect x="{cx-bw/2:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{gy0+gh-yy:.1f}" fill="{col}" rx="2"/>'
        )
        svg.append(f'<text x="{cx:.1f}" y="{yy-4:.1f}" text-anchor="middle" class="note">{pct:.1f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold E(F_p) (147k bits each, green) vs Weak/Trapdoor Controls (orange/red)</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+14} {gy0+gh/2:.1f})">Out-of-Sample Accuracy (%)</text>'
    )

    # =========================================================================
    # PANEL D: Cold W=16 Pollard Rho Omega(sqrt(N)) vs Backdoored Dual-EC O(1)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3B vs Panel 1A: Cold Pollard Rho Omega(sqrt(N)) vs Dual-EC O(1)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 102
    xmin_d, xmax_d = 13.5, 24.5
    ymin_d, ymax_d = -0.5, 15.0

    def map_d(b: float, log2ops: float):
        xx = gx0 + (b - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (log2ops - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0, 3, 6, 9, 12, 15]:
        _, yy = map_d(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [14, 16, 18, 20, 22, 24]:
        xx, _ = map_d(bv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical sqrt(N) reference line (slope 0.5)
    rx0, ry0 = map_d(14.0, 7.0)
    rx1, ry1 = map_d(24.0, 12.0)
    svg.append(
        f'<line x1="{rx0:.1f}" y1="{ry0:.1f}" x2="{rx1:.1f}" y2="{ry1:.1f}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="5,3"/>'
    )

    # Measured W=16 Pollard rho curve
    rho_pts = []
    for r in p3_rho:
        xx, yy = map_d(r["bits"], math.log2(r["mean_ops"]))
        rho_pts.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="#2563eb" stroke="#fff" stroke-width="0.8"/>')
    svg.append(f'<polyline points="{" ".join(rho_pts)}" fill="none" stroke="#2563eb" stroke-width="2.1"/>')

    # Backdoored Dual-EC O(1) horizontal lines (trunc=0, 2, 4)
    for r, col, dash in [
        (p1_dual[0], "#dc2626", ""),
        (p1_dual[1], "#ea580c", "6,3"),
        (p1_dual[2], "#d97706", "3,3"),
    ]:
        lv = math.log2(r["mean_scalar_mults"])
        x0, y0 = map_d(14.0, lv)
        x1, y1 = map_d(24.0, lv)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="{col}" stroke-width="2.0"{da}/>')

    # Legend box
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="72" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#2563eb", f'Cold W=16 Pollard rho (64/64, alpha={p3_sum["rho_alpha_ols"]:.3f})'),
        ("#64748b", "Theoretical Omega(sqrt(N)) slope = 0.500"),
        ("#d97706", f'Dual-EC trapdoor trunc=4b: {p1_dual[2]["mean_scalar_mults"]:.2f} mults (O(1))'),
        ("#dc2626", f'Dual-EC trapdoor trunc=0b: {p1_dual[0]["mean_scalar_mults"]:.2f} mult (O(1))'),
    ]):
        ly = gy0 + 20 + idx * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-Order Curve Bit-Length b (log2 N)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Attacker Cost (EC ops / mults, log2)</text>'
    )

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
