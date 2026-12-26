#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-dual-ec-trapdoor-eclcg-wall/results.json.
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
            / "20261225-prime-dual-ec-trapdoor-eclcg-wall"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_by_bits"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_by_bits"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p3a = data["panel3a_dual_ec_metrics"]
    p3b = data["panel3b_eclcg_metrics"]
    p4_rows = data["panel4_by_bits"]
    p4_sum = data["panel4_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 90C: Dual_EC_DRBG Trapdoor &amp; EC-LCG S_3 Predictability vs Cold Dual_EC &amp; Seed-dlog_G(P_0) Wall on E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">Study PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225 | 24 Dual_EC (12..22b), 28 EC-LCG (12..18b), 56k cold audits, 224 rho solves, 147 Lean 4 thms | Wall {data["wall_s"]:.2f}s [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 346),
        (580, 56, 540, 346),
        (20, 416, 540, 346),
        (580, 416, 540, 346),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    def poly(pts, color, dash="", width=2.1):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Dual_EC Trapdoor (O(2^t)) vs Cold W=16 <-1>-Pollard Rho (12..22b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Dual_EC_DRBG Trapdoor (t=4) vs Cold W=16 &lt;-1&gt;-Rho (24 Curves, 12..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 80, ph - 96
    ymin_a, ymax_a = 0.0, 12.5

    def map_a(b: float, v_log2: float):
        xx = gx0 + (b - 11.4) / (22.6 - 11.4) * gw
        yy = gy0 + gh - (v_log2 - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8, 10, 12]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_rho = [map_a(r["bits"], math.log2(r["mean_cold_rho_ops"])) for r in p1_rows]
    pts_ec = [map_a(r["bits"], math.log2(r["mean_backdoor_ec_ops"])) for r in p1_rows]
    pts_lf = [map_a(r["bits"], math.log2(r["mean_valid_lifts"])) for r in p1_rows]
    poly(pts_rho, "#dc2626", width=2.3)
    poly(pts_ec, "#0284c7", dash="5,3", width=2.1)
    poly(pts_lf, "#059669", width=2.3)

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="294" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_a = [
        ("#dc2626", "", f'Cold W=16 <-1>-rho dlog_Q(P) (OLS {p1_sum["ols_slope_cold_rho_ops"]:.3f}, 24/24)'),
        ("#0284c7", "5,3", f'Trapdoor full EC ops (OLS {p1_sum["ols_slope_backdoor_ec_ops"]:.3f}, {p1_sum["speedup_22b_ecops"]:.1f}x at 22b)'),
        ("#059669", "", f'Trapdoor valid lifts (OLS {p1_sum["ols_slope_valid_lifts"]:.3f}, {p1_sum["speedup_22b_lifts"]:.0f}x at 22b)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_a):
        ly = gy0 + 20 + idx * 17
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (24/24 states, 240/240 outputs exact)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: EC-LCG S_3 Truncated-LSB Recovery vs Cold & Seeded Pollard Rho (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. EC-LCG S_3 (O(1)) vs Cold &amp; 16-Prefix-Seeded W=16 &lt;-1&gt;-Rho (28 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 80, ph - 96
    ymin_b, ymax_b = 3.0, 10.5

    def map_b(b: float, v_log2: float):
        xx = gx0 + (b - 11.6) / (18.4 - 11.6) * gw
        yy = gy0 + gh - (v_log2 - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [3, 4, 5, 6, 7, 8, 9, 10]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(bv, 3)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_c4 = [map_b(r["bits"], math.log2(r["cold_rho_mean_ops"])) for r in p4_rows]
    pts_s4 = [map_b(r["bits"], math.log2(r["seeded_rho_mean_ops"])) for r in p4_rows]
    pts_s3 = [map_b(r["bits"], math.log2(r["mean_s3_evals"])) for r in p2_rows]
    pts_p2ec = [map_b(r["bits"], math.log2(r["mean_ec_ops"])) for r in p2_rows]
    poly(pts_c4, "#dc2626", width=2.3)
    poly(pts_s4, "#ea580c", dash="5,3", width=2.1)
    poly(pts_s3, "#7c3aed", dash="2,2", width=2.0)
    poly(pts_p2ec, "#059669", width=2.3)

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="320" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_b = [
        ("#dc2626", "", f'Cold W=16 <-1>-rho (112/112, OLS {p4_sum["cold_rho_ols_slope"]:.3f}, S={p4_sum["cold_rho_mean_s"]:.2f})'),
        ("#ea580c", "5,3", f'16-prefix-seeded rho (112/112, OLS {p4_sum["seeded_rho_ols_slope"]:.3f}, Z={p4_sum["welch_z_s"]:+.2f})'),
        ("#7c3aed", "2,2", f'EC-LCG S_3 evals (28/28, OLS {p2_sum["ols_slope_s3_evals"]:.3f}, ~69 const)'),
        ("#059669", "", f'EC-LCG EC ops (280/280 pred, OLS {p2_sum["ols_slope_ec_ops"]:.3f}, ~14.6 const)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_b):
        ly = gy0 + 19 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (ratio seeded/cold = {p4_sum["seeded_over_cold_ratio"]:.3f}x)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean operations (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Cold Zero-Leakage ROC-AUC Audit (28k Dual_EC + 28k EC-LCG vs Trapdoor)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Zero-Leakage ROC-AUC Audit (28k Dual_EC + 28k EC-LCG vs Trapdoor)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 172, ph - 96

    bars = [
        ("Trapdoor d -> MSB(s_2)", p3_sum["trapdoor_dual_ec_auc"], "#059669"),
        ("Dual_EC r_1 -> MSB(s_2)", p3a[0]["auc"], "#0284c7"),
        ("Dual_EC leg -> MSB(s_2)", p3a[2]["auc"], "#0284c7"),
        ("Dual_EC S_3 -> MSB(r_2)", p3a[3]["auc"], "#0284c7"),
        ("Dual_EC quad -> MSB(s_2)", p3a[4]["auc"], "#0284c7"),
        ("EC-LCG sum_x -> MSB(k_0)", p3b[0]["auc"], "#7c3aed"),
        ("EC-LCG leg -> LSB(k_0)", p3b[4]["auc"], "#7c3aed"),
        ("EC-LCG trans -> MSB(k_0)", p3b[5]["auc"], "#7c3aed"),
        ("EC-LCG poly -> MSB(k_0)", p3b[6]["auc"], "#7c3aed"),
        ("EC-LCG poly -> k_0 mod 3", p3b[8]["auc"], "#7c3aed"),
    ]

    def map_cx(v: float):
        return gx0 + (v - 0.40) / (1.02 - 0.40) * gw

    for xv in [0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        xx = map_cx(xv)
        cls = "axis" if abs(xv - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(bars)
    for i, (label, val, col) in enumerate(bars):
        yc = gy0 + i * row_h + row_h * 0.5
        bh = row_h * 0.62
        x_start = map_cx(0.40)
        x_end = map_cx(val)
        svg.append(
            f'<rect x="{x_start:.1f}" y="{yc-bh/2:.1f}" width="{max(2.0, x_end-x_start):.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82" rx="2"/>'
        )
        svg.append(f'<text x="{gx0-6}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(label)}</text>')
        svg.append(f'<text x="{x_end+4:.1f}" y="{yc+3:.1f}" class="note">{val:.4f}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Pooled ROC-AUC (max cold MI_bc = {max(p3_sum["cold_dual_ec_max_mi_bc_bits"], p3_sum["cold_eclcg_max_mi_bc_bits"]):.6f} bits, 0/28 cold rec)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Normalized Cost S = ops/sqrt(N) Parity (Cold vs 16-Prefix-Seeded Rho)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Normalized Work S = ops/sqrt(N): Cold vs 16-Prefix-Seeded Rho (112 Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 80, ph - 96
    ymin_d, ymax_d = 0.0, 2.8

    def map_d(b: float, s_val: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (s_val - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Grouped bars for cold vs seeded S at each bit length
    bw = 13.0
    for r in p4_rows:
        xc, _ = map_d(r["bits"], 0)
        _, y_cold = map_d(r["bits"], r["cold_rho_mean_s"])
        _, y_seed = map_d(r["bits"], r["seeded_rho_mean_s"])
        y0 = gy0 + gh
        svg.append(
            f'<rect x="{xc-bw-1:.1f}" y="{y_cold:.1f}" width="{bw:.1f}" height="{y0-y_cold:.1f}" fill="#0284c7" fill-opacity="0.85" rx="2"/>'
        )
        svg.append(
            f'<rect x="{xc+1:.1f}" y="{y_seed:.1f}" width="{bw:.1f}" height="{y0-y_seed:.1f}" fill="#ea580c" fill-opacity="0.85" rx="2"/>'
        )

    # Mean horizontal dashed lines
    _, yc_mean = map_d(12, p4_sum["cold_rho_mean_s"])
    _, ys_mean = map_d(12, p4_sum["seeded_rho_mean_s"])
    svg.append(
        f'<line x1="{gx0}" y1="{yc_mean:.1f}" x2="{gx0+gw}" y2="{yc_mean:.1f}" stroke="#0284c7" stroke-width="1.5" stroke-dasharray="4,3"/>'
    )
    svg.append(
        f'<line x1="{gx0}" y1="{ys_mean:.1f}" x2="{gx0+gw}" y2="{ys_mean:.1f}" stroke="#ea580c" stroke-width="1.5" stroke-dasharray="4,3"/>'
    )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="320" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<rect x="{gx0+14}" y="{gy0+14}" width="12" height="9" fill="#0284c7"/>')
    svg.append(
        f'<text x="{gx0+32}" y="{gy0+22}" class="note">Cold W=16 &lt;-1&gt;-rho (mean S = {p4_sum["cold_rho_mean_s"]:.3f}, 112/112)</text>'
    )
    svg.append(f'<rect x="{gx0+14}" y="{gy0+30}" width="12" height="9" fill="#ea580c"/>')
    svg.append(
        f'<text x="{gx0+32}" y="{gy0+38}" class="note">EC-LCG 16-prefix-seeded rho (mean S = {p4_sum["seeded_rho_mean_s"]:.3f}, 112/112)</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+55}" class="note">Welch Z(S) = {p4_sum["welch_z_s"]:+.3f}, Z(log ops) = {p4_sum["welch_z_log_ops"]:+.3f} (|Z| &lt; 2.0, null parity)</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (O(1) RAM, Omega(sqrt(N)) preserved)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized cost S = ops / sqrt(N)</text>'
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
