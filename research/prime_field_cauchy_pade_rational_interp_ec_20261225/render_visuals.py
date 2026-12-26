#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-cauchy-pade-rational-interp/results.json.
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
        / "20261225-prime-cauchy-pade-rational-interp"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3a_curves = d["panel3a_curves"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]
    p4_curves = d["panel4_curves"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.2px; fill: #4a5568; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="26" class="title">Wave 97B: Cauchy-Pade EEA Rational Function Interpolation vs Prime-Field E(F_p) Maximal Rational-Degree Wall</text>',
        (
            f'<text x="24" y="43" class="subtitle">'
            f'PRIME-CAUCHY-PADE-RATIONAL-INTERPOLATION-EC-WALL-20261225 (EXP-PPAD-001) | '
            f'P1: {p1["exact_recovered"]}/96 ({p1["heldout_hits"]}/9600, OLS {p1["mean_ols_fmul_slope"]:.3f}) | '
            f'P2: L2 {p2["l2_exact_recovered"]}/24 + L3 {p2["l3_exact_recovered"]}/24 ({p2["total_heldout_hits"]}/4800) | '
            f'P3A: {p3a["saturated_sum_ge_m_minus_2"]}/16 sum&gt;=M-2 | '
            f'P3B: 0/28 DLP &amp; SQDH | Lean 4: 190 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Scaling Exponent Comparison (OLS Slope vs 0.50 Rho Barrier)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive O(1) Controls vs Cold E(F_p) Scaling Slopes (OLS vs log2 p / N)</text>')
    gx0, gy0, gw, gh = px + 206, py + 42, pw - 234, ph - 88
    bars = [
        ("P1: Random Rational d=2..8 (96/96)", abs(p1["mean_ols_fmul_slope"]), "#059669"),
        ("P2: Lattes L_2 (4,3) (24/24)", abs(p2["l2_ols_fmul_slope"]), "#10b981"),
        ("P2: Lattes L_3 (9,8) (24/24)", abs(p2["l3_ols_fmul_slope"]), "#0ea5e9"),
        ("P4: Pollard rho W=16 neg (steps)", p4["rho_steps_ols_slope"], "#7c3aed"),
        ("P3A: Minimal rdeg(DLP_G) vs M", p3a["rdeg_ols_slope"], "#d97706"),
        ("P3A: Min sum_deg(DLP_G) vs M", p3a["sum_deg_ols_slope"], "#ea580c"),
        ("P4: Full-domain EEA O(M^2) floor", p4["full_eea_floor_ols_slope"], "#dc2626"),
    ]
    xmax_a = 2.25
    for t in [0.0, 0.5, 1.0, 1.5, 2.0]:
        tx = gx0 + (t / xmax_a) * gw
        svg.append(f'<line x1="{tx:.1f}" y1="{gy0}" x2="{tx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{tx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{t:.1f}</text>')
    rho_x = gx0 + (0.5 / xmax_a) * gw
    svg.append(f'<line x1="{rho_x:.1f}" y1="{gy0-4}" x2="{rho_x:.1f}" y2="{gy0+gh}" stroke="#7c3aed" stroke-width="1.3" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{rho_x+3:.1f}" y="{gy0+9}" class="note" fill="#6d28d9">rho 0.50</text>')

    row_h = gh / len(bars)
    for idx, (label, val, col) in enumerate(bars):
        by = gy0 + idx * row_h + 6
        bh = row_h - 12
        bw = max(2.0, (val / xmax_a) * gw)
        svg.append(f'<text x="{gx0-6}" y="{by+bh*0.72:.1f}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{by+bh*0.72:.1f}" class="tick">{val:.4f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">OLS Scaling Exponent in log2(p) or log2(N)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A Exhaustive Minimal Rational-Degree Ceiling vs M
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 3A: Exhaustive Minimal Rational Degree vs Domain Size M (16 Curves)</text>')
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 90
    m_min, m_max = 50.0, 260.0
    y_min, y_max = 0.0, 260.0
    mx = lambda v: gx0 + ((v - m_min) / (m_max - m_min)) * gw
    my = lambda v: gy0 + gh - ((v - y_min) / (y_max - y_min)) * gh

    for v in [0, 50, 100, 150, 200, 250]:
        yy = my(v)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v}</text>')
    for v in [60, 100, 140, 180, 220, 260]:
        xx = mx(v)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{v}</text>')

    # Theoretical lines: sum = M - 1, rdeg = M / 2, L_2 = 7
    svg.append(f'<line x1="{mx(60):.1f}" y1="{my(59):.1f}" x2="{mx(250):.1f}" y2="{my(249):.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="4,2"/>')
    svg.append(f'<line x1="{mx(60):.1f}" y1="{my(30):.1f}" x2="{mx(250):.1f}" y2="{my(125):.1f}" stroke="#d97706" stroke-width="1.3" stroke-dasharray="4,2"/>')
    svg.append(f'<line x1="{mx(60):.1f}" y1="{my(7):.1f}" x2="{mx(250):.1f}" y2="{my(7):.1f}" stroke="#059669" stroke-width="1.8"/>')

    for r in p3a_curves:
        cx = mx(r["M"])
        svg.append(f'<circle cx="{cx:.1f}" cy="{my(r["min_sum_deg"]):.1f}" r="3.4" fill="#dc2626"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{my(r["min_max_deg"]):.1f}" r="3.2" fill="#d97706"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{my(r["l2_min_sum_deg"]):.1f}" r="2.8" fill="#059669"/>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="248" height="58" fill="#ffffff" fill-opacity="0.9" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.4" fill="#dc2626"/><text x="{gx0+26}" y="{gy0+21}" class="note">min(deg P+deg Q) >= M-2 (16/16, R2={p3a["sum_deg_ols_r2"]:.4f})</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+34}" r="3.2" fill="#d97706"/><text x="{gx0+26}" y="{gy0+37}" class="note">min rdeg >= M/2-1 (16/16, OLS={p3a["rdeg_ols_slope"]:.3f})</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+50}" r="2.8" fill="#059669"/><text x="{gx0+26}" y="{gy0+53}" class="note">Lattes L_2(x) control: exact deg sum = 7 (16/16)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Full x-Domain Size M = (N - 1)/2 (p in [151, 509])</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact Minimal Rational Degree</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Cold Generalization Wall (Held-Out Accuracy & AUC)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3B: Held-Out Generalization — Controls (100%) vs Cold DLP &amp; SQDH (0%)</text>')
    gx0, gy0, gw, gh = px + 188, py + 44, pw - 216, ph - 92
    cbars = [
        ("P1: Random Rational (9600/9600)", 100.0, "#059669", "100.0%"),
        ("P2: Lattes L_2 (2400/2400)", 100.0, "#10b981", "100.0%"),
        ("P2: Lattes L_3 (2400/2400)", 100.0, "#0ea5e9", "100.0%"),
        ("P3B: Cold DLP_G d=4..24 (112k)", p3b["dlp_mean_acc"] * 100.0, "#dc2626", f'{p3b["dlp_mean_acc"]*100:.4f}% (AUC {p3b["dlp_mean_auc"]:.4f})'),
        ("P3B: Cold SQDH d=4..16 (84k)", p3b["sqdh_mean_acc"] * 100.0, "#f97316", f'{p3b["sqdh_mean_acc"]*100:.4f}% (AUC {p3b["sqdh_mean_auc"]:.4f})'),
    ]
    for pct in [0, 25, 50, 75, 100]:
        tx = gx0 + (pct / 100.0) * gw
        svg.append(f'<line x1="{tx:.1f}" y1="{gy0}" x2="{tx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{tx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{pct}%</text>')
    rh = gh / len(cbars)
    for idx, (label, val, col, txt) in enumerate(cbars):
        by = gy0 + idx * rh + 8
        bh = rh - 16
        bw = max(2.5, (val / 100.0) * gw)
        svg.append(f'<text x="{gx0-6}" y="{by+bh*0.68:.1f}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        tx_pos = gx0 + bw + 5 if val < 70 else gx0 + bw - 5
        anchor = "start" if val < 70 else "end"
        tcol = "#18212b" if val < 70 else "#ffffff"
        svg.append(f'<text x="{tx_pos:.1f}" y="{by+bh*0.68:.1f}" text-anchor="{anchor}" class="tick" style="fill:{tcol};font-weight:700">{txt}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="note">Pooled MI_bc (28,000 targets): DLP max={p3b["dlp_max_pooled_mi_bc_bits"]:.6f}b, SQDH max={p3b["sqdh_max_pooled_mi_bc_bits"]:.6f}b</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Held-Out Exact Coordinate/Scalar Prediction Accuracy (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Head-to-Head E2E Work (log2 fmuls vs bit-length 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Live E2E Work (log2 fmuls) — Controls vs Rho vs Full-EEA Floor</text>')
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 90
    b_min, b_max = 11.7, 18.3
    lf_min, lf_max = 6.0, 38.0
    bx = lambda v: gx0 + ((v - b_min) / (b_max - b_min)) * gw
    by_fn = lambda v: gy0 + gh - ((v - lf_min) / (lf_max - lf_min)) * gh

    for lv in [8, 14, 20, 26, 32, 38]:
        yy = by_fn(lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lv}</text>')
    for b in range(12, 19):
        xx = bx(b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')

    # Aggregate mean per bit-length
    bits_list = sorted({r["bits"] for r in p4_curves})
    rho_pts, eea_pts, dlp_probe_pts = [], [], []
    for b in bits_list:
        sub = [r for r in p4_curves if r["bits"] == b]
        rho_m = sum(r["rho_fmuls"] for r in sub) / len(sub)
        eea_m = sum(r["full_eea_fmuls"] for r in sub) / len(sub)
        prb_m = sum(r["dlp_fmuls"] for r in sub) / len(sub)
        rho_pts.append((bx(b), by_fn(math.log2(rho_m))))
        eea_pts.append((bx(b), by_fn(math.log2(eea_m))))
        dlp_probe_pts.append((bx(b), by_fn(math.log2(prb_m))))

    # Horizontal Lattes L_2 / L_3 O(1) lines
    l2_y = by_fn(math.log2(p2["l2_mean_fmuls"]))
    l3_y = by_fn(math.log2(p2["l3_mean_fmuls"]))
    svg.append(f'<line x1="{bx(12):.1f}" y1="{l2_y:.1f}" x2="{bx(18):.1f}" y2="{l2_y:.1f}" stroke="#059669" stroke-width="1.8" stroke-dasharray="5,2"/>')
    svg.append(f'<line x1="{bx(12):.1f}" y1="{l3_y:.1f}" x2="{bx(18):.1f}" y2="{l3_y:.1f}" stroke="#0ea5e9" stroke-width="1.8" stroke-dasharray="5,2"/>')

    series = [
        (eea_pts, "#dc2626", f'Full-domain EEA O(M^2) floor (OLS {p4["full_eea_floor_ols_slope"]:.2f}, 20.1M x rho @18b)'),
        (dlp_probe_pts, "#f97316", "Cold Cauchy-Pade d=24 probe (0/28 solved!)"),
        (rho_pts, "#7c3aed", f'Pollard rho W=16 neg (112/112, OLS {p4["rho_steps_ols_slope"]:.2f}, O(1) RAM)'),
    ]
    for pts, col, _ in series:
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{pstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="295" height="66" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, txt) in enumerate(series):
        ly = gy0 + 16 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')
    ly4 = gy0 + 16 + 3 * 14
    svg.append(f'<line x1="{gx0+14}" y1="{ly4-3}" x2="{gx0+28}" y2="{ly4-3}" stroke="#059669" stroke-width="1.8" stroke-dasharray="5,2"/>')
    svg.append(f'<text x="{gx0+33}" y="{ly4}" class="note">Lattes L_2 ({p2["l2_mean_fmuls"]:.0f}) &amp; L_3 ({p2["l3_mean_fmuls"]:.0f} fmuls, 48/48 O(1))</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-Order Curve Bit-Length b (12b..18b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Field Multiplications log2(fmuls)</text>')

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
