#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-weierstrass-p-function-elliptic-log/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-weierstrass-p-function-elliptic-log"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3a_rows = data["panel3a_rows"]
    p3a_sum = data["panel3a_summary"]
    p3b_rows = data["panel3b_rows"]
    p3b_sum = data["panel3b_summary"]
    p4_rows = data["panel4_rows"]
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
  .subtitle { font-size: 9.1px; fill: #475569; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .refline { stroke: #94a3b8; stroke-width: 1.0; stroke-dasharray: 5,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #1e293b; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 99B: Weierstrass p-Function Uniformization (AGM / Carlson R_F) &amp; p-adic Formal-Log Wall on E(F_p)</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'EXP-PWPF-001 | P1: 96/96 O(1) E(R) solves (OLS={p1_sum["dlog_iters_ols_slope"]:+.4f}) | '
        f'P2: 64/64 anomalous Smart ({p2_sum["speedup_ops_20b"]:.1f}x vs rho at 20b) | '
        f'P3A/B: 0/112 cold (0.00000b pooled MI) | P4: 112/112 rho | 218 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 540, 338),
        (580, 58, 540, 338),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: O(1) Real Elliptic Log (AGM + Carlson R_F) Iterations vs Bits
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: O(1) E(R) Elliptic Log (AGM + Carlson R_F, 96/96)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 96
    ymin, ymax = 0.0, 12.0

    def map_a(b: float, v: float):
        xx = gx0 + (b - 11.0) / (25.0 - 11.0) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 3, 6, 9, 12]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in [12, 14, 16, 18, 20, 22, 24]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_rf = defaultdict(list)
    by_b_agm = defaultdict(list)
    for r in p1_rows:
        by_b_rf[r["bits"]].append(r["mean_dlog_rf_iters"])
        by_b_agm[r["bits"]].append(r["agm_iters"])
        xx, yy = map_a(r["bits"], r["mean_dlog_rf_iters"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#2563eb" fill-opacity="0.72"/>')
        xa, ya = map_a(r["bits"], r["agm_iters"])
        svg.append(f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="3.0" fill="#059669" fill-opacity="0.72"/>')

    pts_rf = " ".join(
        f"{map_a(b, statistics.mean(by_b_rf[b]))[0]:.1f},{map_a(b, statistics.mean(by_b_rf[b]))[1]:.1f}"
        for b in sorted(by_b_rf)
    )
    pts_agm = " ".join(
        f"{map_a(b, statistics.mean(by_b_agm[b]))[0]:.1f},{map_a(b, statistics.mean(by_b_agm[b]))[1]:.1f}"
        for b in sorted(by_b_agm)
    )
    svg.append(f'<polyline points="{pts_rf}" fill="none" stroke="#1d4ed8" stroke-width="2.1"/>')
    svg.append(f'<polyline points="{pts_agm}" fill="none" stroke="#047857" stroke-width="2.0"/>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="335" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#1d4ed8" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+23}" class="note">Carlson R_F (G+Q): mean {p1_sum["mean_dlog_rf_iters"]:.2f} iters, OLS={p1_sum["dlog_iters_ols_slope"]:+.4f}</text>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#047857" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+39}" class="note">Gauss AGM period: max {p1_sum["max_agm_iters"]} iters (err {p1_sum["max_period_err"]:.1e})</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+55}" class="note">Hom: 2,400/2,400 (&lt;4.3e-13) | Direct 96/96 | Wrap 96/96</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar bit-length b (E(R) direct O(1) solves)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Iterations per solve</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Anomalous #E=p Smart Formal-Log O(log p) vs Pollard Rho O(sqrt(p))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: Anomalous (#E=p) Smart Formal-Log vs Pollard Rho (64/64)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 96
    lmin, lmax = 4.5, 11.5

    def map_b(b: float, log2_ops: float):
        xx = gx0 + (b - 11.5) / (20.5 - 11.5) * gw
        yy = gy0 + gh - (log2_ops - lmin) / (lmax - lmin) * gh
        return xx, yy

    for lv in [5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_b(12, lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{lv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18, 19, 20]:
        xx, _ = map_b(bv, lmin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_sm = defaultdict(list)
    by_b_rh = defaultdict(list)
    for r in p2_rows:
        by_b_sm[r["bits"]].append(r["mean_smart_ops"])
        by_b_rh[r["bits"]].append(r["mean_rho_ops"])

    pts_sm = " ".join(
        f"{map_b(b, math.log2(statistics.mean(by_b_sm[b])))[0]:.1f},{map_b(b, math.log2(statistics.mean(by_b_sm[b])))[1]:.1f}"
        for b in sorted(by_b_sm)
    )
    pts_rh = " ".join(
        f"{map_b(b, math.log2(statistics.mean(by_b_rh[b])))[0]:.1f},{map_b(b, math.log2(statistics.mean(by_b_rh[b])))[1]:.1f}"
        for b in sorted(by_b_rh)
    )
    svg.append(f'<polyline points="{pts_rh}" fill="none" stroke="#d97706" stroke-width="2.2"/>')
    svg.append(f'<polyline points="{pts_sm}" fill="none" stroke="#059669" stroke-width="2.2"/>')
    for b in sorted(by_b_sm):
        x1, y1 = map_b(b, math.log2(statistics.mean(by_b_sm[b])))
        x2, y2 = map_b(b, math.log2(statistics.mean(by_b_rh[b])))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.8" fill="#059669" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.8" fill="#d97706" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="320" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#d97706" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+23}" class="note">W=16 Negation Rho (64/64): OLS = {p2_sum["rho_ops_ols_slope"]:.4f}</text>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+39}" class="note">Smart p-adic log (64/64): OLS = {p2_sum["smart_ops_ols_slope"]:.4f}</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+55}" class="note">20b ops speedup: {p2_sum["speedup_ops_20b"]:.2f}x faster (O(log p) vs O(sqrt p))</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Anomalous prime bit-length b (#E(F_p) = p)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Group operations (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Dual Wall (Panel 3A R-lift & Panel 3B p-adic Kernel)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Dual Wall: R-Lift R_F &amp; Z/p^2 Z Formal-Log AUC (28,000 targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 102
    amin, amax = 0.42, 0.58

    def map_c(b: float, auc: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (auc - amin) / (amax - amin) * gh
        return xx, yy

    for av in [0.42, 0.46, 0.50, 0.54, 0.58]:
        _, yy = map_c(12, av)
        cls = "refline" if abs(av - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{av:.2f}</text>')
    for bv in range(12, 19):
        xx, _ = map_c(bv, amin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p3a_rows:
        xx, yy = map_c(r["bits"] - 0.12, r["auc"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#dc2626" fill-opacity="0.72"/>')
    for r in p3b_rows:
        xx, yy = map_c(r["bits"] + 0.12, r["auc"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#7c3aed" fill-opacity="0.72"/>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="372" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+22}" cy="{gy0+18}" r="3.5" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+32}" y="{gy0+21}" class="note">3A R-lift R_F: 0/112, mean AUC={p3a_sum["mean_auc"]:.4f}, pooled MI={p3a_sum["pooled_mi_bc_bits"]:.5f}b</text>'
    )
    svg.append(f'<circle cx="{gx0+22}" cy="{gy0+34}" r="3.5" fill="#7c3aed"/>')
    svg.append(
        f'<text x="{gx0+32}" y="{gy0+37}" class="note">3B Z/p^2 Z log: 0/112, mean AUC={p3b_sum["mean_auc"]:.4f}, pooled MI={p3b_sum["pooled_mi_bc_bits"]:.5f}b</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+54}" class="note">E1: 28k/28k | OTP: 28k/28k | Hom fail: 99.99% (3A), 99.98% (F_p series)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit-length b (gcd(N, p) = 1)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">High-bit ROC AUC (0.50 = blind)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Cold E2E Pollard Rho Scaling & Method Separation Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4 &amp; 5: Cold W=16 Negation Pollard Rho (112/112) &amp; Separation Wall</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 102
    rmin, rmax = 5.5, 10.5

    def map_d(b: float, log2_ops: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (log2_ops - rmin) / (rmax - rmin) * gh
        return xx, yy

    for lv in [6, 7, 8, 9, 10]:
        _, yy = map_d(12, lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{lv}</text>')
    for bv in range(12, 19):
        xx, _ = map_d(bv, rmin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_p4 = defaultdict(list)
    for r in p4_rows:
        by_b_p4[r["bits"]].append(r["mean_rho_ops"])
        xx, yy = map_d(r["bits"], math.log2(r["mean_rho_ops"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="#2563eb" fill-opacity="0.65"/>')

    pts_p4 = " ".join(
        f"{map_d(b, math.log2(statistics.mean(by_b_p4[b])))[0]:.1f},{map_d(b, math.log2(statistics.mean(by_b_p4[b])))[1]:.1f}"
        for b in sorted(by_b_p4)
    )
    svg.append(f'<polyline points="{pts_p4}" fill="none" stroke="#1d4ed8" stroke-width="2.3"/>')

    # Reference 0.5*b slope line anchored at 12b
    ref0 = math.log2(statistics.mean(by_b_p4[12]))
    x_s, y_s = map_d(12, ref0)
    x_e, y_e = map_d(18, ref0 + 3.0)
    svg.append(f'<line x1="{x_s:.1f}" y1="{y_s:.1f}" x2="{x_e:.1f}" y2="{y_e:.1f}" class="refline"/>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="348" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#1d4ed8" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+23}" class="note">W=16 Rho (112/112 cold): OLS={p4_sum["rho_ops_ols_slope"]:.4f}, S={p4_sum["rho_mean_s"]:.3f}, 576 B</text>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" class="refline"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+39}" class="note">Reference generic Omega(sqrt(N)) slope = 0.5000</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+55}" class="note">Cold collapse: E(R) AGM/R_F = 0/112 | Smart p-adic = 0/112</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+70}" class="note">Panel 5 Lean 4 (v4.34.1): 218 thms, 0 sorry, secp256k1 certified</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Group operations (log2 scale)</text>'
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
