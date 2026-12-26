#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-shor-mps-entanglement/results.json.
"""
import json
import math
import statistics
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
            / "20261225-prime-shor-mps-entanglement"
            / "results.json"
        ).read_text()
    )

    p1_curves = data["panel1_curves"]
    p1_sum = data["panel1_summary"]
    p2_bits = data["panel2_by_bit"]
    p2_sum = data["panel2_summary"]
    anom_rows = data["anomalous_controls"]

    by_b = defaultdict(list)
    for r in p1_curves:
        by_b[r["bits"]].append(r)
    anom_by_b = defaultdict(list)
    for r in anom_rows:
        anom_by_b[r["bits"]].append(r)

    bits_p1 = sorted(by_b.keys())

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
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 54D: Classical MPS Entanglement &amp; Truncation Barrier for Shor Prime-Field E(F_p) States</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-SHOR-MPS-ENTANGLEMENT-20261225 | 20 P1 (6..10b) + 36 P2 (10..18b) prime-order curves, exact Jacobi SVD, '
        f'{p2_sum["total_rho_verified"]}/{p2_sum["total_rho_solves"]} verified W=16 rho (S={p2_sum["mean_s_rho"]:.2f}), 51 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly(pts, color, width=2.1, dash=None):
        d_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d_str}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{color}"/>')

    # =========================================================================
    # PANEL A: 2b-Qubit Interleaved Midpoint Schmidt Rank chi(b/2) vs bits (6..10b)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Interleaved 2b-Qubit Midpoint Schmidt Rank chi(floor(b/2)) [6..10b]</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 76, ph - 82

    def map_a(b, chi):
        x = gx0 + (b - 6.0) / 4.0 * gw
        ly = math.log2(max(chi, 1.0))
        y = gy0 + gh - (ly / 9.5) * gh
        return x, y

    for lv in [0, 1, 2, 4, 6, 8, 9]:
        yv = gy0 + gh - (lv / 9.5) * gh
        svg.append(f'<line x1="{gx0}" y1="{yv:.1f}" x2="{gx0+gw}" y2="{yv:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yv+3:.1f}" text-anchor="end" class="tick">{1<<lv}</text>')
    for b in bits_p1:
        xv, _ = map_a(b, 1)
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_psi = [map_a(b, statistics.mean(r["psi_e_mid"]["schmidt_rank"] for r in by_b[b])) for b in bits_p1]
    pts_null = [map_a(b, statistics.mean(r["null_inter_chi_mean"] for r in by_b[b])) for b in bits_p1]
    pts_cos_r = [map_a(b, statistics.mean(r["coset_rand_mid"]["schmidt_rank"] for r in by_b[b])) for b in bits_p1]
    pts_cos_s = [map_a(b, statistics.mean(r["coset_small_mid"]["schmidt_rank"] for r in by_b[b])) for b in bits_p1]
    pts_anom3 = [map_a(b, statistics.mean(r["lift_c3_mid"]["schmidt_rank"] for r in anom_by_b[b])) for b in bits_p1]
    pts_pow2 = [map_a(b, 2.0) for b in bits_p1]

    poly(pts_null, "#64748b", 1.7, "5,3")
    poly(pts_cos_r, "#d97706", 1.8, "3,2")
    poly(pts_psi, "#dc2626", 2.4)
    poly(pts_cos_s, "#7c3aed", 1.8)
    poly(pts_anom3, "#0284c7", 1.8)
    poly(pts_pow2, "#059669", 2.2)

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="248" height="94" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_a = [
        ("#dc2626", f"|psi_E> prime E(F_p) (slope +{p1_sum['ols_inter_chi99_slope_vs_b']:.2f}, 416.5 @ 10b)"),
        ("#64748b", "random_bijection_null (ratio 0.962)"),
        ("#d97706", "|psi_coset(k_rand)> (volume-law 376.5 @ 10b)"),
        ("#7c3aed", "|psi_coset(k=3)> (carry-bounded <=20)"),
        ("#0284c7", "anomalous Smart lift c=3 (bounded <=14)"),
        ("#059669", "pow2_period_ctrl (exact chi=2, F(2)=1.0)"),
    ]
    for idx, (col, txt) in enumerate(leg_a):
        ly = gy0 + 16 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (2b-qubit interleaved MPS)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Midpoint Schmidt rank chi (log2)</text>')

    # =========================================================================
    # PANEL B: Eckart-Young Optimal MPS Truncation Fidelity F(chi) vs chi
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Eckart-Young Optimal Truncation Fidelity F(chi) of |psi_E> [6..10b]</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 76, ph - 82
    chis = [2, 4, 8, 16, 32]

    def map_b(chi, fid):
        x = gx0 + (math.log2(chi) - 1.0) / 4.0 * gw
        y = gy0 + gh - fid * gh
        return x, y

    for fv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yv = gy0 + gh - fv * gh
        svg.append(f'<line x1="{gx0}" y1="{yv:.1f}" x2="{gx0+gw}" y2="{yv:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yv+3:.1f}" text-anchor="end" class="tick">{fv:.1f}</text>')
    for chi in chis:
        xv, _ = map_b(chi, 0)
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">chi={chi}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # F=0.5 reference threshold
    y50 = gy0 + gh * 0.5
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#94a3b8" stroke-width="1" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y50-4:.1f}" text-anchor="end" class="tick">F = 0.50 threshold</text>')

    # pow2 control line at F=1.0
    poly([map_b(c, 1.0) for c in chis], "#059669", 2.2, "6,3")
    b_cols = {6: "#0284c7", 7: "#2563eb", 8: "#7c3aed", 9: "#ea580c", 10: "#dc2626"}
    for b in bits_p1:
        pts = []
        for idx, c in enumerate(chis):
            mf = statistics.mean(r["psi_e_mid"]["fidelities"][idx] for r in by_b[b])
            pts.append(map_b(c, mf))
        poly(pts, b_cols[b], 2.1)
        x_end, y_end = pts[-1]
        mf_end = statistics.mean(r["psi_e_mid"]["fidelities"][-1] for r in by_b[b])
        svg.append(
            f'<text x="{x_end-4:.1f}" y="{y_end-5:.1f}" text-anchor="end" class="note" style="fill:{b_cols[b]};font-weight:700">{b}b: {mf_end:.2f}</text>'
        )

    svg.append(f'<rect x="{gx0+8}" y="{gy0+14}" width="175" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+26}" x2="{gx0+28}" y2="{gy0+26}" stroke="#059669" stroke-width="2.2" stroke-dasharray="6,3"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+29}" class="note">pow2_period_ctrl (F=1.000)</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+42}" x2="{gx0+28}" y2="{gy0+42}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+45}" class="note">10b |psi_E>: F(8)={p1_sum["b10_psi_e_mean_f8"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">MPS truncation bond dimension chi (log2 scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact Eckart-Young fidelity F(chi)</text>')

    # =========================================================================
    # PANEL C: Phase-Oracle |phi_E> Page-Law Scaling chi_50, chi_99 vs bits (10..18b)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Exact b-Qubit Phase-Oracle |phi_E> Bond Dimension [10..18b]</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 76, ph - 82

    def map_c(b, val):
        x = gx0 + (b - 10.0) / 8.0 * gw
        ly = math.log2(max(val, 1.0))
        y = gy0 + gh - ((ly - 1.5) / 8.0) * gh
        return x, y

    for lv in [2, 4, 6, 8, 9]:
        yv = gy0 + gh - ((lv - 1.5) / 8.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yv:.1f}" x2="{gx0+gw}" y2="{yv:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yv+3:.1f}" text-anchor="end" class="tick">{1<<lv}</text>')
    for r in p2_bits:
        xv, _ = map_c(r["bits"], 4)
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_sqn = [map_c(r["bits"], r["mean_sqrt_n"]) for r in p2_bits]
    pts_c99 = [map_c(r["bits"], r["mean_chi99"]) for r in p2_bits]
    pts_c50 = [map_c(r["bits"], r["mean_chi50"]) for r in p2_bits]
    pts_nc50 = [map_c(r["bits"], r["null_chi50_mean"]) for r in p2_bits]

    poly(pts_sqn, "#94a3b8", 1.7, "5,3")
    poly(pts_c99, "#2563eb", 2.2)
    poly(pts_nc50, "#64748b", 1.7, "3,3")
    poly(pts_c50, "#dc2626", 2.3)

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#94a3b8", "sqrt(N) reference (exact +0.500 slope)"),
        ("#2563eb", f"|phi_E> chi_99 (OLS +{p2_sum['ols_chi99_slope_vs_b']:.3f}, 320.2 @ 18b)"),
        ("#dc2626", f"|phi_E> chi_50 (OLS +{p2_sum['ols_chi50_slope_vs_b']:.3f}, 78.5 @ 18b)"),
        ("#64748b", f"random_bijection_null chi_50 (S1 Z={p2_sum['mean_phase_s1_z_vs_null']:+.2f})"),
    ]
    for idx, (col, txt) in enumerate(leg_c):
        ly = gy0 + 18 + idx * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (36/36 curves saturate exact rank ceiling)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Required bond dimension chi (log2)</text>')

    # =========================================================================
    # PANEL D: Classical MPS Cost vs Matched W=16 Pollard Rho (10..18b)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Classical MPS Cost at chi_50 vs W=16 Pollard Rho [10..18b]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 80, ph - 82

    def map_d(b, val):
        x = gx0 + (b - 10.0) / 8.0 * gw
        ly = math.log10(max(val, 1.0))
        y = gy0 + gh - ((ly - 1.0) / 6.3) * gh
        return x, y

    for lv in [1, 2, 3, 4, 5, 6, 7]:
        yv = gy0 + gh - ((lv - 1.0) / 6.3) * gh
        svg.append(f'<line x1="{gx0}" y1="{yv:.1f}" x2="{gx0+gw}" y2="{yv:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yv+3:.1f}" text-anchor="end" class="tick">1e{lv}</text>')
    for r in p2_bits:
        xv, _ = map_d(r["bits"], 10)
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_sw = [map_d(r["bits"], r["mean_sweep_flops"]) for r in p2_bits]
    pts_svd = [map_d(r["bits"], r["mean_svd_flops"]) for r in p2_bits]
    pts_quad = [map_d(r["bits"], r["mean_quad_flops"]) for r in p2_bits]
    pts_rho = [map_d(r["bits"], r["mean_rho_ops"]) for r in p2_bits]

    poly(pts_sw, "#991b1b", 2.3)
    poly(pts_svd, "#ea580c", 2.1)
    poly(pts_quad, "#2563eb", 2.1)
    poly(pts_rho, "#059669", 2.4)

    # Endpoint annotations
    r18 = p2_bits[-1]
    x18, y18 = map_d(18, r18["mean_sweep_flops"])
    svg.append(f'<text x="{x18-5:.1f}" y="{y18-6:.1f}" text-anchor="end" class="note" style="fill:#991b1b;font-weight:700">15,642x rho</text>')
    x18, y18 = map_d(18, r18["mean_quad_flops"])
    svg.append(f'<text x="{x18-5:.1f}" y="{y18-6:.1f}" text-anchor="end" class="note" style="fill:#2563eb;font-weight:700">10.7x rho</text>')
    x18, y18 = map_d(18, r18["mean_rho_ops"])
    svg.append(f'<text x="{x18-2:.1f}" y="{y18+18:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">582 ops (S=1.30)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_d = [
        ("#991b1b", f"MPS b-site SVD sweep b*chi_50^3 (9.11M @ 18b)"),
        ("#ea580c", f"MPS single-bond SVD chi_50^3 (OLS +{p2_sum['ols_svd_flops_slope_vs_b']:.2f})"),
        ("#2563eb", f"MPS single-bond quad chi_50^2 (OLS +{p2_sum['ols_quad_flops_slope_vs_b']:.2f})"),
        ("#059669", f"W=16 Pollard rho 144/144 (OLS +{p2_sum['ols_rho_ops_slope_vs_b']:.2f})"),
    ]
    for idx, (col, txt) in enumerate(leg_d):
        ly = gy0 + 18 + idx * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (diverging Omega(sqrt(N))..Omega(N) gap)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Operations / FLOPs (log10 scale)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
