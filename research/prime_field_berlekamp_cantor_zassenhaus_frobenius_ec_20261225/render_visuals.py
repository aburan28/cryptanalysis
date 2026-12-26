#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-berlekamp-cantor-zassenhaus-frobenius-ec/results.json.
"""
import json
import math
import statistics
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-berlekamp-cantor-zassenhaus-frobenius-ec"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1a_sum = data["panel1a_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3b_rows = data["panel3b_rows"]
    p3b_sum = data["panel3b_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="27" class="title">Wave 100A: Berlekamp Frobenius Kernel &amp; Cantor-Zassenhaus F_p[x] Factorization vs Prime-Order E(F_p) ECDLP</text>',
        '<text x="22" y="44" class="subtitle">EXP-PBCZ-001 | P1: 48/48 Berlekamp/CZ + 72/72 Schoof psi_ell | P2: 96/96 small-k F_k | P3: 144/144 deg=k^2, 4558/4558 pi(P)=P, 112k/112k cold deg=1 | P4: 112/112 rho | P5: 171 Lean 4 thms [pcc:unverified]</text>',
    ]

    panels = [
        (20, 56, 530, 336),
        (570, 56, 530, 336),
        (20, 408, 530, 342),
        (570, 408, 530, 342),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Positive Controls (Small-k F_k & Berlekamp/CZ) vs W=16 Rho (12..20b)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Controls: Flat O(k^4 log p) F_k &amp; CZ vs Rho (12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 82, ph - 88
    xmin, xmax = 11.4, 20.6
    ymin, ymax = 8.5, 19.5

    def map_a(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [10, 12, 14, 16, 18]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    for fit, col, dash in [
        (p2_sum["ols_k3_ops_logp"], "#059669", ""),
        (p2_sum["ols_k5_ops_logp"], "#0284c7", ""),
        (p2_sum["ols_k7_ops_logp"], "#7c3aed", ""),
        (p1a_sum["ols_d16_ops_logp"], "#d97706", "5,3"),
        (p2_sum["ols_rho_ops_logp"], "#dc2626", "5,3"),
    ]:
        p_s = map_a(11.8, fit["intercept"] + fit["slope"] * 11.8)
        p_e = map_a(20.2, fit["intercept"] + fit["slope"] * 20.2)
        poly_path([p_s, p_e], col, "1.8", dash)

    for r in p2_rows:
        lp = math.log2(r["p"])
        lo = math.log2(max(1, r["ops30"]))
        if r["k"] == 3:
            xx, yy = map_a(lp, lo)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="#059669"/>')
        elif r["k"] == 5:
            xx, yy = map_a(lp, lo)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="#0284c7"/>')
            rx, ry = map_a(lp, math.log2(max(1, r["rho_ops30"])))
            svg.append(f'<rect x="{rx-2.5:.1f}" y="{ry-2.5:.1f}" width="5" height="5" fill="#dc2626"/>')
        elif r["k"] == 7:
            xx, yy = map_a(lp, lo)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.5" fill="#7c3aed"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field bit-length log2(p)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Work (ops30, log2)</text>')
    leg_a = [
        ("#059669", f"F_3 (deg 9): slope {p2_sum['ols_k3_ops_logp']['slope']:.3f}"),
        ("#0284c7", f"F_5 (deg 25): slope {p2_sum['ols_k5_ops_logp']['slope']:.3f}"),
        ("#7c3aed", f"F_7 (deg 49): slope {p2_sum['ols_k7_ops_logp']['slope']:.3f}"),
        ("#d97706", f"CZ d=16: slope {p1a_sum['ols_d16_ops_logp']['slope']:.3f}"),
        ("#dc2626", f"W=16 rho: slope {p2_sum['ols_rho_ops_logp']['slope']:.3f}"),
    ]
    for i, (col, txt) in enumerate(leg_a):
        lx, ly = gx0 + 10, gy0 + 13 + i * 13
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+18}" y="{ly}" class="note">{txt}</text>')

    # =========================================================================
    # PANEL B: Division-Polynomial Degree Explosion deg(phi_k)=k^2 & secp256k1 Gap
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Division-Polynomial Degree Wall: deg(phi_k) = k^2 vs Schoof</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 38, pw - 84, ph - 88
    xmin, xmax = 0.0, 260.0
    ymin, ymax = 0.0, 540.0

    def map_b(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 100, 200, 300, 400, 500]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [0, 64, 128, 192, 256]:
        xx, _ = map_b(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Curves: deg(phi_k) = 2*log2(k), Pollard rho = 0.5*log2(N), Schoof max deg <= 2*log2(L) ~ 14b at 256b
    poly_path([map_b(x, 2 * x) for x in range(1, 257, 8)], "#dc2626", "2.2")
    poly_path([map_b(x, 0.5 * x) for x in range(1, 257, 8)], "#0284c7", "2.0", "5,3")
    poly_path([map_b(x, 2 * math.log2(max(3.0, 0.7 * x))) for x in range(8, 257, 8)], "#059669", "2.2")

    # Key annotated milestones
    milestones = [
        (3.32, 6.64, "#7c3aed", "P3A: k=2..10 (144/144 exact, 0 drops)"),
        (128.0, 256.0, "#dc2626", "k=2^128 -> deg 2^256"),
        (256.0, 512.0, "#991b1b", "secp256k1 N -> deg > 2^510"),
        (256.0, 14.0, "#059669", "Schoof ell<=179: deg 16,020 (<2^14)"),
    ]
    for mx, my, col, _ in milestones:
        xx, yy = map_b(mx, my)
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}"/>')

    # Direct labels
    x1, y1 = map_b(145, 340)
    svg.append(f'<text x="{x1:.1f}" y="{y1:.1f}" class="note" fill="#dc2626">deg(phi_k) = k^2 (2*log2 k)</text>')
    x2, y2 = map_b(150, 140)
    svg.append(f'<text x="{x2:.1f}" y="{y2:.1f}" class="note" fill="#0284c7">Pollard rho: O(N^(1/2))</text>')
    x3, y3 = map_b(90, 32)
    svg.append(f'<text x="{x3:.1f}" y="{y3:.1f}" class="note" fill="#059669">Schoof/SEA psi_ell: deg &lt;= 16,020 at 256b</text>')
    x4, y4 = map_b(10, 470)
    svg.append(f'<text x="{x4:.1f}" y="{y4:.1f}" class="note">P3A Frobenius Wall: 4,558/4,558 affine E(F_p) pts</text>')
    svg.append(f'<text x="{x4:.1f}" y="{y4+13:.1f}" class="note">obey pi(P) = (x^p, y^p) = P (16/16 curves, 0 drops)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar / Curve Bit-Length (bits)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Degree / Complexity (log2)</text>')

    # =========================================================================
    # PANEL C: Panel 3B Cold Independence Wall (28 Curves, 28,000 Targets, 112k Probes)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Cold F_ell / psi_ell Independence Wall (28 Curves, 112k Probes)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 82, ph - 88
    xmin, xmax = 0.0, 29.0
    ymin, ymax = 0.45, 0.55

    def map_c(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0.46, 0.48, 0.50, 0.52, 0.54]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    _, y50 = map_c(0, 0.50)
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="4,3"/>')
    # +/- 2 sigma band for n=1000 AUC (~0.0182)
    _, y_hi = map_c(0, 0.5182)
    _, y_lo = map_c(0, 0.4818)
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo-y_hi:.1f}" fill="#0284c7" fill-opacity="0.10"/>')

    for xv in [1, 7, 14, 21, 28]:
        xx, _ = map_c(xv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">C{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p3b_rows:
        xx, yy = map_c(r["curve_idx"] + 1, r["mean_auc_psi_lsb"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#0284c7" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(
        f'<text x="{gx0+10}" y="{gy0+15}" class="note">deg(gcd(F_ell, x^p - x)) == 1: {p3b_sum["deg1_exact"]:,}/{p3b_sum["total_probes"]:,} (100.0%)</text>'
    )
    svg.append(
        f'<text x="{gx0+10}" y="{gy0+28}" class="note">Mean AUC(psi_ell, LSB(k)) = {p3b_sum["mean_auc_psi_lsb"]:.4f} | AUC(root) = {p3b_sum["mean_auc_root_lsb"]:.4f}</text>'
    )
    svg.append(
        f'<text x="{gx0+10}" y="{gy0+gh-18}" class="note">Mean MI_bc(Leg, k mod ell) = {p3b_sum["mean_mi_bc_leg_kmod_bits"]:.5f} b | Cold solves: {p3b_sum["cold_solves"]}/28</text>'
    )
    svg.append(
        f'<text x="{gx0+10}" y="{gy0+gh-5}" class="note">Median curve max|Z| = {statistics.median(r["max_abs_z"] for r in p3b_rows):.2f} (1/448 tail = {p3b_sum["global_max_abs_z"]:.2f}, p_bonf=0.021)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold Prime-Order Curves C1..C28 (12..18b, 1,000 targets each)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Mean ROC AUC (psi_ell -&gt; LSB k)</text>')

    # =========================================================================
    # PANEL D: Panel 4 Head-to-Head E2E Scaling (12..18b)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. E2E Cold Benchmarks: W=16 Rho vs Seq k-Scan &amp; Poly Degree</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 82, ph - 88
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 10.0, 48.0

    def map_d(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [12, 20, 28, 36, 44]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for fit, col, dash in [
        (p4_sum["ols_rho_ops_logn"], "#059669", ""),
        (p4_sum["ols_seq_k_ops_logn"], "#d97706", ""),
        (p4_sum["ols_seq_poly_deg_logn"], "#dc2626", ""),
        (p4_sum["ols_cz_d16_control_logp"], "#64748b", "4,3"),
    ]:
        p_s = map_d(11.7, fit["intercept"] + fit["slope"] * 11.7)
        p_e = map_d(18.3, fit["intercept"] + fit["slope"] * 18.3)
        poly_path([p_s, p_e], col, "1.9", dash)

    for r in p4_rows:
        ln = math.log2(r["order"])
        xr, yr = map_d(ln, math.log2(max(1.0, r["rho_mean_ops30"])))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="2.7" fill="#059669"/>')
        xs, ys = map_d(ln, math.log2(max(1.0, r["seq_ops30"])))
        svg.append(f'<rect x="{xs-2.3:.1f}" y="{ys-2.3:.1f}" width="4.6" height="4.6" fill="#d97706"/>')
        xp, yp = map_d(ln, math.log2(max(1.0, r["seq_poly_deg_sum"])))
        svg.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="2.5" fill="#dc2626"/>')

    leg_d = [
        ("#dc2626", f"Full F_m poly deg sum: slope {p4_sum['ols_seq_poly_deg_logn']['slope']:.2f} (O(N^3))"),
        ("#d97706", f"Live scalar k-scan: slope {p4_sum['ols_seq_k_ops_logn']['slope']:.2f} ({p4_sum['ratio_18b_seq_over_rho_ops']:.1f}x rho @18b)"),
        ("#059669", f"W=16 neg rho (112/112, 512 B): slope {p4_sum['ols_rho_ops_logn']['slope']:.3f}"),
        ("#64748b", f"CZ deg-16 control (non-ECDLP): slope {p4_sum['ols_cz_d16_control_logp']['slope']:.3f}"),
    ]
    for i, (col, txt) in enumerate(leg_d):
        lx, ly = gx0 + 8, gy0 + 13 + i * 13
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+18}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Group Order log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Work / Cumulative Degree (log2)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
