#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-galois-cohomology-twist/results.json.
"""
import json
import math
import statistics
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
        (repo_root / "benchmarks" / "20261225-prime-galois-cohomology-twist" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p4 = data["panel4_summary"]
    p1b_rows = data["panel1b_active_attack_rows"]
    p4_rows = data["panel4_rows"]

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
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 83D: Galois Cohomology Twist Classification, Active Smooth-Twist Attack &amp; Cold E(F_p) Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225 | P1: 36/36 H^1 laws &amp; 24/24 active PH (slope {p1["active_ph_ops30_ols"]["slope"]:.3f} vs rho {p1["matched_rho_ops30_ols"]["slope"]:.3f}) | '
        f'P2: 3,360/3,360 psi &amp; 12/12 Lang | P3-4: 56/56 coprime, 28k targets, 336 rho solves | P5: 164 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1B Active x-Only Smooth-Twist PH vs Matched W=16 <-1>-Rho (12b..22b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Active x-Only Smooth-Twist PH vs Matched W=16 &lt;-1&gt;-Rho</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 40, pw - 84, ph - 86
    xmin, xmax = 11.5, 22.5
    ymin, ymax = 10.0, 18.5

    def tx_a(v):
        return gx0 + (v - xmin) / (xmax - xmin) * gw

    def ty_a(v):
        return gy0 + gh - (v - ymin) / (ymax - ymin) * gh

    for yv in [10, 12, 14, 16, 18]:
        yy = ty_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx = tx_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Scatter + mean lines by bits
    by_b = {}
    for r in p1b_rows:
        by_b.setdefault(r["bits"], []).append(r)
        ln = math.log2(r["n"])
        svg.append(f'<circle cx="{tx_a(ln):.1f}" cy="{ty_a(math.log2(r["ph_ops30"])):.1f}" r="3.2" fill="#059669" fill-opacity="0.72"/>')
        svg.append(f'<circle cx="{tx_a(ln):.1f}" cy="{ty_a(math.log2(r["rho_mean_ops30"])):.1f}" r="3.2" fill="#dc2626" fill-opacity="0.72"/>')

    ph_pts = [(tx_a(b), ty_a(math.log2(statistics.mean(r["ph_ops30"] for r in by_b[b])))) for b in sorted(by_b)]
    rho_pts = [(tx_a(b), ty_a(math.log2(statistics.mean(r["rho_mean_ops30"] for r in by_b[b])))) for b in sorted(by_b)]
    poly_path(ph_pts, "#059669", "2.3")
    poly_path(rho_pts, "#dc2626", "2.3")

    # Legend
    lx, ly = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="256" height="52" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+15}" x2="{lx+26}" y2="{ly+15}" stroke="#dc2626" stroke-width="2.3"/>')
    svg.append(f'<text x="{lx+32}" y="{ly+18}" class="note">Matched W=16 &lt;-1&gt;-Rho (OLS {p1["matched_rho_ops30_ols"]["slope"]:.3f})</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+32}" x2="{lx+26}" y2="{ly+32}" stroke="#059669" stroke-width="2.3"/>')
    svg.append(f'<text x="{lx+32}" y="{ly+35}" class="note">Active x-Only Smooth-Twist PH (OLS {p1["active_ph_ops30_ols"]["slope"]:.3f})</text>')
    svg.append(f'<text x="{lx+8}" y="{ly+47}" class="note" style="font-weight:600;fill:#047857">22b speedup: {p1["mean_22b_ops30_speedup"]:.1f}x ops30 (24/24 verified)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve size log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Exact ops30 (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 4 Head-to-Head Solvers on 12b..18b (Cohort S vs H + psi-Lift)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold Cohort Parity (S vs H) &amp; psi-Lifted F_p2 Overhead (12b..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 40, pw - 84, ph - 86
    xmin, xmax = 11.6, 18.4
    ymin, ymax = 10.5, 16.5

    def tx_b(v):
        return gx0 + (v - xmin) / (xmax - xmin) * gw

    def ty_b(v):
        return gy0 + gh - (v - ymin) / (ymax - ymin) * gh

    for yv in [11, 12, 13, 14, 15, 16]:
        yy = ty_b(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx = tx_b(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b4 = {}
    for r in p4_rows:
        by_b4.setdefault(r["bits"], []).append(r)

    bs = sorted(by_b4)
    series = [
        ("active_ops30", "#059669", "", f'Active x-Only PH (OLS {p4["active_ph_ops30_ols"]["slope"]:.3f})'),
        ("cold_s_ops30", "#2563eb", "", f'Cold Rho Cohort S (OLS {p4["cold_rho_s_ops30_ols"]["slope"]:.3f})'),
        ("cold_h_ops30", "#d97706", "5,3", f'Cold Rho Cohort H (OLS {p4["cold_rho_h_ops30_ols"]["slope"]:.3f})'),
        ("lift_fp2_ops30", "#7c3aed", "", f'psi-Lift F_p2 Rho ({p4["twist_lift_ops30_ratio"]:.2f}x ops30)'),
    ]
    for key, col, dash, _ in series:
        pts = [(tx_b(b), ty_b(math.log2(statistics.mean(r[key] for r in by_b4[b])))) for b in bs]
        poly_path(pts, col, "2.2", dash)
        for cx, cy in pts:
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.0" fill="{col}"/>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="248" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, dash, label) in enumerate(series):
        yy = ly + 15 + idx * 15
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy}" x2="{lx+26}" y2="{yy}" stroke="{col}" stroke-width="2.2"{da}/>')
        svg.append(f'<text x="{lx+32}" y="{yy+3}" class="note">{esc(label)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order cohort bit-length (28 S + 28 H curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Mean ops30 per solve (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 Cold Twist-Observable Leakage Audit (28,000 Cold Targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Twist-Observable Audit (28,000 Targets) &amp; m=2 S_3 Density</text>'
    )
    gx0, gy0, gw, gh = px + 155, py + 44, pw - 185, ph - 102
    auc_min, auc_max = 0.48, 0.52

    def tx_c(v):
        return gx0 + (v - auc_min) / (auc_max - auc_min) * gw

    # Band [0.493, 0.507]
    bx1, bx2 = tx_c(0.493), tx_c(0.507)
    svg.append(f'<rect x="{bx1:.1f}" y="{gy0}" width="{bx2-bx1:.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.65"/>')
    for xv in [0.48, 0.49, 0.50, 0.51, 0.52]:
        xx = tx_c(xv)
        cls = "axis" if abs(xv - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    obs_rows = [
        ("S: Twist RHS Leg.", p3["cohort_s"]["auc_twist_curve_leg"], p3["cohort_s"]["mi_bc_twist_curve_leg"], "#2563eb"),
        ("S: Twist x Smooth", p3["cohort_s"]["auc_twist_x_smooth"], p3["cohort_s"]["mi_bc_twist_x_smooth"], "#2563eb"),
        ("S: psi(Q) F_p2 Norm", p3["cohort_s"]["auc_psi_fp2_norm"], p3["cohort_s"]["mi_bc_psi_fp2_norm"], "#2563eb"),
        ("H: Twist RHS Leg.", p3["cohort_h"]["auc_twist_curve_leg"], p3["cohort_h"]["mi_bc_twist_curve_leg"], "#d97706"),
        ("H: Twist x Smooth", p3["cohort_h"]["auc_twist_x_smooth"], p3["cohort_h"]["mi_bc_twist_x_smooth"], "#d97706"),
        ("H: psi(Q) F_p2 Norm", p3["cohort_h"]["auc_psi_fp2_norm"], p3["cohort_h"]["mi_bc_psi_fp2_norm"], "#d97706"),
    ]
    step_y = gh / len(obs_rows)
    for i, (lbl, auc, mi, col) in enumerate(obs_rows):
        yy = gy0 + (i + 0.5) * step_y
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        x0 = tx_c(0.50)
        x1 = tx_c(auc)
        svg.append(f'<line x1="{x0:.1f}" y1="{yy:.1f}" x2="{x1:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="3.0"/>')
        svg.append(f'<circle cx="{x1:.1f}" cy="{yy:.1f}" r="4.2" fill="{col}"/>')
        svg.append(
            f'<text x="{gx0+gw-4:.1f}" y="{yy+3:.1f}" text-anchor="end" class="tick">AUC={auc:.4f}, MI={mi:.5f}</text>'
        )

    svg.append(
        f'<text x="{px+16}" y="{py+ph-28}" class="note" style="font-weight:600">'
        f'm=2 S_3 Density: Cohort S = {p3["cohort_s"]["s3_density"]:.4f} ({p3["cohort_s"]["s3_hits_verified"]} hits) vs '
        f'Cohort H = {p3["cohort_h"]["s3_density"]:.4f} ({p3["cohort_h"]["s3_hits_verified"]} hits) | Ratio = {p3["s3_density_ratio_s_over_h"]:.4f}</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">ROC AUC vs secret scalar half-bit (green = [0.493, 0.507] null band)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Architectural Summary Bars (Exact Ratios & Formal Guarantees)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Twist-Lift Parity vs Overhead &amp; Algebraic Wall Summary</text>'
    )
    gx0, gy0, gw, gh = px + 178, py + 48, pw - 245, ph - 140
    max_x = 6.5

    def tx_d(v):
        return gx0 + (v / max_x) * gw

    for xv in [0, 1, 2, 3, 4, 5, 6]:
        xx = tx_d(xv)
        cls = "axis" if xv == 1 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars = [
        ("Cold S / H Rho ec_ops", p4["cohort_s_over_h_ec_ratio"], f'{p4["cohort_s_over_h_ec_ratio"]:.3f}x (Z={p4["cohort_s_vs_h_welch_z"]:+.2f})', "#2563eb"),
        ("Cohort S / H S_3 Density", p3["s3_density_ratio_s_over_h"], f'{p3["s3_density_ratio_s_over_h"]:.4f}x', "#0891b2"),
        ("psi-Lift / F_p ec_ops", p4["twist_lift_ec_ops_ratio"], f'{p4["twist_lift_ec_ops_ratio"]:.4f}x (112/112)', "#059669"),
        ("psi-Lift / F_p ops30", p4["twist_lift_ops30_ratio"], f'{p4["twist_lift_ops30_ratio"]:.3f}x', "#7c3aed"),
        ("psi-Lift / F_p fmul", p4["twist_lift_fmul_ratio"], f'{p4["twist_lift_fmul_ratio"]:.3f}x (F_p2 cost)', "#dc2626"),
    ]
    bh = 22.0
    gap = gh / len(bars)
    for idx, (lbl, val, txt, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, (val / max_x) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{esc(txt)}</text>')

    # Box of exact algebraic & Lean 4 invariants
    by_box = gy0 + gh + 26
    svg.append(f'<rect x="{px+16}" y="{by_box}" width="{pw-32}" height="52" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{px+24}" y="{by_box+17}" class="note" style="font-weight:700">Machine-Checked &amp; Exhaustive Structural Wall [pcc:unverified]:</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{by_box+31}" class="note">'
        f'• H^1 laws: 36/36 Generic, 36/36 Quartic (j=1728), 36/36 Sextic (j=0) | Coprime gcd(N,#E^d)=1: 56/56</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{by_box+44}" class="note">'
        f'• psi(E(F_p)) cap E^d(F_p) = {{O}}: 3,360/3,360 | Lang exact seq: 12/12 ({p2["lang_total_fp2_points_audited"]:,} pts) | Lean 4: 164 thms, 0 sorry</text>'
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
