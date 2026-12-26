#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-coppersmith-howgrave-graham-ec/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-coppersmith-howgrave-graham-ec" / "results.json"
    d = json.loads(res_path.read_text())

    p1_rows = d["panel1_rows"]
    p1_sum = d["panel1_summary"]
    p2f_rows = d["panel2_factor_rows"]
    p2_sum = d["panel2_summary"]
    p3s_rows = d["panel3a_small_rows"]
    p3a_sum = d["panel3a_summary"]
    p3b_sum = d["panel3b_summary"]
    p4_sum = d["panel4_summary"]
    cold_rows = d["cold_curve_rows"]

    W, H = 1140, 780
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
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 103A: Coppersmith / Howgrave-Graham Small-Roots LLL Wall on Prime-Order E(F_p)</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        f'EXP-PCOP-001 | Positive Controls: 24/24 e=3 RSA + 24/24 Partial-Factor + 24/24 Biv | '
        f'Cold E(F_p): 16/16 P_DLP &lt; 2, 0/28 S_3 HG norm, B4 work OLS {p3a_sum["s3_b4_optimistic_rel_work_ols"]["slope"]:.3f} vs Rho {p4_sum["rho_ops30_ols"]["slope"]:.3f} | '
        '233 Lean 4 Theorems (0 sorry) [pcc:unverified]'
        '</text>'
    )

    # =========================================================================
    # Panel A (Top-Left): Positive Controls vs Cold S_3 Howgrave-Graham Norm Ratio
    # =========================================================================
    px, py, pw, ph = 24, 62, 536, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Howgrave-Graham Norm Ratio ||h||_2 / (M^m / sqrt(w)) (log10)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 82, ph - 88
    xmin, xmax = 11.0, 56.0
    ymin, ymax = -2.2, 4.4  # log10(norm_ratio)

    def tx_a(b: float) -> float:
        return gx0 + (b - xmin) / (xmax - xmin) * gw

    def ty_a(v: float) -> float:
        return gy0 + gh - (v - ymin) / (ymax - ymin) * gh

    for yv in [-2, -1, 0, 1, 2, 3, 4]:
        yy = ty_a(float(yv))
        cls = "grid" if yv != 0 else ""
        if yv == 0:
            svg.append(
                f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,3"/>'
            )
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')

    for xv in [12, 18, 24, 36, 44, 54]:
        xx = tx_a(float(xv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{gx0+gw-4}" y="{ty_a(0.0)-5:.1f}" text-anchor="end" class="note" style="fill:#dc2626;font-weight:700">HG Threshold = 1.0 (below = exact Z root)</text>'
    )

    # Plot Cold S_3 m=1 (9x9) at B=p^(1/3)
    for r in cold_rows:
        cx = tx_a(math.log2(r["p"]))
        cy = ty_a(math.log10(max(r["s3_m1_b3_ratio"], 1e-3)))
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="#dc2626" fill-opacity="0.78"/>')
    # Plot P1 e=3 RSA
    for r in p1_rows:
        cx = tx_a(math.log2(r["modulus_m"]))
        cy = ty_a(math.log10(max(r["hg_norm_ratio"], 1e-3)))
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="#2563eb" fill-opacity="0.82"/>')
    # Plot P2 Partial-Factor RSA
    for r in p2f_rows:
        cx = tx_a(math.log2(r["modulus_m"]))
        cy = ty_a(math.log10(max(r["hg_norm_ratio"], 1e-3)))
        svg.append(f'<rect x="{cx-2.6:.1f}" y="{cy-2.6:.1f}" width="5.2" height="5.2" fill="#059669" fill-opacity="0.82"/>')

    # Legend A
    lx, ly = gx0 + 145, gy0 + 14
    svg.append(f'<circle cx="{lx}" cy="{ly}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+8}" y="{ly+3}" class="note">Cold E(F_p) S_3 B=p^(1/3): 0/28 (&gt;395x above)</text>')
    svg.append(f'<circle cx="{lx}" cy="{ly+15}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{lx+8}" y="{ly+18}" class="note">RSA e=3 Coppersmith: 24/24 (max 0.197x)</text>')
    svg.append(f'<rect x="{lx-3}" y="{ly+27}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{lx+8}" y="{ly+33}" class="note">RSA Partial-Factor: 24/24 (max 0.132x)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Modulus / Prime Field Bit-Length log2(M or p)</text>')

    # =========================================================================
    # Panel B (Top-Right): Scaling Wall — S_3 Optimistic B4 Work vs Pollard Rho vs RSA LLL
    # =========================================================================
    px, py, pw, ph = 580, 62, 536, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p) Work Scaling: S_3 B=p^(1/4) (OLS {p3a_sum["s3_b4_optimistic_rel_work_ols"]["slope"]:.3f}) vs W=16 Rho ({p4_sum["rho_ops30_ols"]["slope"]:.3f})</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 82, ph - 88
    xmin_b, xmax_b = 11.5, 18.6
    ymin_b, ymax_b = 7.5, 27.5

    def tx_b(b: float) -> float:
        return gx0 + (b - xmin_b) / (xmax_b - xmin_b) * gw

    def ty_b(v: float) -> float:
        return gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh

    for yv in [8, 12, 16, 20, 24]:
        yy = ty_b(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx = tx_b(float(xv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group means per bit-length for clean trend lines
    by_b = defaultdict(list)
    for r in cold_rows:
        by_b[r["bits"]].append(r)

    s3_total_pts = []
    s3_trials_pts = []
    rho_pts = []
    for b in sorted(by_b):
        rs = by_b[b]
        mx = sum(math.log2(r["p"]) for r in rs) / len(rs)
        m_tot = sum(math.log2(r["s3_ops_ratio_vs_rho"] * r["rho_mean_ops30"]) for r in rs) / len(rs)
        m_tr = sum(math.log2(r["optimistic_rel_work_b4"]) for r in rs) / len(rs)
        m_rh = sum(math.log2(r["rho_mean_ops30"]) for r in rs) / len(rs)
        s3_total_pts.append((tx_b(mx), ty_b(m_tot)))
        s3_trials_pts.append((tx_b(mx), ty_b(m_tr)))
        rho_pts.append((tx_b(mx), ty_b(m_rh)))

    def polyline(pts, col, dash=""):
        d_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1"{da} points="{d_str}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}"/>')

    polyline(s3_total_pts, "#dc2626")
    polyline(rho_pts, "#059669")
    polyline(s3_trials_pts, "#d97706", "5,3")

    lx, ly = gx0 + 10, gy0 + 14
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#dc2626" stroke-width="2.1"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+3}" class="note">S_3 B=p^(1/4) Total Optimistic Ops (2,191x rho at 18b)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#059669" stroke-width="2.1"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+18}" class="note">W=16 Negation Pollard Rho ops30 (112/112, OLS {p4_sum["rho_ops30_ols"]["slope"]:.3f})</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+30}" x2="{lx+18}" y2="{ly+30}" stroke="#d97706" stroke-width="2.1" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+33}" class="note">Bare S_3 B=p^(1/4) Relation Trials |S|/p_split (OLS {p3a_sum["s3_b4_optimistic_rel_work_ols"]["slope"]:.3f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold Prime-Order Curve Field Size log2(p)</text>')

    # =========================================================================
    # Panel C (Bottom-Left): Univariate P_DLP Degree Wall + Panel 3B Cold Leakage Audit
    # =========================================================================
    px, py, pw, ph = 24, 414, 536, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Univariate P_DLP Collapse (16/16 &lt; 2) &amp; Cold LLL Leakage Null (5,600 Targets)</text>'
    )

    # Top sub-box: 16 small curves N^(1/d)
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, 108
    for yv in [1.0, 1.5, 2.0]:
        yy = gy0 + gh - (yv - 0.9) / (2.15 - 0.9) * gh
        if yv == 2.0:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,3"/>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+14}" text-anchor="end" class="note" style="fill:#dc2626;font-weight:700">Nontrivial Root Threshold X = 2 (0/16 reach 2)</text>'
    )
    pts_c = []
    for r in p3s_rows:
        cx = gx0 + (r["p"] - 95.0) / (460.0 - 95.0) * gw
        cy = gy0 + gh - (r["coppersmith_bound_n"] - 0.9) / (2.15 - 0.9) * gh
        pts_c.append((cx, cy))
    d_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_c)
    svg.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="1.8" points="{d_str}"/>')
    for x, y in pts_c:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#7c3aed"/>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="note">Exact P_DLP Coppersmith Bound N^(1/d) across 16 primes p in [101, 443] (max {p3a_sum["small_curves_max_coppersmith_bound_n"]:.4f} &lt; 2)</text>'
    )

    # Bottom sub-box: Panel 3B ROC AUC across 28 cold curves
    gy1, gh1 = py + 190, 108
    for yv in [0.35, 0.50, 0.65]:
        yy = gy1 + gh1 - (yv - 0.30) / (0.70 - 0.30) * gh1
        if yv == 0.50:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#0f766e" stroke-width="1.2" stroke-dasharray="4,3"/>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy1}" x2="{gx0}" y2="{gy1+gh1}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy1+gh1}" x2="{gx0+gw}" y2="{gy1+gh1}" class="axis"/>')
    for idx, r in enumerate(cold_rows):
        cx = gx0 + (idx + 0.5) / len(cold_rows) * gw
        cy = gy1 + gh1 - (r["lll_leak_auc"] - 0.30) / (0.70 - 0.30) * gh1
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="#0f766e" fill-opacity="0.82"/>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{gy1+gh1+16}" text-anchor="middle" class="note">'
        f'Cold S_3 LLL Norm Scalar Leakage AUC across 28 curves (mean {p3b_sum["mean_lll_auc"]:.4f}, MI_bc {p3b_sum["mean_lll_mi_bc"]:.4f} b, max |Z| {p3b_sum["max_lll_abs_z"]:.2f}, 0/28 sig)'
        '</text>'
    )

    # =========================================================================
    # Panel D (Bottom-Right): OLS Slope Comparison & Formal secp256k1 Bit-Gap Wall
    # =========================================================================
    px, py, pw, ph = 580, 414, 536, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. OLS Scaling Slopes &amp; Machine-Checked secp256k1 Bit-Security Wall</text>'
    )
    gx0, gy0, gw, gh = px + 178, py + 44, pw - 210, 152
    bars = [
        ("RSA Partial-Factor LLL (24/24)", p2_sum["factor_lll_ops_ols"]["slope"], "#059669"),
        ("RSA e=3 Coppersmith LLL (24/24)", p1_sum["lll_ops_ols"]["slope"], "#2563eb"),
        ("W=16 Negation Pollard Rho (112/112)", p4_sum["rho_ops30_ols"]["slope"], "#0f766e"),
        ("S_3 B=p^(1/4) Rel Work (Optimistic)", p3a_sum["s3_b4_optimistic_rel_work_ols"]["slope"], "#d97706"),
        ("Jochemsz-May S_3 Theory (p^(5/6))", 0.8333, "#dc2626"),
    ]
    max_s = 1.0
    for xv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx = gx0 + (xv / max_s) * gw
        if xv == 0.50:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#0f766e" stroke-width="1.2" stroke-dasharray="4,3"/>')
        else:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 19.0
    gap = gh / len(bars)
    for idx, (lbl, val, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, (val / max_s) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700">{val:.3f}</text>')

    # Formal Lean 4 summary box
    bx, by, bw_box, bh_box = px + 18, py + 220, pw - 36, 106
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw_box}" height="{bh_box}" fill="#f1f5f9" stroke="#94a3b8" rx="5"/>')
    svg.append(f'<text x="{bx+12}" y="{by+19}" class="lbl">Panel 5 Core Lean 4 Certification (233 Theorems, 0 sorry, [propext, Quot.sound])</text>')
    svg.append(f'<text x="{bx+12}" y="{by+37}" class="note">1. Constructive Howgrave-Graham + Cauchy-Schwarz: M^m | h(x0) &amp; w*||h||^2 &lt; M^(2m) =&gt; h(x0) = 0 in Z</text>')
    svg.append(f'<text x="{bx+12}" y="{by+53}" class="note">2. Univariate P_DLP Collapse: d &gt;= log2(N) =&gt; 2^d &gt;= N =&gt; NO integer X &gt;= 2 satisfies X^d &lt; N</text>')
    svg.append(f'<text x="{bx+12}" y="{by+69}" class="note">3. Bivariate S_3 Dichotomy: For ALL B in Nat, either B^4 &gt; p (HG fails) OR W^4 &gt;= p^3 (W &gt;= p^(3/4))</text>')
    svg.append(f'<text x="{bx+12}" y="{by+85}" class="note" style="font-weight:700;fill:#b91c1c">4. secp256k1: Optimistic B &lt;= 2^64 =&gt; W &gt;= 2^192 (+64b worse than rho); Jochemsz-May =&gt; W &gt; 2^213 (+85b)</text>')
    svg.append(f'<text x="{bx+12}" y="{by+100}" class="note">All empirical values tagged [pcc:unverified]; zero PCC-* claims minted.</text>')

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
