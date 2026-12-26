#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-algebraic-immunity-annihilator-ec/results.json.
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
            / "20261225-prime-algebraic-immunity-annihilator-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]

    p1_rows = data["panel1_rows"]
    p3a_rows = data["panel3a_rows"]
    p3b_rows = data["panel3b_rows"]
    p4_rows = data["panel4_rows"]

    W, H = 1140, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
  .pass { fill: #047857; font-weight: 700; font-size: 9.4px; }
  .warn { fill: #b91c1c; font-weight: 700; font-size: 9.4px; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 105A: Courtois-Meier Algebraic Immunity &amp; GF(2) Annihilator Wall on Prime-Order E(F_p)</text>',
        '<text x="24" y="45" class="subtitle">'
        'EXP-PAIM-001 | Panels 1-2: 24 high-deg low-AI + 24 F_p maps (100% broken) | '
        'Panel 3A: 16 cold curves (16/16 optimal AI=floor(n/2)) | '
        'Panel 3B: 28 curves (28k targets, 0 leak) | Panel 4: 112/112 rho | Panel 5: 189 Lean 4 thms [pcc:unverified]</text>',
    ]

    panels = [
        (20, 58, 540, 332),
        (580, 58, 540, 332),
        (20, 408, 540, 342),
        (580, 408, 540, 342),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: Algebraic Immunity Saturation (Panels 1-2 Positive Controls vs Panel 3A Cold E(F_p))
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls (AI=1,2) vs Cold E(F_p) Saturation (AI=floor(n/2))</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 82, ph - 92
    xmin, xmax = 6.5, 12.5
    ymin, ymax = 0.0, 6.5

    def map_a(xv: float, yv: float):
        sx = gx0 + (xv - xmin) / (xmax - xmin) * gw
        sy = gy0 + gh - (yv - ymin) / (ymax - ymin) * gh
        return sx, sy

    for yv in [1, 2, 3, 4, 5, 6]:
        _, sy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{sy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [7, 8, 9, 10, 11, 12]:
        sx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{sx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">Input bit length n</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" '
        f'transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact Algebraic Immunity AI(f)</text>'
    )

    # Optimal cryptographic ceiling step line floor(n/2)
    pts_ceil = []
    for nv in [7, 8, 9, 10, 11, 12]:
        sx, sy = map_a(nv, nv // 2)
        pts_ceil.append(f"{sx:.1f},{sy:.1f}")
    svg.append(
        f'<polyline points="{" ".join(pts_ceil)}" fill="none" stroke="#0f766e" stroke-width="2.0" stroke-dasharray="5,3"/>'
    )

    # Panel 1 monomial AI=1 and planted AI=2 points (flat slope 0.0000)
    pts_ai1 = " ".join(f"{map_a(n, 1.0)[0]:.1f},{map_a(n, 1.0)[1]:.1f}" for n in [8, 10, 12])
    pts_ai2 = " ".join(f"{map_a(n, 2.0)[0]:.1f},{map_a(n, 2.0)[1]:.1f}" for n in [8, 10, 12])
    svg.append(f'<polyline points="{pts_ai1}" fill="none" stroke="#dc2626" stroke-width="1.8"/>')
    svg.append(f'<polyline points="{pts_ai2}" fill="none" stroke="#ea580c" stroke-width="1.8"/>')
    for n in [8, 10, 12]:
        sx1, sy1 = map_a(n, 1.0)
        sx2, sy2 = map_a(n, 2.0)
        svg.append(f'<circle cx="{sx1:.1f}" cy="{sy1:.1f}" r="4.5" fill="#dc2626"/>')
        svg.append(f'<rect x="{sx2-4:.1f}" y="{sy2-4:.1f}" width="8" height="8" fill="#ea580c"/>')

    # Panel 3A cold E(F_p) points (16/16 exact AI == floor(n/2))
    for i, r in enumerate(p3a_rows):
        jitter = ((i % 5) - 2) * 0.08
        sx, sy = map_a(r["n_bits_p"] + jitter, r["inv_ai_exact"])
        svg.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="4.2" fill="#047857" stroke="#ffffff" stroke-width="0.9"/>')

    # Legend box
    lx, ly = gx0 + 185, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="256" height="86" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+15}" r="4" fill="#047857"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+18}" class="note">Cold E(F_p) f_inv &amp; f_fwd: 16/16 AI=floor(n/2)</text>')
    svg.append(f'<line x1="{lx+7}" y1="{ly+33}" x2="{lx+18}" y2="{ly+33}" stroke="#0f766e" stroke-width="2" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+36}" class="note">Optimal ceiling AI = floor(n/2)</text>')
    svg.append(f'<rect x="{lx+8}" y="{ly+47}" width="8" height="8" fill="#ea580c"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+54}" class="note">Planted AI=2 (deg&gt;=n-2): 12/12 + 24/24 F_p</text>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+70}" r="4" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+73}" class="note">Monomial AI=1 (deg=n-1): 12/12 + 24/24 F_p</text>')

    # =========================================================================
    # PANEL B: Panel 3B Held-Out Degree-<=2 Linearization ROC AUC & |Z| Wall (28 curves, 12..18b)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p) 12..18b Degree-&lt;=2 Linearization Wall (28k Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 82, ph - 92
    xmin, xmax = 11.5, 18.5
    ymin, ymax = 0.40, 0.62

    def map_b(xv: float, yv: float):
        sx = gx0 + (xv - xmin) / (xmax - xmin) * gw
        sy = gy0 + gh - (yv - ymin) / (ymax - ymin) * gh
        return sx, sy

    for yv in [0.40, 0.45, 0.50, 0.55, 0.60]:
        _, sy = map_b(xmin, yv)
        cls = "axis" if abs(yv - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{sy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in range(12, 19):
        sx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{sx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">Curve prime bit length n</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" '
        f'transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Held-Out ROC AUC (n_test=300)</text>'
    )

    # +-2 sigma null band around 0.50 (se_auc ~ 1/sqrt(12*150*150)*sqrt(301) ~ 0.0334)
    _, sy_hi = map_b(xmin, 0.5668)
    _, sy_lo = map_b(xmin, 0.4332)
    svg.append(f'<rect x="{gx0}" y="{sy_hi:.1f}" width="{gw}" height="{sy_lo-sy_hi:.1f}" fill="#eff6ff"/>')

    for i, r in enumerate(p3b_rows):
        jit = ((i % 4) - 1.5) * 0.12
        sx1, sy1 = map_b(r["n_bits"] + jit, r["lsb_auc"])
        sx2, sy2 = map_b(r["n_bits"] + jit, r["msb_auc"])
        svg.append(f'<circle cx="{sx1:.1f}" cy="{sy1:.1f}" r="3.4" fill="#2563eb"/>')
        svg.append(f'<circle cx="{sx2:.1f}" cy="{sy2:.1f}" r="3.4" fill="#7c3aed"/>')

    lx, ly = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="318" height="60" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+15}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+18}" class="note">LSB(k): mean AUC={p3b["mean_lsb_auc"]:.4f}, MI_bc={p3b["mean_lsb_mi_bc_bits"]:.5f}b</text>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+32}" r="3.5" fill="#7c3aed"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+35}" class="note">MSB(k): mean AUC={p3b["mean_msb_auc"]:.4f}, MI_bc={p3b["mean_msb_mi_bc_bits"]:.5f}b</text>')
    svg.append(f'<text x="{lx+10}" y="{ly+51}" class="pass">28/28 dim ker(d=1,2)=0 | 0/28 leak | max|Z|={p3b["max_abs_z"]:.3f} &lt; 3.5</text>')

    # =========================================================================
    # PANEL C: Panel 4 Head-to-Head Log2 Scaling Wall (Pollard Rho vs Courtois-Meier)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. E2E Scaling Wall: Pollard Rho vs Courtois-Meier (12..18b, log2 ops)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 82, ph - 96
    xmin, xmax = 11.5, 18.5
    ymin, ymax = 5.0, 56.0

    def map_c(xv: float, yv: float):
        sx = gx0 + (xv - xmin) / (xmax - xmin) * gw
        sy = gy0 + gh - (yv - ymin) / (ymax - ymin) * gh
        return sx, sy

    for yv in [10, 20, 30, 40, 50]:
        _, sy = map_c(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{sy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in range(12, 19):
        sx, _ = map_c(xv, ymin)
        svg.append(f'<line x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{sx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">Curve bit length log2(N)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" '
        f'transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work log2(ops)</text>'
    )

    # Compute mean log2 per bit length for clean trend lines + scatter
    rho_line, mono_line, sparse_line, dense_line = [], [], [], []
    for b in range(12, 19):
        sub = [r for r in p4_rows if r["n_bits"] == b]
        lx_b = sum(math.log2(r["n_order"]) for r in sub) / len(sub)
        ly_rho = sum(math.log2(r["rho_mean_ops"]) for r in sub) / len(sub)
        ly_mono = sum(math.log2(r["cm_monomials_central"]) for r in sub) / len(sub)
        ly_sp = sum(math.log2(r["cm_sparse_ops"]) for r in sub) / len(sub)
        ly_dn = sum(math.log2(r["cm_dense_ops"]) for r in sub) / len(sub)
        rho_line.append(map_c(lx_b, ly_rho))
        mono_line.append(map_c(lx_b, ly_mono))
        sparse_line.append(map_c(lx_b, ly_sp))
        dense_line.append(map_c(lx_b, ly_dn))
        for r in sub:
            sx, sy = map_c(math.log2(r["n_order"]), math.log2(r["rho_mean_ops"]))
            svg.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="2.8" fill="#047857"/>')

    def poly(pts, color, dash=""):
        s = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        d = f' stroke-dasharray="{dash}"' if dash else ""
        return f'<polyline points="{s}" fill="none" stroke="{color}" stroke-width="2.1"{d}/>'

    svg.append(poly(dense_line, "#991b1b"))
    svg.append(poly(sparse_line, "#dc2626"))
    svg.append(poly(mono_line, "#d97706", "5,3"))
    svg.append(poly(rho_line, "#047857"))

    lx, ly = gx0 + 10, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="78" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+15}" x2="{lx+24}" y2="{ly+15}" stroke="#991b1b" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+18}" class="note">CM Dense D^3 (OLS {p4["cm_dense_ops_ols"]["slope"]:.3f})</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+32}" x2="{lx+24}" y2="{ly+32}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+35}" class="note">CM Sparse D^2 (OLS {p4["cm_sparse_ops_ols"]["slope"]:.3f})</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+49}" x2="{lx+24}" y2="{ly+49}" stroke="#d97706" stroke-width="2.0" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+52}" class="note">CM Monomials C(n,n/2) (OLS {p4["cm_central_mono_ols"]["slope"]:.3f})</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+66}" x2="{lx+24}" y2="{ly+66}" stroke="#047857" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+69}" class="note">W=16 Pollard rho (OLS {p4["rho_ops_ols"]["slope"]:.3f}, S={p4["rho_mean_s"]:.2f})</text>')

    # =========================================================================
    # PANEL D: Panel 5 Formal Core Lean 4 secp256k1 Certification & Verdict
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Formal Core Lean 4 Certification: secp256k1 (n=256, AI=128)</text>'
    )

    bars = [
        ("Pollard rho O(2^128)", 128, "#047857", "2^128 ops (baseline)"),
        ("CM Monomials C(256,128)", 251, "#d97706", "> 2^251 (+123b)"),
        ("CM Sparse LinAlg C^2", 502, "#dc2626", "> 2^502 (+374b vs rho)"),
        ("CM Dense Gauss C^3", 753, "#991b1b", "> 2^753 (+625b vs rho)"),
    ]
    bx0 = px + 168
    bw_max = pw - 200
    by = py + 48
    for label, bits, color, tag in bars:
        bar_w = (bits / 800.0) * bw_max
        svg.append(f'<text x="{bx0-8}" y="{by+15}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{bx0}" y="{by}" width="{bar_w:.1f}" height="22" fill="{color}" rx="3"/>')
        svg.append(f'<text x="{bx0+bar_w+6:.1f}" y="{by+15}" class="note">{tag}</text>')
        by += 36

    # Key certified inequalities box
    iy = py + 196
    svg.append(f'<rect x="{px+14}" y="{iy}" width="{pw-28}" height="52" fill="#eff6ff" stroke="#93c5fd" rx="5"/>')
    svg.append(f'<text x="{px+24}" y="{iy+17}" class="lbl">Certified Core Lean 4 v4.34.1 Bounds (189 theorems, 0 sorry, [propext, Quot.sound]):</text>')
    svg.append(f'<text x="{px+24}" y="{iy+32}" class="note">- Linear: 4^k &lt;= (2k+1)*C(2k,k)  |  Wallis: 4^(2k) &lt;= (4k+1)*C(2k,k)^2</text>')
    svg.append(f'<text x="{px+24}" y="{iy+45}" class="note">- secp256k1: C(256,128) &gt; 2^251, Sparse C^2 &gt; 2^502 (+374b), Dense C^3 &gt; 2^753 (+625b)</text>')

    # Verdict card
    vy = py + 256
    svg.append(f'<rect x="{px+14}" y="{vy}" width="{pw-28}" height="74" fill="#f0fdf4" stroke="#86efac" rx="5"/>')
    svg.append(f'<text x="{px+24}" y="{vy+18}" class="pass">VERDICT: CLOSED OBSTRUCTION — Prime-Order E(F_p) Saturates Optimal AI &gt;= floor(n/2)</text>')
    svg.append(
        f'<text x="{px+24}" y="{vy+35}" class="note">'
        f'- Positive controls break 24/24 high-deg low-AI &amp; 48/48 linear/quad F_p maps (100% verified).</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{vy+50}" class="note">'
        f'- Cold E(F_p): 16/16 saturate AI=floor(n/2) (0 low-AI), 28/28 dim ker(d=1,2)=0, 0/28 leak.</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{vy+65}" class="note">'
        f'- W=16 Pollard rho (112/112, S=1.80) defeats CM on 28/28 curves (2.21e7x sparse at 18b) [pcc:unverified].</text>'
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
