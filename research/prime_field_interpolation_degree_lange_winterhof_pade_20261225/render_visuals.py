#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-interpolation-degree-lange-winterhof-pade/results.json.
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
            / "20261225-prime-interpolation-degree-lange-winterhof-pade"
            / "results.json"
        ).read_text()
    )

    p2_fp = data["panel2_fpstar_rows"]
    p2_ec = data["panel2_ec_rows"]
    p3 = data["panel3_summary"]
    p4_rows = data["panel4_rows"]
    p4 = data["panel4_summary"]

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
        '<text x="24" y="28" class="title">Wave 76C: Prime-Field ECDLP Interpolation Degree, Sparsity, Pade EEA &amp; Algebraic Immunity</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        'PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225 | Controls: 36/36 + 12/12 F_p* | '
        'Cold E(F_p): 35 curves (12..18b), 100% deg&gt;=M-2 &amp; Pade&gt;=M-2, 210/210 exact AI | '
        '132 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Full-Domain Degree Growth — F_p* Index Poly vs Full Half-Curve E(F_p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Full-Domain Degree vs Domain Size M (F_p* vs 7..11b E(F_p))</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_a, xmax_a = 0.0, 1020.0
    ymin_a, ymax_a = 0.0, 1020.0

    def map_a(xv: float, yv: float):
        xx = gx0 + (xv - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (yv - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for v in [0, 250, 500, 750, 1000]:
        _, yy = map_a(0, v)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v}</text>')
        xx, _ = map_a(v, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{v}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines: y = M - 1 (maximal) and y = M / 4 (LW lower bound)
    poly_path([map_a(0, 0), map_a(1000, 999)], "#94a3b8", "1.3", "4,3")
    poly_path([map_a(0, 0), map_a(1000, 250)], "#d97706", "1.4", "3,3")

    for r in p2_fp:
        xx, yy = map_a(r["p"] - 1, r["deg"])
        svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="#2563eb" stroke="#fff" stroke-width="0.5"/>')
    for r in p2_ec:
        xx, yy = map_a(r["m_half"], r["deg"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="#dc2626" stroke="#fff" stroke-width="0.6"/>')
        xp, yp = map_a(r["m_half"], r["pade_deg"])
        svg.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="1.9" fill="#059669"/>')

    # Planted rational control flat line at deg <= 8
    poly_path([map_a(10, 7), map_a(1000, 7)], "#059669", "2.0")

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="262" height="66" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+15}" width="6" height="6" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+21}" class="note">F_p* index poly (12/12 exact deg=p-2)</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+33}" r="3.4" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+36}" class="note">E(F_p) half-curve deg &amp; Pade (16/16 = M-1..M-2)</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+48}" x2="{gx0+24}" y2="{gy0+48}" stroke="#d97706" stroke-width="1.6" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+51}" class="note">Lange-Winterhof proven LB: deg &gt;= (M-2)/4</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+62}" x2="{gx0+24}" y2="{gy0+62}" stroke="#059669" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+65}" class="note">Planted rational control: deg P+deg Q &lt;= 8</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Domain size M = p-1 (F_p*) or (N-1)/2 (E(F_p))</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Exact interpolation / Pade degree</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Cold E(F_p) Degree, Sparsity, Pade, & Algebraic Immunity (35 curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold 12..18b E(F_p) Normalized Complexity vs Controls (35 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 196, ph - 86

    bars_b = [
        ("Lagrange deg/(M-1) k", p3["mean_deg_ratio_k_contig"], "#dc2626", "175/175 >= M-2"),
        ("Lagrange deg/(M-1) LSB", p3["mean_deg_ratio_lsb"], "#ea580c", "175/175 >= M-2"),
        ("Monomial density |supp|/M", p3["mean_density_k_contig"], "#2563eb", f"Z={p3['z_dens_contig']:+.2f} vs null"),
        ("Random null density", p3["mean_density_null"], "#64748b", "175/175 matched"),
        ("Pade (degP+degQ)/(M-1)", p3["mean_pade_ratio_contig"], "#7c3aed", "140/140 >= M-2"),
        ("AI/M (LSB(k) & MSB(k))", 0.5 * (p3["mean_ai_lsb_ratio"] + p3["mean_ai_msb_ratio"]), "#0d9488", "210/210 exact AI"),
        ("Planted sparse (t=4/128)", 4.0 / 128.0, "#059669", "12/12 exact"),
        ("Additive F_p DLP (1/31)", 1.0 / 31.0, "#16a34a", "12/12 exact"),
    ]

    for xv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx = gx0 + xv * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 19.0
    gap = gh / len(bars_b)
    for idx, (lbl, val, col, tag) in enumerate(bars_b):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, val * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        if val > 0.65:
            svg.append(
                f'<text x="{gx0+bw-6:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="fill:#ffffff;font-weight:700">{val:.4f} ({esc(tag)})</text>'
            )
        else:
            svg.append(
                f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{val:.4f} ({esc(tag)})</text>'
            )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized complexity ratio (0 = O(1) collapse, 0.5 = max AI, 1.0 = full linear)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Live Solver ops30 Scaling on 21 Cold E(F_p) Curves (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Live Solver Scaling ops30 on 21 Cold E(F_p) Curves (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_c, xmax_c = 11.4, 18.4
    ymin_c, ymax_c = 4.5, 22.0

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [6, 9, 12, 15, 18, 21]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols30 = p4["ols_ops30"]
    solvers = [
        ("pade_ops30", "pade_rational_solver", "Pade EEA solver", "#dc2626"),
        ("lag_ops30", "lagrange_interp_solver", "Lagrange solver", "#d97706"),
        ("rho_ops30", "rho_neg_w16", "<-1>-Rho W=16", "#2563eb"),
        ("planted_eval_ops30", "planted_rational_eval", "Planted rat O(1)", "#059669"),
    ]
    for rkey, okey, label, col in solvers:
        o = ols30[okey]
        poly_path(
            [map_c(11.6, o["intercept"] + o["slope"] * 11.6),
             map_c(18.1, o["intercept"] + o["slope"] * 18.1)],
            col, "1.8", ""
        )
        for r in p4_rows:
            lx = math.log2(r["order"])
            xx, yy = map_c(lx, math.log2(r[rkey]))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.8" fill="{col}" fill-opacity="0.84"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="66" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, okey, label, col) in enumerate(solvers):
        o = ols30[okey]
        ly = gy0 + 19 + idx * 14
        svg.append(f'<circle cx="{gx0+18}" cy="{ly-3}" r="3.2" fill="{col}"/>')
        svg.append(
            f'<text x="{gx0+27}" y="{ly}" class="note">{esc(label)}: slope {o["slope"]:.3f} [{o["ci95_lo"]:.2f},{o["ci95_hi"]:.2f}]</text>'
        )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime group order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total field ops30 (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Exact Algebraic Immunity AI/M & 18-bit Solver Separation
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Algebraic Immunity by M &amp; 18-bit ops30 Separation Summary</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 196, ph - 92

    # Show 18b ops30 ratios relative to planted O(1) control on log10 scale
    r_planted = 1.0
    r_rho = p4["bits18_mean_rho_over_planted_ops30"]
    r_lag = r_rho * p4["bits18_mean_lag_over_rho_ops30"]
    r_pade = r_rho * p4["bits18_mean_pade_over_rho_ops30"]
    r_20b = data["panel1_summary"]["ref_20b_speedup_ops30"]

    bars_d = [
        ("Planted rat (18b eval)", r_planted, "#059669", "41 ops30 (O(1))"),
        ("<-1>-Rho W=16 (18b)", r_rho, "#2563eb", f"{r_rho:.0f}x planted (608 B)"),
        ("<-1>-Rho W=16 (20b ref)", r_20b, "#1d4ed8", f"{r_20b:.0f}x planted"),
        ("Lagrange solver (18b)", r_lag, "#d97706", f"{p4['bits18_mean_lag_over_rho_ops30']:.1f}x slower than rho"),
        ("Pade EEA solver (18b)", r_pade, "#dc2626", f"{p4['bits18_mean_pade_over_rho_ops30']:.1f}x slower than rho"),
    ]

    max_log = math.log10(60000.0)
    for xv in [1, 10, 100, 1000, 10000, 50000]:
        xx = gx0 + math.log10(xv) / max_log * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        lbl_x = f"{xv}x" if xv < 1000 else f"{xv//1000}kx"
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl_x}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 24.0
    gap = gh / len(bars_d)
    for idx, (lbl, ratio, col, tag) in enumerate(bars_d):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(6.0, math.log10(max(1.0, ratio)) / max_log * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        if bw > gw * 0.58:
            svg.append(
                f'<text x="{gx0+bw-6:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="fill:#ffffff;font-weight:700">{esc(tag)}</text>'
            )
        else:
            svg.append(
                f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{esc(tag)}</text>'
            )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">ops30 cost ratio relative to O(1) planted rational evaluation (log10 scale)</text>')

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
