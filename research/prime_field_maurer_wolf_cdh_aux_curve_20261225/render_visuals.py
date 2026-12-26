#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-maurer-wolf-cdh-aux-curve/results.json.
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
            / "20261225-prime-maurer-wolf-cdh-aux-curve"
            / "results.json"
        ).read_text()
    )

    p1_bits = data["panel1_per_bit"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p2_discs = data["panel2_cold_discriminators"]
    p3a_sum = data["panel3a_summary"]
    p3b_bits = data["panel3b_per_bit"]
    p3b_sum = data["panel3b_summary"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.4px; fill: #475569; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.4px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 78C: Maurer-Wolf CDH =&gt; DLP via Smooth E_aux(F_N), k=2 Bilinear DDH, &amp; Cold E(F_p) Obstruction</text>',
        (
            '<text x="24" y="45" class="subtitle">'
            'PRIME-MAURER-WOLF-CDH-AUX-CURVE-REDUCTION-20261225 | P1: 160/160 Maurer-Wolf (alpha=0.115) | '
            'P2: k=2 Tate 100% vs 19,200 cold DDH (max |Z|=0.72) | P3: deg&lt;=3 CDH fail + E2E 300/300 | 103 Lean 4 thms [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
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
    # PANEL A: Live Positive Control A — Maurer-Wolf CDH => DLP vs W=16 Rho (12..26b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Control A: Maurer-Wolf Smooth E_aux(F_N) vs W=16 &lt;-1&gt;-Rho (Log2 Ops)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 88
    min_x, max_x = 11.5, 26.5
    min_y, max_y = 4.5, 14.5
    for yv in [5, 7, 9, 11, 13]:
        yy = gy0 + gh - ((yv - min_y) / (max_y - min_y)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20, 22, 24, 26]:
        xx = gx0 + ((bv - min_x) / (max_x - min_x)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def pt_a(b, val):
        xx = gx0 + ((b - min_x) / (max_x - min_x)) * gw
        yy = gy0 + gh - ((math.log2(val) - min_y) / (max_y - min_y)) * gh
        return (xx, yy)

    rho_pts = [pt_a(r["bits"], r["mean_rho_ops"]) for r in p1_bits]
    cdh_pts = [pt_a(r["bits"], r["mean_cdh_calls"]) for r in p1_bits]
    eaux_pts = [pt_a(r["bits"], r["mean_e_aux_ops"]) for r in p1_bits]

    poly_path(rho_pts, "#dc2626", "2.2")
    poly_path(cdh_pts, "#2563eb", "2.2")
    poly_path(eaux_pts, "#0f766e", "2.2")
    for pts, col in [(rho_pts, "#dc2626"), (cdh_pts, "#2563eb"), (eaux_pts, "#0f766e")]:
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')

    lx, ly = gx0 + 10, gy0 + 12
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+23}" y="{ly+3}" class="note">W=16 &lt;-1&gt;-Rho (alpha={p1_sum["ext_ols_rho"]["slope"]:.3f}, O(1) RAM)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+23}" y="{ly+18}" class="note">Maurer-Wolf CDH calls (alpha={p1_sum["ext_ols_cdh"]["slope"]:.3f}, {p1_sum["speedup_26b_rho_over_cdh"]:.1f}x @26b)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+30}" x2="{lx+18}" y2="{ly+30}" stroke="#0f766e" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+23}" y="{ly+33}" class="note">Maurer-Wolf E_aux ops (alpha={p1_sum["ext_ols_eaux"]["slope"]:.3f}, {p1_sum["speedup_26b_rho_over_eaux"]:.0f}x @26b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Target curve prime-order bit-size log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean oracle / group operations</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Control B (k=2 Bilinear DDH) vs Cold E(F_p) 6 Coordinate DDH Discriminators
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Control B: k=2 Tate Bilinear DDH (AUC=1.00) vs Cold E(F_p) DDH (19,200 Tuples)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 178, ph - 88
    for xv in [0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        xx = gx0 + ((xv - 0.40) / 0.65) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    # Vertical random-guess line at AUC = 0.50
    x50 = gx0 + ((0.50 - 0.40) / 0.65) * gw
    svg.append(f'<line x1="{x50:.1f}" y1="{gy0}" x2="{x50:.1f}" y2="{gy0+gh}" stroke="#94a3b8" stroke-width="1.4" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_items = [("k=2 Tate Pairing (SS)", p2_sum["ss_auc"], "#0f766e", "2400/2400")]
    short_names = {
        "weierstrass_x_cross_ratio": "D1: x cross-ratio",
        "semaev_s3_residual": "D2: Semaev S_3",
        "legendre_product": "D3: Legendre prod",
        "x_add_minus_xc": "D4: x(A+B)-x(C)",
        "lowdeg_bilinear_corr": "D5: Bilinear corr",
        "slope_product_residual": "D6: Slope residual",
    }
    for d in p2_discs:
        lbl = short_names.get(d["discriminator"], d["discriminator"])
        bar_items.append((lbl, d["auc"], "#64748b", f'Z={d["z_score"]:+.2f}'))

    row_h = gh / len(bar_items)
    for idx, (lbl, auc_v, col, tag) in enumerate(bar_items):
        cy = gy0 + idx * row_h + row_h * 0.5
        bh = row_h * 0.56
        x_end = gx0 + ((auc_v - 0.40) / 0.65) * gw
        svg.append(f'<text x="{gx0-6}" y="{cy+3:.1f}" text-anchor="end" class="tick">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{cy-bh/2:.1f}" width="{max(2.0, x_end-gx0):.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{x_end+5:.1f}" y="{cy+3:.1f}" class="note">{auc_v:.4f} ({tag})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">ROC-AUC for DDH distinction (0.50 = random, 1.00 = exact)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Coordinate-Only CDH Deg-<=3 Polynomial Non-Approximability (Panel 3A)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3A: Coordinate-Only deg&lt;=3 Polynomial CDH Approximation (12,000 Holdout Pairs)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 96
    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = gy0 + gh - yv * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(yv*100)}%</text>')
    y50 = gy0 + gh - 0.50 * gh
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#94a3b8" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    c_bars = [
        ("Add (F_p,+)\nExact F_p", p3a_sum["additive_control_exact_hits"] / p3a_sum["additive_control_holdout"], "#0f766e", "100.0%"),
        ("Add (F_p,+)\nLSB Acc", p3a_sum["additive_control_lsb_hits"] / p3a_sum["additive_control_holdout"], "#0d9488", "100.0%"),
        ("Cold E(F_p)\nExact F_p", p3a_sum["cold_exact_fp_rate"], "#dc2626", "0.008% (1/12k)"),
        ("Cold E(F_p)\nInterp LSB", p3a_sum["cold_interp_lsb_acc"], "#64748b", f'{p3a_sum["cold_interp_lsb_acc"]*100:.2f}%'),
        ("Cold E(F_p)\nOLS LSB", p3a_sum["cold_ols_lsb_acc"], "#475569", f'{p3a_sum["cold_ols_lsb_acc"]*100:.2f}%'),
        ("Cold E(F_p)\nOLS AUC", p3a_sum["cold_ols_lsb_auc"], "#334155", f'{p3a_sum["cold_ols_lsb_auc"]:.4f}'),
    ]
    slot = gw / len(c_bars)
    for idx, (lbl, val, col, vtxt) in enumerate(c_bars):
        cx = gx0 + idx * slot + slot * 0.5
        bw = slot * 0.56
        bh = max(2.0, val * gh)
        yy = gy0 + gh - bh
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{yy-5:.1f}" text-anchor="middle" class="note">{esc(vtxt)}</text>')
        lines = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{esc(lines[0])}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{esc(lines[1])}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Cold OLS holdout R^2 = {p3a_sum["cold_ols_mean_r2"]:.4f} (no coordinate-only CDH signal)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Holdout accuracy / AUC</text>')

    # -------------------------------------------------------------------------
    # PANEL D: End-to-End Live Solver Comparison & CDH <=> DLP Equivalence Barrier (12..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3B: End-to-End Solvers (12..20b, 300/300 Verified) &amp; CDH &lt;=&gt; DLP Barrier</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 84, ph - 92
    min_xd, max_xd = 11.5, 20.5
    min_yd, max_yd = 6.0, 22.0
    for yv in [7, 10, 13, 16, 19, 22]:
        yy = gy0 + gh - ((yv - min_yd) / (max_yd - min_yd)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20]:
        xx = gx0 + ((bv - min_xd) / (max_xd - min_xd)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def pt_d(b, val):
        xx = gx0 + ((b - min_xd) / (max_xd - min_xd)) * gw
        yy = gy0 + gh - ((math.log2(val) - min_yd) / (max_yd - min_yd)) * gh
        return (xx, yy)

    emul_pts = [pt_d(r["bits"], r["mean_emul_ec_ops"]) for r in p3b_bits]
    rho_d_pts = [pt_d(r["bits"], r["mean_rho_neg_ops"]) for r in p3b_bits]
    mw_d_pts = [pt_d(r["bits"], r["mean_mw_cdh_calls"]) for r in p3b_bits]

    poly_path(emul_pts, "#7c3aed", "2.2")
    poly_path(rho_d_pts, "#dc2626", "2.2")
    poly_path(mw_d_pts, "#2563eb", "2.2")
    for pts, col in [(emul_pts, "#7c3aed"), (rho_d_pts, "#dc2626"), (mw_d_pts, "#2563eb")]:
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')

    r20 = p3b_bits[-1]["emul_over_rho_ratio"]
    lx, ly = gx0 + 10, gy0 + 12
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#7c3aed" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+23}" y="{ly+3}" class="note">MW w/ rho-emulated CDH (alpha={p3b_sum["ols_emulated_cdh"]["slope"]:.3f}, {r20:.0f}x worse @20b)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+23}" y="{ly+18}" class="note">Direct W=16 &lt;-1&gt;-Rho (alpha={p3b_sum["ols_rho_neg_w16"]["slope"]:.3f}, O(1) RAM)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+30}" x2="{lx+18}" y2="{ly+30}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+23}" y="{ly+33}" class="note">MW w/ free CDH oracle (alpha={p3b_sum["ols_maurer_cdh"]["slope"]:.3f}, 100/100 verified)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Target curve bit-size log2(N) (100/100 emulated lose to direct rho)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total operations (log2 scale)</text>')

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
