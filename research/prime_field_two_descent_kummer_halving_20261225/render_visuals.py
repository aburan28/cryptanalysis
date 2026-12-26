#!/usr/bin/env python3
"""Render Wave 77C publication-quality 4-panel REPORT.svg and REPORT.pdf directly from results.json."""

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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-two-descent-kummer-halving"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p3_cells = d["panel3_leakage_cells"]
    p4 = d["panel4_summary"]

    W, H = 1200, 800
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append("<style>")
    svg.append("  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #1e293b; }")
    svg.append("  .title { font-size: 18px; font-weight: 700; }")
    svg.append("  .sub { font-size: 12px; fill: #475569; }")
    svg.append("  .ptitle { font-size: 13.5px; font-weight: 700; fill: #0f172a; }")
    svg.append("  .lbl { font-size: 10.5px; fill: #334155; }")
    svg.append("  .sm { font-size: 9.5px; fill: #475569; }")
    svg.append("  .val { font-size: 10px; font-weight: 700; fill: #0f172a; }")
    svg.append("  .grid { stroke: #e2e8f0; stroke-width: 1; }")
    svg.append("  .axis { stroke: #64748b; stroke-width: 1.2; }")
    svg.append("</style>")
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>')

    # Header
    svg.append(
        '<text x="30" y="32" class="title">Wave 77C: 2-Descent Kummer Homomorphisms, Char-0 Quartics &amp; Algebraic Point-Halving Audit</text>'
    )
    svg.append(
        '<text x="30" y="51" class="sub">PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225 | 18 Even-Order Controls, 12 Char-0 E(Q), 36 Prime-Order E(F_p), 336 Verified Solves, 90 Lean 4 Theorems [pcc:unverified]</text>'
    )

    # Panel frames
    panels = [
        (28, 70, 560, 335, "A. Even-Order 2^e | #E Kummer PH Speedup vs Theory 2^(e/2)"),
        (612, 70, 560, 335, "B. Char-0 C_d Height Compression on E(Q) vs Mod-p Collapse"),
        (28, 428, 560, 335, "C. Odd-Prime Halving Chain Leakage (18k Targets) vs Kummer Control"),
        (612, 428, 560, 335, "D. Live E2E ECDLP Scaling (12..18b): fmul_eq & Group Ops"),
    ]
    for x, y, w, h, title in panels:
        svg.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="8" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.2"/>'
        )
        svg.append(f'<text x="{x+14}" y="{y+24}" class="ptitle">{esc(title)}</text>')

    # ---- Panel A: 2^e-Sylow PH Speedup by e ----
    ax0, ay0, aw, ah = 88, 120, 470, 225
    ymax_a = 10.0
    for tick in [0, 2, 4, 6, 8, 10]:
        yy = ay0 + ah - (tick / ymax_a) * ah
        svg.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax0+aw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-8}" y="{yy+4:.1f}" text-anchor="end" class="sm">{tick}x</text>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay0+ah}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay0+ah}" x2="{ax0+aw}" y2="{ay0+ah}" class="axis"/>')

    sp_list = p1["speedup_by_e"]
    n_a = len(sp_list)
    theory_pts = []
    for i, item in enumerate(sp_list):
        cx = ax0 + (i + 0.5) * (aw / n_a)
        sp = item["gops_speedup"]
        th = item["theory_2_pow_e_over_2"]
        bh = (sp / ymax_a) * ah
        by = ay0 + ah - bh
        svg.append(
            f'<rect x="{cx-20:.1f}" y="{by:.1f}" width="40" height="{bh:.1f}" rx="3" fill="#2563eb" opacity="0.88"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{by-5:.1f}" text-anchor="middle" class="val">{sp:.2f}x</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{ay0+ah+16:.1f}" text-anchor="middle" class="lbl">e={item["e"]}</text>'
        )
        ty = ay0 + ah - (th / ymax_a) * ah
        theory_pts.append((cx, ty))

    pts_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in theory_pts)
    svg.append(
        f'<polyline points="{pts_str}" fill="none" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="5,4"/>'
    )
    for cx, ty in theory_pts:
        svg.append(f'<circle cx="{cx:.1f}" cy="{ty:.1f}" r="4" fill="#dc2626"/>')

    # Legend & callout A
    svg.append('<rect x="102" y="128" width="12" height="10" fill="#2563eb" opacity="0.88"/>')
    svg.append('<text x="119" y="137" class="sm">Measured 2^e-Sylow PH Speedup (72/72 verified)</text>')
    svg.append('<line x1="102" y1="150" x2="114" y2="150" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="4,2"/>')
    svg.append('<text x="119" y="154" class="sm">Theory 2^(e/2) (hom 3600/3600, LSB 9000/9000)</text>')
    svg.append(
        '<text x="323" y="388" text-anchor="middle" class="sm">2-Sylow Exponent e (12..20b cyclic E(F_p), 0/2 halves vs 1 unique on prime-order)</text>'
    )

    # ---- Panel B: Char-0 Height Compression vs Mod-p ----
    bx0, by0, bw, bh_tot = 678, 120, 468, 225
    ymax_b = 4.5
    for tick in [0, 1, 2, 3, 4]:
        yy = by0 + bh_tot - (tick / ymax_b) * bh_tot
        svg.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx0+bw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{bx0-8}" y="{yy+4:.1f}" text-anchor="end" class="sm">{tick}.0x</text>')
    # Reference 1.0x line
    y1b = by0 + bh_tot - (1.0 / ymax_b) * bh_tot
    svg.append(f'<line x1="{bx0}" y1="{y1b:.1f}" x2="{bx0+bw}" y2="{y1b:.1f}" stroke="#94a3b8" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by0+bh_tot}" class="axis"/>')
    svg.append(f'<line x1="{bx0}" y1="{by0+bh_tot}" x2="{bx0+bw}" y2="{by0+bh_tot}" class="axis"/>')

    b_bars = [
        ("h(x(pi_d)) / h(u)", p2["mean_ratio_p_over_u"], "#059669", "Char-0 deg-2"),
        ("h(X(phi(P))) / h(u)", p2["mean_ratio_phi_over_u"], "#0d9488", "Char-0 deg-4"),
        ("h(x([2]P)) / h(x(P))", p2["mean_ratio_2p_over_p"], "#0284c7", "Char-0 [2]"),
        ("Mod-p Bit Ratio", p2["mean_mod_p_bit_ratio"], "#ef4444", "F_p Collapse"),
    ]
    for i, (label, val, col, sublbl) in enumerate(b_bars):
        cx = bx0 + (i + 0.5) * (bw / len(b_bars))
        bar_h = (val / ymax_b) * bh_tot
        by = by0 + bh_tot - bar_h
        svg.append(
            f'<rect x="{cx-32:.1f}" y="{by:.1f}" width="64" height="{bar_h:.1f}" rx="4" fill="{col}" opacity="0.88"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{by-6:.1f}" text-anchor="middle" class="val">{val:.2f}x</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{by0+bh_tot+16:.1f}" text-anchor="middle" class="sm">{esc(label)}</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{by0+bh_tot+29:.1f}" text-anchor="middle" class="sm">{esc(sublbl)}</text>'
        )
    svg.append(
        '<text x="912" y="388" text-anchor="middle" class="sm">12/12 Exact BigInt Char-0 E(Q) C_d Coverings vs 16..20b Prime Reduction</text>'
    )

    # ---- Panel C: MI_bc (bits) — Even-Order Kummer Control vs 6 Prime-Order Halving Observables ----
    cx0, cy0, cw, ch = 175, 476, 385, 225
    # Horizontal bar chart comparing MI (bits) on LSB(k): 1.0 bit control vs ~0.0000 bit prime-order
    lsb_map = {c["observable"]: c for c in p3_cells if c["target"] == "LSB(k)"}
    c_items = [
        ("Even 2^e | #E delta(Q)", p1["pooled_lsb_mi_bits"], p1["pooled_lsb_auc"], "#dc2626"),
        ("Prime x(Q_1) mod 2", lsb_map["x_q1_parity"]["mi_bc_bits"], lsb_map["x_q1_parity"]["auc"], "#2563eb"),
        ("Prime (x(Q_1) | p)", lsb_map["legendre_x_q1"]["mi_bc_bits"], lsb_map["legendre_x_q1"]["auc"], "#2563eb"),
        ("Prime y(Q_1) < p/2", lsb_map["y_q1_half_range"]["mi_bc_bits"], lsb_map["y_q1_half_range"]["auc"], "#2563eb"),
        ("Prime Rem Cubic Roots", lsb_map["rem_cubic_root_count"]["mi_bc_bits"], lsb_map["rem_cubic_root_count"]["auc"], "#2563eb"),
        ("Prime (Disc(H_Q) | p)", lsb_map["quartic_disc_leg"]["mi_bc_bits"], lsb_map["quartic_disc_leg"]["auc"], "#2563eb"),
        ("Prime Chain Parity (8b)", lsb_map["chain_parity_8"]["mi_bc_bits"], lsb_map["chain_parity_8"]["auc"], "#2563eb"),
    ]
    for tick in [0.0, 0.25, 0.5, 0.75, 1.0]:
        xx = cx0 + tick * (cw - 60)
        svg.append(f'<line x1="{xx:.1f}" y1="{cy0}" x2="{xx:.1f}" y2="{cy0+ch}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{cy0+ch+15:.1f}" text-anchor="middle" class="sm">{tick:.2f}b</text>')
    svg.append(f'<line x1="{cx0}" y1="{cy0}" x2="{cx0}" y2="{cy0+ch}" class="axis"/>')
    svg.append(f'<line x1="{cx0}" y1="{cy0+ch}" x2="{cx0+cw-60}" y2="{cy0+ch}" class="axis"/>')

    row_h = ch / len(c_items)
    for i, (lbl, mi_val, auc_val, col) in enumerate(c_items):
        ry = cy0 + i * row_h + 6
        bar_w = max(2.0, mi_val * (cw - 60)) if mi_val > 0 else 2.0
        svg.append(
            f'<text x="{cx0-8}" y="{ry+13:.1f}" text-anchor="end" class="sm">{esc(lbl)}</text>'
        )
        svg.append(
            f'<rect x="{cx0}" y="{ry:.1f}" width="{bar_w:.1f}" height="{row_h-12:.1f}" rx="2" fill="{col}" opacity="0.88"/>'
        )
        txt_x = cx0 + bar_w + 6 if mi_val < 0.7 else cx0 + bar_w - 115
        txt_fill = "#ffffff" if mi_val >= 0.7 else "#0f172a"
        svg.append(
            f'<text x="{txt_x:.1f}" y="{ry+13:.1f}" style="font-size:9.5px;font-weight:700;fill:{txt_fill}">MI={mi_val:.4f}b | AUC={auc_val:.4f}</text>'
        )
    svg.append(
        f'<text x="310" y="746" text-anchor="middle" class="sm">LSB(k) Mutual Information (bits) | 36 Prime Curves, 288k Verified Halvings, Per-Step max|Z|={p3["per_step_lsb_max_abs_z"]:.2f}</text>'
    )

    # ---- Panel D: Log2(fmul_eq) vs Bits across 3 Prime-Order Arms ----
    dx0, dy0, dw, dh = 678, 476, 468, 225
    bits_vals = [12, 14, 16, 18]
    ymin_d, ymax_d = 9.0, 21.0
    for tick in [10, 12, 14, 16, 18, 20]:
        yy = dy0 + dh - ((tick - ymin_d) / (ymax_d - ymin_d)) * dh
        svg.append(f'<line x1="{dx0}" y1="{yy:.1f}" x2="{dx0+dw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{dx0-8}" y="{yy+4:.1f}" text-anchor="end" class="sm">2^{tick}</text>')
    svg.append(f'<line x1="{dx0}" y1="{dy0}" x2="{dx0}" y2="{dy0+dh}" class="axis"/>')
    svg.append(f'<line x1="{dx0}" y1="{dy0+dh}" x2="{dx0+dw}" y2="{dy0+dh}" class="axis"/>')
    for i, b in enumerate(bits_vals):
        xx = dx0 + 35 + i * ((dw - 70) / (len(bits_vals) - 1))
        svg.append(f'<line x1="{xx:.1f}" y1="{dy0}" x2="{xx:.1f}" y2="{dy0+dh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{dy0+dh+16:.1f}" text-anchor="middle" class="lbl">{b}b</text>')

    arms = [
        (
            "neg_rho_w16",
            "#059669",
            f'neg_rho_w16 (a_gops={p4["neg_rho_w16"]["ols_gops"]["slope"]:.2f}, O(1) RAM)',
        ),
        (
            "halving_step_rho",
            "#ea580c",
            f'halving_step_rho (a_gops={p4["halving_step_rho"]["ols_gops"]["slope"]:.2f}, {p4["fmul_eq_ratio_halving_rho_vs_neg_rho"]:.1f}x fmul_eq)',
        ),
        (
            "halving_chain_bsgs",
            "#7c3aed",
            f'halving_chain_bsgs (a_gops={p4["halving_chain_bsgs"]["ols_gops"]["slope"]:.2f}, {p4["fmul_eq_ratio_halving_bsgs_vs_neg_rho"]:.1f}x, O(sqrt N) RAM)',
        ),
    ]
    for idx, (key, col, leg) in enumerate(arms):
        arm = p4[key]
        pts = []
        for i, row in enumerate(arm["by_bit"]):
            xx = dx0 + 35 + i * ((dw - 70) / (len(bits_vals) - 1))
            lv = math.log2(row["mean_fmul_eq"])
            yy = dy0 + dh - ((lv - ymin_d) / (ymax_d - ymin_d)) * dh
            pts.append((xx, yy, lv))
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts)
        svg.append(f'<polyline points="{pstr}" fill="none" stroke="{col}" stroke-width="2.4"/>')
        for xx, yy, lv in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.2" fill="{col}"/>')
        # Legend inside top-left of Panel D
        ly = dy0 + 14 + idx * 16
        svg.append(f'<line x1="{dx0+12}" y1="{ly}" x2="{dx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.5"/>')
        svg.append(f'<text x="{dx0+34}" y="{ly+3}" class="sm">{esc(leg)}</text>')

    svg.append(
        f'<text x="912" y="746" text-anchor="middle" class="sm">Mean Equivalent Field Multiplications (fmul + 10*finv) | 192/192 Prime + 144/144 Even Verified</text>'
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
        f"Rendered {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
