#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-boolean-algebraic-immunity-ec/results.json.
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
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-boolean-algebraic-immunity-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3a_rows = data["panel3a_rows"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]
    p4_bits = data["panel4_by_bits"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.3px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 89A: Boolean Algebraic Immunity, Courtois-Meier F_2-Annihilator Attacks &amp; Prime-Order E(F_p) Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225 | 24 planted controls, 16 Kummer curves, 16 exhaustive 7..10b + 28 cold 12..18b curves, 147 Lean 4 theorems | Wall {data["wall_s"]:.2f}s [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 346),
        (580, 56, 540, 346),
        (20, 418, 540, 346),
        (580, 418, 540, 346),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    def poly(pts, color, dash="", width=2.1):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Positive Controls (AI separation + Kummer AUC)
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">A. Positive Controls: Planted F_2 AI(f) &amp; Even-Order Kummer LSB(k)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 92
    # Grouped bar chart of mean AI(f) at n=8,9,10 for Affine, Quad-Ann, Majority/Random
    cats = [
        ("Affine\n(AI=1)", "affine_ai1", "#dc2626"),
        ("Quad-Ann\n(AI=2)", "quadratic_annihilated_ai2", "#ea580c"),
        ("Majority\n(ceil n/2)", "majority_high_ai", "#059669"),
        ("Random\n(high AI)", "random_high_ai", "#2563eb"),
    ]
    ymax = 5.5
    for yv in range(0, 6):
        yy = gy0 + gh - (yv / ymax) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by (family, n)
    fam_vals = defaultdict(list)
    for r in p1_rows:
        fam_vals[r["family"]].append(r["measured_ai"])
    bar_w = 56
    gap = (gw - len(cats) * bar_w) / (len(cats) + 1)
    for idx, (label, fam, col) in enumerate(cats):
        vals = fam_vals[fam]
        mval = sum(vals) / len(vals)
        bx = gx0 + gap + idx * (bar_w + gap)
        bh = (mval / ymax) * gh
        by = gy0 + gh - bh
        svg.append(
            f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="{col}" fill-opacity="0.85" rx="3"/>'
        )
        svg.append(
            f'<text x="{bx+bar_w/2:.1f}" y="{by-6:.1f}" text-anchor="middle" class="lbl" style="fill:{col}">{mval:.2f}</text>'
        )
        lines = label.split("\n")
        svg.append(
            f'<text x="{bx+bar_w/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lines[0])}</text>'
        )
        svg.append(
            f'<text x="{bx+bar_w/2:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">{esc(lines[1])}</text>'
        )
    # Callout box for Kummer positive control
    svg.append(
        f'<rect x="{gx0+6}" y="{gy0+6}" width="212" height="54" fill="#f0fdf4" stroke="#86efac" rx="4"/>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+21}" class="note" style="fill:#166534;font-weight:700">Panel 1: {p1["exact_ai_detected"]}/24 exact AI, {p1["witnesses_verified_all_inputs"]}/24 witnesses</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+36}" class="note" style="fill:#166534;font-weight:700">Panel 2 (2|#E): {p2["exact_lsb_hits"]:,}/{p2["total_points"]:,} Kummer LSB</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+51}" class="note" style="fill:#166534">AUC={p2["pooled_auc"]:.4f}, MI_bc={p2["pooled_mi_bc_bits"]:.4f} bits</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact Algebraic Immunity AI(f)</text>'
    )

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Exhaustive 7b..10b Prime-Order E(F_p) AI & ANF
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">B. Exhaustive 7..10b Prime-Order E(F_p): AI Saturation &amp; Max ANF</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 84, ph - 92
    by_b = defaultdict(list)
    for r in p3a_rows:
        by_b[r["bits"]].append(r)
    bs = sorted(by_b.keys())
    ymax_b = 11.5
    for yv in [0, 2, 4, 6, 8, 10]:
        yy = gy0 + gh - (yv / ymax_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def map_b(b_val, y_val):
        tx = (b_val - 6.7) / 3.6
        ty = y_val / ymax_b
        return (gx0 + tx * gw, gy0 + gh - ty * gh)

    for b in bs:
        xx, _ = map_b(b, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="tick">{b}b</text>')

    pts_anf_l = [map_b(b, sum(r["deg_anf_lsb_xy"] for r in by_b[b]) / len(by_b[b])) for b in bs]
    pts_anf_m = [map_b(b, sum(r["deg_anf_msb_x"] for r in by_b[b]) / len(by_b[b])) for b in bs]
    pts_ai_l = [map_b(b, sum(r["ai_lsb_xy"] for r in by_b[b]) / len(by_b[b])) for b in bs]
    pts_ai_r = [map_b(b, sum(r["ai_lsb_xy_rand_mean"] for r in by_b[b]) / len(by_b[b])) for b in bs]
    pts_ai_m = [map_b(b, sum(r["ai_msb_x"] for r in by_b[b]) / len(by_b[b])) for b in bs]

    poly(pts_anf_l, "#1d4ed8", width=2.2)
    poly(pts_anf_m, "#7c3aed", dash="5,3", width=2.0)
    poly(pts_ai_l, "#059669", width=2.2)
    poly(pts_ai_r, "#64748b", dash="3,3", width=1.6)
    poly(pts_ai_m, "#0891b2", dash="6,2", width=2.0)

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="265" height="90" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_b = [
        ("#1d4ed8", "", "E(F_p) deg_ANF(f_LSB) (16/16 >= n)"),
        ("#7c3aed", "5,3", "E(F_p) deg_ANF(f_MSB) (16/16 >= n-1)"),
        ("#059669", "", "E(F_p) AI(f_LSB) (0 deg-1/2 on 16/16)"),
        ("#64748b", "3,3", "Matched random null AI (exact match)"),
        ("#0891b2", "6,2", f'E(F_p) AI(f_MSB) (|Z_NL|={p3a["mean_abs_z_nl_msb"]:.2f})'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_b):
        ly = gy0 + 20 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve bit-length n</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Degree / Algebraic Immunity</text>'
    )

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Cold 12..18b Out-of-Sample ROC AUC Comparison
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">C. Cold 12..18b Generalization (14,000 Held-Out Targets): Controls vs EC</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 92
    bars_c = [
        ("Kummer\n2|#E", p2["pooled_auc"], "#059669"),
        ("Planted\nAI=2", p3b["ctrl_ai2_pooled_auc"], "#0284c7"),
        ("EC d<=2\nLSB", p3b["pooled_deg2_lsb_auc"], "#dc2626"),
        ("EC d<=2\nMSB", p3b["pooled_deg2_msb_auc"], "#ea580c"),
        ("EC d<=3\nLSB(t8)", p3b["pooled_deg3_top8_lsb_auc"], "#9333ea"),
        ("EC d<=3\nMSB(t8)", p3b["pooled_deg3_top8_msb_auc"], "#64748b"),
    ]
    for yv in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        yy = gy0 + gh - ((yv - 0.4) / 0.65) * gh
        cls = "axis" if abs(yv - 0.5) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw_c = 50
    gap_c = (gw - len(bars_c) * bw_c) / (len(bars_c) + 1)
    for idx, (lbl, val, col) in enumerate(bars_c):
        bx = gx0 + gap_c + idx * (bw_c + gap_c)
        bh = max(2.0, ((val - 0.4) / 0.65) * gh)
        by = gy0 + gh - bh
        svg.append(
            f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw_c}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>'
        )
        svg.append(
            f'<text x="{bx+bw_c/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="tick" style="fill:{col};font-weight:700">{val:.4f}</text>'
        )
        l1, l2 = lbl.split("\n")
        svg.append(f'<text x="{bx+bw_c/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{bx+bw_c/2:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">{esc(l2)}</text>')
    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+18}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Cold EC: 0/28 generalizing annihilators, MI_bc &lt;= 6.6e-5 bits</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Held-Out ROC AUC</text>'
    )

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Scaling — Courtois-Meier LA Floor vs W=16 Pollard Rho
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">D. Live Cost Scaling (12..18b): Courtois-Meier LA vs W=16 Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 92
    y_min_d, y_max_d = 5.0, 36.0
    for yv in [5, 10, 15, 20, 25, 30, 35]:
        yy = gy0 + gh - ((yv - y_min_d) / (y_max_d - y_min_d)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def map_d(b_val, log2_y):
        tx = (b_val - 11.7) / 6.6
        ty = (log2_y - y_min_d) / (y_max_d - y_min_d)
        return (gx0 + tx * gw, gy0 + gh - ty * gh)

    for r in p4_bits:
        xx, _ = map_d(r["bits"], y_min_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="tick">{r["bits"]}b</text>')

    pts_cm_full = [map_d(r["bits"], math.log2(r["cm_la_quad_full"])) for r in p4_bits]
    pts_cm_cent = [map_d(r["bits"], math.log2(r["cm_la_quad_central"])) for r in p4_bits]
    pts_rho = [map_d(r["bits"], math.log2(r["rho_mean_ops"])) for r in p4_bits]

    poly(pts_cm_full, "#991b1b", dash="5,3", width=2.0)
    poly(pts_cm_cent, "#dc2626", width=2.3)
    poly(pts_rho, "#059669", width=2.4)

    x18c, y18c = pts_cm_cent[-1]
    svg.append(
        f'<text x="{x18c-6:.1f}" y="{y18c+14:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">2.33e6x rho at 18b (slope {p4["ols_slope_cm_la_central"]:.2f})</text>'
    )
    x18r, y18r = pts_rho[-1]
    svg.append(
        f'<text x="{x18r-6:.1f}" y="{y18r-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">112/112 rho, 720 B RAM (slope {p4["ols_slope_rho"]:.2f})</text>'
    )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="292" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_d = [
        ("#991b1b", "5,3", f'Courtois-Meier full D(n,n/2)^2 (slope {p4["ols_slope_cm_la_full"]:.2f})'),
        ("#dc2626", "", f'Courtois-Meier central C(n,n/2)^2 (slope {p4["ols_slope_cm_la_central"]:.2f})'),
        ("#059669", "", f'W=16 negation Pollard rho (slope {p4["ols_slope_rho"]:.2f}, 112/112)'),
        ("#475569", "", f'secp256k1 gap: +{p4["secp256k1_log2_gap"]:.1f} bits (503.3 vs 128.0)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_d):
        ly = gy0 + 20 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        if idx < 3:
            svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve bit-length n</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work cost (log2 operations)</text>'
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
