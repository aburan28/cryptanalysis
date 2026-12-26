#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-functional-graph-flajolet-odlyzko/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-functional-graph-flajolet-odlyzko" / "results.json"
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    by_r = p2["by_r"]
    rules = p3["rules"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 65C: Prime-Field E(F_p) Complete Functional-Graph Anatomy &amp; Flajolet-Odlyzko Optimality</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-FUNCTIONAL-GRAPH-FLAJOLET-ODLYZKO-20261225 | 24 curves (10..14b), 10,752+ complete graphs, '
        '320/320 cold ECDLP solves (12..18b), 104 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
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

    # =========================================================================
    # PANEL A: Positive Controls — Leaf Fraction & In-Degree Variance Comparison
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">Panel 1: Positive Controls — Exact Algebraic Deviations vs Flajolet-Odlyzko</text>')

    gx0, gy0, gw, gh = px + 140, py + 48, 365, 226
    for xv in [0.0, 0.2, 0.3679, 0.5, 0.8, 1.0]:
        xx = gx0 + xv * gw
        dash = "4,3" if abs(xv - 0.3679) < 1e-3 else "3,3"
        col = "#dc2626" if abs(xv - 0.3679) < 1e-3 else "#e2e8f0"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="0.9" stroke-dasharray="{dash}"/>')
        lbl_txt = "1/e" if abs(xv - 0.3679) < 1e-3 else f"{xv:.1f}"
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl_txt}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p1_bars = [
        ("Lattes [2]P (24/24)", 0.0, 0.0, "#0284c7", "0.000 leaves, Var=0.000 (100% cyclic)"),
        ("F_p* x^2 (16/16)", 0.5000, 1.0000, "#7c3aed", "0.500 leaves, 0.500 indeg=2, depth e"),
        ("Uniform Rand (768)", p1["uniform_random_mapping"]["mean_leaf_frac"], p1["uniform_random_mapping"]["mean_indeg_var"], "#059669", f"leaf={p1['uniform_random_mapping']['mean_leaf_frac']:.4f}, Var={p1['uniform_random_mapping']['mean_indeg_var']:.4f}"),
        ("r=32 Adding (384)", by_r[4]["mean_leaf_frac"], by_r[4]["mean_indeg_var"], "#2563eb", f"leaf={by_r[4]['mean_leaf_frac']:.4f}, Var={by_r[4]['mean_indeg_var']:.4f}"),
        ("r=64 Adding (384)", by_r[5]["mean_leaf_frac"], by_r[5]["mean_indeg_var"], "#0f766e", f"leaf={by_r[5]['mean_leaf_frac']:.4f}, Var={by_r[5]['mean_indeg_var']:.4f}"),
    ]
    row_h = gh / len(p1_bars)
    for idx, (label, lf, vr, col, note) in enumerate(p1_bars):
        yc = gy0 + idx * row_h + row_h * 0.22
        svg.append(f'<text x="{gx0-8}" y="{yc+14:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(label)}</text>')
        w_lf = max(2.0, lf * gw)
        w_vr = max(2.0, vr * gw)
        svg.append(f'<rect x="{gx0}" y="{yc:.1f}" width="{w_lf:.1f}" height="10" fill="{col}" fill-opacity="0.88" rx="2"/>')
        svg.append(f'<rect x="{gx0}" y="{yc+13:.1f}" width="{w_vr:.1f}" height="10" fill="#94a3b8" fill-opacity="0.72" rx="2"/>')
        tx = gx0 + max(w_lf, w_vr) + 5
        if tx > gx0 + gw - 125:
            tx = gx0 + 6
            svg.append(f'<text x="{tx:.1f}" y="{yc+9:.1f}" class="note" style="fill:#ffffff;font-weight:600">{esc(note)}</text>')
        else:
            svg.append(f'<text x="{tx:.1f}" y="{yc+16:.1f}" class="note">{esc(note)}</text>')

    svg.append(f'<rect x="{gx0+4}" y="{py+34}" width="10" height="7" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+18}" y="{py+41}" class="note">Leaf fraction Pr[indeg=0]</text>')
    svg.append(f'<rect x="{gx0+155}" y="{py+34}" width="10" height="7" fill="#94a3b8"/>')
    svg.append(f'<text x="{gx0+169}" y="{py+41}" class="note">In-degree variance Var(indeg)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Exact Graph Invariant Value (dashed red = 1/e = 0.3679) [pcc:unverified]</text>')

    # =========================================================================
    # PANEL B: Panel 2 — r-Adding Walk Convergence (r = 2..64)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">Panel 2: Exhaustive r-Adding Walks (r=2..64, 2,304 Full Graphs)</text>')

    gx0, gy0, gw, gh = px + 58, py + 48, 446, 226
    r_vals = [row["r"] for row in by_r]
    xs_pos = [gx0 + (i / (len(r_vals) - 1)) * gw for i in range(len(r_vals))]
    y_min, y_max = 0.8, 4.0

    def map_y_b(v):
        return gy0 + gh - ((v - y_min) / (y_max - y_min)) * gh

    for yv in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]:
        yy = map_y_b(yv)
        col = "#dc2626" if abs(yv - 1.0) < 1e-6 else "#e2e8f0"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="0.9" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')

    for i, r in enumerate(r_vals):
        svg.append(f'<line x1="{xs_pos[i]:.1f}" y1="{gy0}" x2="{xs_pos[i]:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xs_pos[i]:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">r={r}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_rho = [(xs_pos[i], map_y_b(row["mean_rho_fo"])) for i, row in enumerate(by_r)]
    pts_tail = [(xs_pos[i], map_y_b(row["mean_tail_fo"])) for i, row in enumerate(by_r)]
    pts_theo = [(xs_pos[i], map_y_b(row["theoretical_teske_rho"])) for i, row in enumerate(by_r)]

    poly_path(pts_theo, "#64748b", "1.6", "5,3")
    poly_path(pts_tail, "#0284c7", "1.8")
    poly_path(pts_rho, "#dc2626", "2.4")

    for i, row in enumerate(by_r):
        cx, cy = pts_rho[i]
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.0" fill="#dc2626"/>')
        dy = -8 if i > 0 else 14
        dx = 0 if i > 0 else 28
        svg.append(f'<text x="{cx+dx:.1f}" y="{cy+dy:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:#b91c1c">{row["mean_rho_fo"]:.2f}x</text>')
        tx, ty = pts_tail[i]
        svg.append(f'<circle cx="{tx:.1f}" cy="{ty:.1f}" r="3.0" fill="#0284c7"/>')

    # Legend in Panel B
    lx, ly = gx0 + 180, py + 62
    svg.append(f'<rect x="{lx-6}" y="{ly-12}" width="265" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+20}" y2="{ly}" stroke="#dc2626" stroke-width="2.4"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+3}" class="note">E[lambda+mu] / sqrt(pi N/2) (3.71x -> 1.00x)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+16}" x2="{lx+20}" y2="{ly+16}" stroke="#0284c7" stroke-width="1.8"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+19}" class="note">E[lambda] / sqrt(pi N/8) (1.70x -> 0.99x)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+32}" x2="{lx+20}" y2="{ly+32}" stroke="#64748b" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+35}" class="note">Variance-only bound sqrt(r/(r-1))</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Number of Adding Branches r (0/2,304 indeg &gt; r violations) [pcc:unverified]</text>')

    # =========================================================================
    # PANEL C: Panel 2 — Exact Finite-r Binomial Leaf Law (1 - 1/r)^r -> 1/e
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">Panel 3: Exact Finite-r Binomial Leaf Law (1-1/r)^r &amp; Variance 1-1/r</text>')

    gx0, gy0, gw, gh = px + 58, py + 48, 446, 228
    xs_c = [gx0 + (i / (len(r_vals) - 1)) * gw for i in range(len(r_vals))]
    y_min_c, y_max_c = 0.22, 0.39

    def map_y_c(v):
        return gy0 + gh - ((v - y_min_c) / (y_max_c - y_min_c)) * gh

    for yv in [0.24, 0.28, 0.32, 0.36, 0.3679]:
        yy = map_y_c(yv)
        is_e = abs(yv - 0.3679) < 1e-3
        col = "#dc2626" if is_e else "#e2e8f0"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="0.9" stroke-dasharray="3,3"/>')
        lbl_t = "1/e" if is_e else f"{yv:.2f}"
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl_t}</text>')

    for i, r in enumerate(r_vals):
        svg.append(f'<line x1="{xs_c[i]:.1f}" y1="{gy0}" x2="{xs_c[i]:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xs_c[i]:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">r={r}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_t_leaf = [(xs_c[i], map_y_c(row["theoretical_leaf_frac"])) for i, row in enumerate(by_r)]
    pts_o_leaf = [(xs_c[i], map_y_c(row["mean_leaf_frac"])) for i, row in enumerate(by_r)]
    poly_path(pts_t_leaf, "#0f172a", "1.8", "5,3")
    poly_path(pts_o_leaf, "#059669", "2.2")

    for i, row in enumerate(by_r):
        cx, cy = pts_o_leaf[i]
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.2" fill="#059669"/>')
        dy = 15 if i == 0 else -9
        svg.append(f'<text x="{cx:.1f}" y="{cy+dy:.1f}" text-anchor="middle" class="note" style="font-weight:600;fill:#065f46">{row["mean_leaf_frac"]:.4f}</text>')

    lx, ly = gx0 + 185, gy0 + gh - 56
    svg.append(f'<rect x="{lx-6}" y="{ly-12}" width="254" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+20}" y2="{ly}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+3}" class="note">Observed E(F_p) leaf frac (max err 0.0003)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+16}" x2="{lx+20}" y2="{ly+16}" stroke="#0f172a" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+19}" class="note">Exact theory (1 - 1/r)^r -> 1/e = 0.3679</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Exact Binomial(r, 1/r) In-Degree Law on E(F_p) [pcc:unverified]</text>')

    # =========================================================================
    # PANEL D: Panel 3 — 5 Walk Rules (7,680 Full Graphs + 320 Cold Solves)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">Panel 4: Walk-Rule Optimality (7,680 Graphs + 320 Cold Solves)</text>')

    gx0, gy0, gw, gh = px + 140, py + 50, 360, 224
    max_x = 1.90
    for xv in [0.0, 0.5, 0.7071, 1.0, 1.25, 1.5, 1.75]:
        xx = gx0 + (xv / max_x) * gw
        is_fo = abs(xv - 1.0) < 1e-3
        is_q = abs(xv - 0.7071) < 1e-3
        col = "#dc2626" if is_fo else ("#059669" if is_q else "#e2e8f0")
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="0.9" stroke-dasharray="3,3"/>')
        t = "1/v2" if is_q else ("1.0" if is_fo else f"{xv:.2f}" if xv == 1.25 or xv == 1.75 else f"{xv:.1f}")
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{t}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    order_idx = [4, 0, 2, 1, 3]  # neg_quot, uniform, heavy, classic3, extreme
    labels_map = {
        "neg_quotient_r32": "<-1> Quot r=32",
        "uniform_r32": "Uniform r=32",
        "heavy_skew_r32": "Skew p0=0.50",
        "classic_3set": "Classic 3-Set",
        "extreme_skew_r32": "Skew p0=0.80",
    }
    colors_map = {
        "neg_quotient_r32": "#059669",
        "uniform_r32": "#2563eb",
        "heavy_skew_r32": "#d97706",
        "classic_3set": "#9333ea",
        "extreme_skew_r32": "#dc2626",
    }

    bh = 25.0
    gap = gh / len(order_idx)
    for row_i, ri in enumerate(order_idx):
        r = rules[ri]
        yy = gy0 + row_i * gap + (gap - bh) / 2.0
        val = r["mean_rho_fo_full_n"]
        bw = (val / max_x) * gw
        col = colors_map[r["rule"]]
        lbl = labels_map[r["rule"]]
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        cold_rel = r["cold_ratio_vs_uniform"]
        txt = f'{val:.3f}x (cold {cold_rel:.2f}x)'
        if bw > gw - 110:
            svg.append(f'<text x="{gx0+bw-6:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="fill:#ffffff;font-weight:700">{esc(txt)}</text>')
        else:
            svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">E[rho] / sqrt(pi N/2) (24/24 Uniform Wins; Only &lt;-1&gt; Hits ~1/sqrt(2)) [pcc:unverified]</text>')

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
