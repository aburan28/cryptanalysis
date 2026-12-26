#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-matrix-group-gl2-rep-dim/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-matrix-group-gl2-rep-dim" / "results.json"
    d = json.loads(res_path.read_text())

    p1_rows = d["panel1_rows"]
    p1_sum = d["panel1_summary"]
    p2_rows = d["panel2_rows"]
    p2_sum = d["panel2_summary"]
    p3a_rows = d["panel3a_rows"]
    p3a_sum = d["panel3a_summary"]
    p3b_sum = d["panel3b_summary"]
    p4_rows = d["panel4_rows"]
    p4_sum = d["panel4_summary"]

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
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 89C: GL_2(F_p)/SL_2(F_p) Menezes-Wu Collapse vs Prime-Order E(F_p) Faithful Rep-Dim Wall</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225 | P1: 24 primes (12..22b) all 3 classes | '
        'P2: 16 k=2 curves (1,600/1,600 hom) | P3-P4: 32 cold curves + 112 rho | P5: 116 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.8", dash=""):
        pts_s = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{pts_s}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Controls (P1 + P2) Menezes-Wu Sub-Rho Collapse vs Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls: GL_2/SL_2 &amp; k=2 EC Menezes-Wu Collapse (12..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 88
    xmin_a, xmax_a = 8.0, 21.6
    ymin_a, ymax_a = 4.0, 17.5

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (ly - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [5, 8, 11, 14, 17]:
        _, yy = map_a(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 13, 16, 19, 21]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Trend lines + scatter
    series_a = [
        ("Unipotent O(1)", p1_sum["ols_unipotent_ops30"], "#059669",
         [(math.log2(r["p"]), math.log2(r["unipotent"]["ops30"])) for r in p1_rows], ""),
        ("Split GL_2 MW+IC", p1_sum["ols_split_mw_ic_ops30"], "#2563eb",
         [(math.log2(r["r_split"]), math.log2(r["split_mw_ic"]["ops30"])) for r in p1_rows], ""),
        ("Nonsplit SL_2 Z[i] IC", p1_sum["ols_nonsplit_mw_ic_ops30"], "#7c3aed",
         [(math.log2(r["r_ns"]), math.log2(r["nonsplit_mw_ic"]["ops30"])) for r in p1_rows], ""),
        ("k=2 EC->SL_2 MW+IC", p2_sum["ols_k2_mw_ic_ops30"], "#d97706",
         [(math.log2(r["n"]), math.log2(r["k2_embed_mw_ic"]["total_ops30"])) for r in p2_rows], ""),
        ("Matched Split GL_2 rho", p1_sum["ols_split_rho_ops30"], "#dc2626",
         [(math.log2(r["r_split"]), math.log2(r["split_rho"]["ops30"])) for r in p1_rows], "4,3"),
    ]
    for _, o, col, pts, dash in series_a:
        x0 = min(x for x, _ in pts)
        x1 = max(x for x, _ in pts)
        poly_path(
            [map_a(x0, o["intercept"] + o["slope"] * x0),
             map_a(x1, o["intercept"] + o["slope"] * x1)],
            col, "1.7", dash
        )
        for lx, ly in pts:
            xx, yy = map_a(lx, ly)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.5" fill="{col}" fill-opacity="0.80"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="212" height="80" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (lbl, o, col, _, dash) in enumerate(series_a):
        ly = gy0 + 16 + idx * 14.2
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3:.1f}" x2="{gx0+25}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{gx0+30}" y="{ly:.1f}" class="note">{esc(lbl)}: {o["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subgroup order log2(r) (or log2(p) for unipotent)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted ops30 = fmul + 30*finv (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Cold Prime-Order E(F_p) Faithful Rep-Dim Wall d_min = ord_N(p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold Prime-Order E(F_p): Faithful Rep-Dim d_min = ord_N(p) (32 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 88
    xmin_b, xmax_b = 10.6, 20.4
    ymin_b, ymax_b = 0.0, 21.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0, 5, 10, 15, 20]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines: d = N (y = x), d = 32 (y = 5), d = 2 (y = 1)
    poly_path([map_b(11.0, 11.0), map_b(20.0, 20.0)], "#94a3b8", "1.2", "3,3")
    poly_path([map_b(10.8, 5.0), map_b(20.2, 5.0)], "#dc2626", "1.3", "5,3")
    poly_path([map_b(10.8, 1.0), map_b(20.2, 1.0)], "#059669", "1.6", "")

    o_dmin = p3a_sum["ols_d_min_fp"]
    poly_path(
        [map_b(11.0, o_dmin["intercept"] + o_dmin["slope"] * 11.0),
         map_b(20.0, o_dmin["intercept"] + o_dmin["slope"] * 20.0)],
        "#1d4ed8", "1.8", ""
    )

    # Auxiliary chars (light dots) + native F_p (dark dots)
    for r in p3a_rows:
        lx = math.log2(r["n"])
        for dq in r["aux_d_mins"]:
            xx, yy = map_b(lx, math.log2(dq))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="1.8" fill="#64748b" fill-opacity="0.35"/>')
        xx, yy = map_b(lx, math.log2(r["d_min_fp"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="#1d4ed8" stroke="#fff" stroke-width="0.6"/>')

    # k=2 supersingular curves sit at d = 2 (log2 = 1)
    for r in p2_rows:
        lx = math.log2(r["n"])
        if xmin_b <= lx <= xmax_b:
            xx, yy = map_b(lx, 1.0)
            svg.append(f'<rect x="{xx-2.4:.1f}" y="{yy-2.4:.1f}" width="4.8" height="4.8" fill="#059669"/>')

    # Annotations
    _, y32 = map_b(16, 5.0)
    svg.append(f'<text x="{gx0+gw-4}" y="{y32-4:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">d = 32 audit cap: 0/32 native &amp; 0/160 aux hits</text>')
    _, y2 = map_b(16, 1.0)
    svg.append(f'<text x="{gx0+gw-4}" y="{y2-4:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">k=2 supersingular: d_min = 2 (SL_2)</text>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="218" height="46" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+17}" r="3.2" fill="#1d4ed8"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+20}" class="note">Cold d_min(F_p): slope {o_dmin["slope"]:.3f}, med d/N={p3a_sum["median_d_min_over_n"]:.3f}</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+34}" r="2.2" fill="#64748b"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+37}" class="note">Aux chars q in {{2,3,5,7,11}}: 160/160 &gt; 32</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime curve order log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Min faithful rep dimension log2(d_min)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: OLS Scaling Exponent Forest Plot with 95% CIs (All 6 Regimes)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. OLS Scaling Exponents (95% CI): O(1) &amp; Sub-Rho vs Rho vs Omega(N^2)</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 40, pw - 176, ph - 82
    xmin_c, xmax_c = -0.10, 2.35

    def map_cx(v: float):
        return gx0 + (v - xmin_c) / (xmax_c - xmin_c) * gw

    for xv in [0.0, 0.35, 0.50, 1.00, 1.50, 2.00]:
        xx = map_cx(xv)
        col = "#dc2626" if xv == 0.50 else ("#059669" if xv == 0.35 else "#cbd5e1")
        dash = "4,3" if xv in (0.35, 0.50, 2.00) else "2,3"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    forest = [
        ("P1: GL_2 Unipotent O(1)", p1_sum["ols_unipotent_ops30"], "#059669"),
        ("P2: k=2 EC->SL_2 MW+IC", p2_sum["ols_k2_mw_ic_ops30"], "#d97706"),
        ("P1: SL_2 Nonsplit Z[i] IC", p1_sum["ols_nonsplit_mw_ic_ops30"], "#7c3aed"),
        ("P1: GL_2 Split F_p* IC", p1_sum["ols_split_mw_ic_ops30"], "#2563eb"),
        ("P1: Matched GL_2 Rho", p1_sum["ols_split_rho_ops30"], "#64748b"),
        ("P2: Matched k=2 EC Rho", p2_sum["ols_k2_rho_ops30"], "#64748b"),
        ("P4: Cold EC Rho (W=16)", p4_sum["ols_cold_rho_ops30"], "#0f766e"),
        ("P3A: Cold d_min=ord_N(p)", p3a_sum["ols_d_min_fp"], "#1d4ed8"),
        ("P4: Cold d_min^2 Matvec", p3a_sum["ols_matvec_floor"], "#dc2626"),
    ]
    step_y = gh / (len(forest) + 0.6)
    for idx, (lbl, o, col) in enumerate(forest):
        yy = gy0 + (idx + 0.8) * step_y
        x_lo = map_cx(max(xmin_c, o["ci95_lo"]))
        x_hi = map_cx(min(xmax_c, o["ci95_hi"]))
        x_pt = map_cx(o["slope"])
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy-3.5:.1f}" x2="{x_lo:.1f}" y2="{yy+3.5:.1f}" stroke="{col}" stroke-width="1.4"/>')
        svg.append(f'<line x1="{x_hi:.1f}" y1="{yy-3.5:.1f}" x2="{x_hi:.1f}" y2="{yy+3.5:.1f}" stroke="{col}" stroke-width="1.4"/>')
        svg.append(f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<text x="{x_hi+5:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:600">{o["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Empirical log-log scaling exponent alpha (cost ~ N^alpha)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Cold E(F_p) Head-to-Head: W=16 Pollard Rho vs Omega(d_min^2) Floor
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Cold E(F_p) Wall: O(sqrt(N)) Rho (112/112) vs Single d_min^2 Matvec</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 88
    xmin_d, xmax_d = 10.6, 20.4
    ymin_d, ymax_d = 9.0, 39.5

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [10, 15, 20, 25, 30, 35]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    o_rho = p4_sum["ols_cold_rho_ops30"]
    o_mv = p3a_sum["ols_matvec_floor"]
    poly_path(
        [map_d(11.0, o_rho["intercept"] + o_rho["slope"] * 11.0),
         map_d(18.2, o_rho["intercept"] + o_rho["slope"] * 18.2)],
        "#0f766e", "1.9", ""
    )
    poly_path(
        [map_d(11.0, o_mv["intercept"] + o_mv["slope"] * 11.0),
         map_d(20.0, o_mv["intercept"] + o_mv["slope"] * 20.0)],
        "#dc2626", "1.9", ""
    )
    for r in p4_rows:
        lx = math.log2(r["n"])
        x1, y1 = map_d(lx, math.log2(r["rho_mean_ops30"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.0" fill="#0f766e" stroke="#fff" stroke-width="0.6"/>')
    for r in p3a_rows:
        lx = math.log2(r["n"])
        x2, y2 = map_d(lx, math.log2(r["matvec_ops_floor"]))
        svg.append(f'<rect x="{x2-2.7:.1f}" y="{y2-2.7:.1f}" width="5.4" height="5.4" fill="#dc2626" fill-opacity="0.82"/>')

    # Legend & P3B summary box
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="268" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+13}" y="{gy0+13}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+19}" class="note">Single d_min x d_min matvec: slope {o_mv["slope"]:.3f} (32/32 &gt; rho)</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+32}" r="3.2" fill="#0f766e"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+35}" class="note">Cold EC Pollard rho W=16: slope {o_rho["slope"]:.3f} (608 B RAM)</text>')
    svg.append(
        f'<text x="{gx0+13}" y="{gy0+52}" class="note" style="fill:#475569">'
        f'P3B lifts: 0/{p3b_sum["total_cold_additions"]} hom | AUC [{p3b_sum["min_auc"]:.3f},{p3b_sum["max_auc"]:.3f}] | MI&lt;={p3b_sum["max_mi_bc_bits"]:.4f}b</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime curve order log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Arithmetic ops (log2)</text>')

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
