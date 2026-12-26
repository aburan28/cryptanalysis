#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-weil-descent-ghs-genus-bound/results.json.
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
            / "20261225-prime-weil-descent-ghs-genus-bound"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_ghs_rows"]
    p2_sum = data["panel2_summary"]
    b1_rows = data["panel2_b1_rows"]
    b2_rows = data["panel2_b2_rows"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1160, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.5px; fill: #334155; font-weight: 600; }
  .leg { font-size: 8.8px; fill: #1e293b; }
  .note { font-size: 8.4px; fill: #475569; }
</style>""",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 82D: GHS Cover Genus Bounds, Gaudry-Theriault 2 - 2/g Dichotomy &amp; Prime-Field n = 1 Collapse</text>',
        '<text x="24" y="45" class="subtitle">PRIME-ELLIPTIC-WEIL-DESCENT-GHS-GENUS-BOUND-20261225 (EXP-PGHS-001) | Zero-dep Rust + 135-theorem Core Lean 4 (0 sorry) | [pcc:unverified]</text>',
    ]

    # Helper to draw panel box
    def panel_box(x0, y0, pw, ph, title):
        svg.append(
            f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )
        svg.append(f'<text x="{x0 + 12}" y="{y0 + 20}" class="ptitle">{esc(title)}</text>')

    # ------------------------------------------------------------------
    # Panel A (top-left): GHS Minimum Cover Genus log2(g_min) — Composite vs Prime vs n=1
    # ------------------------------------------------------------------
    ax0, ay0, apw, aph = 24, 62, 548, 336
    panel_box(ax0, ay0, apw, aph, "A. GHS Cover Genus Dichotomy: Composite vs Prime F_(2^n) & n = 1")
    px0, py0, pw, ph = ax0 + 54, ay0 + 38, apw - 76, aph - 86
    svg.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#ffffff" stroke="#e2e8f0"/>')

    # Select representative n values for clean bar chart
    show_n = [1, 12, 15, 16, 24, 32, 31, 127, 17, 11, 23, 89, 13, 19, 29, 61, 163]
    row_map = {r["n"]: r for r in p1_rows}
    ymax_a = 170.0
    for yv in [0, 40, 80, 120, 160]:
        yy = py0 + ph - (yv / ymax_a) * ph
        svg.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')

    bar_w = pw / len(show_n) * 0.68
    step_x = pw / len(show_n)
    for idx, nv in enumerate(show_n):
        cx = px0 + (idx + 0.5) * step_x
        if nv == 1:
            val = 0.0
            col = "#0f766e"
        else:
            r = row_map[nv]
            val = r["ghs_genus_min_log2"]
            col = "#2563eb" if not r["is_prime"] else ("#f59e0b" if r["ord_n_2"] <= 11 else "#dc2626")
        bh = max(2.0, (val / ymax_a) * ph)
        by = py0 + ph - bh
        svg.append(f'<rect x="{cx - bar_w/2:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
        svg.append(f'<text x="{cx:.1f}" y="{py0+ph+13}" text-anchor="middle" class="tick">{nv}</text>')
        if val >= 25 or nv in (1, 31, 127):
            svg.append(f'<text x="{cx:.1f}" y="{by-3:.1f}" text-anchor="middle" class="tick">{int(round(val))}</text>')

    svg.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')
    svg.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
    svg.append(f'<text x="{px0 + pw/2:.1f}" y="{py0+ph+30}" text-anchor="middle" class="lbl">Extension degree n (n=1 prime field, composite, Mersenne prime, full-ord prime)</text>')
    svg.append(f'<text x="{ax0+15}" y="{py0+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 {ax0+15} {py0+ph/2:.1f})" class="lbl">log2(g_min)</text>')
    # Legend A
    lx, ly = px0 + 10, py0 + 14
    for col, txt, dx in [
        ("#0f766e", "n=1 (g=1)", 0),
        ("#2563eb", "Composite (g<=7)", 74),
        ("#f59e0b", "Small-ord prime", 184),
        ("#dc2626", "Full-ord prime (exp g)", 286),
    ]:
        svg.append(f'<rect x="{lx+dx}" y="{ly-7}" width="9" height="9" fill="{col}"/>')
        svg.append(f'<text x="{lx+dx+12}" y="{ly+1}" class="leg">{esc(txt)}</text>')

    # ------------------------------------------------------------------
    # Panel B (top-right): Live Sub-Rho Positive Control B1 (Jac(C_3)) & B2 (E_1(F_{q^3}))
    # ------------------------------------------------------------------
    bx0, by0, bpw, bph = 588, 62, 548, 336
    panel_box(bx0, by0, bpw, bph, "B. Live Sub-Rho Positive Controls: Ambient Jac(C_3) & Composite E_1(F_(q^3))")
    qpx0, qpy0, qpw, qph = bx0 + 58, by0 + 38, bpw - 78, bph - 86
    svg.append(f'<rect x="{qpx0}" y="{qpy0}" width="{qpw}" height="{qph}" fill="#ffffff" stroke="#e2e8f0"/>')

    xmin_b, xmax_b = 7.0, 17.5
    ymin_b, ymax_b = 12.0, 20.0
    def map_bx(x): return qpx0 + (x - xmin_b) / (xmax_b - xmin_b) * qpw
    def map_by(y): return qpy0 + qph - (y - ymin_b) / (ymax_b - ymin_b) * qph

    for xv in [8, 10, 12, 14, 16]:
        xx = map_bx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{qpy0}" x2="{xx:.1f}" y2="{qpy0+qph}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{qpy0+qph+13}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [12, 14, 16, 18, 20]:
        yy = map_by(yv)
        svg.append(f'<line x1="{qpx0}" y1="{yy:.1f}" x2="{qpx0+qpw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{qpx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')

    def draw_series(pts, color, dash="", shape="circle"):
        pts_s = sorted(pts)
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{map_bx(x):.1f},{map_by(y):.1f}" for i, (x, y) in enumerate(pts_s))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d_str}" fill="none" stroke="{color}" stroke-width="2.0"{da}/>')
        for x, y in pts_s:
            cx, cy = map_bx(x), map_by(y)
            if shape == "circle":
                svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="{color}"/>')
            else:
                svg.append(f'<rect x="{cx-3:.1f}" y="{cy-3:.1f}" width="6" height="6" fill="{color}"/>')

    b1_rho_pts = [(r["order_bits"], math.log2(r["rho_mean_ops30"])) for r in b1_rows]
    b1_ic_pts = [(r["order_bits"], math.log2(r["ic_ops30"])) for r in b1_rows]
    b2_rho_pts = [(r["order_bits"], math.log2(r["rho_mean_ops30"])) for r in b2_rows]
    b2_ic_pts = [(r["order_bits"], math.log2(r["ic_ops30"])) for r in b2_rows]

    draw_series(b1_rho_pts, "#dc2626", "5,3", "circle")
    draw_series(b1_ic_pts, "#16a34a", "", "circle")
    draw_series(b2_rho_pts, "#7c3aed", "5,3", "square")
    draw_series(b2_ic_pts, "#2563eb", "", "square")

    svg.append(f'<line x1="{qpx0}" y1="{qpy0+qph}" x2="{qpx0+qpw}" y2="{qpy0+qph}" class="axis"/>')
    svg.append(f'<line x1="{qpx0}" y1="{qpy0}" x2="{qpx0}" y2="{qpy0+qph}" class="axis"/>')
    svg.append(f'<text x="{qpx0+qpw/2:.1f}" y="{qpy0+qph+30}" text-anchor="middle" class="lbl">Subgroup / Jacobian order log2(N)</text>')
    svg.append(f'<text x="{bx0+15}" y="{qpy0+qph/2:.1f}" text-anchor="middle" transform="rotate(-90 {bx0+15} {qpy0+qph/2:.1f})" class="lbl">log2(ops30)</text>')

    b1_ic_s = p2_sum["b1_ic_ops30_ols"]["slope"]
    b1_rh_s = p2_sum["b1_rho_ops30_ols"]["slope"]
    b2_ic_s = p2_sum["b2_ic_ops30_ols"]["slope"]
    b2_rh_s = p2_sum["b2_rho_ops30_ols"]["slope"]
    lx, ly = qpx0 + 8, qpy0 + 14
    for i_l, (col, txt) in enumerate([
        ("#16a34a", f"B1 Jac(C_3) GT-1LP IC (slope {b1_ic_s:.3f}, 2.92x win at q=53)"),
        ("#dc2626", f"B1 Jac(C_3) Ambient Rho (slope {b1_rh_s:.3f})"),
        ("#2563eb", f"B2 E_1(F_(q^3)) Phi->Jac(C_3) IC (slope {b2_ic_s:.3f})"),
        ("#7c3aed", f"B2 E_1(F_(q^3)) Pollard Rho (slope {b2_rh_s:.3f})"),
    ]):
        svg.append(f'<rect x="{lx}" y="{ly + i_l*13 - 7}" width="9" height="9" fill="{col}"/>')
        svg.append(f'<text x="{lx+13}" y="{ly + i_l*13 + 1}" class="leg">{esc(txt)}</text>')

    # ------------------------------------------------------------------
    # Panel C (bottom-left): Exact 2 - 2/g vs Ambient (g/2) and Subgroup (n/2)
    # ------------------------------------------------------------------
    cx0, cy0, cpw, cph = 24, 414, 548, 342
    panel_box(cx0, cy0, cpw, cph, "C. Gaudry-Theriault 2 - 2/g Exponent Dichotomy: Ambient vs n = 1, 2, 3")
    cpx0, cpy0, cp_w, cp_h = cx0 + 54, cy0 + 38, cpw - 74, cph - 86
    svg.append(f'<rect x="{cpx0}" y="{cpy0}" width="{cp_w}" height="{cp_h}" fill="#ffffff" stroke="#e2e8f0"/>')

    xmin_c, xmax_c = 1.8, 6.2
    ymin_c, ymax_c = 0.0, 3.2
    def map_cx(g): return cpx0 + (g - xmin_c) / (xmax_c - xmin_c) * cp_w
    def map_cy(v): return cpy0 + cp_h - (v - ymin_c) / (ymax_c - ymin_c) * cp_h

    for gv in [2, 3, 4, 5, 6]:
        xx = map_cx(gv)
        svg.append(f'<line x1="{xx:.1f}" y1="{cpy0}" x2="{xx:.1f}" y2="{cpy0+cp_h}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{cpy0+cp_h+13}" text-anchor="middle" class="tick">g={gv}</text>')
    for yv in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        yy = map_cy(yv)
        svg.append(f'<line x1="{cpx0}" y1="{yy:.1f}" x2="{cpx0+cp_w}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{cpx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    # Horizontal lines for n=1 (0.5), n=2 (1.0), n=3 (1.5)
    for val, col, lab in [
        (0.5, "#0f766e", "n=1 Prime E(F_p) rho = 0.50 (ALWAYS BELOW 2-2/g)"),
        (1.0, "#64748b", "n=2 Quadratic rho = 1.00 (ties at g=2)"),
        (1.5, "#2563eb", "n=3 Cubic rho = 1.50 (g=2,3 sub-rho)"),
    ]:
        yy = map_cy(val)
        svg.append(f'<line x1="{cpx0}" y1="{yy:.1f}" x2="{cpx0+cp_w}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.5" stroke-dasharray="5,3"/>')
        svg.append(f'<text x="{cpx0+cp_w-4}" y="{yy-4:.1f}" text-anchor="end" class="note" style="fill:{col}">{esc(lab)}</text>')

    # Ambient rho g/2 line
    amb_d = " ".join(f"{'M' if i==0 else 'L'}{map_cx(g):.1f},{map_cy(g/2.0):.1f}" for i, g in enumerate([2, 3, 4, 5, 6]))
    svg.append(f'<path d="{amb_d}" fill="none" stroke="#9333ea" stroke-width="2.0" stroke-dasharray="3,2"/>')
    for g in [2, 3, 4, 5, 6]:
        svg.append(f'<circle cx="{map_cx(g):.1f}" cy="{map_cy(g/2.0):.1f}" r="3.2" fill="#9333ea"/>')

    # 2 - 2/g curve
    gt_d = " ".join(f"{'M' if i==0 else 'L'}{map_cx(g):.1f},{map_cy(2.0 - 2.0/g):.1f}" for i, g in enumerate([2, 3, 4, 5, 6]))
    svg.append(f'<path d="{gt_d}" fill="none" stroke="#dc2626" stroke-width="2.6"/>')
    for g in [2, 3, 4, 5, 6]:
        val = 2.0 - 2.0 / g
        svg.append(f'<circle cx="{map_cx(g):.1f}" cy="{map_cy(val):.1f}" r="3.8" fill="#dc2626"/>')
        svg.append(f'<text x="{map_cx(g):.1f}" y="{map_cy(val)-7:.1f}" text-anchor="middle" class="tick" style="fill:#991b1b;font-weight:700">{val:.2f}</text>')

    svg.append(f'<line x1="{cpx0}" y1="{cpy0+cp_h}" x2="{cpx0+cp_w}" y2="{cpy0+cp_h}" class="axis"/>')
    svg.append(f'<line x1="{cpx0}" y1="{cpy0}" x2="{cpx0}" y2="{cpy0+cp_h}" class="axis"/>')
    svg.append(f'<text x="{cpx0+cp_w/2:.1f}" y="{cpy0+cp_h+30}" text-anchor="middle" class="lbl">Cover genus g</text>')
    svg.append(f'<text x="{cx0+15}" y="{cpy0+cp_h/2:.1f}" text-anchor="middle" transform="rotate(-90 {cx0+15} {cpy0+cp_h/2:.1f})" class="lbl">Exponent in base field q (or p)</text>')
    svg.append(f'<rect x="{cpx0+8}" y="{cpy0+8}" width="9" height="9" fill="#dc2626"/>')
    svg.append(f'<text x="{cpx0+21}" y="{cpy0+16}" class="leg">Gaudry-Theriault 2 - 2/g (min 1.00 at g=2, rises to 2.00)</text>')
    svg.append(f'<rect x="{cpx0+8}" y="{cpy0+22}" width="9" height="9" fill="#9333ea"/>')
    svg.append(f'<text x="{cpx0+21}" y="{cpy0+30}" class="leg">Ambient Jac(C_g) Pollard rho g/2 (beaten iff g &gt;= 3)</text>')

    # ------------------------------------------------------------------
    # Panel D (bottom-right): Cold Prime-Field E_1(F_p) Live ECDLP (28 curves 12b..18b)
    # ------------------------------------------------------------------
    dx0, dy0, dpw, dph = 588, 414, 548, 342
    panel_box(dx0, dy0, dpw, dph, "D. Live Prime-Field E_1(F_p) Benchmarks (28 Curves 12b..18b, 100% Verified)")
    dpx0, dpy0, dp_w, dp_h = dx0 + 58, dy0 + 38, dpw - 78, dph - 86
    svg.append(f'<rect x="{dpx0}" y="{dpy0}" width="{dp_w}" height="{dp_h}" fill="#ffffff" stroke="#e2e8f0"/>')

    by_b = defaultdict(list)
    for r in p4_rows:
        by_b[r["bits"]].append(r)
    bits_sorted = sorted(by_b.keys())

    xmin_d, xmax_d = 11.7, 18.3
    ymin_d, ymax_d = 11.5, 37.5
    def map_dx(b): return dpx0 + (b - xmin_d) / (xmax_d - xmin_d) * dp_w
    def map_dy(v): return dpy0 + dp_h - (v - ymin_d) / (ymax_d - ymin_d) * dp_h

    for bv in bits_sorted:
        xx = map_dx(bv)
        svg.append(f'<line x1="{xx:.1f}" y1="{dpy0}" x2="{xx:.1f}" y2="{dpy0+dp_h}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{dpy0+dp_h+13}" text-anchor="middle" class="tick">{bv}b</text>')
    for yv in [12, 16, 20, 24, 28, 32, 36]:
        yy = map_dy(yv)
        svg.append(f'<line x1="{dpx0}" y1="{yy:.1f}" x2="{dpx0+dp_w}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{dpx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')

    def draw_d_series(key_fn, color, dash="", shape="circle"):
        pts = []
        for b in bits_sorted:
            vals = [key_fn(r) for r in by_b[b]]
            pts.append((b, math.log2(sum(vals) / len(vals))))
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{map_dx(x):.1f},{map_dy(y):.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d_str}" fill="none" stroke="{color}" stroke-width="2.1"{da}/>')
        for x, y in pts:
            cx, cy = map_dx(x), map_dy(y)
            if shape == "circle":
                svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.3" fill="{color}"/>')
            else:
                svg.append(f'<rect x="{cx-3:.1f}" y="{cy-3:.1f}" width="6" height="6" fill="{color}"/>')

    draw_d_series(lambda r: r["ideal_la0_plain_sqrt_ops30"], "#94a3b8", "4,3", "square")
    draw_d_series(lambda r: r["ic_ops30"], "#dc2626", "", "circle")
    draw_d_series(lambda r: r["pb_ops30"], "#f59e0b", "5,3", "square")
    draw_d_series(lambda r: r["rho_ops30"], "#16a34a", "", "circle")

    svg.append(f'<line x1="{dpx0}" y1="{dpy0+dp_h}" x2="{dpx0+dp_w}" y2="{dpy0+dp_h}" class="axis"/>')
    svg.append(f'<line x1="{dpx0}" y1="{dpy0}" x2="{dpx0}" y2="{dpy0+dp_h}" class="axis"/>')
    svg.append(f'<text x="{dpx0+dp_w/2:.1f}" y="{dpy0+dp_h+30}" text-anchor="middle" class="lbl">Prime-order E_1(F_p) bit-length log2(p)</text>')
    svg.append(f'<text x="{dx0+15}" y="{dpy0+dp_h/2:.1f}" text-anchor="middle" transform="rotate(-90 {dx0+15} {dpy0+dp_h/2:.1f})" class="lbl">log2(mean ops30)</text>')

    ols4 = p4_sum["ols_ops30"]
    lx, ly = dpx0 + 8, dpy0 + 13
    for i_l, (col, txt) in enumerate([
        ("#94a3b8", f"Ideal la=0 plain-IC |B|=sqrt(p) (slope {ols4['jac_c2_gaudry_ideal_la0_plain_sqrt']['slope']:.3f})"),
        ("#dc2626", f"Live Jac(C_2) Gaudry 2LP IC (slope {ols4['jac_c2_gaudry_ic']['slope']:.3f}, 884x loss @18b)"),
        ("#f59e0b", f"Live Jac(C_2) pi* Pullback Rho (slope {ols4['jac_c2_pullback_rho']['slope']:.3f}, 8.4x loss @18b)"),
        ("#16a34a", f"Live E_1(F_p) Pollard Rho W=16 (slope {ols4['pollard_rho_w16_neg']['slope']:.3f}, wins 28/28)"),
    ]):
        svg.append(f'<rect x="{lx}" y="{ly + i_l*13 - 7}" width="9" height="9" fill="{col}"/>')
        svg.append(f'<text x="{lx+13}" y="{ly + i_l*13 + 1}" class="leg">{esc(txt)}</text>')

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
