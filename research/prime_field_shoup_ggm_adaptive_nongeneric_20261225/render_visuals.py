#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-shoup-ggm-adaptive-nongeneric/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-shoup-ggm-adaptive-nongeneric"
            / "results.json"
        ).read_text()
    )

    p1a_rows = data["panel1a_rows"]
    p1b_sum = data["panel1b_summary"]
    cheon_rows = data["panel1b_cheon_rows"]
    ic_rows = data["panel1b_fp_star_ic_rows"]
    p2_overall = data["panel2_overall"]
    p3_cells = data["panel3_cells"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 72B: Shoup (1997) GGM Lower Bound vs Non-Generic Coordinate-Steered Adaptive Strategies on E(F_p)</text>',
        (
            '<text x="24" y="45" class="subtitle">'
            'PRIME-SHOUP-GGM-ADAPTIVE-NON-GENERIC-AUDIT-20261225 | P1: 30,000 Shoup oracle trials + (F_p,+)/F_p*/Cheon escapes | '
            'P2: 1,920 solves (0/6 beat rho) | P3: 4,000 targets (0 violations) | 90 Lean 4 thms [pcc:unverified]</text>'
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
    # PANEL A: Exact Shoup Oracle Calibration (Control 1A, 30,000 trials)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Control 1A: Exact Shoup Opaque-Handle Oracle vs Birthday &amp; Shoup Ceiling</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 88
    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = gy0 + gh - yv * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        xx = gx0 + (xv / 2.1) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical curves: Shoup ceiling min(1, c^2/2) and Birthday 1 - exp(-c^2/2)
    shoup_pts = []
    bday_pts = []
    for i in range(43):
        c = i * 0.05
        xx = gx0 + (c / 2.1) * gw
        shoup_pts.append((xx, gy0 + gh - min(1.0, 0.5 * c * c) * gh))
        bday_pts.append((xx, gy0 + gh - (1.0 - math.exp(-0.5 * c * c)) * gh))
    poly_path(shoup_pts, "#dc2626", "2.0", "5,3")
    poly_path(bday_pts, "#0f766e", "2.0")

    # Empirical mean points over 14..24b
    for c in [0.25, 0.50, 1.00, 1.50, 2.00]:
        rs = [r for r in p1a_rows if abs(r["c"] - c) < 1e-6]
        mp = statistics.mean(r["p_emp"] for r in rs)
        xx = gx0 + (c / 2.1) * gw
        yy = gy0 + gh - mp * gh
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.4" fill="#2563eb" stroke="#ffffff" stroke-width="1.0"/>')

    # Legend A
    lx, ly = gx0 + 12, gy0 + 14
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+20}" y2="{ly}" stroke="#dc2626" stroke-width="2.0" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+3}" class="note">Shoup ceiling min(1, q(q-1)/2N)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+20}" y2="{ly+15}" stroke="#0f766e" stroke-width="2.0"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+18}" class="note">Birthday law 1 - exp(-q^2/2N)</text>')
    svg.append(f'<circle cx="{lx+10}" cy="{ly+30}" r="4.0" fill="#2563eb"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+33}" class="note">Feistel PRP oracle (30k trials, MAE=0.0081)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Query budget c = q / sqrt(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Win probability Pr[win &lt;= q]</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Non-Generic Positive Controls Shattering Shoup's Bound (16..24b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Control 1B: Non-Generic Escapes Shattering Shoup Ceiling (Log Scale)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 88
    bits_x = [16, 18, 20, 22, 24]
    # y in log10(shatter factor) from 0 to 7.5
    max_ly = 7.6
    for lv, lbl in [(0, "1x"), (1, "10x"), (2, "10^2x"), (4, "10^4x"), (6, "10^6x"), (7, "10^7x")]:
        yy = gy0 + gh - (lv / max_ly) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for b in bits_x:
        xx = gx0 + ((b - 15.5) / 9.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Additive (F_p, +) shatter_vs_q2
    add_pts = []
    for r in data["panel1b_additive_rows"]:
        if r["bits"] >= 16:
            xx = gx0 + ((r["bits"] - 15.5) / 9.0) * gw
            yy = gy0 + gh - (math.log10(max(1.0, r["shatter_vs_q2"])) / max_ly) * gh
            add_pts.append((xx, yy))
    poly_path(add_pts, "#7c3aed", "2.2")
    for xx, yy in add_pts:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#7c3aed"/>')

    # Cheon d-DLP mean shatter per bit
    cheon_pts = []
    for b in bits_x:
        rs = [r for r in cheon_rows if r["bits"] == b]
        ms = statistics.mean(r["shatter_factor"] for r in rs)
        xx = gx0 + ((b - 15.5) / 9.0) * gw
        yy = gy0 + gh - (math.log10(max(1.0, ms)) / max_ly) * gh
        cheon_pts.append((xx, yy))
    poly_path(cheon_pts, "#d97706", "2.2")
    for xx, yy in cheon_pts:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#d97706"/>')

    # F_p^* IC shatter per bit
    ic_pts = []
    for r in ic_rows:
        xx = gx0 + ((r["bits"] - 15.5) / 9.0) * gw
        yy = gy0 + gh - (math.log10(max(1.0, r["shatter_factor"])) / max_ly) * gh
        ic_pts.append((xx, yy))
    poly_path(ic_pts, "#059669", "2.2")
    for xx, yy in ic_pts:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#059669"/>')

    # Real E(F_p) generic baseline = 1.0x
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh:.1f}" x2="{gx0+gw}" y2="{gy0+gh:.1f}" stroke="#0f172a" stroke-width="1.6" stroke-dasharray="4,2"/>')

    # Legend B
    lx, ly = gx0 + 10, gy0 + 14
    svg.append(f'<circle cx="{lx+5}" cy="{ly}" r="3.5" fill="#7c3aed"/><text x="{lx+14}" y="{ly+3}" class="note">Additive (F_p,+) q=1: 1.2e7x at 24b</text>')
    svg.append(f'<circle cx="{lx+5}" cy="{ly+15}" r="3.5" fill="#d97706"/><text x="{lx+14}" y="{ly+18}" class="note">Cheon d-DLP E(F_p): slope {p1b_sum["cheon_q_ols"]["slope"]:.3f}, 150.9x at 24b</text>')
    svg.append(f'<circle cx="{lx+5}" cy="{ly+30}" r="3.5" fill="#059669"/><text x="{lx+14}" y="{ly+33}" class="note">F_p^* safe-prime IC: 2.6x at 24b</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group order bit-length</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Shoup shatter factor (Pr_win / bound)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 — 6 Non-Generic Coordinate-Steered Strategies vs Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 2: Cost T_coll / sqrt(N) on Cold E(F_p) (14..20b, 1,920 Solves)</text>'
    )
    gx0, gy0, gw, gh = px + 140, py + 42, pw - 196, ph - 82
    max_lx = math.log10(45.0)
    # Show log10 scale from 0.5x to 45x
    min_lx = math.log10(0.5)

    def map_x_c(val):
        return gx0 + (math.log10(max(0.5, val)) - min_lx) / (max_lx - min_lx) * gw

    for xv in [0.5, 1.0, 2.0, 5.0, 10.0, 30.0]:
        xx = map_x_c(xv)
        col = "#dc2626" if xv == 1.0 else "#e2e8f0"
        sw = "1.2" if xv == 1.0 else "0.8"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="{sw}" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:g}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    labels_c = {
        "generic_rho_neg_w16": ("Generic rho <-1>", "#0f766e"),
        "qr_legendre_steered_walk": ("QR Legendre steered", "#2563eb"),
        "generic_rho_plain_w16": ("Generic rho plain", "#059669"),
        "smooth_x_biased_walk": ("Smooth-x biased (r=4)", "#d97706"),
        "greedy_min_x_walk": ("Greedy min-x (r=4)", "#ea580c"),
        "hamming_min_x_walk": ("Hamming min-x (r=4)", "#dc2626"),
        "lsb_zero_forcing_walk": ("LSB zero-force (r=4)", "#b91c1c"),
        "x_diff_beam_walk": ("x-diff beam (W=4)", "#7c3aed"),
    }
    ordered = sorted(p2_overall, key=lambda r: r["mean_t_over_sqrt_n"])
    bh = 20.0
    gap = gh / len(ordered)
    for idx, r in enumerate(ordered):
        lbl, col = labels_c[r["strategy"]]
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        x_end = map_x_c(r["mean_t_over_sqrt_n"])
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{max(4.0, x_end - gx0):.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(
            f'<text x="{x_end+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{r["mean_t_over_sqrt_n"]:.2f}x (a={r["ols_slope"]:.2f})</text>'
        )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Mean honest EC additions / sqrt(N) (log scale; 0/6 non-generic &lt; 1.0x)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 — Adaptive q-Query Win-Probability Envelope (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3: Adaptive q-Query Envelope on Cold E(F_p) (4,000 Targets, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 88
    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = gy0 + gh - yv * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [0.25, 0.50, 1.00, 1.50]:
        xx = gx0 + (xv / 1.6) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shoup ceiling & birthday curve on [0, 1.55]
    sh_pts = []
    bd_pts = []
    for i in range(32):
        c = i * 0.05
        xx = gx0 + (c / 1.6) * gw
        sh_pts.append((xx, gy0 + gh - min(1.0, 0.5 * c * c) * gh))
        bd_pts.append((xx, gy0 + gh - (1.0 - math.exp(-0.5 * c * c)) * gh))
    poly_path(sh_pts, "#dc2626", "2.0", "5,3")
    poly_path(bd_pts, "#64748b", "1.6", "2,2")

    p3_series = [
        ("generic_rho_plain_w16", "Generic rho plain", "#0f766e"),
        ("qr_legendre_steered_walk", "QR Legendre steered", "#2563eb"),
        ("x_diff_beam_walk", "x-diff beam (W=4)", "#7c3aed"),
        ("greedy_min_x_walk", "r=4 greedy min-x (~16x loss)", "#ea580c"),
    ]
    for sname, _lbl, col in p3_series:
        pts = []
        for cv in [0.25, 0.50, 1.00, 1.50]:
            cs = [x for x in p3_cells if x["strategy"] == sname and abs(x["c"] - cv) < 1e-6]
            mp = statistics.mean(x["p_emp"] for x in cs)
            pts.append((gx0 + (cv / 1.6) * gw, gy0 + gh - mp * gh))
        poly_path(pts, col, "2.1")
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.5" fill="{col}" stroke="#ffffff" stroke-width="0.7"/>')

    # Legend D
    lx, ly = gx0 + 10, gy0 + 12
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#dc2626" stroke-width="2.0" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+23}" y="{ly+3}" class="note">Shoup ceiling (0/112 violations, max Z=1.29)</text>')
    for idx, (_s, lbl, col) in enumerate(p3_series):
        yy = ly + 14 * (idx + 1)
        svg.append(f'<line x1="{lx}" y1="{yy}" x2="{lx+18}" y2="{yy}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{lx+23}" y="{yy+3}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Query budget c = q / sqrt(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Empirical Pr[win &lt;= q]</text>')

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
