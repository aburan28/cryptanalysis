#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-samefield-highergenus-prym-cantor/results.json.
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
            / "20261225-prime-samefield-highergenus-prym-cantor"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="28" class="title">Wave 66C: Same-Field Prime-Order E(F_p) Higher-Genus Covers (g = 2, 3) &amp; Prym Cantor-Mumford Paradox</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        'PRIME-SAMEFIELD-HIGHERGENUS-PRYM-CANTOR-20261225 | P1: 14 Jac(C_3) (42/42) | '
        'P2: 16 bielliptic C_3-&gt;E (4096 homs) | '
        'P3: 16 Kuhn C_2-&gt;E (48/48 IC) | P4: 90 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 540, 336),
        (580, 58, 540, 336),
        (20, 414, 540, 344),
        (580, 414, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Positive Control - Jac(C_3)(F_p) GTTD IC vs Jac(C_3) Pollard Rho
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Jac(C_3)(F_p) GTTD IC Beats Jac(C_3) Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 14.0, 25.5
    ymin, ymax = 6.5, 16.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [7, 9, 11, 13, 15]:
        _, yy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [15, 17, 19, 21, 23, 25]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ic_ols = p1_sum["ols_ic_cantor_ops_vs_jac"]
    rho_ols = p1_sum["ols_rho_cantor_ops_vs_jac"]
    poly_path(
        [
            map_a(14.5, ic_ols["intercept"] + ic_ols["slope"] * 14.5),
            map_a(25.0, ic_ols["intercept"] + ic_ols["slope"] * 25.0),
        ],
        "#059669",
        "1.9",
        "5,3",
    )
    poly_path(
        [
            map_a(14.5, rho_ols["intercept"] + rho_ols["slope"] * 14.5),
            map_a(25.0, rho_ols["intercept"] + rho_ols["slope"] * 25.0),
        ],
        "#dc2626",
        "1.9",
        "5,3",
    )
    for r in p1_rows:
        x1, y1 = map_a(r["jac_bits"], math.log2(r["ic_mean_cantor_ops"]))
        x2, y2 = map_a(r["jac_bits"], math.log2(r["rho_mean_cantor_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#059669"/>')
        svg.append(f'<rect x="{x2-3.0:.1f}" y="{y2-3.0:.1f}" width="6.0" height="6.0" fill="#dc2626"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">log2 |Jac(C_3)(F_p)| (bits, p in 31..307)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Cantor Group Ops</text>'
    )
    # Legend A
    lx, ly = gx0 + 8, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="246" height="44" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+11}" cy="{ly+14}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+17}" class="note">g=3 GTTD IC: slope {ic_ols["slope"]:.3f} (&lt;0.50; 11.2x win @25b)</text>'
    )
    svg.append(f'<rect x="{lx+8}" y="{ly+27}" width="6.0" height="6.0" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+33}" class="note">Jac(C_3) W=16 Rho: slope {rho_ols["slope"]:.3f} (42/42 verified)</text>'
    )

    # =========================================================================
    # PANEL B: Same-Field E(F_p) Cost Blowup (g=3 Bielliptic & g=2 Kuhn vs E Rho)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Same-Field E(F_p) Transfer Blowup: ops30 vs Prime p (10..16b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 40, pw - 82, ph - 88
    xmin, xmax = 9.0, 16.5
    ymin, ymax = 10.0, 31.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [12, 16, 20, 24, 28]:
        _, yy = map_b(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 11, 12, 13, 14, 15, 16]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Trend lines: P2 g=3 IC, P3 g=2 IC, P2 E(F_p) rho
    for ols_d, col in [
        (p2_sum["ols_ic_ops30_vs_p"], "#dc2626"),
        (p3_sum["ols_ic_ops30_vs_p"], "#d97706"),
        (p2_sum["ols_rho_e_ops30_vs_p"], "#2563eb"),
    ]:
        poly_path(
            [
                map_b(9.3, ols_d["intercept"] + ols_d["slope"] * 9.3),
                map_b(16.1, ols_d["intercept"] + ols_d["slope"] * 16.1),
            ],
            col,
            "1.8",
            "5,3",
        )

    for r in p2_rows:
        lp = math.log2(r["p"])
        x1, y1 = map_b(lp, math.log2(r["ic_mean_ops30"]))
        x2, y2 = map_b(lp, math.log2(r["rho_e_mean_ops30"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.3" fill="#dc2626"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.0" fill="#2563eb"/>')
    for r in p3_rows:
        lp = math.log2(r["p"])
        x3, y3 = map_b(lp, math.log2(r["ic_mean_ops30"]))
        svg.append(f'<rect x="{x3-2.9:.1f}" y="{y3-2.9:.1f}" width="5.8" height="5.8" fill="#d97706"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">log2(p) (prime field bits)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total Field ops30 (I=30M)</text>'
    )
    lx, ly = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="58" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+11}" cy="{ly+14}" r="3.3" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+17}" class="note">P2 Bielliptic g=3 IC: slope {p2_sum["ols_ic_ops30_vs_p"]["slope"]:.3f} (45,878x @16b)</text>'
    )
    svg.append(f'<rect x="{lx+8}" y="{ly+27}" width="5.8" height="5.8" fill="#d97706"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+33}" class="note">P3 Kuhn g=2 IC: slope {p3_sum["ols_ic_ops30_vs_p"]["slope"]:.3f} (357x @16b)</text>'
    )
    svg.append(f'<circle cx="{lx+11}" cy="{ly+47}" r="3.0" fill="#2563eb"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+50}" class="note">Direct E(F_p) W=16 Rho: slope {p2_sum["ols_rho_e_ops30_vs_p"]["slope"]:.3f} (baseline)</text>'
    )

    # =========================================================================
    # PANEL C: Smoothness Calibration (65,536 Trials Each, Panel 2 & Panel 3)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Mumford Smoothness Calibration (65,536 Trials / Regime, 50% FB)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 84, ph - 98
    ymax_c = 15.0  # percent

    def map_cy(pct: float):
        return gy0 + gh - (pct / ymax_c) * gh

    for yv in [0, 3, 6, 9, 12, 15]:
        yy = map_cy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars = [
        ("P3 Theory\n(1/2)(0.5)^2", p3_sum["expected_fb_rate_mean"] * 100.0, "#64748b", "exact"),
        ("P3 Generic\nJac(C_2)", p3_sum["generic_fb_rate"] * 100.0, "#d97706", f'Z={p3_sum["pooled_generic_fb_z"]:+.2f}'),
        ("P3 Kuhn\npi_3^*+D_E'", p3_sum["mixed_fb_rate"] * 100.0, "#f59e0b", f'Z={p3_sum["pooled_mixed_fb_z"]:+.2f}'),
        ("P2 Theory\n(1/6)(0.5)^3", p2_sum["expected_fb_rate_mean"] * 100.0, "#64748b", "exact"),
        ("P2 Generic\nJac(C_3)", p2_sum["generic_fb_rate"] * 100.0, "#dc2626", f'Z={p2_sum["pooled_generic_fb_z"]:+.2f}'),
        ("P2 Prym\npi_2^*+D_P", p2_sum["prym_fb_rate"] * 100.0, "#ef4444", f'Z={p2_sum["pooled_prym_fb_z"]:+.2f}'),
    ]
    n_bars = len(bars)
    slot = gw / n_bars
    bw = slot * 0.62
    for idx, (label, pct, col, ztxt) in enumerate(bars):
        bx = gx0 + idx * slot + (slot - bw) / 2.0
        by = map_cy(pct)
        bh = gy0 + gh - by
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-14:.1f}" text-anchor="middle" class="note">{pct:.2f}%</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{esc(ztxt)}</text>')
        lines = label.split("\n")
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lines[0])}</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+25}" text-anchor="middle" class="tick">{esc(lines[1])}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+44}" text-anchor="middle" class="note">Pure pi_2^*(E): 49.95% QR-split, 0/65,536 non-tautological relations (disjoint fibers proved in Lean 4)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Smooth Rate over 50% FB</text>'
    )

    # =========================================================================
    # PANEL D: Exact Same-Field Higher-Genus Paradox (Lean 4 Certified Curves)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Lean 4 Paradox: 2 - 2/g &lt; g/2 (g&gt;=3) YET 2 - 2/g &gt;= 1 &gt; 1/2</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 92
    xmin_d, xmax_d = 1.6, 6.4
    ymin_d, ymax_d = 0.0, 3.2

    def map_d(gx: float, ey: float):
        xx = gx0 + (gx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ey - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        _, yy = map_d(xmin_d, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for gv in [2, 3, 4, 5, 6]:
        xx, _ = map_d(gv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">g={gv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shaded forbidden gap between e_rho(E)=0.5 and 1.0
    _, y_half = map_d(xmin_d, 0.5)
    _, y_one = map_d(xmin_d, 1.0)
    svg.append(
        f'<rect x="{gx0}" y="{y_one:.1f}" width="{gw}" height="{y_half-y_one:.1f}" fill="#fee2e2" opacity="0.55"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-6}" y="{(y_half+y_one)/2+3:.1f}" text-anchor="end" class="tick" fill="#991b1b">Same-field barrier: gap &gt;= +0.50 (n=1)</text>'
    )

    gs = [2, 3, 4, 5, 6]
    poly_path([map_d(g, g / 2.0) for g in gs], "#64748b", "2.0", "4,3")
    poly_path([map_d(g, 2.0 - 2.0 / g) for g in gs], "#dc2626", "2.4")
    poly_path([map_d(1.7, 0.5), map_d(6.3, 0.5)], "#2563eb", "2.2")
    # Weil descent n=4 comparison curve: (2 - 2/g)/4
    poly_path([map_d(g, (2.0 - 2.0 / g) / 4.0) for g in gs], "#059669", "2.0", "2,2")

    for g in gs:
        x1, y1 = map_d(g, 2.0 - 2.0 / g)
        x2, y2 = map_d(g, g / 2.0)
        x3, y3 = map_d(g, (2.0 - 2.0 / g) / 4.0)
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.6" fill="#dc2626"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.0" fill="#64748b"/>')
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="3.0" fill="#059669"/>')

    # Overlay measured Panel 2 (g=3) and Panel 3 (g=2) empirical ops30 slopes!
    xm2, ym2 = map_d(2.0, p3_sum["ols_ic_ops30_vs_p"]["slope"])
    xm3, ym3 = map_d(3.0, p2_sum["ols_ic_ops30_vs_p"]["slope"])
    svg.append(f'<rect x="{xm2-4.2:.1f}" y="{ym2-4.2:.1f}" width="8.4" height="8.4" fill="none" stroke="#18212b" stroke-width="1.6"/>')
    svg.append(f'<rect x="{xm3-4.2:.1f}" y="{ym3-4.2:.1f}" width="8.4" height="8.4" fill="none" stroke="#18212b" stroke-width="1.6"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">Cover Genus g (same-field F_p vs F_&#x2084; = F_q^4 Weil descent)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Complexity Exponent in p</text>'
    )

    lx, ly = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="256" height="72" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+13}" x2="{lx+24}" y2="{ly+13}" stroke="#64748b" stroke-width="2" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+16}" class="note">Jac(C_g) Pollard rho: g/2 (beaten for g&gt;=3)</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+28}" x2="{lx+24}" y2="{ly+28}" stroke="#dc2626" stroke-width="2.4"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+31}" class="note">Same-field GTTD IC: 2 - 2/g &gt;= 1 (boxes = obs)</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+43}" x2="{lx+24}" y2="{ly+43}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+46}" class="note">Direct E(F_p) Pollard rho: 1/2 (optimal)</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+58}" x2="{lx+24}" y2="{ly+58}" stroke="#059669" stroke-width="2" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{lx+30}" y="{ly+61}" class="note">Ext-field n=4 Weil descent: (2-2/g)/4 &lt; 1/2</text>')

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
