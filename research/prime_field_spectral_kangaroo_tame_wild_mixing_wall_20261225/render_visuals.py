#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-spectral-kangaroo-tame-wild-mixing-wall/results.json.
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
            / "20261225-prime-spectral-kangaroo-tame-wild-mixing-wall"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_narrow_interval"]
    p2 = data["panel2_ucurve_and_swarms"]
    p3 = data["panel3_cold_full_interval"]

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

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 101C: Spectral Kangaroo Tame-Wild Mixing Wall &amp; AM-GM Constant Floor on Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'EXP-PKNG-001 | 2,096/2,096 verified live solves ({data["total_wall_s"]:.2f}s) | '
        f'P1 narrow W=sqrt(N): OLS 0.22..0.29 (18.7x..29.1x vs rho) | '
        f'P3 cold W=N: ALL 5 locked in [0.45, 0.53] | 160 Lean 4 theorems (0 sorry) [pcc:unverified]'
        f'</text>'
    )

    pw, ph = 528, 326
    panels = [(24, 62), (568, 62), (24, 408), (568, 408)]
    for x0, y0 in panels:
        svg.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" class="card"/>')

    # =========================================================================
    # PANEL A (Top-Left): Panel 1 Narrow-Interval O(N^{1/4}) vs Full Rho O(N^{1/2})
    # =========================================================================
    px, py = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Narrow Interval W=floor(sqrt(N)) vs Full-Range Rho (14..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 94
    x_min, x_max = 13.5, 22.5
    y_min, y_max = 3.0, 12.2

    def tx1(x):
        return gx0 + (x - x_min) / (x_max - x_min) * gw

    def ty1(y):
        return gy0 + gh - (y - y_min) / (y_max - y_min) * gh

    for yv in [4, 6, 8, 10, 12]:
        yy = ty1(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [14, 16, 18, 20, 22]:
        xx = tx1(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    series_a = [
        ("rho_full_ops", "Full-range W=16 neg-rho", "#dc2626", p1["ols_group_ops"]["rho_full"]["slope"]),
        ("k2_ops", "Narrow 2-kang (W=sqrt(N))", "#2563eb", p1["ols_group_ops"]["kang_2"]["slope"]),
        ("k4_ops", "Narrow 4-kang GS/GPR", "#059669", p1["ols_group_ops"]["kang_4"]["slope"]),
        ("kneg_ops", "Narrow GR neg-kang", "#7c3aed", p1["ols_group_ops"]["kang_neg"]["slope"]),
    ]
    for key, lbl, col, slope in series_a:
        pts = []
        for row in p1["curves"]:
            lx = math.log2(row["n"])
            ly = math.log2(max(1.0, row[key]))
            pts.append((tx1(lx), ty1(ly)))
            svg.append(f'<circle cx="{tx1(lx):.1f}" cy="{ty1(ly):.1f}" r="2.6" fill="{col}"/>')
        # Fit line using OLS
        ols = p1["ols_group_ops"][
            {"rho_full_ops": "rho_full", "k2_ops": "kang_2", "k4_ops": "kang_4", "kneg_ops": "kang_neg"}[key]
        ]
        xa, xb = 13.8, 22.1
        ya = ols["slope"] * xa + ols["intercept"]
        yb = ols["slope"] * xb + ols["intercept"]
        svg.append(
            f'<line x1="{tx1(xa):.1f}" y1="{ty1(ya):.1f}" x2="{tx1(xb):.1f}" y2="{ty1(yb):.1f}" '
            f'stroke="{col}" stroke-width="2.0"/>'
        )

    # Legend A
    lx0, ly0 = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx0-4}" y="{ly0-4}" width="218" height="66" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, lbl, col, slope) in enumerate(series_a):
        yy = ly0 + 10 + idx * 14
        svg.append(f'<line x1="{lx0+2}" y1="{yy-3}" x2="{lx0+18}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx0+24}" y="{yy}" class="note">{esc(lbl)} (a={slope:.2f})</text>')
    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+gh-8}" text-anchor="end" class="note" style="font-weight:700;fill:#059669">'
        f'22b speedup: 18.7x (2k) / 25.7x (4k) / 29.1x (neg) [pcc:unverified]</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N) [96/96 exact solves per engine]</text>')

    # =========================================================================
    # PANEL B (Top-Right): Panel 2 AM-GM U-Curve S(c) = 2c + 1/(2c)
    # =========================================================================
    px, py = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control: AM-GM U-Curve S(c) = 2c + 1/(2c) &amp; Circular Wrap</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 94
    cx_min, cx_max = 0.08, 1.08
    cy_min, cy_max = 1.2, 4.0

    def tx2(x):
        return gx0 + (x - cx_min) / (cx_max - cx_min) * gw

    def ty2(y):
        return gy0 + gh - (y - cy_min) / (cy_max - cy_min) * gh

    for yv in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0]:
        yy = ty2(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for xv in [0.15, 0.25, 0.375, 0.50, 0.75, 1.00]:
        xx = tx2(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:g}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical AM-GM curve 2c + 1/(2c)
    theo_pts = []
    for k in range(80):
        cc = 0.14 + (1.02 - 0.14) * k / 79.0
        sv = 2.0 * cc + 1.0 / (2.0 * cc)
        if sv <= cy_max:
            theo_pts.append(f"{tx2(cc):.1f},{ty2(sv):.1f}")
    svg.append(f'<polyline points="{" ".join(theo_pts)}" fill="none" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5,3"/>')

    # Bounded W=N/8 U-curve (exact AM-GM U-shape)
    b_pts = [f"{tx2(r['c']):.1f},{ty2(r['mean_s']):.1f}" for r in p2["ucurve_bounded"]]
    svg.append(f'<polyline points="{" ".join(b_pts)}" fill="none" stroke="#2563eb" stroke-width="2.4"/>')
    for r in p2["ucurve_bounded"]:
        svg.append(f'<circle cx="{tx2(r["c"]):.1f}" cy="{ty2(r["mean_s"]):.1f}" r="4.0" fill="#2563eb"/>')

    # Full-N circular wrap curve
    f_pts = [f"{tx2(r['c']):.1f},{ty2(r['mean_s']):.1f}" for r in p2["ucurve_full_n"]]
    svg.append(f'<polyline points="{" ".join(f_pts)}" fill="none" stroke="#ea580c" stroke-width="2.0" stroke-dasharray="3,2"/>')
    for r in p2["ucurve_full_n"]:
        svg.append(f'<circle cx="{tx2(r["c"]):.1f}" cy="{ty2(r["mean_s"]):.1f}" r="3.4" fill="#ea580c"/>')

    # Horizontal AM-GM floor line at 2.0 and birthday floor sqrt(pi)=1.772
    svg.append(f'<line x1="{gx0}" y1="{ty2(2.0):.1f}" x2="{gx0+gw}" y2="{ty2(2.0):.1f}" stroke="#0f172a" stroke-width="0.9" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{ty2(2.0)-4:.1f}" text-anchor="end" class="note">AM-GM floor = 2.00</text>')

    lx0, ly0 = gx0 + 185, gy0 + 8
    svg.append(f'<rect x="{lx0-4}" y="{ly0-4}" width="256" height="54" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx0+2}" y1="{ly0+8}" x2="{lx0+18}" y2="{ly0+8}" stroke="#2563eb" stroke-width="2.4"/>')
    svg.append(f'<text x="{lx0+24}" y="{ly0+11}" class="note">Bounded W=N/8 (384 solves): convex U-curve</text>')
    svg.append(f'<line x1="{lx0+2}" y1="{ly0+23}" x2="{lx0+18}" y2="{ly0+23}" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx0+24}" y="{ly0+26}" class="note">Exact AM-GM theory: 2c + 1/(2c)</text>')
    svg.append(f'<line x1="{lx0+2}" y1="{ly0+38}" x2="{lx0+18}" y2="{ly0+38}" stroke="#ea580c" stroke-width="2.0" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{lx0+24}" y="{ly0+41}" class="note">Full W=N wraparound (384 solves): birthday floor</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized jump mean c = m / sqrt(W) [16 curves, 14..18b]</text>')

    # =========================================================================
    # PANEL C (Bottom-Left): Panel 3A Cold Full-Interval OLS Scaling Lock (12..18b)
    # =========================================================================
    px, py = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Full-Interval E(F_p) Theta(sqrt(N)) Scaling Lock (28 Curves, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 94
    x3_min, x3_max = 11.5, 18.5
    y3_min, y3_max = 5.5, 10.8

    def tx3(x):
        return gx0 + (x - x3_min) / (x3_max - x3_min) * gw

    def ty3(y):
        return gy0 + gh - (y - y3_min) / (y3_max - y3_min) * gh

    for yv in [6, 7, 8, 9, 10]:
        yy = ty3(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx = tx3(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    series_c = [
        ("k2_hash_ops", "kang_2_hash", "2-kang (hash-of-x)", "#2563eb"),
        ("k2_coord_ops", "kang_2_coord", "2-kang (coord/Leg/y)", "#ea580c"),
        ("k4_gs_ops", "kang_4_gs", "4-kang GS/GPR", "#059669"),
        ("kneg_gr_ops", "kang_neg_gr", "GR neg-map kang", "#7c3aed"),
        ("rho_neg_ops", "rho_neg_w16", "W=16 neg Pollard rho", "#dc2626"),
    ]
    for rkey, okey, lbl, col in series_c:
        for row in p3["curves"]:
            lx = math.log2(row["n"])
            ly = math.log2(max(1.0, row[rkey]))
            svg.append(f'<circle cx="{tx3(lx):.1f}" cy="{ty3(ly):.1f}" r="2.3" fill="{col}"/>')
        ols = p3["ols_group_ops"][okey]
        xa, xb = 11.8, 18.2
        svg.append(
            f'<line x1="{tx3(xa):.1f}" y1="{ty3(ols["slope"]*xa+ols["intercept"]):.1f}" '
            f'x2="{tx3(xb):.1f}" y2="{ty3(ols["slope"]*xb+ols["intercept"]):.1f}" '
            f'stroke="{col}" stroke-width="2.0"/>'
        )

    lx0, ly0 = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx0-4}" y="{ly0-4}" width="218" height="78" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, okey, lbl, col) in enumerate(series_c):
        yy = ly0 + 10 + idx * 14
        sl = p3["ols_group_ops"][okey]["slope"]
        svg.append(f'<line x1="{lx0+2}" y1="{yy-3}" x2="{lx0+18}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx0+24}" y="{yy}" class="note">{esc(lbl)} (a={sl:.3f})</text>')

    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+gh-8}" text-anchor="end" class="note" style="font-weight:700;fill:#0f172a">'
        f'Coord vs Hash Welch Z = {p3["coord_vs_hash"]["welch_z"]:+.2f} | 0/28 homing [pcc:unverified]</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve order log2(N) [560/560 exact solves]</text>')

    # =========================================================================
    # PANEL D (Bottom-Right): Panel 4 Constant-Factor Ordering & Swarm Invariance
    # =========================================================================
    px, py = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Constant-Factor Ordering (T / sqrt(N)) &amp; Swarm Work Invariance</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 216, ph - 96
    max_s = 2.4
    bars = [
        ("W=16 Neg Pollard Rho", p3["distributions"]["rho_neg_w16"]["mean_s"], p3["distributions"]["rho_neg_w16"]["max_peak_bytes"], "#dc2626"),
        ("GR Neg-Map Kangaroo", p3["distributions"]["kang_neg_gr"]["mean_s"], p3["distributions"]["kang_neg_gr"]["max_peak_bytes"], "#7c3aed"),
        ("4-Kangaroo GS / GPR", p3["distributions"]["kang_4_gs"]["mean_s"], p3["distributions"]["kang_4_gs"]["max_peak_bytes"], "#059669"),
        ("2-Kangaroo (Coord/Leg)", p3["distributions"]["kang_2_coord"]["mean_s"], p3["distributions"]["kang_2_coord"]["max_peak_bytes"], "#ea580c"),
        ("2-Kangaroo (Hash-of-x)", p3["distributions"]["kang_2_hash"]["mean_s"], p3["distributions"]["kang_2_hash"]["max_peak_bytes"], "#2563eb"),
        ("Swarm M=4 (Total Ops)", p2["swarms"][1]["mean_total_s"], 0, "#0284c7"),
        ("Swarm M=8 (Total Ops)", p2["swarms"][2]["mean_total_s"], 0, "#0369a1"),
    ]
    for xv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        xx = gx0 + (xv / max_s) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    bh = 20.0
    gap = gh / len(bars)
    for idx, (lbl, val, mem_b, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(6.0, (val / max_s) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        if mem_b > 0:
            tag = f"{val:.3f} ({mem_b/1024:.1f} KiB)"
        else:
            w_s = p2["swarms"][1 if "M=4" in lbl else 2]["mean_wall_s"]
            tag = f"{val:.3f} (wall {w_s:.2f})"
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{esc(tag)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized group operations S = T / sqrt(N) [O(1) DP RAM]</text>')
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
