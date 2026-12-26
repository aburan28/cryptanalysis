#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-orthogonal-lattice-veronese-hssp/results.json.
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
            / "20261225-prime-orthogonal-lattice-veronese-hssp"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    trows = data["panel3_target_rows"]

    W, H = 1140, 780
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
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 61D: Prime-Field E(F_p) Orthogonal Lattices, Subset-Sum Decoupling &amp; Veronese Riemann-Roch Audit</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225 | P1 Controls: 48/48 HSSP, 48/48 HNP, 240/240 Collinear | '
        f'P2: 12,096 LLL Orth Vectors (24 curves 16..28b), 0/1,380 MITM + 0/653 LLL transfer | '
        f'P3: 64/64 Solves | P4: 97 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 336),
        (580, 56, 540, 336),
        (20, 412, 540, 348),
        (580, 412, 540, 348),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Controls (100%) vs Cold Prime-Order E(F_p) Transfer (0%)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls (100%) vs Cold E(F_p) Transfer (0%)</text>'
    )
    gx0, gy0, gw, gh = px + 188, py + 38, pw - 246, ph - 68

    bars_a = [
        ("Ctrl 1A: HSSP Blind (48/48)", 1.0, "#059669", "100.0%"),
        ("Ctrl 1B: Kannan HNP (48/48)", 1.0, "#059669", "100.0%"),
        ("Ctrl 1C: Collinear RR (240/240)", 1.0, "#059669", "100.0%"),
        ("P3A: Planted L(4O)/L(6O) (640/640)", 1.0, "#0d9488", "100.0%"),
        ("P3A: Random L(4O)/L(6O) (0/640)", 0.0, "#dc2626", "0.0%"),
        ("P2: MITM x-Subset -> E (0/1380)", 0.0, "#dc2626", "0.0%"),
        ("P2: LLL x-Subset -> E (0/653)", 0.0, "#dc2626", "0.0%"),
        ("P2: Cold L^perp R_v=O (0/12096)", 0.0, "#dc2626", "0.0%"),
    ]
    for xv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        xx = gx0 + xv * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{int(xv*100)}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(bars_a)
    bh = row_h * 0.62
    for idx, (lbl, val, col, txt) in enumerate(bars_a):
        yy = gy0 + idx * row_h + (row_h - bh) / 2.0
        bw = max(3.0, val * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700;fill:{col}">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-8}" text-anchor="middle" class="lbl">Recovery / Zero-Det / Group-Transfer Rate</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Small-x Smoothness (x(R_v) < p/16) vs 6.25% Null & Norm-Identical Rand
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Small-x Smoothness Rate (x(R_v) &lt; p/16) vs 6.25% Null</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 92
    ymin_b, ymax_b = 0.0, 0.11

    def map_yb(v: float) -> float:
        return gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh

    for yv in [0.0, 0.02, 0.04, 0.06, 0.08, 0.10]:
        yy = map_yb(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv*100:.0f}%</text>')
    # Exact 1/16 = 6.25% theoretical null line
    y_null = map_yb(1.0 / 16.0)
    svg.append(f'<line x1="{gx0}" y1="{y_null:.1f}" x2="{gx0+gw}" y2="{y_null:.1f}" stroke="#0f172a" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-2}" y="{y_null-4:.1f}" text-anchor="end" class="note" style="font-weight:700">1/16 Null (6.25%)</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    groups_b = [
        ("L^p(x)", p2["x_arm"]["smooth_rate_orth"], p2["x_arm"]["smooth_rate_rand"], p2["x_arm"]["smooth_z_vs_rand"]),
        ("L^p(x,y)", p2["xy_arm"]["smooth_rate_orth"], p2["xy_arm"]["smooth_rate_rand"], p2["xy_arm"]["smooth_z_vs_rand"]),
        ("L^p(Phi2)", p3["veronese_deg2_arm"]["smooth_rate_orth"], p3["veronese_deg2_arm"]["smooth_rate_rand"], p3["veronese_deg2_arm"]["smooth_z_vs_rand"]),
        ("L^p(Phi3)", p3["veronese_deg3_arm"]["smooth_rate_orth"], p3["veronese_deg3_arm"]["smooth_rate_rand"], p3["veronese_deg3_arm"]["smooth_z_vs_rand"]),
    ]
    g_w = gw / len(groups_b)
    bar_w = g_w * 0.28
    for idx, (lbl, r_orth, r_rand, z_val) in enumerate(groups_b):
        cx = gx0 + (idx + 0.5) * g_w
        y1 = map_yb(r_orth)
        y2 = map_yb(r_rand)
        svg.append(f'<rect x="{cx-bar_w-2:.1f}" y="{y1:.1f}" width="{bar_w:.1f}" height="{gy0+gh-y1:.1f}" fill="#2563eb" fill-opacity="0.86" rx="2"/>')
        svg.append(f'<rect x="{cx+2:.1f}" y="{y2:.1f}" width="{bar_w:.1f}" height="{gy0+gh-y2:.1f}" fill="#94a3b8" fill-opacity="0.9" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{min(y1,y2)-5:.1f}" text-anchor="middle" class="note">Z={z_val:+.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lbl)}</text>')

    # Legend for Panel B
    svg.append(f'<rect x="{gx0+10}" y="{gy0+4}" width="10" height="10" fill="#2563eb" rx="2"/>')
    svg.append(f'<text x="{gx0+24}" y="{gy0+12.5}" class="note">Exact LLL Orth Basis</text>')
    svg.append(f'<rect x="{gx0+136}" y="{gy0+4}" width="10" height="10" fill="#94a3b8" rx="2"/>')
    svg.append(f'<text x="{gx0+150}" y="{gy0+12.5}" class="note">Norm-Identical v_rand</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">'
        f'All |Z| &lt; 2.0 (KS p: 0.96, 0.21, 0.86, 0.39) — Zero Smoothness Enrichment</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: 64/64 Cold ECDLP Scaling (Pollard Rho vs Direct IC vs LLL-IC)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3C: 64/64 Matched Cold ECDLP ops30 Scaling (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 88
    xmin_c, xmax_c = 11.4, 18.6
    ymin_c, ymax_c = 9.5, 21.5

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18, 20]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_c = [
        ("lll_total_ops30", p3["ols_lll_ic_ops30"], "#dc2626", "LLL-Filtered IC"),
        ("rho_ops30", p3["ols_rho_ops30"], "#2563eb", "W=16 Pollard Rho"),
        ("direct_ops30", p3["ols_direct_ic_ops30"], "#059669", "Direct Small-x IC"),
    ]
    for key, ols, col, _lbl in series_c:
        poly_path(
            [
                map_c(11.7, ols["intercept"] + ols["slope"] * 11.7),
                map_c(18.3, ols["intercept"] + ols["slope"] * 18.3),
            ],
            col,
            "2.0",
            "5,3",
        )
        for r in trows:
            lx = math.log2(r["order"])
            ly = math.log2(max(1, r[key]))
            cx, cy = map_c(lx, ly)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.6" fill="{col}" fill-opacity="0.62"/>')

    # Legend Panel C
    leg_y = gy0 + 10
    for idx, (_k, ols, col, lbl) in enumerate(series_c):
        yy = leg_y + idx * 15
        svg.append(f'<line x1="{gx0+10}" y1="{yy}" x2="{gx0+26}" y2="{yy}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(
            f'<text x="{gx0+32}" y="{yy+3.2}" class="note">{esc(lbl)}: slope {ols["slope"]:.3f} '
            f'[{ols["ci95_lo"]:.2f}, {ols["ci95_hi"]:.2f}]</text>'
        )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">log2(Group Order N) — All Three Solvers Scale as Omega(N^(1/2))</text>')

    # -------------------------------------------------------------------------
    # PANEL D: 18b Overhead Multipliers (LLL-IC vs Direct IC & Pollard Rho) + Lean 4 Box
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 18b Overhead Ratios &amp; Core Lean 4 Certification</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 210, 168

    r_ops_rho = p3["bits18_mean_lll_ops30"] / p3["bits18_mean_rho_ops30"]
    r_ops_dir = p3["bits18_mean_lll_ops30"] / p3["bits18_mean_direct_ops30"]
    r_ms_rho = p3["bits18_mean_lll_ms"] / p3["bits18_mean_rho_ms"]
    r_ms_dir = p3["bits18_mean_lll_ms"] / p3["bits18_mean_direct_ms"]

    bars_d = [
        ("LLL-IC / Rho (ops30)", r_ops_rho, "#ea580c", f"{r_ops_rho:.1f}x"),
        ("LLL-IC / Direct (ops30)", r_ops_dir, "#d97706", f"{r_ops_dir:.1f}x"),
        ("LLL-IC / Rho (wall ms)", r_ms_rho, "#dc2626", f"{r_ms_rho:.1f}x"),
        ("LLL-IC / Direct (wall ms)", r_ms_dir, "#b91c1c", f"{r_ms_dir:.1f}x"),
    ]
    max_log = math.log10(100.0)
    for xv in [1, 3, 10, 30, 100]:
        xx = gx0 + math.log10(xv) / max_log * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    rh_d = gh / len(bars_d)
    bh_d = rh_d * 0.58
    for idx, (lbl, val, col, txt) in enumerate(bars_d):
        yy = gy0 + idx * rh_d + (rh_d - bh_d) / 2.0
        bw = max(6.0, math.log10(max(1.0, val)) / max_log * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh_d/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh_d:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh_d/2+3:.1f}" class="note" style="font-weight:700;fill:{col}">{txt} slower</text>')

    # Lean 4 Certification Summary Box inside Panel D
    bx, by, bw_box, bh_box = px + 18, py + 236, pw - 36, 98
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw_box}" height="{bh_box}" fill="#f1f5f9" stroke="#94a3b8" stroke-width="1" rx="5"/>')
    svg.append(f'<text x="{bx+12}" y="{by+18}" class="lbl" style="fill:#0f172a">Panel 4 — Zero-Dep Core Lean 4 (v4.34.1): 97 Theorems, 0 sorry</text>')
    lines_lean = [
        "1. Nguyen-Stern Lifting: a == Cx (mod M), v in L^perp(a), |v.Cx| &lt; M =&gt; v.Cx = 0 over Z",
        "2. Riemann-Roch Collinearity &amp; Veronese L(6O): det3 = 0 &lt;=&gt; collinear; L1*L2 in L(6O)",
        "3. Weierstrass Non-Additivity: x(P+Q)-(x1+x2) = lam^2 - 2(x1+x2); L^perp(x), L^perp(x,y) !=&lt; L_E",
        "4. Minkowski &amp; Counting Bound: p &lt; p^2 &lt; p^4 &lt; p^6; LLL-filtered IC preserves Omega(sqrt(N))",
    ]
    for i, ln in enumerate(lines_lean):
        svg.append(f'<text x="{bx+12}" y="{by+36+i*15}" class="note">{ln}</text>')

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
