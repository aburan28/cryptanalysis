#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-maurer-wolf-cdh-dlp-aux-curve/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-maurer-wolf-cdh-dlp-aux-curve" / "results.json"
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_cold_rows"]
    p3_sum = data["panel3_summary"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 96B: Maurer-Wolf E_aux(F_N) CDH-&gt;DLP Reduction vs Cold Prime-Order E(F_p) CDH/DDH Wall</text>',
        (
            f'<text x="24" y="45" class="subtitle">'
            f'PRIME-MAURER-WOLF-CDH-DLP-AUXILIARY-CURVE-WALL-20261225 | P1 MW: 20/20 (slope {p1_sum["mw_cdh_queries_ols"]["slope"]:.4f}) | '
            f'P2 DB: 16/16 (slope {p2_sum["db_cdh_queries_ols"]["slope"]:.4f}), SQDH 1600/1600 | '
            f'P3 Cold CDH/DDH: 0/28 vs k=2 Pairing 16/16 | P5: 152 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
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

    # =========================================================================
    # PANEL A: Log-Log Scaling - Maurer-Wolf, Den Boer, and Pollard Rho (12..20b)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live CDH-&gt;DLP Polylog Collapse vs O(sqrt(N)) Pollard Rho</text>')
    gx0, gy0, gw, gh = px + 60, py + 40, pw - 82, ph - 88
    xmin, xmax = 11.2, 20.5
    ymin, ymax = 4.5, 13.0

    def map_a(lx, ly):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [5, 7, 9, 11, 13]:
        _, yy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Scatter points + OLS fit lines
    series = [
        ("Matched W=16 Rho steps", [(math.log2(r["n"]), math.log2(r["rho_steps"])) for r in p1_rows], p1_sum["rho_steps_ols"], "#dc2626"),
        ("Maurer-Wolf E_aux CDH q", [(math.log2(r["n"]), math.log2(r["mw_cdh_queries"])) for r in p1_rows], p1_sum["mw_cdh_queries_ols"], "#2563eb"),
        ("Den Boer F_N* CDH q", [(math.log2(r["n"]), math.log2(r["db_cdh_queries"])) for r in p2_rows], p2_sum["db_cdh_queries_ols"], "#059669"),
    ]
    for name, pts, ols, col in series:
        for lx, ly in pts:
            cx, cy = map_a(lx, ly)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.0" fill="{col}" fill-opacity="0.82"/>')
        x1, x2 = 11.5, 20.1
        y1 = ols["slope"] * x1 + ols["intercept"]
        y2 = ols["slope"] * x2 + ols["intercept"]
        poly_path([map_a(x1, y1), map_a(x2, y2)], col, "2.0")

    # Legend box
    lx0, ly0 = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="218" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    leg_a = [
        (f'Pollard Rho steps: slope {p1_sum["rho_steps_ols"]["slope"]:.3f}', "#dc2626"),
        (f'Maurer-Wolf E_aux: slope {p1_sum["mw_cdh_queries_ols"]["slope"]:.3f}', "#2563eb"),
        (f'Den Boer smooth N-1: slope {p2_sum["db_cdh_queries_ols"]["slope"]:.3f}', "#059669"),
    ]
    for idx, (txt, col) in enumerate(leg_a):
        yy = ly0 + 15 + idx * 17
        svg.append(f'<line x1="{lx0+8}" y1="{yy-3}" x2="{lx0+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<text x="{lx0+30}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N) [bits]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Queries / Steps (log2)</text>')

    # =========================================================================
    # PANEL B: DDH & CDH Wall - Cold E(F_p) vs Supersingular k=2 Tate Pairing
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p) CDH/DDH Wall vs k=2 Tate Pairing Control</text>')
    gx0, gy0, gw, gh = px + 165, py + 44, pw - 195, ph - 92

    bars_b = [
        ("k=2 Tate Pairing DDH", p3_sum["k2_pairing_auc"], p3_sum["k2_pairing_mi_bc"], "#059669", "16/16 (100%)"),
        ("Cold E(F_p) DDH Probe", p3_sum["ddh_cold_auc"], p3_sum["ddh_cold_mi_bc"], "#64748b", "0/28 broken"),
        ("Cold E(F_p) CDH Bit", p3_sum["cdh_bit_auc"], p3_sum["cdh_bit_mi_bc"], "#94a3b8", "0/28 broken"),
    ]
    for xv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        xx = gx0 + xv * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    # Chance reference line at 0.50
    x50 = gx0 + 0.5 * gw
    svg.append(f'<line x1="{x50:.1f}" y1="{gy0}" x2="{x50:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{x50+4:.1f}" y="{gy0+12}" class="note" style="fill:#dc2626">AUC=0.50 null</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(bars_b)
    for idx, (lbl, auc, mi, col, tag) in enumerate(bars_b):
        cy = gy0 + idx * row_h + row_h * 0.22
        bh = 20.0
        svg.append(f'<text x="{gx0-8}" y="{cy+14:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<text x="{gx0-8}" y="{cy+28:.1f}" text-anchor="end" class="tick">{esc(tag)}</text>')
        bw_auc = max(2.0, auc * gw)
        bw_mi = max(2.0, mi * gw)
        svg.append(f'<rect x="{gx0}" y="{cy:.1f}" width="{bw_auc:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+bw_auc+5:.1f}" y="{cy+13:.1f}" class="note">AUC {auc:.4f}</text>')
        svg.append(f'<rect x="{gx0}" y="{cy+bh+4:.1f}" width="{bw_mi:.1f}" height="12" fill="#0ea5e9" fill-opacity="0.78" rx="2"/>')
        svg.append(f'<text x="{gx0+bw_mi+5:.1f}" y="{cy+bh+14:.1f}" class="tick">MI_bc {mi:.5f} b</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">ROC-AUC (top bar) &amp; Bias-Corrected MI in bits (blue bar)</text>')

    # =========================================================================
    # PANEL C: Generic-Group Affine Non-Representability (|c_i| <= 8, 28k Triples)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Affine-Linear Non-Representability (|c_i|&lt;=8, 28,000 Cold Triples)</text>')
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 88
    xmin_c, xmax_c = 11.4, 18.6
    ymin_c, ymax_c = 1.0, 11.2

    def map_c(lx, ly):
        return (
            gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw,
            gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh,
        )

    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [2, 4, 6, 8, 10]:
        _, yy = map_c(xmin_c, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical curve 1000 * 4913 / N
    theo_pts = [map_c(x, math.log2(1000.0 * 4913.0 / (2.0 ** x))) for x in [11.6, 13.0, 15.0, 17.0, 18.4]]
    poly_path(theo_pts, "#0f172a", "1.8", "5,3")

    for r in p3_rows:
        lx = math.log2(r["n"])
        ly_obs = math.log2(max(1.0, float(r["aff_b8_hits"])))
        cx, cy = map_c(lx, ly_obs)
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="#7c3aed" fill-opacity="0.82"/>')

    # Annotation card
    ax0, ay0 = gx0 + gw - 228, gy0 + 10
    svg.append(f'<rect x="{ax0}" y="{ay0}" width="220" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{ax0+8}" y="{ay0+16}" class="note" style="font-weight:700">Total |c_i|&lt;=8 (4,913 combos/triple)</text>')
    svg.append(f'<text x="{ax0+8}" y="{ay0+31}" class="note">Observed: {p3_sum["affine_b8_hits"]:,} vs Null: {p3_sum["affine_b8_expected"]:,.1f}</text>')
    svg.append(f'<text x="{ax0+8}" y="{ay0+46}" class="note">Poisson Z = {p3_sum["affine_b8_z"]:+.4f} (matches 1/N null)</text>')
    svg.append(f'<text x="{ax0+8}" y="{ay0+61}" class="note">Max single-triple hits (|c|&lt;=2): {p3_sum["affine_b2_max_single_triple_hits"]}/1000</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve order log2(N) [bits]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Affine hits / 1,000 triples (log2)</text>')

    # =========================================================================
    # PANEL D: End-to-End 5-Arm Outcome & Cold Maurer-Wolf Collapse
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End 5-Arm Solve / Break Rates &amp; Cold Wall</text>')
    gx0, gy0, gw, gh = px + 188, py + 44, pw - 216, ph - 92

    arms_d = [
        ("Maurer-Wolf E_aux (CDH)", 100.0, "#2563eb", f'20/20 (slope {p1_sum["mw_cdh_queries_ols"]["slope"]:.3f})'),
        ("Den Boer F_N* (CDH)", 100.0, "#059669", f'16/16 (slope {p2_sum["db_cdh_queries_ols"]["slope"]:.3f})'),
        ("Cold W=16 Pollard Rho", 100.0, "#d97706", f'112/112 ({p4_sum["cold_rho_max_ram_bytes"]} B, O(N^0.5))'),
        ("k=2 Tate Pairing DDH", 100.0, "#0891b2", "16/16 (1600/1600)"),
        ("Cold Coord-CDH MW Probe", 0.0, "#dc2626", "0/28 (wall collapse)"),
        ("Cold DDH Distinguisher", 0.0, "#dc2626", "0/28 (AUC 0.5027)"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 22.0
    gap = gh / len(arms_d)
    for idx, (lbl, pct, col, detail) in enumerate(arms_d):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, (pct / 100.0) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        if pct > 50.0:
            svg.append(f'<text x="{gx0+8:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="fill:#ffffff;font-weight:700">{esc(detail)}</text>')
        else:
            svg.append(f'<text x="{gx0+10:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="fill:#b91c1c;font-weight:700">{esc(detail)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Verified solve / break rate (%) across all 5 experimental arms</text>')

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
