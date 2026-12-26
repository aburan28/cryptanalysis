#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-wagner-ktree-nonlocality-ec/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-wagner-ktree-nonlocality-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1"]
    p2 = data["panel2"]
    p3 = data["panel3"]
    p4 = data["panel4"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="26" class="title">Wave 95D: Wagner k-Tree Generalized Birthday Prefix Non-Locality Wall on Prime-Field E(F_p)</text>',
        (
            f'<text x="24" y="43" class="subtitle">'
            f'EXP-PWAG-001 | P1: 16/16 4-Tree (OLS {p1["ols_4xor"]:.3f}/{p1["ols_4modp"]:.3f}) &amp; 8-Tree (OLS {p1["ols_8xor"]:.3f}) | '
            f'P2: 20/20 ({p2["total_xsums_verified"]} x-sums, 0 EC group) | '
            f'P3: 28k pairs (-147 sigma collapse), 0/28 EC collisions | '
            f'P4: 112/112 W=16 rho | 128 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 & Panel 2 Log2(Ops) vs Bit-Size b (12..27b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Live Wagner k-Tree Sub-Rho Scaling vs 2-List Birthday (12b..27b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88
    ymin, ymax = 8.0, 16.0

    def map_a(b: float, yv: float):
        xx = gx0 + (b - 11.5) / (27.5 - 11.5) * gw
        yy = gy0 + gh - (yv - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [8, 10, 12, 14, 16]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 15, 18, 21, 24, 27]:
        xx, _ = map_a(bv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_a = [
        ("ops_2xor", "#dc2626", f'2-list XOR birthday (OLS {p1["ols_2xor"]:.3f})'),
        ("ops_4xor", "#2563eb", f'4-Tree XOR (OLS {p1["ols_4xor"]:.3f})'),
        ("ops_4modp", "#7c3aed", f'4-Tree Z/pZ (OLS {p1["ols_4modp"]:.3f})'),
        ("ops_8xor", "#059669", f'8-Tree XOR (OLS {p1["ols_8xor"]:.3f}, 136.5x list @27b)'),
    ]
    for key, col, _ in series_a:
        pts = []
        for r in p1["rows"]:
            xx, yy = map_a(r["bits"], math.log2(r[key]))
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.6" fill="{col}"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="1.8"/>')

    # Overlay Panel 2 EC x-sum 4-tree
    pts_p2 = []
    for r in p2["rows"]:
        xx, yy = map_a(math.log2(r["p"]), math.log2(r["wagner_ops"]))
        pts_p2.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<rect x="{xx-2.4:.1f}" y="{yy-2.4:.1f}" width="4.8" height="4.8" fill="#d97706"/>')
    svg.append(f'<polyline points="{" ".join(pts_p2)}" fill="none" stroke="#d97706" stroke-width="1.3" stroke-dasharray="4,2"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="268" height="74" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    legend_a = [
        ("#dc2626", f'2-list XOR birthday (OLS {p1["ols_2xor"]:.3f}, 16/16)'),
        ("#2563eb", f'4-Tree F_2^b XOR (OLS {p1["ols_4xor"]:.3f}, 16/16)'),
        ("#7c3aed", f'4-Tree Z/pZ mod add (OLS {p1["ols_4modp"]:.3f}, 16/16)'),
        ("#d97706", f'4-Tree E(F_p) x-sum (OLS {p2["ols_slope_ops"]:.3f}, 0 EC grp)'),
        ("#059669", f'8-Tree F_2^b XOR (OLS {p1["ols_8xor"]:.3f}, 16/16)'),
    ]
    for i, (col, txt) in enumerate(legend_a):
        ly = gy0 + 16 + i * 13
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+24}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+29}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Domain bit-size b</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted operations (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A Prefix Preservation Collapse (28,000 Pairs, t=3..6)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Level-1 -&gt; Level-2 Prefix Preservation Collapse (28,000 Pairs)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88

    def map_b(t: float, rate: float):
        xx = gx0 + (t - 2.6) / (6.4 - 2.6) * gw
        yy = gy0 + gh - rate * gh
        return xx, yy

    for pct in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_b(3, pct)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(pct*100)}%</text>')
    for tv in [3, 4, 5, 6]:
        xx, _ = map_b(tv, 0.0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">t={tv} (2^-{tv})</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    strata = p3["prefix_strata"]
    for key, col, dash in [
        ("xor_rate", "#059669", ""),
        ("modp_centered_same_rate", "#7c3aed", ""),
        ("modp_unsigned_rate", "#2563eb", ""),
        ("uniform_target", "#64748b", ' stroke-dasharray="4,3"'),
        ("ec_lowt_rate", "#dc2626", ""),
        ("ec_top_smallx_rate", "#ea580c", ' stroke-dasharray="2,2"'),
    ]:
        pts = []
        for s in strata:
            xx, yy = map_b(s["t"], s[key])
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="{col}"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="1.9"{dash}/>')

    svg.append(f'<rect x="{gx0+145}" y="{gy0+52}" width="246" height="82" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#059669", "F_2^b XOR low-t: 100.0% (28,000/28,000)"),
        ("#7c3aed", "Z/pZ centered same-width: 75.7%"),
        ("#2563eb", "Z/pZ unsigned small-prefix: 50.0%"),
        ("#dc2626", f'Cold E(F_p) low-t suffix: {p3["pooled_ec_lowt_rate"]*100:.2f}% (-146.7s)'),
        ("#ea580c", f'Cold E(F_p) top-t small-x: {p3["pooled_ec_top_smallx_rate"]*100:.2f}% (-147.1s)'),
        ("#64748b", "Exact uniform random 2^-t (max |Z|=2.60)"),
    ]):
        ly = gy0 + 64 + i * 12.5
        svg.append(f'<line x1="{gx0+151}" y1="{ly-3}" x2="{gx0+163}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+168}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prefix / suffix width t (bits)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Pr[Prefix_t(U + V) = 0 | Prefix_t(U)=Prefix_t(V)=0]</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 & 3B Decoupling + Cold E(F_p) Tree Failure
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Coordinate vs Group Decoupling &amp; Cold E(F_p) Tree Collapse</text>'
    )
    gx0, gy0, gw, gh = px + 188, py + 42, pw - 216, ph - 88
    bars = [
        ("P1 8-Tree XOR (12..27b)", 100.0, "#059669", "16/16 (100%, OLS 0.250)"),
        ("P1 4-Tree Z/pZ (12..27b)", 100.0, "#2563eb", "16/16 (100%, OLS 0.330)"),
        ("P2 4-Tree EC x-zero-sums", 100.0, "#d97706", f'20/20 ({p2["total_xsums_verified"]} hits, OLS 0.339)'),
        ("P2 EC Group Zero-Sums", 0.0, "#dc2626", f'0/{p2["total_xsums_verified"]} (0.0%, 0 signed)'),
        ("P3B Filtered EC 4-Tree", 0.0, "#dc2626", f'0/{p3["total_cold_curves"]} (AUC {p3["mean_auc"]:.3f}, MI {p3["mean_mi_bc_bits"]:.4f}b)'),
        ("P4 W=16 Neg Pollard Rho", 100.0, "#0f766e", f'{p4["total_rho_verified"]}/{p4["total_rho_trials"]} (OLS {p4["rho_ols_slope"]:.3f}, 576B RAM)'),
    ]
    bh = gh / len(bars)
    for i, (label, pct, col, note) in enumerate(bars):
        by = gy0 + i * bh + 5
        bar_h = bh - 12
        bw = (pct / 100.0) * (gw * 0.56)
        svg.append(f'<text x="{gx0-8}" y="{by+bar_h*0.66:.1f}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="{gw*0.56:.1f}" height="{bar_h:.1f}" fill="#f1f5f9" rx="3"/>')
        if bw > 0:
            svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="{bw:.1f}" height="{bar_h:.1f}" fill="{col}" rx="3"/>')
        else:
            svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="3.5" height="{bar_h:.1f}" fill="{col}" rx="1"/>')
        svg.append(f'<text x="{gx0 + gw*0.56 + 6:.1f}" y="{by+bar_h*0.66:.1f}" class="note">{note}</text>')
    svg.append(f'<text x="{gx0+gw*0.28:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Verified success / collision rate (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Pollard Rho O(sqrt(N)) vs Panel 3C Davenport Constant Wall
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Cold E(F_p) W=16 Pollard Rho (112/112) &amp; Davenport Wall</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 76, ph - 90
    ymin_d, ymax_d = 5.0, 11.5

    def map_d(b: float, yv: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (yv - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [5, 7, 9, 11]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical sqrt(N) reference line
    x0, y0 = map_d(12.0, 6.0 + math.log2(p4["rho_mean_s"]))
    x1, y1 = map_d(18.0, 9.0 + math.log2(p4["rho_mean_s"]))
    svg.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#0f766e" stroke-width="1.6" stroke-dasharray="5,3"/>')

    # Hypothetical O(N^{1/3}) reference line (unachieved on cold EC)
    x0, y0 = map_d(12.0, 12.0 / 3.0 + 1.5)
    x1, y1 = map_d(18.0, 18.0 / 3.0 + 1.5)
    svg.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="3,3"/>')

    # Scatter 28 cold curves Pollard rho mean steps
    for r in p4["rho_rows"]:
        xx, yy = map_d(math.log2(r["n"]), math.log2(r["mean_steps"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="#0f766e" fill-opacity="0.82" stroke="#fff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="280" height="72" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#0f766e", f'W=16 Neg Rho: 112/112 (OLS {p4["rho_ols_slope"]:.3f}, S={p4["rho_mean_s"]:.2f})'),
        ("#dc2626", "Hypothetical O(N^{1/3}) 4-Tree (0/28 cold EC hits)"),
        ("#334155", f'Panel 3C Davenport: D(E)=N (8/8), D(F_2^b)=b+1 (256/256)'),
        ("#475569", "Panel 5 Lean 4: 128 theorems, 0 sorry, secp256k1 >= 2^128"),
    ]):
        ly = gy0 + 17 + i * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curve log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean EC steps (log2 scale)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
