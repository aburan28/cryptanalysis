#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-riemann-roch-high-deg-splitting/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-riemann-roch-high-deg-splitting"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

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
  .tick { font-size: 8.9px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 96D: High-Degree Riemann-Roch L(m(O)) Splitting Wall on Cold Prime-Order E(F_p) vs Genus-3 Jac(C_3)</text>',
        (
            f'<text x="24" y="44" class="subtitle">'
            f'EXP-PRRD-001 | P1: {p1["verified_abel_jacobi"]}/{p1["total_calibrations"]} Abel-Jacobi (100%) | '
            f'P2 Jac(C_3): {p2["gaudry_verified"]}/{p2["curves"]} sub-rho OLS={p2["ols_gaudry_total"]["slope"]:.3f} vs rho={p2["ols_rho_total"]["slope"]:.3f} | '
            f'P3A: {p3["p3a_pooled_ratio"]:.4f}x (0/28 confirmed) | P3B s=2: {p3["p3b_pooled_ratio"]:.3f}x of (|B|/N)^2/2 | Lean 4: 167 thms (0 sorry)'
            f'</text>'
        ),
    ]

    pw, ph = 526, 336
    panels = [(24, 58), (570, 58), (24, 408), (570, 408)]
    for x, y in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{pw}" height="{ph}" class="card"/>')

    # ------------------------------------------------------------------
    # Panel A: Genus-3 Jac(C_3) Sub-Rho Positive Control
    # ------------------------------------------------------------------
    px, py = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control B: Genus-3 Jac(C_3) Gaudry-Theriault vs Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82
    x_min, x_max = 14.0, 23.5
    y_min, y_max = 16.5, 25.0

    def map_a(xv: float, yv: float) -> tuple[float, float]:
        return (
            gx0 + (xv - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (yv - y_min) / (y_max - y_min) * gh,
        )

    for xv in [15, 17, 19, 21, 23]:
        xx, _ = map_a(xv, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [17, 19, 21, 23, 25]:
        _, yy = map_a(x_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    for fit, col in [
        (p2["ols_rho_total"], "#dc2626"),
        (p2["ols_gaudry_total"], "#059669"),
    ]:
        x1, y1 = x_min + 0.3, fit["intercept"] + fit["slope"] * (x_min + 0.3)
        x2, y2 = x_max - 0.3, fit["intercept"] + fit["slope"] * (x_max - 0.3)
        p1x, p1y = map_a(x1, max(y_min, min(y_max, y1)))
        p2x, p2y = map_a(x2, max(y_min, min(y_max, y2)))
        svg.append(
            f'<line x1="{p1x:.1f}" y1="{p1y:.1f}" x2="{p2x:.1f}" y2="{p2y:.1f}" stroke="{col}" stroke-width="2.0" stroke-dasharray="5,3"/>'
        )
    for r in p2["rows"]:
        lx = r["jac_bits"]
        rx, ry = map_a(lx, math.log2(r["rho_total_ops"]))
        gx, gy = map_a(lx, math.log2(r["gaudry_total_ops"]))
        svg.append(f'<circle cx="{rx:.1f}" cy="{ry:.1f}" r="3.6" fill="#dc2626" fill-opacity="0.88"/>')
        svg.append(f'<circle cx="{gx:.1f}" cy="{gy:.1f}" r="3.6" fill="#059669" fill-opacity="0.92"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="246" height="40" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+21}" class="note">Matched Jac(C_3) Pollard rho (OLS={p2["ols_rho_total"]["slope"]:.3f})</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+34}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+37}" class="note">Gaudry-Theriault RR IC (OLS={p2["ols_gaudry_total"]["slope"]:.3f}, 12/12 wins)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2 |Jac(C_3)(F_p)| (12 prime-order genus-3 curves, p in 29..199)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">Total Field + LA Ops (log2)</text>'
    )

    # ------------------------------------------------------------------
    # Panel B: Cold E(F_p) 1-Residual Uniformity & s=2 Suppression
    # ------------------------------------------------------------------
    px, py = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Cold E(F_p) Hit Rate / Theory (44,800 s=1 + 1.34M s=2 Trials)</text>'
    )
    gx0, gy0, gw, gh = px + 96, py + 38, pw - 134, ph - 82
    bars_b = [(f["family"], f["obs_over_exp"], "#2563eb" if "simple" in f["family"] else ("#d97706" if "tangency" in f["family"] else "#7c3aed")) for f in p3["p3a_families"]]
    bars_b.append(("s=2 m=4,6 vs (B/N)^2/2", p3["p3b_pooled_ratio"], "#0f766e"))
    max_r = 1.45
    for rv in [0.0, 0.5, 1.0, 1.25]:
        xx = gx0 + rv / max_r * gw
        cls = "axis" if rv == 1.0 else "grid"
        extra = ' stroke="#dc2626" stroke-dasharray="4,3"' if rv == 1.0 else ""
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"{extra}/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{rv:.2f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 19.0
    gap = gh / len(bars_b)
    for i, (lbl, val, col) in enumerate(bars_b):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = min(gw, val / max_r * gw)
        svg.append(f'<text x="{gx0-6}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.84" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{val:.3f}x</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Observed / Theoretical Uniform Rate (red dashed = 1.00x; AUC={p3["p3a_auc"]:.3f}, MI_bc=0.000 b)</text>')

    # ------------------------------------------------------------------
    # Panel C: Per-Trial O(m^3) Linear-System & Norm-Division Cost
    # ------------------------------------------------------------------
    px, py = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Per-Trial L(m(O)) Field Ops Blowup vs Degree m (O(m^3) Wall)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82
    fam_map = {f["family"]: f["mean_field_ops"] for f in p3["p3a_families"]}
    c_bars = [
        ("m=3\nsimple", fam_map["m3_simple"], "#0284c7"),
        ("m=4\nsimple", fam_map["m4_simple"], "#2563eb"),
        ("m=5\nsimple", fam_map["m5_simple"], "#4f46e5"),
        ("m=5\nQ-shift", fam_map["m5_qshifted"], "#7c3aed"),
        ("m=6\nsimple", fam_map["m6_simple"], "#9333ea"),
        ("m=6\ntang-2", fam_map["m6_tangency2"], "#c026d3"),
        ("m=8\nsimple", fam_map["m8_simple"], "#db2777"),
        ("m=8\ntang-3", fam_map["m8_tangency3"], "#dc2626"),
    ]
    max_ops = 900.0
    for ov in [0, 200, 400, 600, 800]:
        yy = gy0 + gh - ov / max_ops * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{ov}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(c_bars)
    bw = slot * 0.62
    for i, (lbl, ops_val, col) in enumerate(c_bars):
        xx = gx0 + i * slot + (slot - bw) / 2.0
        bh_val = ops_val / max_ops * gh
        yy = gy0 + gh - bh_val
        svg.append(f'<rect x="{xx:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh_val:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<text x="{xx+bw/2:.1f}" y="{yy-4:.1f}" text-anchor="middle" class="note" style="font-weight:600">{ops_val:.0f}</text>')
        l1, l2 = lbl.split("\n")
        svg.append(f'<text x="{xx+bw/2:.1f}" y="{gy0+gh+12}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{xx+bw/2:.1f}" y="{gy0+gh+22}" text-anchor="middle" class="tick">{esc(l2)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-8}" text-anchor="middle" class="lbl">Riemann-Roch Family (monotone m=3 &lt; 4 &lt; 5 &lt; 6 &lt; 8; tangencies add jet cost)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">Mean F_p Ops per RR Trial</text>'
    )

    # ------------------------------------------------------------------
    # Panel D: End-to-End Live Scaling on 28 Cold E(F_p) Curves (12b..18b)
    # ------------------------------------------------------------------
    px, py = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. End-to-End Live Scaling on 28 Cold E(F_p) Curves (12b..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 80, ph - 82
    x_min_d, x_max_d = 10.8, 18.4
    y_min_d, y_max_d = 9.0, 32.5

    def map_d(xv: float, yv: float) -> tuple[float, float]:
        return (
            gx0 + (xv - x_min_d) / (x_max_d - x_min_d) * gw,
            gy0 + gh - (yv - y_min_d) / (y_max_d - y_min_d) * gh,
        )

    for xv in [11, 12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, y_min_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [10, 14, 18, 22, 26, 30]:
        _, yy = map_d(x_min_d, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    tracks = [
        ("s2_total_ops", p4["ols_s2_ops"], "#7c3aed", "s=2 Subspace (OLS=1.326, ~N^(4/3))"),
        ("m6_total_ops", p4["ols_m6_ops"], "#dc2626", "m=6 Tangency (OLS=1.015, O(m^3 N))"),
        ("m3_total_ops", p4["ols_m3_ops"], "#d97706", "m=3 RR Harvest (OLS=0.951, Omega(N))"),
        ("rho_mean_ops", p4["ols_rho_ops"], "#059669", "Pollard rho W=16 (OLS=0.566, 800 B)"),
    ]
    for key, fit, col, _ in tracks:
        x1, y1 = 11.0, fit["intercept"] + fit["slope"] * 11.0
        x2, y2 = 18.1, fit["intercept"] + fit["slope"] * 18.1
        p1x, p1y = map_d(x1, max(y_min_d, min(y_max_d, y1)))
        p2x, p2y = map_d(x2, max(y_min_d, min(y_max_d, y2)))
        svg.append(
            f'<line x1="{p1x:.1f}" y1="{p1y:.1f}" x2="{p2x:.1f}" y2="{p2y:.1f}" stroke="{col}" stroke-width="1.9" stroke-dasharray="5,3"/>'
        )
        for c in p4["curves_detail"]:
            cx, cy = map_d(math.log2(c["n"]), math.log2(max(1.0, c[key])))
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.7" fill="{col}" fill-opacity="0.82"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="228" height="66" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, _, col, lbl) in enumerate(tracks):
        yy = gy0 + 18 + idx * 14
        svg.append(f'<circle cx="{gx0+18}" cy="{yy}" r="3.2" fill="{col}"/>')
        svg.append(f'<text x="{gx0+27}" y="{yy+3}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2 N (28 cold prime-order E(F_p) curves; 28/28 RR tracks lose to rho)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">Total Field + LA Ops (log2)</text>'
    )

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
