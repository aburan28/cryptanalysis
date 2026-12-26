#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-boolean-influence-noise-lmn/results.json.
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
            / "20261225-prime-boolean-influence-noise-lmn"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1_controls_1a"]
    p1b = data["panel1_controls_1b"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    rhos = data["rhos"]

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
        '<text x="24" y="27" class="title">Wave 64D: Prime-Order E(F_p) Boolean Influences, Noise Stability, Low-Degree Weight &amp; LMN Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225 | P1: 16 1A + 4 Smart-lift 1B (87,040/87,040) | '
        f'P2: 24 curves / 120 FWHT spectra (Parseval err 0.0, 2.61M coeffs) | '
        f'P3: LMN 50.0%, 0 GL heavy, 64/64 rho | P4: 138 Lean 4 theorems [pcc:unverified]</text>'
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
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Per-Bit Influence Inf_i at b = 16 (Uniform 0.500 vs Controls)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Per-Bit Influence Inf_i(f) at b = 16: Prime E(F_p) vs Controls</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 42, pw - 74, ph - 92

    def map_a(bit: float, val: float):
        xx = gx0 + (bit / 15.0) * gw
        yy = gy0 + gh - (val / 1.05) * gh
        return xx, yy

    for yv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        _, yy = map_a(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for bv in [0, 3, 6, 9, 12, 15]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">b{bv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Random expectation 0.500 line
    poly_path([map_a(0, 0.5), map_a(15, 0.5)], "#94a3b8", "1.4", "4,3")

    # Anomalous Smart 1-junta (spike at bit 15 = 1.0, 0 elsewhere)
    smart_pts = [map_a(i, 1.0 if i == 15 else 0.0) for i in range(16)]
    poly_path(smart_pts, "#059669", "2.0")
    for x, y in smart_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="#059669"/>')

    # 3-junta Mux3 (bit 0,1,2 = 0.5, 0 elsewhere)
    j3_pts = [map_a(i, 0.5 if i <= 2 else 0.0) for i in range(16)]
    poly_path(j3_pts, "#d97706", "1.8", "5,2")

    # Majority_16 uniform per-bit influence (~3.142/16 = 0.1964)
    maj16 = next(r for r in p1a if r["b"] == 16 and r["name"] == "majority")
    maj_per_bit = maj16["total_inf"] / 16.0
    poly_path([map_a(0, maj_per_bit), map_a(15, maj_per_bit)], "#7c3aed", "1.8", "3,2")

    # Prime-order E(F_p) empirical per-bit means at b = 16
    ec_bit_pts = [map_a(r["bit"], r["mean_inf"]) for r in p2_sum["bit_influence_16b"]]
    poly_path(ec_bit_pts, "#dc2626", "2.4")
    for x, y in ec_bit_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#dc2626"/>')

    # Legend A
    lx, ly = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="290" height="68" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (col, lbl) in enumerate([
        ("#dc2626", f"Prime E(F_p) 16b (0.4991..0.5010, max|Z|={p2_sum['max_abs_pooled_z_bit_16']:.2f})"),
        ("#059669", "Anomalous Smart 1-Junta (Inf_15 = 1.000, I = 1.00)"),
        ("#d97706", "3-Junta Mux3 (bits 0..2 = 0.500, I = 1.50)"),
        ("#7c3aed", f"Majority Maj_16 (per-bit ~{maj_per_bit:.3f}, I = {maj16['total_inf']:.2f})"),
    ]):
        yy = ly + 13 + idx * 14
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar bit position i (0 = LSB .. 15 = MSB)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Distinct-Point Noise Stability Stab_rho^{!=}(f) at b = 16
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Distinct-Point Noise Stability Stab_rho^(!=) at b = 16</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 92

    def map_b(rho: float, val: float):
        xx = gx0 + (rho - 0.45) / (0.98 - 0.45) * gw
        yy = gy0 + gh - ((val + 0.05) / 0.98) * gh
        return xx, yy

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8]:
        _, yy = map_b(0.5, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for rv in rhos:
        xx, _ = map_b(rv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{rv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Smart 1-junta distinct stability at b=16: (rho - ((1+rho)/2)^16)/(1 - ((1+rho)/2)^16)
    smart_dist = [
        (r - (0.5 * (1.0 + r)) ** 16) / (1.0 - (0.5 * (1.0 + r)) ** 16) for r in rhos
    ]
    j3_16 = next(r for r in p1a if r["b"] == 16 and r["name"] == "junta3_mux")
    mod_16 = next(r for r in p1a if r["b"] == 16 and r["name"] == "mod_linear_msb")
    ec_16 = next(r for r in p2_sum["by_bit_length"] if r["b"] == 16)

    curves_b = [
        ("#059669", "Anomalous Smart 1-Junta", smart_dist, ""),
        ("#d97706", "3-Junta Mux3", j3_16["stab_distinct_rho"], ""),
        ("#2563eb", "Mod-Linear MSB(3k mod p)", mod_16["stab_distinct_rho"], ""),
        ("#7c3aed", "Majority Maj_16", maj16["stab_distinct_rho"], ""),
        ("#64748b", "20x Random Boolean Null", ec_16["null_distinct_mean"], "4,3"),
        ("#dc2626", f"Prime E(F_p) 16b (max|Z|={p2_sum['max_abs_pooled_z_distinct']:.2f})", ec_16["ec_distinct_mean"], ""),
    ]
    for col, _, ys, dash in curves_b:
        pts = [map_b(r, y) for r, y in zip(rhos, ys)]
        poly_path(pts, col, "2.1" if col != "#64748b" else "1.6", dash)
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="{col}"/>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="248" height="92" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (col, lbl, _, dash) in enumerate(curves_b):
        yy = ly + 13 + idx * 14
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Noise correlation parameter rho (Stab_rho^(!=) = E[f(x)f(y) | y != x])</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Low-Degree Fourier Weight W^{<= 2}[f] Decay vs Bit-Length b (log10)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Low-Degree Spectral Weight W^(&lt;=2)[f] vs Bit-Length b</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 80, ph - 92
    ymin_c, ymax_c = -3.0, 0.12

    def map_c(b_val: float, w_val: float):
        xx = gx0 + (b_val - 9.6) / (16.4 - 9.6) * gw
        ly = math.log10(max(1e-4, w_val))
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yexp, ylbl in [(0, "100%"), (-1, "10%"), (-2, "1%"), (-3, "0.1%")]:
        _, yy = map_c(10, 10 ** yexp)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{ylbl}</text>')
    for bv in [10, 12, 14, 16]:
        xx, _ = map_c(bv, 1.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">b={bv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bs = [10, 12, 14, 16]
    w2_smart = [next(r for r in p1b if r["b"] == b)["weight_le_d"][1] for b in bs]
    w2_mod = [next(r for r in p1a if r["b"] == b and r["name"] == "mod_linear_msb")["weight_le_d"][1] for b in bs]
    w2_maj = [next(r for r in p1a if r["b"] == b and r["name"] == "majority")["weight_le_d"][1] for b in bs]
    w2_ec = [next(r for r in p2_sum["by_bit_length"] if r["b"] == b)["ec_wle_mean"][1] for b in bs]
    w2_bin = [next(r for r in p2_sum["by_bit_length"] if r["b"] == b)["binom_wle_exact"][1] for b in bs]

    series_c = [
        ("#059669", "Anomalous Smart & 3-Junta (100.0%)", w2_smart, ""),
        ("#2563eb", "Mod-Linear MSB(3k mod p) (74..75%)", w2_mod, ""),
        ("#7c3aed", "Majority Maj_b (66..67%)", w2_maj, ""),
        ("#64748b", "Exact Binomial sum_{j<=2} C(b,j)/2^b", w2_bin, "4,3"),
        ("#dc2626", "Prime E(F_p) Mean (5.52% -> 0.21%)", w2_ec, ""),
    ]
    for col, _, ys, dash in series_c:
        pts = [map_c(b, y) for b, y in zip(bs, ys)]
        poly_path(pts, col, "2.2" if col != "#64748b" else "1.6", dash)
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    lx, ly = gx0 + 10, gy0 + gh - 84
    svg.append(f'<rect x="{lx}" y="{ly}" width="256" height="78" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for idx, (col, lbl, _, dash) in enumerate(series_c):
        yy = ly + 13 + idx * 14
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar bit-length b (log10 W^(&lt;=2)[f]: exponential decay on E(F_p))</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Live Degree-2 LMN Held-Out Accuracy & GL Heavy-Hitter Separation
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live Degree-2 LMN Held-Out Accuracy &amp; GL Extraction</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 216, ph - 96

    def mean_ctrl_acc(cname: str) -> float:
        vals = [r["lmn_acc"] for r in p1a if r["name"] == cname]
        return sum(vals) / len(vals)

    bars = [
        ("Smart Anomalous (1B)", sum(r["lmn_acc"] for r in p1b) / len(p1b), "4/4 GL", "#059669"),
        ("3-Junta Mux3 (1A)", mean_ctrl_acc("junta3_mux"), "4/4 GL", "#0d9488"),
        ("Mod-Linear MSB (1A)", mean_ctrl_acc("mod_linear_msb"), "4/4 GL", "#2563eb"),
        ("Majority Maj_b (1A)", mean_ctrl_acc("majority"), "4/4 GL", "#7c3aed"),
        ("Weighted LTF (1A)", mean_ctrl_acc("ltf_weighted"), "4/4 GL", "#d97706"),
        ("E(F_p) LMN O(b^2)", p3_sum["lmn_b2_mean_acc"], "0/80 GL", "#dc2626"),
        ("E(F_p) LMN O(2^{b/2})", p3_sum["lmn_sqrt_mean_acc"], "0/80 GL", "#b91c1c"),
    ]

    for xv in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        xx = gx0 + (xv - 0.4) / 0.6 * gw
        cls = "axis" if abs(xv - 0.5) < 1e-6 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{int(xv*100)}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 20.0
    gap = gh / len(bars)
    for idx, (lbl, acc, gl_tag, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, (acc - 0.4) / 0.6 * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(
            f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{acc*100:.2f}% ({gl_tag})</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Held-out accuracy (50% coin-flip line) | Matched W=16 rho: 64/64 verified (S={p3_sum["rho_mean_s"]:.2f})</text>'
    )

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
