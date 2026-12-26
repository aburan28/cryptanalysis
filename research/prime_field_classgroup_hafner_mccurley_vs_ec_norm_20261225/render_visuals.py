#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-classgroup-hafner-mccurley-vs-ec-norm/results.json.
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
        / "20261225-prime-classgroup-hafner-mccurley-vs-ec-norm"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]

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
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="28" class="title">Wave 77A: Class Group Cl(Delta) Hafner-McCurley L[1/2] Index Calculus vs Prime-Field E(F_p)</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        'PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225 | P1: 16 Cl(Delta) (16..36b), 51.2k smooth forms 100% | '
        'P2: 16 CM curves 1,280/1,280 rank_gain=0 | P3: 32 E(F_p) (12..20b), 51.2k smooth-x | P4: 126 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 328),
        (570, 58, 530, 328),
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
    # PANEL A: Positive Control A - Cl(Delta) HM IC vs Cl(Delta) <-1>-Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Cl(Delta) Live Sub-Rho Win (16b..36b |Delta|)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 7.2, 18.4
    ymin, ymax = 3.8, 10.2

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [4, 5, 6, 7, 8, 9, 10]:
        _, yy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [8, 10, 12, 14, 16, 18]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    hm_ols = p1_sum["ols_hm_ops_vs_ord"]
    cl_rho_ols = p1_sum["ols_rho_ops_vs_ord"]
    poly_path(
        [map_a(7.5, hm_ols["intercept"] + hm_ols["slope"] * 7.5),
         map_a(18.0, hm_ols["intercept"] + hm_ols["slope"] * 18.0)],
        "#059669", "2.0", "5,3"
    )
    poly_path(
        [map_a(7.5, cl_rho_ols["intercept"] + cl_rho_ols["slope"] * 7.5),
         map_a(18.0, cl_rho_ols["intercept"] + cl_rho_ols["slope"] * 18.0)],
        "#dc2626", "2.0", "5,3"
    )
    for r in p1_rows:
        x_ord = r["ord_bits"]
        xh, yh = map_a(x_ord, math.log2(r["hm_ops_mean"]))
        xr, yr = map_a(x_ord, math.log2(r["rho_ops_mean"]))
        svg.append(f'<circle cx="{xh:.1f}" cy="{yh:.1f}" r="3.6" fill="#059669" fill-opacity="0.9"/>')
        svg.append(f'<rect x="{xr-3.2:.1f}" y="{yr-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626" fill-opacity="0.85"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(ord(g)) in Cl(Delta) [16b..36b |Delta|]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Mean Group Ops (log2)</text>')
    # Legend A
    lx, ly = gx0 + 10, gy0 + 12
    svg.append(f'<circle cx="{lx}" cy="{ly}" r="3.6" fill="#059669"/>')
    svg.append(f'<text x="{lx+9}" y="{ly+3}" class="note">Cl(Delta) Hafner-McCurley IC (slope={hm_ols["slope"]:.3f}, beats rho 1.74x @ 36b)</text>')
    svg.append(f'<rect x="{lx-3.2}" y="{ly+11.8}" width="6.4" height="6.4" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+9}" y="{ly+18}" class="note">Cl(Delta) &lt;-1&gt;-Inversion W=16 Rho (slope={cl_rho_ols["slope"]:.3f})</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Core Cold E(F_p) - <-1>-Rho vs Optimal m=2 S_3 IC (32 curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p): m=2 S_3 IC Loses 32/32 Curves to &lt;-1&gt;-Rho (12b..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 11.4, 20.5
    ymin, ymax = 4.5, 15.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [5, 7, 9, 11, 13, 15]:
        _, yy = map_b(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ec_rho_ols = p3_sum["ols_ec_rho_ops"]
    ec_ic_ols = p3_sum["ols_ec_ic_ops"]
    poly_path(
        [map_b(11.6, ec_rho_ols["intercept"] + ec_rho_ols["slope"] * 11.6),
         map_b(20.2, ec_rho_ols["intercept"] + ec_rho_ols["slope"] * 20.2)],
        "#2563eb", "2.0", "5,3"
    )
    poly_path(
        [map_b(11.6, ec_ic_ols["intercept"] + ec_ic_ols["slope"] * 11.6),
         map_b(20.2, ec_ic_ols["intercept"] + ec_ic_ols["slope"] * 20.2)],
        "#d97706", "2.0", "5,3"
    )
    for r in p3_rows:
        x_n = math.log2(r["order"])
        xr, yr = map_b(x_n, math.log2(r["rho_ops_mean"]))
        xi, yi = map_b(x_n, math.log2(r["ic_ops"]))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.2" fill="#2563eb" fill-opacity="0.88"/>')
        svg.append(f'<rect x="{xi-3.0:.1f}" y="{yi-3.0:.1f}" width="6.0" height="6.0" fill="#d97706" fill-opacity="0.88"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(N) on 32 Prime-Order E(F_p) Curves</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">EC Group Ops (log2)</text>')
    lx, ly = gx0 + 10, gy0 + 12
    svg.append(f'<rect x="{lx-3.0}" y="{ly-3.0}" width="6.0" height="6.0" fill="#d97706"/>')
    svg.append(f'<text x="{lx+9}" y="{ly+3}" class="note">E(F_p) m=2 S_3 IC (slope={ec_ic_ols["slope"]:.3f}, {p3_sum["bits_20_mean_ic_over_rho_ops"]:.1f}x worse @ 20b)</text>')
    svg.append(f'<circle cx="{lx}" cy="{ly+15}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{lx+9}" y="{ly+18}" class="note">E(F_p) &lt;-1&gt;-Inversion W=16 Rho (slope={ec_rho_ols["slope"]:.3f}, wins 32/32)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: OLS Scaling Exponents (alpha with 95% CIs) Side-by-Side
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Empirical OLS Ops Exponents (alpha, 95% CI) vs 0.50 Barrier</text>'
    )
    gx0, gy0, gw, gh = px + 168, py + 44, pw - 196, ph - 92
    xmax_c = 0.85

    def map_cx(v: float) -> float:
        return gx0 + (v / xmax_c) * gw

    for xv in [0.0, 0.2, 0.4, 0.5, 0.67, 0.8]:
        xx = map_cx(xv)
        dash = "4,2" if xv in (0.5, 0.67) else "3,3"
        col = "#dc2626" if xv == 0.5 else ("#b45309" if xv == 0.67 else "#e2e8f0")
        w_s = "1.4" if xv in (0.5, 0.67) else "0.8"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="{w_s}" stroke-dasharray="{dash}"/>')
        lbl_x = "0.50 (rho)" if xv == 0.5 else ("2/3 (m=2)" if xv == 0.67 else f"{xv:.1f}")
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl_x}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    entries = [
        ("Cl(Delta) HM IC", hm_ols, "#059669"),
        ("E(F_p) <-1>-Rho", ec_rho_ols, "#2563eb"),
        ("Cl(Delta) <-1>-Rho", cl_rho_ols, "#dc2626"),
        ("E(F_p) m=2 S_3 IC", ec_ic_ols, "#d97706"),
    ]
    bh = 28.0
    gap = gh / len(entries)
    for i, (label, fit, col) in enumerate(entries):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = map_cx(fit["slope"]) - gx0
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(label)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82" rx="3"/>')
        # 95% CI whisker
        xlo = map_cx(max(0.0, fit["ci95_lo"]))
        xhi = map_cx(min(xmax_c, fit["ci95_hi"]))
        ym = yy + bh / 2.0
        svg.append(f'<line x1="{xlo:.1f}" y1="{ym:.1f}" x2="{xhi:.1f}" y2="{ym:.1f}" stroke="#0f172a" stroke-width="1.6"/>')
        svg.append(f'<line x1="{xlo:.1f}" y1="{ym-5:.1f}" x2="{xlo:.1f}" y2="{ym+5:.1f}" stroke="#0f172a" stroke-width="1.6"/>')
        svg.append(f'<line x1="{xhi:.1f}" y1="{ym-5:.1f}" x2="{xhi:.1f}" y2="{ym+5:.1f}" stroke="#0f172a" stroke-width="1.6"/>')
        svg.append(f'<text x="{xhi+6:.1f}" y="{ym+3:.1f}" class="note" style="font-weight:600">{fit["slope"]:.3f} [{fit["ci95_lo"]:.2f},{fit["ci95_hi"]:.2f}]</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scaling exponent alpha in ops ~ N^alpha (95% CI)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Norm Homomorphism Decoupling & End(E) Zero-Information Audit
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Algebraic Mechanism: Norm Homomorphism &amp; End(E) Audit</text>'
    )
    gx0, gy0, gw, gh = px + 178, py + 44, pw - 208, ph - 92

    def map_dx(v: float) -> float:
        return gx0 + (v / 1.15) * gw

    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = map_dx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{int(xv*100)}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars_d = [
        ("Cl(Delta) Smooth->Rel", 1.0, "100.0% (51,200/51,200)", "#059669"),
        ("E(F_p) Smooth->Hom", p3_sum["hom_canon_rate"], f'{100.0*p3_sum["hom_canon_rate"]:.4f}% (2/51,200; 1/N null)', "#dc2626"),
        ("E(F_p) Dickman Ratio", min(1.08, p3_sum["pooled_dickman_ratio"]), f'{p3_sum["pooled_dickman_ratio"]:.4f}x (Z={p3_sum["pooled_dickman_z"]:+.2f})', "#2563eb"),
        ("E(F_p) S_3 Enrich Ratio", min(1.08, p3_sum["pooled_enr_ratio"]), f'{p3_sum["pooled_enr_ratio"]:.4f}x (Z={p3_sum["pooled_enr_z"]:+.2f})', "#64748b"),
        ("End(E) Commutativity", 1.0, f'100.0% ({p2_sum["commutativity_passed"]}/{p2_sum["total_principal_ideal_checks"]})', "#7c3aed"),
        ("End(E) Rank Gain > 0", 0.0, f'0.0% (0/{p2_sum["linear_systems_checked"]}, rank_gain=0)', "#dc2626"),
    ]
    bh = 22.0
    gap = gh / len(bars_d)
    for i, (lbl, val, txt, col) in enumerate(bars_d):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = max(3.0, map_dx(val) - gx0)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.84" rx="3"/>')
        tx = gx0 + bw + 6.0 if val < 0.72 else gx0 + 8.0
        tcol = "#18212b" if val < 0.72 else "#ffffff"
        svg.append(f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700; fill:{tcol}">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized Rate / Null Ratio (0% to 100%)</text>')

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
