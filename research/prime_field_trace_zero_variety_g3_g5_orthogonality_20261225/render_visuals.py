#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-trace-zero-variety-g3-g5-orthogonality/results.json.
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
            / "20261225-prime-trace-zero-variety-g3-g5-orthogonality"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3_fp = data["panel3_fp_rows"]
    p3_g3 = data["panel3_g3_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  .bg { fill: #f8fafc; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }
  .title { font: 700 18px "DejaVu Sans", Arial, sans-serif; fill: #0f172a; }
  .sub { font: 400 11.5px "DejaVu Sans", Arial, sans-serif; fill: #475569; }
  .ptitle { font: 700 13px "DejaVu Sans", Arial, sans-serif; fill: #0f172a; }
  .lbl { font: 600 10.5px "DejaVu Sans", Arial, sans-serif; fill: #334155; }
  .tick { font: 400 9.5px "DejaVu Sans", Arial, sans-serif; fill: #475569; }
  .note { font: 400 10px "DejaVu Sans", Arial, sans-serif; fill: #1e293b; }
  .axis { stroke: #334155; stroke-width: 1.2; }
  .grid { stroke: #e2e8f0; stroke-width: 0.9; stroke-dasharray: 3,3; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" class="bg"/>')
    svg.append(
        '<text x="24" y="30" class="title">Wave 73B: Frey-Lange Trace-Zero Varieties G3(E) &amp; G5(E) vs Prime-Order E(Fp) Orthogonality</text>'
    )
    svg.append(
        f'<text x="24" y="48" class="sub">PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225 | 12 P1 + 24 P2 Cold + 26 P3 Live Rho Curves | 124 Core Lean 4 Theorems (0 sorry) | [pcc:unverified]</text>'
    )

    # Panel geometry
    panels = [
        (24, 64, 536, 330),
        (580, 64, 536, 330),
        (24, 412, 536, 334),
        (580, 412, 536, 334),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # Panel A: G_3(E) Diem-Scholten Linear Factor Base |F_{G3}| / p -> 1.000
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">A. Positive Control: G3(E) Diem-Scholten Factor Base &amp; S3 Relations (10..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 48, pw - 90, ph - 102
    x_min, x_max = 9.0, 18.5
    y_min, y_max = 0.88, 1.08

    def sx_a(v: float) -> float:
        return gx0 + (v - x_min) / (x_max - x_min) * gw

    def sy_a(v: float) -> float:
        return gy0 + gh - (v - y_min) / (y_max - y_min) * gh

    for yv in [0.90, 0.95, 1.00, 1.05]:
        yy = sy_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [10, 12, 14, 16, 18]:
        xx = sx_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    # Reference line y = 1.000
    y1 = sy_a(1.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y1:.1f}" x2="{gx0+gw}" y2="{y1:.1f}" stroke="#0284c7" stroke-width="1.5" stroke-dasharray="6,3"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_a = []
    for r in p1_rows:
        lp = math.log2(r["p"])
        rat = r["g3_fb_ratio_to_p"]
        xx, yy = sx_a(lp), sy_a(rat)
        pts_a.append((xx, yy, r["g3_s3_relations_verified"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.5" fill="#0f766e" stroke="#ffffff" stroke-width="1.2"/>')
    pts_a.sort(key=lambda t: t[0])
    poly_a = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts_a)
    svg.append(f'<polyline points="{poly_a}" fill="none" stroke="#0f766e" stroke-width="1.6" stroke-opacity="0.7"/>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+16}" text-anchor="end" class="note" fill="#0f766e">Mean |F_G3|/p = {p1_sum["g3_fb_mean_ratio_to_p"]:.4f} (485,394/485,394 Tr3=O)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+32}" text-anchor="end" class="note" fill="#0284c7">386 verified G3(E) S3 relations | 4,200/4,200 G3+G5 proj OK</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="lbl">Prime field size log2(p) [12 binomial F_p^3 &amp; F_p^5 curves]</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">|F_G3| / p ratio</text>'
    )

    # =========================================================================
    # Panel B: Asymptotic Exponent Separation (G5 Rho, G5 GTTD, G3 Rho, E(Fp) Rho)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">B. Live &amp; Asymptotic Scaling: G5(E) / G3(E) vs Native E(Fp) Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 48, pw - 90, ph - 102
    x_min, x_max = 7.0, 20.5
    y_min, y_max = 4.0, 42.0

    def sx_b(v: float) -> float:
        return gx0 + (v - x_min) / (x_max - x_min) * gw

    def sy_b(v: float) -> float:
        return gy0 + gh - (v - y_min) / (y_max - y_min) * gh

    for yv in [5, 10, 15, 20, 25, 30, 35, 40]:
        yy = sy_b(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [8, 10, 12, 14, 16, 18, 20]:
        xx = sx_b(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical curves over log2(p) in [7.2, 20.0]
    curves_b = [
        ("G5 Rho O(p^2.00)", 2.0, 0.0, "#dc2626", "5,3"),
        ("G5 GTTD O(p^1.50)", 1.5, 0.0, "#ea580c", "4,2"),
        ("G3 Rho O(p^1.00)", 1.0, 0.0, "#7c3aed", "4,2"),
        ("E(Fp) Rho O(p^0.50)", 0.5, 0.0, "#0284c7", "none"),
    ]
    for _, slp, icp, col, dash in curves_b:
        x1, x2 = 7.2, 20.0
        y1, y2 = slp * x1 + icp, slp * x2 + icp
        if y2 > y_max:
            x2 = (y_max - icp) / slp
            y2 = y_max
        d_attr = "" if dash == "none" else f' stroke-dasharray="{dash}"'
        svg.append(
            f'<line x1="{sx_b(x1):.1f}" y1="{sy_b(y1):.1f}" x2="{sx_b(x2):.1f}" y2="{sy_b(y2):.1f}" stroke="{col}" stroke-width="1.8"{d_attr}/>'
        )

    # Overlay LIVE G3 Pollard rho points (8..12b)
    for r in p3_g3:
        xx = sx_b(math.log2(r["p"]))
        yy = sy_b(math.log2(r["mean_ops"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4" fill="#7c3aed" stroke="#ffffff" stroke-width="1"/>')

    # Overlay LIVE E(Fp) Pollard rho points (12..20b)
    for r in p3_fp:
        xx = sx_b(math.log2(r["p"]))
        yy = sy_b(math.log2(r["native_mean_ops"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="#0284c7" stroke="#ffffff" stroke-width="1"/>')

    # Legend box
    lx, ly = gx0 + 8, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="212" height="74" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    legend_b = [
        ("#dc2626", "G5 Pollard Rho: slope 2.00"),
        ("#ea580c", "G5 GTTD Weil-Res: slope 1.50"),
        ("#7c3aed", f'Live G3 Rho (40/40): {p3_sum["g3_ops_ols_vs_log2_p"]["slope"]:.2f}'),
        ("#0284c7", f'Live E(Fp) Rho (64/64): {p3_sum["native_ops_ols_vs_log2_n"]["slope"]:.2f}'),
    ]
    for idx, (col, txt) in enumerate(legend_b):
        yy = ly + 15 + idx * 16
        svg.append(f'<circle cx="{lx+12}" cy="{yy-3}" r="3.8" fill="{col}"/>')
        svg.append(f'<text x="{lx+22}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="lbl">Prime field size log2(p)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">log2(Group Operations / Cost)</text>'
    )

    # =========================================================================
    # Panel C: Panel 2 Cold Frobenius Orthogonality & Non-Transfer Scorecard
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">C. Panel 2 Cold Orthogonality Audit (24 Prime-Order Curves, 12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 188, py + 48, pw - 230, ph - 92

    bars_c = [
        ("F_p3 pi_G3(P)=O Annih.", 100.0 * p2_sum["fp3_proj_zero_ok"] / p2_sum["fp3_base_tested"], f'{p2_sum["fp3_proj_zero_ok"]}/{p2_sum["fp3_base_tested"]}', "#0f766e"),
        ("F_p5 pi_G5(P)=O Annih.", 100.0 * p2_sum["fp5_proj_zero_ok"] / p2_sum["fp5_base_tested"], f'{p2_sum["fp5_proj_zero_ok"]}/{p2_sum["fp5_base_tested"]}', "#0f766e"),
        ("Cyclotomic Cong. (G3,G5)", 100.0 * p2_sum["g3_cyclotomic_mod_ok"] / p2_sum["total_curves"], f'{p2_sum["g3_cyclotomic_mod_ok"]}/24 & {p2_sum["g5_cyclotomic_mod_ok"]}/24', "#0284c7"),
        ("Coprime Hom=0 (G3,G5)", 100.0 * p2_sum["gcd_n_g3_eq_1_curves"] / p2_sum["total_curves"], f'{p2_sum["gcd_n_g3_eq_1_curves"]}/24 & {p2_sum["gcd_n_g5_eq_1_curves"]}/24', "#0284c7"),
        ("Mixed Rel. Decoupled", 100.0 * p2_sum["mixing_full_decoupled_ok"] / p2_sum["mixing_trials"], f'{p2_sum["mixing_full_decoupled_ok"]}/{p2_sum["mixing_trials"]}', "#4f46e5"),
        ("Cross-Rank Transfer", 100.0 * p2_sum["mixing_pure_g3_induced_fp_rels"] / p2_sum["mixing_trials"], f'{p2_sum["mixing_pure_g3_induced_fp_rels"]}/{p2_sum["mixing_trials"]} (0.0%)', "#dc2626"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + xv / 100.0 * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 24.0
    gap = gh / len(bars_c)
    for idx, (lbl, pct, badge, col) in enumerate(bars_c):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, pct / 100.0 * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3.5:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        if pct > 55.0:
            svg.append(f'<text x="{gx0+bw-6:.1f}" y="{yy+bh/2+3.5:.1f}" text-anchor="end" class="note" style="fill:#ffffff;font-weight:700">{esc(badge)}</text>')
        else:
            svg.append(f'<text x="{gx0+bw+8:.1f}" y="{yy+bh/2+3.5:.1f}" class="note" style="fill:#dc2626;font-weight:700">{esc(badge)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="lbl">Verified fraction across 24 cold prime-order curves (unrestricted p mod 15)</text>'
    )

    # =========================================================================
    # Panel D: Live W=16 Pollard Rho F_p-Mul Overhead (Native vs Base-Changed F_p3)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">D. Panel 3 Cold Shootout: E(Fp) vs E(Fp) in E(Fp3) Fp-Mul Overhead (12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 48, pw - 90, ph - 102
    x_min, x_max = 11.4, 20.2
    y_min, y_max = 8.0, 18.0

    def sx_d(v: float) -> float:
        return gx0 + (v - x_min) / (x_max - x_min) * gw

    def sy_d(v: float) -> float:
        return gy0 + gh - (v - y_min) / (y_max - y_min) * gh

    for yv in [8, 10, 12, 14, 16, 18]:
        yy = sy_d(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx = sx_d(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    nat_pts = []
    ext_pts = []
    for r in p3_fp:
        ln = math.log2(r["ord_e1"])
        y_nat = math.log2(r["native_mean_fmuls"])
        y_ext = math.log2(r["fp3_mean_fmuls"])
        nat_pts.append((sx_d(ln), sy_d(y_nat)))
        ext_pts.append((sx_d(ln), sy_d(y_ext)))
    nat_pts.sort(key=lambda t: t[0])
    ext_pts.sort(key=lambda t: t[0])
    svg.append(
        f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in ext_pts)}" fill="none" stroke="#dc2626" stroke-width="1.9"/>'
    )
    svg.append(
        f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in nat_pts)}" fill="none" stroke="#0284c7" stroke-width="1.9"/>'
    )
    for x, y in ext_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#dc2626" stroke="#ffffff" stroke-width="1"/>')
    for x, y in nat_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#0284c7" stroke="#ffffff" stroke-width="1"/>')

    # Legend box
    lx, ly = gx0 + 8, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="252" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+14}" r="3.8" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+17}" class="note">E(Fp) in E(Fp3): {p3_sum["mean_fmul_overhead_ratio"]:.2f}x Fp-muls (8.25..10.5x)</text>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+32}" r="3.8" fill="#0284c7"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+35}" class="note">Native E(Fp): 1.00x (exact 1.000x op parity)</text>')
    svg.append(f'<text x="{lx+10}" y="{ly+50}" class="note" style="fill:#475569">128/128 verified | {p3_sum["mean_wall_overhead_ratio"]:.2f}x mean wall slowdown</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="lbl">Prime group order log2(#E(Fp)) [16 curves, 4 targets/curve]</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">log2(Mean Fp Multiplications / Solve)</text>'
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
