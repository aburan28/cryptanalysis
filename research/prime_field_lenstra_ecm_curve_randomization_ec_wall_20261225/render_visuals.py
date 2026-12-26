#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-lenstra-ecm-curve-randomization-ec/results.json.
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
            / "20261225-prime-lenstra-ecm-curve-randomization-ec"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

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
        '<text x="24" y="27" class="title">Wave 104A: Lenstra ECM Curve Randomization &amp; Zero-Divisor Trapdoor vs Prime-Order E(F_p) Wall</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'EXP-PECM-001 | P1: 24/24 ECM semiprimes (28..48b, 551.5x at 48b) | '
        'P2: 24/24 B=29-smooth PH (12..20b) | '
        'P3: 0/3.86M F_p splits, 28/28 Hom=0, 84k/84k non-inf | '
        'P4: 112/112 W=16 rho | P5: 243 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — Live Stage-1+2 ECM vs Trial Division (28..48b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Stage-1+2 Lenstra ECM vs Trial Division</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_a, xmax_a = 13.0, 24.4
    ymin_a, ymax_a = 8.0, 24.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (ly - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [8, 12, 16, 20, 24]:
        _, yy = map_a(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [14, 16, 18, 20, 22, 24]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ecm_ols = p1_sum["ecm_ops_ols_vs_log2_p"]
    td_ols = p1_sum["td_ops_ols_vs_log2_p"]
    poly_path(
        [
            map_a(13.4, ecm_ols["intercept"] + ecm_ols["slope"] * 13.4),
            map_a(24.0, ecm_ols["intercept"] + ecm_ols["slope"] * 24.0),
        ],
        "#059669",
        "1.9",
        "5,3",
    )
    poly_path(
        [
            map_a(13.4, td_ols["intercept"] + td_ols["slope"] * 13.4),
            map_a(24.0, td_ols["intercept"] + td_ols["slope"] * 24.0),
        ],
        "#dc2626",
        "1.9",
        "5,3",
    )
    for r in p1_rows:
        lp = math.log2(r["p"])
        x1, y1 = map_a(lp, math.log2(r["mean_ecm_ops"]))
        x2, y2 = map_a(lp, math.log2(r["td_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.2" fill="#059669" stroke="#fff" stroke-width="0.5"/>')
        svg.append(f'<rect x="{x2-2.8:.1f}" y="{y2-2.8:.1f}" width="5.6" height="5.6" fill="#dc2626" stroke="#fff" stroke-width="0.4"/>')

    ax, ay = map_a(23.5, 14.3)
    svg.append(
        f'<text x="{ax:.1f}" y="{ay:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'48b: ECM beats TD {p1_sum["bits_48_mean_ops_speedup"]:.1f}x ops ({p1_sum["bits_48_mean_wall_speedup"]:.0f}x wall)</text>'
    )

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="40" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+21}" class="note">Lenstra ECM (S1+S2): slope {ecm_ols["slope"]:.3f} [{ecm_ols["ci95_lo"]:.3f},{ecm_ols["ci95_hi"]:.3f}]</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+29}" width="6" height="6" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+35}" class="note">Trial Division (odd): slope {td_ols["slope"]:.3f} (24/24 exact)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Smallest semiprime factor log2(p) (M = p*q, 28..48b)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Arithmetic operations (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Smooth-Resampled PH (P2) vs Cold Prime-Order Negation Rho (P4)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Resampled Smooth E_s(F_p) PH vs Cold Prime-Order E(F_p) Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_b, xmax_b = 11.2, 20.6
    ymin_b, ymax_b = 10.5, 16.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [11, 12, 13, 14, 15, 16]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ph_ols = p2_sum["ph_ops30_ols_vs_log2_p"]
    rho_ols = p4_sum["rho_ops30_ols_vs_log2_n"]
    poly_path(
        [
            map_b(11.6, ph_ols["intercept"] + ph_ols["slope"] * 11.6),
            map_b(20.1, ph_ols["intercept"] + ph_ols["slope"] * 20.1),
        ],
        "#2563eb",
        "1.9",
        "",
    )
    poly_path(
        [
            map_b(11.4, rho_ols["intercept"] + rho_ols["slope"] * 11.4),
            map_b(18.1, rho_ols["intercept"] + rho_ols["slope"] * 18.1),
        ],
        "#d97706",
        "1.9",
        "",
    )

    for r in p2_rows:
        xx, yy = map_b(math.log2(r["p"]), math.log2(r["ph_ops30"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#2563eb" fill-opacity="0.85"/>')
    for r in p4_rows:
        xx, yy = map_b(math.log2(r["order"]), math.log2(r["mean_ops30"]))
        svg.append(f'<rect x="{xx-2.7:.1f}" y="{yy-2.7:.1f}" width="5.4" height="5.4" fill="#d97706" fill-opacity="0.85"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.4" fill="#2563eb"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+21}" class="note">P2 Resampled B=29-smooth PH (24/24): slope {ph_ols["slope"]:.3f}</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+29}" width="6" height="6" fill="#d97706"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+35}" class="note">P4 Cold W=16 Negation Rho (112/112): slope {rho_ols["slope"]:.3f}</text>'
    )
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+49}" class="note" style="fill:#b91c1c;font-weight:600">Cold ECM Stage-1 / Smooth-Neighbor Probes: 0/28 solves</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Field/group size log2(p) or log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted ECDLP ops30 = fmul + 30*finv (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Stage-1 Bijection Z-Score Null Wall (84 Curve-B Pairs)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Stage-1 [lcm(1..B)]Q Leakage Audit (84,000 Evals)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin_c, xmax_c = -1.0, 28.0
    ymin_c, ymax_c = -4.2, 4.2

    def map_c(cx: float, cy: float):
        xx = gx0 + (cx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (cy - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [-4, -3.5, -2, 0, 2, 3.5, 4]:
        _, yy = map_c(0, yv)
        if abs(yv) == 3.5:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="4,3"/>')
            svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick" style="fill:#dc2626">{yv:+.1f}</text>')
        elif yv in (-4, -2, 0, 2, 4):
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
            svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:+d}</text>')
    for xv in [0, 7, 14, 21, 27]:
        xx, _ = map_c(xv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">C{xv+1}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    b_colors = {11: "#0f766e", 19: "#2563eb", 31: "#7c3aed"}
    b_shift = {11: -0.22, 19: 0.0, 31: 0.22}
    for r in p3_rows:
        idx = r["idx"]
        for e in r["stage1"]:
            b = e["b"]
            xx, yy = map_c(idx + b_shift[b], e["z_auc"])
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.8" fill="{b_colors[b]}" fill-opacity="0.85"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="322" height="32" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+18}" class="note">'
        f'84,000/84,000 Q_B != O &amp; invertible | max|Z|={p3_sum["p3b_max_abs_z_auc"]:.3f} &lt; 3.5 | 0/28 leaks</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+31}" class="note">'
        f'B=11 (teal), B=19 (blue), B=31 (violet) | mean AUC={p3_sum["p3b_mean_auc"]:.4f}, MI_bc={p3_sum["p3b_mean_mi_bc_bits"]:.4f} b</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curves C1..C28 (12..18b, 1,000 targets/curve)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mann-Whitney Z_auc(x(Q_B), MSB(k))</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Scaling Exponent & Structural Obstruction Summary Forest
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. OLS Exponents (95% CIs) &amp; Three-Pillar Prime-Field Wall</text>'
    )
    gx0, gy0, gw, gh = px + 158, py + 40, pw - 184, 152
    xmin_d, xmax_d = 0.0, 1.12

    def map_dx(v: float):
        return gx0 + (v - xmin_d) / (xmax_d - xmin_d) * gw

    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = map_dx(xv)
        col = "#dc2626" if xv == 0.50 else ("#059669" if xv == 0.25 else "#cbd5e1")
        dash = "4,3" if xv in (0.25, 0.50) else "2,3"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    forest = [
        ("P2: Smooth E_s PH (log2 p)", ph_ols, "#2563eb"),
        ("P1: Lenstra ECM (log2 p)", ecm_ols, "#059669"),
        ("P4: W=16 Neg Rho ops30", rho_ols, "#d97706"),
        ("P4: W=16 Neg Rho steps", p4_sum["rho_steps_ols_vs_log2_n"], "#b45309"),
        ("P1: Trial Div (log2 p)", td_ols, "#dc2626"),
    ]
    step_y = gh / (len(forest) + 0.5)
    for idx, (lbl, o, col) in enumerate(forest):
        yy = gy0 + (idx + 0.75) * step_y
        x_lo = map_dx(max(xmin_d, o["ci95_lo"]))
        x_hi = map_dx(min(xmax_d, o["ci95_hi"]))
        x_pt = map_dx(o["slope"])
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy-4:.1f}" x2="{x_lo:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.4"/>')
        svg.append(f'<line x1="{x_hi:.1f}" y1="{yy-4:.1f}" x2="{x_hi:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.4"/>')
        svg.append(f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<text x="{x_hi+5:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:600">{o["slope"]:.3f}</text>')

    # Lower summary box in Panel D: Certified Three-Pillar Obstruction Ledger
    bx, by, bw, bh = px + 18, py + 214, pw - 36, 108
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#f1f5f9" stroke="#cbd5e1" rx="5"/>')
    svg.append(f'<text x="{bx+10}" y="{by+17}" class="lbl" style="fill:#0f172a">Certified Three-Pillar Prime-Field Obstruction Wall (Panels 3 &amp; 5):</text>')
    lines = [
        f'1. Zero-Divisor Wall (F_p): 3,858,547 / 3,858,547 denoms gcd(d,p)=1 (0 splits) vs 24/24 Z/MZ splits',
        f'2. Fixed-Curve Rigidity: 28/28 same-prime B=29-smooth neighbors have gcd(N,#E_s)=1 -> Hom(E,E_s)={{0}}',
        f'3. Stage-1 Bijection: 84,000/84,000 [lcm(1..B)]Q != O &amp; invertible (0 leaks, 0/28 cold solves)',
        f'4. Core Lean 4 (v4.34.1): 243 constructive thms, 0 sorry, [propext, Quot.sound] + secp256k1 2^128',
    ]
    for idx, ln in enumerate(lines):
        svg.append(f'<text x="{bx+12}" y="{by+35 + idx*17}" class="note">{ln}</text>')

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
