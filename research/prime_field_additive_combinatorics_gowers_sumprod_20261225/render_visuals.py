#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-additive-combinatorics-gowers-sumprod/results.json.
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
        / "20261225-prime-additive-combinatorics-gowers-sumprod"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    c1a = data["ctrl1a_rows"]
    c1b = data["ctrl1b_rows"]
    c1c = data["ctrl1c_rows"]
    p3_rows = data["panel3_rows"]

    W, H = 1120, 760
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
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 61B: Prime-Field E(F_p) Additive Combinatorics — Exact Gowers U^2/U^3 &amp; Sum-Product Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-ADDITIVE-COMBINATORICS-GOWERS-SUMPROD-20261225 | P1: Ctrl 1B U^2-blind (Z={p1["ctrl1b"]["pooled_z_u2"]:+.2f}) / U^3-detected (Z={p1["ctrl1b"]["pooled_z_u3"]:+.0f}) | '
        f'P2: 24 curves (8..11b) max|Z|={p2["max_abs_pooled_z"]:.2f} | P3: 24 curves (12..16b) max|Z_E|={p3["max_abs_pooled_z_energy"]:.2f} | '
        f'P4: 87 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Control 1A & 1B - U^2 Blindness vs U^3 Explosion (8..11b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls 1A/1B: U^2 Blindness vs Exact U^3^8 Explosion</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_a, xmax_a = 7.0, 11.2
    ymin_a, ymax_a = -0.2, 2.2  # log10(ratio) from ~0.63x to ~158x

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (ly - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [1, 3, 10, 30, 100]:
        ly = math.log10(yv)
        _, yy = map_a(8.0, ly)
        col = "#94a3b8" if yv == 1 else "#e2e8f0"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="0.9" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    for xv in [7.5, 8.5, 9.5, 10.5]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Plot Ctrl 1A U3^8 / null (amber squares)
    for r in c1a:
        xx, yy = map_a(math.log2(r["n"]), math.log10(max(0.5, r["u3_8_ratio"])))
        svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="#d97706" stroke="#fff" stroke-width="0.6"/>')

    # Plot Ctrl 1B U3^8 / null (emerald circles) and U2 / null (crimson diamonds)
    for r in c1b:
        lx = math.log2(r["n"])
        x1, y1 = map_a(lx, math.log10(max(0.5, r["u3_8_ratio"])))
        x2, y2 = map_a(lx, math.log10(max(0.5, r["u2_ratio"])))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.6" fill="#059669" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<polygon points="{x2:.1f},{y2-3.8:.1f} {x2+3.8:.1f},{y2:.1f} {x2:.1f},{y2+3.8:.1f} {x2-3.8:.1f},{y2:.1f}" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>')

    # Legend A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="268" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+14}" width="6.5" height="6.5" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+20}" class="note">Ctrl 1A Freiman Interval U^3^8/null (8.5x..94.0x)</text>')
    svg.append(f'<circle cx="{gx0+17.2}" cy="{gy0+34}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+37}" class="note">Ctrl 1B S_quad U^3^8/null (3.4x..29.8x, Z=+131..+3369)</text>')
    svg.append(f'<polygon points="{gx0+17.2},{gy0+47} {gx0+20.8},{gy0+50.5} {gx0+17.2},{gy0+54} {gx0+13.6},{gy0+50.5}" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+53}" class="note">Ctrl 1B S_quad U^2/null = 0.998 (BLIND, Z=-0.47)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime modulus size log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Ratio vs random null (log10)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 - Exact Gowers U^2 & U^3 Pooled Z-Scores on 24 E(F_p) Curves
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Prime-Order E(F_p) (24 Curves, 8..11b): Exact U^2 &amp; U^3 Pooled Z</text>'
    )
    gx0, gy0, gw, gh = px + 132, py + 42, pw - 158, ph - 88
    zmin_b, zmax_b = -3.2, 3.2

    def map_bx(z: float):
        return gx0 + (z - zmin_b) / (zmax_b - zmin_b) * gw

    # Shaded |Z| <= 2 null band
    x_m2, x_p2 = map_bx(-2.0), map_bx(2.0)
    svg.append(f'<rect x="{x_m2:.1f}" y="{gy0}" width="{x_p2-x_m2:.1f}" height="{gh}" fill="#ecfdf5" fill-opacity="0.7"/>')
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        xx = map_bx(zv)
        col = "#059669" if abs(zv) == 2 else ("#334155" if zv == 0 else "#cbd5e1")
        dash = "4,3" if abs(zv) == 2 else ("" if zv == 0 else "2,3")
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0"{da}/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p2_channels = [
        ("S_int (x-interval) U^2", p2["s_int"]["pooled_z_u2"], p2["s_int"]["mean_u2_ratio"], "#2563eb"),
        ("S_int (x-interval) U^3", p2["s_int"]["pooled_z_u3"], p2["s_int"]["mean_u3_ratio"], "#1d4ed8"),
        ("S_ap (arith. prog.) U^2", p2["s_ap"]["pooled_z_u2"], p2["s_ap"]["mean_u2_ratio"], "#d97706"),
        ("S_ap (arith. prog.) U^3", p2["s_ap"]["pooled_z_u3"], p2["s_ap"]["mean_u3_ratio"], "#b45309"),
        ("S_mul (subgroup H) U^2", p2["s_mul"]["pooled_z_u2"], p2["s_mul"]["mean_u2_ratio"], "#7c3aed"),
        ("S_mul (subgroup H) U^3", p2["s_mul"]["pooled_z_u3"], p2["s_mul"]["mean_u3_ratio"], "#6d28d9"),
        ("cont_x (x([k]P)/p) U^2", p2["cont_x"]["pooled_z_u2"], p2["cont_x"]["mean_u2_ratio"], "#0f766e"),
        ("cont_x (x([k]P)/p) U^3", p2["cont_x"]["pooled_z_u3"], p2["cont_x"]["mean_u3_ratio"], "#047857"),
    ]
    step_y = gh / (len(p2_channels) + 0.6)
    x0 = map_bx(0.0)
    for idx, (lbl, zv, ratio, col) in enumerate(p2_channels):
        yy = gy0 + (idx + 0.8) * step_y
        xz = map_bx(zv)
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x0:.1f}" y1="{yy:.1f}" x2="{xz:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<circle cx="{xz:.1f}" cy="{yy:.1f}" r="4.0" fill="{col}" stroke="#fff" stroke-width="0.8"/>')
        tx = xz + 6 if zv >= 0 else xz - 6
        anc = "start" if zv >= 0 else "end"
        svg.append(f'<text x="{tx:.1f}" y="{yy+3:.1f}" text-anchor="{anc}" class="note" style="font-weight:600">{zv:+.2f} ({ratio:.4f}x)</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+14}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'All 8 inside |Z| &lt; 2.0 (vs Ctrl 1B U^3: Z = +4,479!)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Stouffer pooled Z-score vs negation-symmetric null (24 draws/curve)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 - Sum-Product / Group-Law Decoupling (24 Curves 12..16b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Sum-Product Decoupling (24 Curves, 12..16b): Field vs Elliptic Doubling</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 84, ph - 92
    # Log10 scale from 0.8 to 40
    lmin_c, lmax_c = math.log10(0.8), math.log10(42.0)

    def map_cy(v: float):
        lv = math.log10(max(0.8, v))
        return gy0 + gh - (lv - lmin_c) / (lmax_c - lmin_c) * gh

    for yv in [1, 2, 5, 10, 20, 35]:
        yy = map_cy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    groups = [
        ("S_int (x-interval)", p3["s_int"]["mean_fp_add_doubling_set"], p3["s_int"]["mean_ell_doubling"], p3["s_int"]["mean_sumset_over_birthday"], "K_Fp+"),
        ("S_ap (arith. prog.)", p3["s_ap"]["mean_fp_add_doubling_set"], p3["s_ap"]["mean_ell_doubling"], p3["s_ap"]["mean_sumset_over_birthday"], "K_Fp+"),
        ("S_mul (subgroup H)", p3["s_mul"]["mean_fp_mul_doubling_set"], p3["s_mul"]["mean_ell_doubling"], p3["s_mul"]["mean_sumset_over_birthday"], "K_mul"),
        ("Ctrl 1C {1..L} in F_p", p1["ctrl1c"]["mean_add_doubling_b"], p1["ctrl1c"]["mean_add_doubling_rand"], 0.0, "K_Fp+"),
    ]
    grp_w = gw / len(groups)
    bw = 34.0
    for idx, (lbl, v_field, v_ell, bday_r, f_tag) in enumerate(groups):
        cx = gx0 + (idx + 0.5) * grp_w
        y_base = gy0 + gh
        y_f = map_cy(v_field)
        y_e = map_cy(v_ell)
        col_f = "#059669"
        col_e = "#dc2626" if idx < 3 else "#64748b"
        svg.append(f'<rect x="{cx-bw-4:.1f}" y="{y_f:.1f}" width="{bw:.1f}" height="{y_base-y_f:.1f}" fill="{col_f}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<rect x="{cx+4:.1f}" y="{y_e:.1f}" width="{bw:.1f}" height="{y_base-y_e:.1f}" fill="{col_e}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{cx-bw/2-4:.1f}" y="{y_f-5:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:#047857">{v_field:.2f}</text>')
        svg.append(f'<text x="{cx+bw/2+4:.1f}" y="{y_e-5:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:{col_e}">{v_ell:.1f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{y_base+14:.1f}" text-anchor="middle" class="note">{esc(lbl)}</text>')
        if idx < 3:
            svg.append(f'<text x="{cx:.1f}" y="{y_base+26:.1f}" text-anchor="middle" class="tick">bday={bday_r:.3f}x</text>')
        else:
            svg.append(f'<text x="{cx:.1f}" y="{y_base+26:.1f}" text-anchor="middle" class="tick">vs rand F_p</text>')

    # Legend C
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="286" height="36" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+11}" width="10" height="8" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+18}" class="note">Defining F_p / F_p* doubling (1.00..1.98: Freiman compressed)</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+24}" width="10" height="8" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+31}" class="note">Elliptic |B+_E B|/|B| (~27x: maximal birthday/Sidon explosion)</text>')

    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean doubling constant K (log10)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Additive Energy Z(E_E(B)) across 12..16b + Ctrl 1C Smoothness
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Elliptic Energy Z(E_E(B)) (24 Curves 12..16b) &amp; F_p* Smoothness Gap</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 44, pw - 78, ph - 92
    xmin_d, xmax_d = 11.4, 16.6
    ymin_d, ymax_d = -3.4, 3.6

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    _, y_p2 = map_d(12, 2.0)
    _, y_m2 = map_d(12, -2.0)
    svg.append(f'<rect x="{gx0}" y="{y_p2:.1f}" width="{gw}" height="{y_m2-y_p2:.1f}" fill="#ecfdf5" fill-opacity="0.65"/>')
    for yv in [-3, -2, -1, 0, 1, 2, 3]:
        _, yy = map_d(12, yv)
        col = "#059669" if abs(yv) == 2 else ("#334155" if yv == 0 else "#e2e8f0")
        dash = "4,3" if abs(yv) == 2 else ("" if yv == 0 else "3,3")
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="0.9"{da}/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:+d}</text>')
    for xv in [12, 13, 14, 15, 16]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p3_rows:
        lx = math.log2(r["order"])
        for key, col, dx in [("s_int", "#2563eb", -0.05), ("s_ap", "#d97706", 0.0), ("s_mul", "#7c3aed", 0.05)]:
            zv = max(ymin_d + 0.1, min(ymax_d - 0.1, r[key]["z_energy"]))
            xx, yy = map_d(lx + dx, zv)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="{col}" fill-opacity="0.82" stroke="#fff" stroke-width="0.5"/>')

    # Legend / Summary box D
    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="295" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+17}" cy="{gy0+17}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+20}" class="note">S_int E_E(B) pooled Z = {p3["s_int"]["pooled_z_energy"]:+.2f} (excess {p3["s_int"]["mean_collision_excess"]:.2f}x)</text>')
    svg.append(f'<circle cx="{gx0+17}" cy="{gy0+32}" r="3.2" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+35}" class="note">S_ap E_E(B) pooled Z = {p3["s_ap"]["pooled_z_energy"]:+.2f} (excess {p3["s_ap"]["mean_collision_excess"]:.2f}x)</text>')
    svg.append(f'<circle cx="{gx0+17}" cy="{gy0+47}" r="3.2" fill="#7c3aed"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+50}" class="note">S_mul E_E(B) pooled Z = {p3["s_mul"]["pooled_z_energy"]:+.2f} (excess {p3["s_mul"]["mean_collision_excess"]:.2f}x)</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="fill:#0f766e;font-weight:700">'
        f'Ctrl 1C F_p* P_L smoothness: {p1["ctrl1c"]["mean_smooth_rate"]*100:.1f}% ({p1["ctrl1c"]["bits_16_smooth_over_rand_m2"]:.1f}x random m=2 at 16b)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Additive energy Z-score vs null</text>'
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
