#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-polymethod-cartier/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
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
        (repo_root / "benchmarks" / "20261225-prime-polymethod-cartier" / "results.json").read_text()
    )

    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    sp_cells = data["splitting_cells"]
    gk_cells = data["guth_katz_cells"]
    p2_rows = data["panel2_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 52B: L(mO) Polynomial-Method Splitting, Guth-Katz Partitioning &amp; Cartier-Manin Audit</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-POLYMETHOD-CARTIER-20261225 | 32+48+16 curves (12..18b), 160/160 forced-interp verified, '
        f'{p2_sum["ap_matches_trace_verified"]}/48 Hasse-Witt &amp; {p2_sum["supersingular_ap_zero_verified"]}/16 SS=0, '
        f'24,576 Cartier pts, 192/192 W=16 rho, 60 Lean 4 theorems [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: L(m O) Complete-Splitting Excess Ratio (log10): Natural vs Planted
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. L(mO) Splitting Ratio vs binom(B,m)/p^m (log10 scale, 32 curves)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 98
    ymin_a, ymax_a = -0.5, 3.6  # 10^-0.5 to 10^3.6 (~4000x)

    def map_a(b: float, logv: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (logv - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for lv, lbl in [(0.0, "1x"), (1.0, "10x"), (2.0, "100x"), (3.0, "1000x")]:
        _, yy = map_a(12, lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for bv in range(12, 19):
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Heuristic 1x line & 100x line
    _, y1x = map_a(12, 0.0)
    _, y100x = map_a(12, 2.0)
    svg.append(f'<line x1="{gx0}" y1="{y1x:.1f}" x2="{gx0+gw}" y2="{y1x:.1f}" stroke="#0f172a" stroke-width="1.1" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y100x:.1f}" x2="{gx0+gw}" y2="{y100x:.1f}" stroke="#dc2626" stroke-width="0.9" stroke-dasharray="5,4"/>')

    m_colors = {3: "#2563eb", 4: "#059669", 5: "#d97706"}

    def poly(pts, color, dash=""):
        dstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.0"{da} points="{dstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{color}"/>')

    for m in [3, 4, 5]:
        pts_pl, pts_nat = [], []
        for bv in range(12, 19):
            sub = [c for c in sp_cells if c["m_deg"] == m and c["bits"] == bv]
            pl_r = statistics.mean(c["planted_excess_ratio"] for c in sub)
            nat_obs = sum(c["n_split_natural"] for c in sub)
            nat_exp = sum(c["expected_p_heuristic"] for c in sub)
            nat_r = max(nat_obs / max(nat_exp, 1e-9), 0.35)
            pts_pl.append(map_a(bv, math.log10(pl_r)))
            pts_nat.append(map_a(bv, math.log10(nat_r)))
        poly(pts_pl, m_colors[m])
        poly(pts_nat, m_colors[m], "4,3")

    # Callout badge for forced interpolation 160/160
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="218" height="42" fill="#eff6ff" stroke="#3b82f6" rx="4"/>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+21}" class="note" style="font-weight:700;fill:#1d4ed8">Forced Interp L((B+1)O): 160/160</text>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+36}" class="note" style="fill:#1e40af">rank=B, ker=1, rem=0, 0 sparse rels</text>')

    # Legend in clean middle white band (between 3x and 40x)
    svg.append(f'<rect x="{gx0+gw-186}" y="{gy0+gh-128}" width="180" height="50" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (m, txt) in enumerate([(3, "m=3 (Z=+1.57, med 183x)"), (4, "m=4 (Z=+0.41, med 282x)"), (5, "m=5 (Z=-1.67, med 377x)")]):
        yy = gy0 + gh - 114 + idx * 14
        svg.append(f'<line x1="{gx0+gw-179}" y1="{yy-3}" x2="{gx0+gw-165}" y2="{yy-3}" stroke="{m_colors[m]}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+gw-160}" y="{yy}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (solid: planted_collinear_bundle; dashed: natural E(F_p))</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Obs / heuristic ratio</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Guth-Katz Incidence Partitioning (d = 2, 3, 4) vs Parabolic Control
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Guth-Katz Incidence Partitioning: E(F_p) vs F_p^2 Parabolic Control</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 98
    ymin_b, ymax_b = -0.3, 4.0  # 0.5x to 10,000x

    def map_b(b: float, logv: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (logv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for lv, lbl in [(0.0, "1x"), (1.0, "10x"), (2.0, "100x"), (3.0, "1000x"), (4.0, "10^4x")]:
        _, yy = map_b(12, lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for bv in range(12, 19):
        xx, _ = map_b(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    _, yb1 = map_b(12, 0.0)
    _, yb10 = map_b(12, 1.0)
    svg.append(f'<line x1="{gx0}" y1="{yb1:.1f}" x2="{gx0+gw}" y2="{yb1:.1f}" stroke="#0f172a" stroke-width="1.1" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{yb10:.1f}" x2="{gx0+gw}" y2="{yb10:.1f}" stroke="#dc2626" stroke-width="0.9" stroke-dasharray="5,4"/>')

    pts_pos, pts_int, pts_rnd = [], [], []
    for bv in range(12, 19):
        sub = [c for c in gk_cells if c["bits"] == bv]
        pos_r = statistics.mean(c["pos_ctrl_excess_ratio"] for c in sub)
        i_obs = sum(c["interval_inc_struct"] + c["interval_inc_rand"] for c in sub)
        i_exp = sum(c["expected_inc_interval"] for c in sub)
        r_obs = sum(c["random_inc_struct"] + c["random_inc_rand"] for c in sub)
        r_exp = sum(c["expected_inc_random"] for c in sub)
        pts_pos.append(map_b(bv, math.log10(max(pos_r, 1.0))))
        pts_int.append(map_b(bv, math.log10(max(i_obs / max(i_exp, 1e-9), 0.55))))
        pts_rnd.append(map_b(bv, math.log10(max(r_obs / max(r_exp, 1e-9), 0.55))))

    poly(pts_pos, "#dc2626")
    poly(pts_int, "#2563eb")
    poly(pts_rnd, "#059669", "4,3")

    # Endpoint annotations
    x_end, y_end = pts_pos[-1]
    svg.append(f'<text x="{x_end-4:.1f}" y="{y_end-8:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">mean 1,352x (min 72.5x)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#dc2626", "F_p^2 parabolic/cubic/quartic (96/96 > 72x)"),
        ("#2563eb", "E(F_p) interval_x cells (pooled |Z| <= 0.93)"),
        ("#059669", "E(F_p) random_x cells (pooled |Z| <= 0.54)"),
    ]):
        yy = gy0 + 20 + idx * 14
        svg.append(f'<line x1="{gx0+15}" y1="{yy-3}" x2="{gx0+31}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+36}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (pooled across algebraic degrees d in {{2, 3, 4}})</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Incidence / random ratio</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cartier-Manin Differential Pullback MI Z-Scores (24,576 points)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cartier-Manin Differential MI Permutation Z-Scores (24,576 pts)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 104
    ymin_c, ymax_c = -3.0, 3.0

    def map_yc(v: float) -> float:
        return gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh

    # Shaded null band [-2.5, +2.5]
    y_hi = map_yc(2.5)
    y_lo = map_yc(-2.5)
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo-y_hi:.1f}" fill="#ecfdf5" fill-opacity="0.7"/>')
    for yv in [-3, -2, -1, 0, 1, 2, 3]:
        yy = map_yc(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:+d}</text>')
    y0c = map_yc(0.0)
    svg.append(f'<line x1="{gx0}" y1="{y0c:.1f}" x2="{gx0+gw}" y2="{y0c:.1f}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_hi:.1f}" x2="{gx0+gw}" y2="{y_hi:.1f}" stroke="#059669" stroke-width="1" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_lo:.1f}" x2="{gx0+gw}" y2="{y_lo:.1f}" stroke="#059669" stroke-width="1" stroke-dasharray="4,3"/>')

    mi_bars = [
        ("Psi LSB", "k mod 2", p2_sum["pooled_psi_lsb_k2_z"], "#2563eb"),
        ("Psi chi2", "k mod 3", p2_sum["pooled_psi_chi2_k3_z"], "#7c3aed"),
        ("Psi q8", "k mod N", p2_sum["pooled_psi_q8_kn_z"], "#0891b2"),
        ("Phi q8", "k mod N", p2_sum["pooled_phi_q8_kn_z"], "#059669"),
        ("Lam q8", "k mod N", p2_sum["pooled_lam_q8_kn_z"], "#d97706"),
    ]
    bw = 42.0
    step_x = gw / len(mi_bars)
    for idx, (l1, l2, zv, col) in enumerate(mi_bars):
        cx = gx0 + (idx + 0.5) * step_x
        yv = map_yc(zv)
        top = min(y0c, yv)
        bh = abs(yv - y0c)
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{top:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        ty = top - 5 if zv >= 0 else top + bh + 12
        svg.append(f'<text x="{cx:.1f}" y="{ty:.1f}" text-anchor="middle" class="note" style="font-weight:700">{zv:+.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">{esc(l2)}</text>')

    # Calibration badges inside Panel C
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-44}" width="212" height="38" fill="#fef3c7" stroke="#f59e0b" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+gh-29}" class="note" style="font-weight:700;fill:#92400e">Planted Parity Control: +5,372 sigma</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+gh-15}" class="note" style="fill:#92400e">48/48 curves &gt; 55.6 sigma (MI=0.184 b)</text>')

    svg.append(f'<rect x="{gx0+gw-198}" y="{gy0+gh-44}" width="192" height="38" fill="#eff6ff" stroke="#3b82f6" rx="4"/>')
    svg.append(f'<text x="{gx0+gw-191}" y="{gy0+gh-29}" class="note" style="font-weight:700;fill:#1d4ed8">Hasse-Witt Exact Identity</text>')
    svg.append(f'<text x="{gx0+gw-191}" y="{gy0+gh-15}" class="note" style="fill:#1e40af">48/48 A_p==t_E, 16/16 SS A_p==0</text>')

    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Pooled MI Z-score</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Deuring Supersingular Distance |t_E|/(2*sqrt(p)) vs Y_3 & S_rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Deuring Supersingular Distance |t_E|/(2*sqrt(p)) vs Y_3 &amp; W=16 Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 100
    ymin_d, ymax_d = 0.0, 4.0

    def map_d(ds: float, val: float):
        xx = gx0 + (ds / 1.05) * gw
        yy = gy0 + gh - (min(val, ymax_d) - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4]:
        _, yy = map_d(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx, _ = map_d(xv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines: Y3 = 1.0 and mean S_rho
    _, yy3_ref = map_d(0, 1.0)
    _, yrho_ref = map_d(0, p2_sum["mean_rho_s"])
    svg.append(f'<line x1="{gx0}" y1="{yy3_ref:.1f}" x2="{gx0+gw}" y2="{yy3_ref:.1f}" stroke="#2563eb" stroke-width="1" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{yrho_ref:.1f}" x2="{gx0+gw}" y2="{yrho_ref:.1f}" stroke="#dc2626" stroke-width="1" stroke-dasharray="4,3"/>')

    for r in p2_rows:
        x1, y1 = map_d(r["deuring_dist"], r["rel3_yield_ratio"])
        x2, y2 = map_d(r["deuring_dist"], r["rho_s_norm"])
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#2563eb" fill-opacity="0.72" stroke="#ffffff" stroke-width="0.5"/>')
        svg.append(f'<rect x="{x2-3.0:.1f}" y="{y2-3.0:.1f}" width="6.0" height="6.0" fill="#dc2626" fill-opacity="0.72" stroke="#ffffff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="42" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+19}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+22}" class="note">3-pt yield Y_3(E): r={p2_sum["corr_deuring_rel3_pearson"]:+.3f}, Z={p2_sum["corr_deuring_rel3_z"]:+.2f} (null)</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+31}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+37}" class="note">W=16 Pollard rho S_rho (192/192): r={p2_sum["corr_deuring_rho_pearson"]:+.3f}, Z={p2_sum["corr_deuring_rho_z"]:+.2f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized Deuring supersingular distance |t_E| / (2*sqrt(p))</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized Y_3 / S_rho</text>')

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
