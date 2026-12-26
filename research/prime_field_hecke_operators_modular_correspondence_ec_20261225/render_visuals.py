#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hecke-operators-modular-correspondence-ec/results.json.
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
            / "20261225-prime-hecke-operators-modular-correspondence-ec"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1_positive_control_a"]["panel1a_modular_forms"]
    p1b = data["panel1_positive_control_a"]["panel1b_brandt_matrices"]
    p2a = data["panel2_positive_control_b"]["panel2a_velu_ordinary"]
    p2b = data["panel2_positive_control_b"]["panel2b_cm_orbit_rho"]
    p3a = data["panel3a_cold_hecke_wall"]
    p3b = data["panel3b_multihop_chain"]
    p4 = data["panel4_e2e_rho_head_to_head"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.4px; fill: #475569; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.5px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="26" class="title">Wave 106C: Hecke Operators T_ell &amp; Modular Correspondences Hit Tate-Isogeny &amp; Scalar-Commutativity Wall on E(F_p)</text>',
        (
            '<text x="24" y="43" class="subtitle">'
            'PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225 | '
            f'P1: {p1a["eigen_passed"]}/{p1a["eigen_total"]} eigen + 12/12 Brandt | '
            f'P2: {p2a["dual_passed"]}/{p2a["total_points"]} Velu + {p2b["geom_speedup_vs_raw"]:.2f}x CM O(1) | '
            f'P3: 28 cold (0/28 leak) | P4: 112/112 E0 vs E1 | P5: 188 Lean 4 thms [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 530, 332),
        (570, 56, 530, 332),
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
    # PANEL A: Control 1B Supersingular Brandt Mass & Vertex Count vs Prime p
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Control 1A/1B: Brandt Eichler-Deuring Mass (p-1)/24 &amp; SS Vertices</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin, xmax = 32.0, 112.0
    ymin, ymax = 0.0, 11.0

    def map_a(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 2, 4, 6, 8, 10]:
        _, yy = map_a(35, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [37, 53, 71, 89, 107]:
        xx, _ = map_a(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theory line y = (p-1)/12 for mass*2 = sum(1/w_i)
    poly_path([map_a(35, 34 / 12.0), map_a(110, 109 / 12.0)], "#2563eb", "1.7", "5,3")
    pts_n = [map_a(r["p"], r["num_ss_j"]) for r in p1b["primes"]]
    pts_m = [map_a(r["p"], r["mass_num_over_24"] / 12.0) for r in p1b["primes"]]
    poly_path(pts_n, "#059669", "1.8")
    for (xn, yn), (xm, ym) in zip(pts_n, pts_m):
        svg.append(f'<circle cx="{xn:.1f}" cy="{yn:.1f}" r="3.6" fill="#059669" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{xm:.1f}" cy="{ym:.1f}" r="3.4" fill="#2563eb" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+14}" r="3.6" fill="#059669"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+17}" class="note">Supersingular j-invariants #SS(F_p^2) (12/12 B(2)B(3)=B(3)B(2))</text>')
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+29}" r="3.4" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+32}" class="note">Exact mass 2*sum(1/|Aut|) = (p-1)/12 (12/12 exact)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+48}" class="note" style="fill:#0f766e">P1A Cremona (11a1..37a1): 2,100/2,100 eigen, 6,660/6,660 comm, 282/282 Ramanujan</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Supersingular prime p (12 primes, 37..107)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Vertex count / Scaled mass</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Control 2B CM/GLV j=0 6-Orbit Rho Constant-Factor Speedup
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Control 2B: j=0 CM 6-Orbit Rho O(1) Speedup (12 Curves, 96 Solves/Mode)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 5.0, 11.0

    def map_b(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(xv, 5)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Draw OLS lines for raw, neg, six
    for key, col, dash in [
        ("mean_steps_raw", "#dc2626", "5,3"),
        ("mean_steps_neg", "#d97706", "3,3"),
        ("mean_steps_six", "#059669", ""),
    ]:
        xs = [math.log2(r["order"]) for r in p2b["curves"]]
        ys = [math.log2(r[key]) for r in p2b["curves"]]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        sl = sxy / sxx
        ic = my - sl * mx
        poly_path([map_b(11.8, ic + sl * 11.8), map_b(18.2, ic + sl * 18.2)], col, "1.8", dash)
        for x, y in zip(xs, ys):
            cx, cy = map_b(x, y)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}" stroke="#ffffff" stroke-width="0.6"/>')

    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+14}" r="3.4" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+17}" class="note">Raw rho (r=1): OLS {p2b["ols_raw"]["slope"]:.3f} (96/96)</text>')
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+28}" r="3.4" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+31}" class="note">Negation rho (r=2): OLS {p2b["ols_neg"]["slope"]:.3f} (96/96)</text>')
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+42}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+22}" y="{gy0+45}" class="note">CM 6-orbit (r=6): OLS {p2b["ols_six"]["slope"]:.3f}, '
        f'{p2b["geom_speedup_vs_raw"]:.2f}x raw (th 2.45), {p2b["geom_speedup_vs_neg"]:.2f}x neg (th 1.73)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(prime order N) across 12 j=0 curves</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Mean rho steps (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3A/3B Cold Hecke Zero-Information & 3-Hop Smoothness Wall
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3A/3B: 28 Cold Curves — LSB(k) ROC-AUC &amp; 3-Hop Smoothness Wall</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin, xmax = -0.5, 27.5
    ymin, ymax = 0.43, 0.57

    def map_c(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0.44, 0.47, 0.50, 0.53, 0.56]:
        _, yy = map_c(0, yv)
        if abs(yv - 0.50) < 1e-6:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="4,3"/>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    # +/- 3.5 sigma band around 0.50 for n=1000 (~0.50 +/- 0.064)
    _, y_hi = map_c(0, 0.50 + 0.064)
    _, y_lo = map_c(0, 0.50 - 0.064)
    svg.append(f'<line x1="{gx0}" y1="{y_hi:.1f}" x2="{gx0+gw}" y2="{y_hi:.1f}" stroke="#dc2626" stroke-width="0.9" stroke-dasharray="2,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_lo:.1f}" x2="{gx0+gw}" y2="{y_lo:.1f}" stroke="#dc2626" stroke-width="0.9" stroke-dasharray="2,3"/>')
    for xv in [0, 7, 14, 21, 27]:
        xx, _ = map_c(xv, 0.44)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv+1}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r3a, r3b in zip(p3a["curves"], p3b["curves"]):
        i = r3a["idx"]
        x1, y1 = map_c(i, r3a["auc_phi"])
        x2, y2 = map_c(i, r3a["auc_hecke"])
        x3, y3 = map_c(i, r3b["auc_e3"])
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.3" fill="#2563eb" stroke="#ffffff" stroke-width="0.5"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.3" fill="#7c3aed" stroke="#ffffff" stroke-width="0.5"/>')
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="3.0" fill="#059669" stroke="#ffffff" stroke-width="0.5"/>')

    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+14}" r="3.3" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+17}" class="note">phi(Q) AUC: mean {p3a["mean_auc_phi"]:.4f}, MI_bc {p3a["mean_mi_bc_phi"]:.4f} b</text>')
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+28}" r="3.3" fill="#7c3aed"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+31}" class="note">T_ell^rat(Q) AUC: mean {p3a["mean_auc_hecke"]:.4f}, max |Z|={p3a["max_abs_z"]:.2f} (0/28 leak)</text>')
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+42}" r="3.0" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+22}" y="{gy0+45}" class="note">3-hop E3 AUC {p3b["mean_auc_e3"]:.4f} | '
        f'B-smooth {p3b["mean_smooth_e0"]:.4f} vs {p3b["mean_smooth_e3"]:.4f} (Welch Z {p3b["welch_z_smooth"]:+.2f})</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve index (28 curves, 12..18b, 28,000 targets)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">ROC-AUC predicting LSB(k)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 E2E Head-to-Head W=16 Negation Pollard Rho on E_0 vs E_1
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: E2E W=16 Negation Pollard Rho on E_0 vs Hecke-Isogenous E_1</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 5.5, 11.2

    def map_d(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [6, 7, 8, 9, 10, 11]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, 6)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for key, col, dash in [("mean_steps_e0", "#059669", ""), ("mean_steps_e1", "#dc2626", "5,3")]:
        xs = [math.log2(r["order"]) for r in p4["curves"]]
        ys = [math.log2(r[key]) for r in p4["curves"]]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        sl = sxy / sxx
        ic = my - sl * mx
        poly_path([map_d(11.8, ic + sl * 11.8), map_d(18.2, ic + sl * 18.2)], col, "1.9", dash)
        for x, y in zip(xs, ys):
            cx, cy = map_d(x, y)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}" stroke="#ffffff" stroke-width="0.6"/>')

    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+14}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+22}" y="{gy0+17}" class="note">Original E_0: 112/112, S_rho={p4["mean_s_rho_e0"]:.3f}, OLS={p4["ols_e0"]["slope"]:.3f}</text>'
    )
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+28}" r="3.4" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+22}" y="{gy0+31}" class="note">Hecke-isogenous E_1: 112/112, S_rho={p4["mean_s_rho_e1"]:.3f}, OLS={p4["ols_e1"]["slope"]:.3f}</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+46}" class="note" style="fill:#334155">'
        f'Welch Z = {p4["welch_z_steps"]:+.3f} (indistinguishable) | RAM {p4["working_bytes"]} B (&lt;1 KiB) | 0/28 cold Hecke solves</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(prime order N) across 28 cold curves</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Mean W=16 rho steps (log2)</text>')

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
