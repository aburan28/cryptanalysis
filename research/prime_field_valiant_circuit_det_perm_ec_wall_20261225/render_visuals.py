#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261226-prime-valiant-circuit-det-perm-ec/results.json.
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
        (repo_root / "benchmarks" / "20261226-prime-valiant-circuit-det-perm-ec" / "results.json").read_text()
    )

    p1 = data["panel1"]
    p2 = data["panel2"]
    p3a = data["panel3a"]
    p3b = data["panel3b"]
    p4 = data["panel4"]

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
        '<text x="22" y="28" class="title">Wave 99D: Valiant Algebraic Circuits (VP vs VNP), Det vs Perm, &amp; Forward-to-Inverse E(F_p) Wall</text>'
    )
    svg.append(
        f'<text x="22" y="45" class="subtitle">'
        f'EXP-PVAL-001 | P1: Det O(n^3) vs Ryser Perm O(n 2^n) (2278x at n=18) | P2: 2400/2400 O(log N) SLP &amp; O(1) Mobius | '
        f'P3A/B: 16/16 full deg/Hankel, 0/112 cold solves | P4: 112/112 W=16 rho (OLS 0.503) | 219 Lean 4 thms [pcc:unverified]</text>'
    )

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

    # -------------------------------------------------------------------------
    # PANEL A: VP vs VNP (Gaussian Det vs Gray-code Ryser Perm over F_p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: VP Det(A) vs VNP Ryser Perm(A) over F_p</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 1.5, 18.8
    ymin, ymax = 0.0, 23.0

    def map_a(x: float, y: float):
        return (
            gx0 + (x - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (y - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 5, 10, 15, 20]:
        _, yy = map_a(2, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [2, 6, 10, 14, 18]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">n={xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    det_pts = [map_a(r["n"], math.log2(max(1.0, r["det_mean_fmul"]))) for r in p1["rows"]]
    perm_pts = [map_a(r["n"], math.log2(max(1.0, r["perm_mean_fmul"]))) for r in p1["rows"]]
    poly_path(det_pts, "#059669", "2.2")
    poly_path(perm_pts, "#dc2626", "2.2")
    for x, y in det_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#059669"/>')
    for x, y in perm_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')

    # Annotate n=14 and n=18 gaps
    x14, y14 = map_a(14, math.log2(p1["rows"][6]["perm_mean_fmul"]))
    svg.append(f'<text x="{x14-6:.1f}" y="{y14-8:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">n=14: 230.5x Gray (1045x direct)</text>')
    x18, y18 = map_a(18, math.log2(p1["rows"][8]["perm_mean_fmul"]))
    svg.append(f'<text x="{x18-6:.1f}" y="{y18+12:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">n=18: 2278.3x fmul</text>')

    # Legend
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="225" height="48" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+20}" x2="{gx0+32}" y2="{gy0+20}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+23}" class="note">Ryser Perm (tail slope {p1["perm_exp_ols_tail_n"]["slope"]:.3f} in n)</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+38}" x2="{gx0+32}" y2="{gy0+38}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+41}" class="note">Gaussian Det (poly deg {p1["det_poly_ols_log_n"]["slope"]:.2f} in n)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Matrix dimension n (70/70 F_2, 9/9 J_n, 9/9 diag exact)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Full-Degree Inverse Interpolation & Full-Rank Hankel Wall (Panel 3A)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 3A: Inverse Degree &amp; Hankel Rank Saturation (16 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 40.0, 250.0
    ymin, ymax = 0.0, 250.0

    def map_b(x: float, y: float):
        return (
            gx0 + (x - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (y - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 50, 100, 150, 200, 250]:
        _, yy = map_b(50, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [50, 100, 150, 200, 250]:
        xx, _ = map_b(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines y = M-1 and y = M/2
    poly_path([map_b(50, 49), map_b(245, 244)], "#2563eb", "1.4", "4,3")
    poly_path([map_b(50, 25), map_b(245, 122.5)], "#7c3aed", "1.4", "4,3")
    poly_path([map_b(50, 2), map_b(245, 2)], "#059669", "1.8")

    for r in p3a["rows"]:
        m = r["m_distinct_x"]
        xd, yd = map_b(m, r["interp_degree"])
        svg.append(f'<circle cx="{xd:.1f}" cy="{yd:.1f}" r="3.4" fill="#2563eb"/>')
        xh, yh = map_b(m, r["hankel_inv_rank"])
        svg.append(f'<rect x="{xh-2.8:.1f}" y="{yh-2.8:.1f}" width="5.6" height="5.6" fill="#7c3aed"/>')
        xc, yc = map_b(m, r["hankel_linear_ctrl_rank"])
        svg.append(f'<circle cx="{xc:.1f}" cy="{yc:.1f}" r="2.6" fill="#059669"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="252" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+19}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+22}" class="note">Inverse deg(P_inv) = M-1 (16/16, R^2=1.0000)</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+33}" width="5.6" height="5.6" fill="#7c3aed"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+39}" class="note">EC Hankel rank = floor(M/2) (16/16 full)</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+54}" r="2.8" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+57}" class="note">Linear F_p^+ control Hankel rank = 2 (16/16)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Distinct x-coordinates M = (N-1)/2 (256/256 div-poly deg=k^2 exact)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold Circuit/Jacobian/Det-Trace Probes ROC-AUC (Panel 3B)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3B: Cold Circuit/Jacobian/Det Probes (28 Curves, 28k Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 114, py + 42, pw - 144, ph - 88
    xmin, xmax = 0.45, 1.02

    def map_cx(v: float) -> float:
        return gx0 + (v - xmin) / (xmax - xmin) * gw

    for xv in [0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        xx = map_cx(xv)
        col = "#94a3b8" if xv == 0.50 else "#e2e8f0"
        dash = "" if xv == 0.50 else ' stroke-dasharray="3,3"'
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0"{dash}/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_items = [("Quad D1 Ctrl", 1.0000, "#059669", "28/28 (100%)")]
    name_map = {
        "jacobian_d1": "Jacobian D1",
        "jacobian_d2": "Jacobian D2",
        "secant_lambda": "Secant lambda",
        "slp_deg2": "SLP deg-2",
        "slp_deg4": "SLP deg-4",
        "slp_deg8": "SLP deg-8",
        "slp_deg16": "SLP deg-16",
        "det2x2_trace": "Det 2x2 trace",
        "det3x3_trace": "Det 3x3 trace",
    }
    for ps in p3b["predictor_summaries"]:
        bar_items.append((
            name_map.get(ps["name"], ps["name"]),
            ps["mean_auc"],
            "#dc2626" if "det" in ps["name"] else ("#2563eb" if "slp" in ps["name"] else "#d97706"),
            f"0/112 (Z={ps['stouffer_z']:+.2f})",
        ))

    gap = gh / len(bar_items)
    bh = gap * 0.62
    x_half = map_cx(0.50)
    for idx, (lbl, auc, col, tag) in enumerate(bar_items):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        x_val = map_cx(auc)
        bx = min(x_half, x_val)
        bw = max(4.0, abs(x_val - x_half))
        svg.append(f'<rect x="{bx:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="2"/>')
        tx = max(x_val, x_half) + 6.0
        if auc > 0.85:
            svg.append(f'<text x="{x_val-6:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="fill:#ffffff;font-weight:700">AUC={auc:.3f} | {tag}</text>')
        else:
            svg.append(f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note">AUC={auc:.4f} | {tag}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Mean MSB(k) ROC-AUC across 28 cold curves (chance = 0.50, 0/112 solves)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: E2E Head-to-Head Scaling: O(1) Mobius vs O(log N) SLP vs O(sqrt N) Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 2 &amp; 4: Forward O(log N) SLP vs O(1) Control vs W=16 Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin, xmax = 11.4, 22.6
    ymin, ymax = 4.0, 16.5

    def map_d(x: float, y: float):
        return (
            gx0 + (x - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (y - ymin) / (ymax - ymin) * gh,
        )

    for yv in [4, 6, 8, 10, 12, 14, 16]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Trend lines
    rho_ols = p4["rho_ops30_ols"]
    poly_path(
        [map_d(11.7, rho_ols["intercept"] + rho_ols["slope"] * 11.7),
         map_d(18.3, rho_ols["intercept"] + rho_ols["slope"] * 18.3)],
        "#dc2626", "2.0", "5,3"
    )
    daa_ols = p2["daa_ols"]
    poly_path(
        [map_d(11.7, daa_ols["intercept"] + daa_ols["slope"] * 11.7),
         map_d(22.3, daa_ols["intercept"] + daa_ols["slope"] * 22.3)],
        "#2563eb", "2.0"
    )
    mont_ols = p2["mont_ols"]
    poly_path(
        [map_d(11.7, mont_ols["intercept"] + mont_ols["slope"] * 11.7),
         map_d(22.3, mont_ols["intercept"] + mont_ols["slope"] * 22.3)],
        "#0891b2", "2.0"
    )
    mob_y = math.log2(35.0)
    poly_path([map_d(11.7, mob_y), map_d(22.3, mob_y)], "#059669", "2.0")

    for r in p4["rows"]:
        xr, yr = map_d(r["log2_order"], math.log2(r["rho_mean_ops30"]))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.0" fill="#dc2626" fill-opacity="0.85"/>')
    for r in p2["rows"]:
        xd, yd = map_d(r["log2_order"], math.log2(r["daa_mean_ops30"]))
        svg.append(f'<circle cx="{xd:.1f}" cy="{yd:.1f}" r="2.6" fill="#2563eb" fill-opacity="0.85"/>')
        xm, ym = map_d(r["log2_order"], math.log2(r["mont_mean_ops30"]))
        svg.append(f'<circle cx="{xm:.1f}" cy="{ym:.1f}" r="2.6" fill="#0891b2" fill-opacity="0.85"/>')

    svg.append(f'<rect x="{gx0+168}" y="{gy0+6}" width="222" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+174}" y1="{gy0+19}" x2="{gx0+192}" y2="{gy0+19}" stroke="#dc2626" stroke-width="2.0" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{gx0+198}" y="{gy0+22}" class="note">W=16 Rho inverse (OLS {rho_ols["slope"]:.3f}, 112/112)</text>')
    svg.append(f'<line x1="{gx0+174}" y1="{gy0+36}" x2="{gx0+192}" y2="{gy0+36}" stroke="#2563eb" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+198}" y="{gy0+39}" class="note">Forward DAA SLP (OLS {daa_ols["slope"]:.3f})</text>')
    svg.append(f'<line x1="{gx0+174}" y1="{gy0+52}" x2="{gx0+192}" y2="{gy0+52}" stroke="#0891b2" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+198}" y="{gy0+55}" class="note">Forward Mont SLP (OLS {mont_ols["slope"]:.3f})</text>')
    svg.append(f'<line x1="{gx0+174}" y1="{gy0+68}" x2="{gx0+192}" y2="{gy0+68}" stroke="#059669" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+198}" y="{gy0+71}" class="note">Mobius O(1) ctrl (OLS 0.000, 0/112 EC)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime subgroup bit-length log2(N) vs log2(ops30)</text>')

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
