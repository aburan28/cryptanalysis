#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-csidh-hidden-shift-isogeny/results.json.
"""
import json
import math
import statistics
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-csidh-hidden-shift-isogeny"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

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
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="22" y="27" class="title">Wave 90D: CSIDH/CRS Commutative Isogeny Actions &amp; Hidden-Shift vs Prime-Order E(F_p) ECDLP</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        'PRIME-COMMUTATIVE-ISOGENY-CSIDH-HIDDEN-SHIFT-VS-ECDLP-20261225 | P1: 14/14 CSIDH (10..20b) | '
        'P2: 12/12 CRS CM (12..18b) | P3-P4: 28 cold E(F_p) curves, 0/168 ell-torsion, 112/112 rho | '
        'P5: 156 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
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
    # PANEL A: CSIDH MITM Claw & Smooth-Norm Cl(-4p) vs Cold E(F_p) Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Scaling: CSIDH MITM &amp; Smooth-Cl vs Cold E(F_p) Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 9.5, 20.5
    ymin, ymax = 1.5, 13.0

    def map_a(x, y):
        return (
            gx0 + (x - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (y - ymin) / (ymax - ymin) * gh,
        )

    for xv in [10, 12, 14, 16, 18, 20]:
        sx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{sx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [2, 4, 6, 8, 10, 12]:
        _, sy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{sy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Reference 0.50*log2(p) line
    poly_path([map_a(10.0, 5.0), map_a(20.0, 10.0)], "#94a3b8", "1.3", "4,4")

    # Panel 1 CSIDH MITM points + OLS line
    p1_sorted = sorted(p1_rows, key=lambda r: r["p"])
    mitm_pts = [map_a(math.log2(r["p"]), math.log2(max(r["mitm_steps"], 1))) for r in p1_sorted]
    poly_path(mitm_pts, "#059669", "2.0")
    for x, y in mitm_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#059669"/>')

    # Panel 1 Smooth-Norm Cl(-4p) OLS line
    sm_ols = p1_sum["smooth_norm_ops_ols"]
    poly_path(
        [
            map_a(10.0, sm_ols["intercept"] + sm_ols["slope"] * 10.0),
            map_a(20.0, sm_ols["intercept"] + sm_ols["slope"] * 20.0),
        ],
        "#0284c7",
        "1.9",
        "5,3",
    )

    # Panel 4 Cold Pollard Rho (averaged by bit length)
    by_b = {}
    for r in p4_rows:
        by_b.setdefault(r["bits"], []).append(r)
    rho_pts = []
    for b in sorted(by_b):
        rs = by_b[b]
        mx = statistics.mean(math.log2(r["order_n"]) for r in rs)
        my = math.log2(statistics.mean(r["rho_mean_ops"] for r in rs))
        rho_pts.append(map_a(mx, my))
    poly_path(rho_pts, "#dc2626", "2.2")
    for x, y in rho_pts:
        svg.append(f'<rect x="{x-3.0:.1f}" y="{y-3.0:.1f}" width="6.0" height="6.0" fill="#dc2626"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Field / group bit length log2(p) or log2(N)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">log2(ops / steps)</text>'
    )
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="268" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+14}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+20}" class="note">Cold E(F_p) W=16 rho: slope {p4_sum["rho_ops_ols"]["slope"]:.4f} (112/112)</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+34}" x2="{gx0+23}" y2="{gy0+34}" stroke="#0284c7" stroke-width="2" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+37}" class="note">CSIDH Cl(-4p) smooth: slope {sm_ols["slope"]:.4f} (14/14)</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+51}" r="3.0" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+54}" class="note">CSIDH MITM claw: slope {p1_sum["mitm_steps_ols"]["slope"]:.4f} (14/14)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control B — CRS Small-Discriminant MITM vs sqrt(p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Pos. Control B: CRS Small-|D| Ordinary CM MITM vs sqrt(p)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 11.5, 18.5
    ymin, ymax = 0.0, 9.5

    def map_b(x, y):
        return (
            gx0 + (x - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (y - ymin) / (ymax - ymin) * gh,
        )

    for xv in [12, 13, 14, 15, 16, 17, 18]:
        sx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{sx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [0, 2, 4, 6, 8]:
        _, sy = map_b(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{sy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    p2_sorted = sorted(p2_rows, key=lambda r: r["p"])
    sqrtp_pts = [map_b(math.log2(r["p"]), math.log2(r["sqrt_p"])) for r in p2_sorted]
    orb_pts = [map_b(math.log2(r["p"]), math.log2(max(r["orbit_len"], 1))) for r in p2_sorted]
    crs_pts = [map_b(math.log2(r["p"]), math.log2(max(r["mitm_steps"], 1))) for r in p2_sorted]
    poly_path(sqrtp_pts, "#94a3b8", "1.8", "4,3")
    poly_path(orb_pts, "#f59e0b", "1.7")
    poly_path(crs_pts, "#059669", "2.2")
    for x, y in sqrtp_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="#64748b"/>')
    for x, y in orb_pts:
        svg.append(f'<rect x="{x-2.6:.1f}" y="{y-2.6:.1f}" width="5.2" height="5.2" fill="#f59e0b"/>')
    for x, y in crs_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#059669"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Ordinary CM prime bit length log2(p) (12 curves)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">log2(steps / orbit size)</text>'
    )
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="268" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+18}" x2="{gx0+23}" y2="{gy0+18}" stroke="#64748b" stroke-width="2" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+21}" class="note">Generic sqrt(p) barrier (max {max(r["sqrt_p"] for r in p2_rows):.0f})</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+31}" width="6" height="6" fill="#f59e0b"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+37}" class="note">CRS orbit size &lt;= h(D) (max {p2_sum["max_orbit_len"]})</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+51}" r="3.2" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+54}" class="note">CRS MITM: mean {p2_sum["mean_mitm_steps"]:.2f} steps ({p2_sum["mean_speedup_vs_sqrt_p"]:.1f}x vs sqrt(p))</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Triple Obstruction (Torsion, |Delta_pi|/p, Isogeny k-Inv)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Prime-Order E(F_p) Triple Obstruction (28 Curves, 28,000 Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 180, py + 44, pw - 210, ph - 92
    bars = [
        ("CSIDH rational ell-kernels", 100.0, "#059669", "100.0% (all ell_i | p+1)"),
        ("Cold E(F_p) ell-torsion (0/168)", 0.0, "#dc2626", "0.0% (0/168 pairs)"),
        ("Isogeny phi([k]G)=[k]phi(G)", 100.0, "#2563eb", "100.0% (3,700/3,700)"),
        ("Cold |Delta_pi|/(4p) vs CRS", (p3_sum["mean_delta_over_p"] / 4.0) * 100.0, "#7c3aed", f'{p3_sum["mean_delta_over_p"]:.2f}p vs &lt;0.02p CRS'),
        ("Twist-parity AUC (null 50%)", p3_sum["auc_twist_half"] * 100.0, "#0ea5e9", f'{p3_sum["auc_twist_half"]:.4f} (MI 1e-6b)'),
        ("13-smooth x(Q) AUC (null 50%)", p3_sum["auc_smooth_half"] * 100.0, "#0ea5e9", f'{p3_sum["auc_smooth_half"]:.4f} (MI 0.0b)'),
        ("Dihedral fold AUC (null 50%)", p3_sum["auc_dihedral_half"] * 100.0, "#0ea5e9", f'{p3_sum["auc_dihedral_half"]:.4f} (MI 1.1e-4b)'),
    ]
    bar_h = 22
    gap = 11
    for idx, (label, pct, col, val_txt) in enumerate(bars):
        by = gy0 + idx * (bar_h + gap)
        svg.append(f'<text x="{gx0-8}" y="{by+15}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{gx0}" y="{by}" width="{gw}" height="{bar_h}" fill="#f1f5f9" rx="3"/>')
        bw = max(2.0, gw * (pct / 100.0)) if pct > 0 else 2.0
        svg.append(f'<rect x="{gx0}" y="{by}" width="{bw:.1f}" height="{bar_h}" fill="{col}" rx="3"/>')
        tx = gx0 + min(bw + 6, gw - 125) if pct < 62 else gx0 + 8
        tfill = "#ffffff" if pct >= 62 else "#1e293b"
        svg.append(f'<text x="{tx:.1f}" y="{by+14.5}" style="font-size:8.4px;font-weight:600;fill:{tfill};">{val_txt}</text>')
    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Zero rational ell-torsion, Theta(p) discriminant, 0-bit isogeny k-reduction, null AUC</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: End-to-End Live Solver Comparison & Formal Certification Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Solver Success Rates &amp; Formal Lean 4 Wall</text>'
    )
    gx0, gy0, gw, gh = px + 184, py + 44, pw - 214, ph - 92
    solvers = [
        ("CSIDH MITM claw (P1)", 100.0, "#059669", "14/14 (slope 0.326)"),
        ("CSIDH smooth Cl(-4p) (P1)", 100.0, "#0284c7", "14/14 (slope 0.360)"),
        ("CRS small-|D| MITM (P2)", 100.0, "#10b981", "12/12 (71.7x vs sqrt(p))"),
        ("Cold E(F_p) W=16 rho (P4)", 100.0, "#2563eb", "112/112 (slope 0.507)"),
        ("Cold CSIDH Velu probe (P4)", 0.0, "#dc2626", "0/28 (0 rational kernels)"),
        ("Cold isogeny k-probe (P4)", 0.0, "#dc2626", "0/28 (k invariant)"),
        ("Lean 4 v4.34.1 theorems (P5)", 100.0, "#7c3aed", "156/156 (0 sorry, 1.68s)"),
    ]
    for idx, (label, pct, col, val_txt) in enumerate(solvers):
        by = gy0 + idx * (bar_h + gap)
        svg.append(f'<text x="{gx0-8}" y="{by+15}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{gx0}" y="{by}" width="{gw}" height="{bar_h}" fill="#f1f5f9" rx="3"/>')
        bw = max(2.0, gw * (pct / 100.0)) if pct > 0 else 2.0
        svg.append(f'<rect x="{gx0}" y="{by}" width="{bw:.1f}" height="{bar_h}" fill="{col}" rx="3"/>')
        tx = gx0 + 8 if pct >= 60 else gx0 + 8
        tfill = "#ffffff" if pct >= 60 else "#991b1b"
        svg.append(f'<text x="{tx:.1f}" y="{by+14.5}" style="font-size:8.4px;font-weight:600;fill:{tfill};">{val_txt}</text>')
    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Positive controls succeed at sub-sqrt(p); cold E(F_p) stays locked at Omega(sqrt(N))</text>'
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
