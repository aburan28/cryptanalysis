#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-lwe-kannan-hnp-vs-cold-ec/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-lwe-kannan-hnp-vs-cold-ec" / "results.json").read_text()
    )

    p1s = data["panel1_summary"]
    p1_rows = data["panel1_low_noise_rows"]
    p1_phase = data["panel1_phase_cells"]
    p2s = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3s = data["panel3_summary"]
    p3_rows = data["panel3_rows"]
    p3c = data["panel3c_gap_calibration"]
    p4s = data["panel4_summary"]
    p4_rho = data["panel4_cold_rho_by_bits"]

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
        '<text x="22" y="28" class="title">Wave 93C: Kannan-LLL &amp; Babai CVP on Small-Error LWE &amp; Biased ECDSA HNP vs Cold E(F_p)</text>'
    )
    svg.append(
        f'<text x="22" y="45" class="subtitle">'
        f'PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225 | P1 LWE: {p1s["low_noise_verified"]}/{p1s["total_primes"]} | '
        f'P2 Biased HNP: {p2s["biased_recovered"]}/{p2s["total_curves"]} ({p2s["speedup_22b_ec_ops"]:.1f}x rho EC ops) vs Unb {p2s["unbiased_recovered"]}/{p2s["total_curves"]} | '
        f'P3 Cold: {p3s["total_solved_3b"]}/{p3s["total_trials_3b"]} | P5: 158 Lean 4 thms [pcc:unverified]</text>'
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
    # PANEL A: LWE Gaussian-Heuristic Phase Transition Cliff (240 Trials)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1: LWE Phase-Transition Cliff Across ||e||_2 / GH(L) = 1.0</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 0.0, 2.35
    ymin, ymax = -0.04, 1.08

    def map_a(xval: float, yval: float):
        xx = gx0 + (xval - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (yval - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_a(0.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(yv*100)}%</text>')
    for xv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        xx, _ = map_a(xv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')

    # GH = 1.0 vertical threshold
    x_gh, _ = map_a(1.0, 0.0)
    svg.append(f'<line x1="{x_gh:.1f}" y1="{gy0}" x2="{x_gh:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{x_gh+4:.1f}" y="{gy0+14}" class="note" style="fill:#dc2626;font-weight:700">GH(L) = 1.0 cliff</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_k = [map_a(c["mean_err_over_gh"], c["recovered_kannan"] / c["trials"]) for c in p1_phase]
    pts_b = [map_a(c["mean_err_over_gh"], c["recovered_babai"] / c["trials"]) for c in p1_phase]
    poly_path(pts_k, "#2563eb", "2.2")
    poly_path(pts_b, "#0d9488", "1.9", "5,3")
    for x, y in pts_k:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#2563eb"/>')
    for x, y in pts_b:
        svg.append(f'<rect x="{x-2.8:.1f}" y="{y-2.8:.1f}" width="5.6" height="5.6" fill="#0d9488"/>')

    svg.append(f'<line x1="{gx0+14}" y1="{gy0+gh-36}" x2="{gx0+34}" y2="{gy0+gh-36}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+gh-33}" class="note">Kannan-LLL SVP (100% -&gt; 0%)</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+gh-20}" x2="{gx0+34}" y2="{gy0+gh-20}" stroke="#0d9488" stroke-width="1.9" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+gh-17}" class="note">Babai Nearest-Plane CVP</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Measured Error Ratio ||e||_2 / GH(L_q(A)) (240 LWE Trials, n=4, m=8)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Scaling Laws — O(1) LWE/HNP Controls vs O(sqrt(N)) Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panels 1, 2 &amp; 4: Live Scaling (O(1) LWE/HNP vs O(sqrt(N)) Rho)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_b, xmax_b = 11.4, 22.6
    ymin_b, ymax_b = 4.0, 13.5

    def map_b(xval: float, yval: float):
        xx = gx0 + (xval - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (yval - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group means by bit size
    def avg_by_bits(rows, bkey, vfn):
        buckets = {}
        for r in rows:
            buckets.setdefault(r[bkey], []).append(vfn(r))
        return [(b, sum(vs) / len(vs)) for b, vs in sorted(buckets.items())]

    lwe_pts = [map_b(b, math.log2(v)) for b, v in avg_by_bits(p1_rows, "bits", lambda r: r["total_lll_ops"])]
    hnp_pts = [map_b(b, math.log2(v)) for b, v in avg_by_bits(p2_rows, "bits", lambda r: r["biased_total_ops"])]
    hnp_ec_pts = [map_b(b, math.log2(v)) for b, v in avg_by_bits(p2_rows, "bits", lambda r: max(1, r["biased_ec_ops"]))]
    rho2_pts = [map_b(b, math.log2(v)) for b, v in avg_by_bits(p2_rows, "bits", lambda r: r["rho_mean_ec_ops"])]
    rho4_pts = [map_b(r["bits"], math.log2(r["mean_ec_ops"])) for r in p4_rho]

    poly_path(rho2_pts, "#dc2626", "2.2")
    poly_path(rho4_pts, "#ea580c", "1.9", "4,3")
    poly_path(lwe_pts, "#2563eb", "2.0")
    poly_path(hnp_pts, "#16a34a", "2.0")
    poly_path(hnp_ec_pts, "#059669", "1.7", "2,2")

    for pts, col in [(rho2_pts, "#dc2626"), (rho4_pts, "#ea580c"), (lwe_pts, "#2563eb"), (hnp_pts, "#16a34a")]:
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.1" fill="{col}"/>')

    leg_x, leg_y = gx0 + 10, gy0 + 14
    legend = [
        ("#dc2626", f'W=16 Pollard Rho 14..22b (OLS {p2s["rho_ops_ols_slope"]:.3f})'),
        ("#ea580c", f'Cold W=16 Rho 12..18b (OLS {p4s["cold_rho_ols_slope"]:.3f}, S={p4s["cold_rho_mean_s"]:.2f})'),
        ("#2563eb", f'LWE Kannan-LLL 12..22b (OLS {p1s["ols_ops_slope"]:.3f})'),
        ("#16a34a", f'Biased HNP Total Ops (OLS {p2s["biased_ops_ols_slope"]:.3f})'),
        ("#059669", f'Biased HNP EC Ops ({p2s["speedup_22b_ec_ops"]:.1f}x faster at 22b)'),
    ]
    for idx, (col, txt) in enumerate(legend):
        yy = leg_y + idx * 14
        svg.append(f'<rect x="{leg_x}" y="{yy-7}" width="12" height="4" fill="{col}"/>')
        svg.append(f'<text x="{leg_x+18}" y="{yy}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime / Group Bit Size (log2 ops scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Coordinate Residual vs Uniform Noise & GH Ceiling
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3A: Cold E(F_p) Residual Norm vs GH(L) (28,000 Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_c, xmax_c = 11.4, 18.6
    ymin_c, ymax_c = 0.0, 10.2

    def map_c(xval: float, yval: float):
        xx = gx0 + (xval - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (yval - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8, 10]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    for xv in [12, 14, 16, 18]:
        xx, _ = map_c(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    _, y_one = map_c(12, 1.0)
    svg.append(f'<line x1="{gx0}" y1="{y_one:.1f}" x2="{gx0+gw}" y2="{y_one:.1f}" stroke="#16a34a" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_one-4:.1f}" text-anchor="end" class="note" style="fill:#15803d;font-weight:700">GH(L) = 1.0 (solvable below)</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    e1_pts = [map_c(b, v) for b, v in avg_by_bits(p3_rows, "bits", lambda r: r["enc1"]["mean_err_over_gh"])]
    e2_pts = [map_c(b, v) for b, v in avg_by_bits(p3_rows, "bits", lambda r: r["enc2"]["mean_err_over_gh"])]
    e3_pts = [map_c(b, v) for b, v in avg_by_bits(p3_rows, "bits", lambda r: r["enc3"]["mean_err_over_gh"])]
    v1_pts = [map_c(b, v) for b, v in avg_by_bits(p3_rows, "bits", lambda r: r["mean_v1_over_gh_3b"])]

    poly_path(e1_pts, "#dc2626", "2.1")
    poly_path(e2_pts, "#7c3aed", "2.0", "5,2")
    poly_path(e3_pts, "#d97706", "1.9", "2,2")
    poly_path(v1_pts, "#475569", "1.8", "6,3")
    for pts, col in [(e1_pts, "#dc2626"), (e2_pts, "#7c3aed"), (e3_pts, "#d97706"), (v1_pts, "#475569")]:
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    cleg = [
        ("#dc2626", f'Enc1 x([k+i]G)-a_i*k: R_unif={p3s["enc1_overall"]["mean_r_unif"]:.3f}, >GH 99.996%'),
        ("#7c3aed", f'Enc2 x([i]Q)-i*x(Q): R_unif={p3s["enc2_overall"]["mean_r_unif"]:.3f}, AUC={p3s["enc2_overall"]["auc"]:.3f}'),
        ("#d97706", f'Enc3 x(Q)+x([i]G)-x(Q+[i]G): R_unif={p3s["enc3_overall"]["mean_r_unif"]:.3f}, MI={p3s["enc3_overall"]["mi_bc_bits"]:.4f}b'),
        ("#475569", f'Cold Kannan LLL ||v_1||/GH = {p3s["mean_v1_over_gh_3b"]:.3f} (0/280 solved)'),
    ]
    for idx, (col, txt) in enumerate(cleg):
        yy = gy0 + 14 + idx * 14
        svg.append(f'<rect x="{gx0+10}" y="{yy-7}" width="12" height="4" fill="{col}"/>')
        svg.append(f'<text x="{gx0+28}" y="{yy}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold E(F_p) Bit Size (||e||_2 / GH(L) grows as M^(1/6))</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3C Unique-SVP Gap Collapse Calibration (Log Scale)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3C: Unique-SVP Gap Collapse (GH / ||target|| vs Solves)</text>'
    )
    gx0, gy0, gw, gh = px + 146, py + 46, pw - 178, ph - 98
    min_log, max_log = math.log10(0.05), math.log10(30.0)

    def map_d_x(val: float) -> float:
        lv = math.log10(max(0.05, min(30.0, val)))
        return gx0 + (lv - min_log) / (max_log - min_log) * gw

    for xv in [0.1, 0.3, 1.0, 3.0, 10.0, 20.0]:
        xx = map_d_x(xv)
        col = "#dc2626" if xv == 1.0 else "#e2e8f0"
        sw = "1.4" if xv == 1.0 else "0.8"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="{sw}" stroke-dasharray="3,3"/>')
        lbl_x = f"{xv:.1f}x" if xv < 1.0 else f"{int(xv)}x"
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl_x}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_meta = [
        ("lwe_low_noise", "LWE Low-Noise", "#2563eb", "24/24 (100%)"),
        ("ecdsa_biased_hnp", "Biased ECDSA HNP", "#16a34a", "24/24 (100%)"),
        ("cold_ec_coord_lattice", "Cold E(F_p) Coords", "#dc2626", "0/280 (0%)"),
        ("ecdsa_unbiased_hnp", "Unbiased ECDSA HNP", "#991b1b", "0/24 (0%)"),
    ]
    by_reg = {row["regime"]: row for row in p3c}
    gap_y = gh / len(bar_meta)
    bh = 28.0
    x_zero = map_d_x(0.05)

    for idx, (key, label, col, badge) in enumerate(bar_meta):
        row = by_reg[key]
        val = row["gh_over_err"]
        yy = gy0 + idx * gap_y + (gap_y - bh) / 2.0
        x_end = map_d_x(val)
        bw = max(6.0, x_end - x_zero)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(label)}</text>')
        svg.append(f'<rect x="{x_zero:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(
            f'<text x="{x_zero+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700">{val:.2f}x | {badge}</text>'
        )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Kannan Gap GH(L) / ||target||_2 (log scale; &gt;1x required for uSVP)</text>')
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
