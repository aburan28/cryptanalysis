#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-abelian-hsp-shor-qft-decoherence/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-abelian-hsp-shor-qft-decoherence" / "results.json").read_text()
    )

    p1_rows = data["panel1_rows"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3a_curve = data["panel3a_gamma_curve"]
    p3b_rows = data["panel3b_rows"]
    p3c_res = data["panel3c_resource_audit"]
    p3c_ols = data["panel3c_scaling"]
    p4_small = data["panel4_small_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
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
        '<text x="24" y="28" class="title">Wave 88C: Abelian HSP Shor QFT Interference, Phase Decoherence Collapse, &amp; Classical Omega(N^2) Wall on E(F_p)</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        'PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225 | P1/P2: 16/16 exact &amp; pow-2 QFT+CF verified | '
        'P3A: 96/96 dephasing err &lt; 1e-15 | P3B: 28 cold curves 0/28 rec | P4: 176/176 rho | P5: 144 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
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
    # PANEL A: Positive Controls A & B - Single-Shot Recovery Probability (16 curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Quantum Positive Controls: 1-Shot Key Recovery (16 Curves, N in [17,127])</text>')
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 88
    xmin_a, xmax_a = 12.0, 132.0
    ymin_a, ymax_a = 0.35, 1.03

    def map_a(x: float, y: float):
        return (
            gx0 + (x - xmin_a) / (xmax_a - xmin_a) * gw,
            gy0 + gh - (y - ymin_a) / (ymax_a - ymin_a) * gh,
        )

    for yv in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        _, yy = map_a(xmin_a, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for xv in [20, 40, 60, 80, 100, 120]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Dirichlet 8/pi^2 and 4/pi^2 reference lines
    for val, lbl, col in [(p2_sum["dirichlet_8_over_pi2"], "8/pi^2 = 0.811", "#b45309"),
                          (p2_sum["dirichlet_4_over_pi2"], "4/pi^2 = 0.405", "#94a3b8")]:
        _, yy = map_a(xmin_a, val)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.2" stroke-dasharray="4,3"/>')
        svg.append(f'<text x="{gx0+gw-4}" y="{yy-4:.1f}" text-anchor="end" class="note" style="fill:{col}">{lbl}</text>')

    pts_exact = [map_a(r["order"], r["single_shot_recover_prob"]) for r in p1_rows]
    pts_2d = [map_a(r["order"], r["qft_2d_single_shot_prob"]) for r in p2_rows]
    pts_cf = [map_a(r["order"], r["cf_exact_single_shot_prob"]) for r in p2_rows]
    poly_path(pts_exact, "#059669", "2.0")
    poly_path(pts_2d, "#2563eb", "1.7")
    poly_path(pts_cf, "#7c3aed", "1.7")
    for x, y in pts_exact:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#059669" stroke="#fff" stroke-width="0.5"/>')
    for x, y in pts_2d:
        svg.append(f'<rect x="{x-2.6:.1f}" y="{y-2.6:.1f}" width="5.2" height="5.2" fill="#2563eb" stroke="#fff" stroke-width="0.4"/>')
    for x, y in pts_cf:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="#7c3aed" stroke="#fff" stroke-width="0.4"/>')

    # Legend A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+106}" width="252" height="56" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (lbl, col) in enumerate([
        ("Exact QFT_(N x N): (N-1)/N (16/16, off &lt; 1e-32)", "#059669"),
        ("Pow-2 QFT_(2^m x 2^m): mean 0.902 (16/16)", "#2563eb"),
        ("1D QFT_(2^m) + Legendre CF: mean 0.921 (16/16)", "#7c3aed"),
    ]):
        ly = gy0 + 120 + idx * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+27}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+32}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order N</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Single-shot recovery probability</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Phase Decoherence Sweep (gamma in [0, 1], 16 curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Phase Decoherence Collapse: P_dual(gamma) = (1 - gamma) + gamma/N</text>')
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 88

    def map_b(g: float, p: float):
        return gx0 + g * gw, gy0 + gh - p * gh

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        _, yy = map_b(0.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for xv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        xx, _ = map_b(xv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_n17 = [map_b(r["gamma"], r["n17_p_dual"]) for r in p3a_curve]
    pts_mean = [map_b(r["gamma"], r["mean_p_dual_num"]) for r in p3a_curve]
    pts_n127 = [map_b(r["gamma"], r["n127_p_dual"]) for r in p3a_curve]
    poly_path(pts_n17, "#d97706", "2.0", "4,2")
    poly_path(pts_mean, "#2563eb", "2.2")
    poly_path(pts_n127, "#dc2626", "2.2")
    for x, y in pts_n17:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#d97706" stroke="#fff" stroke-width="0.6"/>')
    for x, y in pts_mean:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#2563eb" stroke="#fff" stroke-width="0.6"/>')
    for x, y in pts_n127:
        svg.append(f'<rect x="{x-3.0:.1f}" y="{y-3.0:.1f}" width="6.0" height="6.0" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>')

    # Annotations at gamma=0 and gamma=1
    x0, y0 = map_b(0.0, 1.0)
    x1, y1 = map_b(1.0, 0.007874)
    svg.append(f'<text x="{x0+10:.1f}" y="{y0+14:.1f}" class="note" style="fill:#047857;font-weight:700">gamma=0 (Pure Quantum): P_dual = 1.0000</text>')
    svg.append(f'<text x="{x1-6:.1f}" y="{y1-14:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">gamma=1 (Classical): 1/127 = 0.0079</text>')

    # Legend B
    svg.append(f'<rect x="{gx0+174}" y="{gy0+10}" width="250" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (lbl, col) in enumerate([
        ("N = 17: collapses 1.000 -&gt; 0.0588 (1/17)", "#d97706"),
        ("16-curve mean: 1.000 -&gt; 0.0257 (err &lt; 1e-15)", "#2563eb"),
        ("N = 127: collapses 1.000 -&gt; 0.0079 (1/127)", "#dc2626"),
    ]):
        ly = gy0 + 24 + idx * 15
        svg.append(f'<line x1="{gx0+180}" y1="{ly-3}" x2="{gx0+193}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+198}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Dephasing strength gamma (0 = coherent quantum, 1 = classical mixture)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Dual-line mass P_dual(gamma)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold 28-Curve K-Query Classical QFT Probe (AUC & MI_bc)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. 28 Cold Curves (12b..18b): Collision-Free K-Query Classical QFT Probe</text>')
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 84, ph - 92
    ymin_c, ymax_c = 0.480, 0.520

    def map_cy(v: float):
        return gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh

    # Band [0.493, 0.507]
    by_top = map_cy(0.507)
    by_bot = map_cy(0.493)
    svg.append(f'<rect x="{gx0}" y="{by_top:.1f}" width="{gw}" height="{by_bot-by_top:.1f}" fill="#dcfce7" fill-opacity="0.55"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{by_top+11:.1f}" text-anchor="end" class="note" style="fill:#166534">Preregistered null band [0.493, 0.507]</text>')

    for yv in [0.48, 0.49, 0.50, 0.51, 0.52]:
        yy = map_cy(yv)
        col = "#dc2626" if yv == 0.50 else "#e2e8f0"
        dash = "4,3" if yv == 0.50 else "2,3"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.0" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.3f}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    step_x = gw / len(p3b_rows)
    for idx, r in enumerate(p3b_rows):
        cx = gx0 + (idx + 0.5) * step_x
        auc = r["auc_phase_weighted"]
        mi = r["mi_bc_phase_weighted"]
        se = 1.0 / math.sqrt(12.0 * r["n_pos"])
        yy = map_cy(auc)
        y_lo = map_cy(auc - 1.96 * se)
        y_hi = map_cy(auc + 1.96 * se)
        svg.append(f'<line x1="{cx:.1f}" y1="{y_lo:.1f}" x2="{cx:.1f}" y2="{y_hi:.1f}" stroke="#2563eb" stroke-width="2.2"/>')
        svg.append(f'<line x1="{cx-5:.1f}" y1="{y_lo:.1f}" x2="{cx+5:.1f}" y2="{y_lo:.1f}" stroke="#2563eb" stroke-width="1.5"/>')
        svg.append(f'<line x1="{cx-5:.1f}" y1="{y_hi:.1f}" x2="{cx+5:.1f}" y2="{y_hi:.1f}" stroke="#2563eb" stroke-width="1.5"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{yy:.1f}" r="4.5" fill="#2563eb" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">K={r["k_queries"]}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{y_hi-7:.1f}" text-anchor="middle" class="note" style="font-weight:600">{auc:.4f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{y_lo+13:.1f}" text-anchor="middle" class="note">MI={mi:.1e}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+27}" text-anchor="middle" class="note" style="fill:#b91c1c">0/28 rec</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Classical collision-free oracle queries K (28,672 pos + 28,672 neg / K)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Dual-line vs off-line AUC (95% CI)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Classical QFT Omega(N^2) vs Pollard Rho Omega(sqrt(N)) vs Shor O(n^3 log n)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Resource Wall (n = 12..256b): Classical QFT vs Rho vs Quantum Shor</text>')
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 92
    xmin_d, xmax_d = 0.0, 266.0
    ymin_d, ymax_d = 0.0, 560.0

    def map_d(bits: float, log2_ops: float):
        return (
            gx0 + (bits - xmin_d) / (xmax_d - xmin_d) * gw,
            gy0 + gh - (log2_ops - ymin_d) / (ymax_d - ymin_d) * gh,
        )

    for yv in [0, 100, 200, 300, 400, 500]:
        _, yy = map_d(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [0, 64, 128, 192, 256]:
        xx, _ = map_d(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_sv = [map_d(r["bits"], r["classical_qft_2d_fft_log2_ops"]) for r in p3c_res]
    pts_rho = [map_d(r["bits"], r["classical_rho_log2_ec_ops"]) for r in p3c_res]
    pts_shor = [map_d(r["bits"], r["roetteler_log2_toffoli"]) for r in p3c_res]

    poly_path(pts_sv, "#dc2626", "2.2")
    poly_path(pts_rho, "#059669", "2.2")
    poly_path(pts_shor, "#7c3aed", "2.2", "5,3")
    for x, y in pts_sv:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>')
    for x, y in pts_rho:
        svg.append(f'<rect x="{x-2.8:.1f}" y="{y-2.8:.1f}" width="5.6" height="5.6" fill="#059669" stroke="#fff" stroke-width="0.5"/>')
    for x, y in pts_shor:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#7c3aed" stroke="#fff" stroke-width="0.5"/>')

    # Live small-curve overlay note
    x256_sv, y256_sv = pts_sv[-1]
    x256_rho, y256_rho = pts_rho[-1]
    x256_shor, y256_shor = pts_shor[-1]
    svg.append(f'<text x="{x256_sv-6:.1f}" y="{y256_sv+14:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">2^522 (Classical QFT)</text>')
    svg.append(f'<text x="{x256_rho-6:.1f}" y="{y256_rho-7:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">2^127.8 (Pollard rho)</text>')
    svg.append(f'<text x="{x256_shor-6:.1f}" y="{y256_shor-7:.1f}" text-anchor="end" class="note" style="fill:#6d28d9;font-weight:700">2^36.9 Toffoli (2330 q)</text>')

    # Legend D (top left)
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="62" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (lbl, col) in enumerate([
        (f"Classical QFT sim: 2^(2n) (live OLS {p3c_ols['ols_classical_sim_qft_2d_ops']['slope']:.2f} ops)", "#dc2626"),
        (f"Classical Pollard rho: 2^(n/2) (cold OLS {p3c_ols['ols_cold_rho_ops30']['slope']:.2f})", "#059669"),
        ("Quantum Shor (Roetteler 2017): 448 n^3 log2 n", "#7c3aed"),
    ]):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+27}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+32}" y="{ly}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime-order curve bit-length n = log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Work complexity (log2 ops)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
