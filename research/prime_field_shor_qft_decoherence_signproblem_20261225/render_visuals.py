#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-shor-qft-decoherence-signproblem/results.json.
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
            / "20261225-prime-shor-qft-decoherence-signproblem"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #1e293b; }
  .leg { font-size: 8.8px; fill: #1e293b; }
  .note { font-size: 8.4px; fill: #334155; }
  .box { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.0; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="24" y="28" class="title">Wave 71A: Shor 2D QFT Statevector ECDLP, Decoherence Cliff, Sign-Problem L1 Explosion &amp; 3-Way Hierarchy</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225 | 12 curves N in [13,199] + 14-curve 8..20b ladder | 112 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    pw, ph = 538, 344
    coords = [(20, 60), (580, 60), (20, 418), (580, 418)]

    # =========================================================================
    # PANEL A: Panel 1 — Shor 2D QFT_N vs Radix-2 QFT_{2^m} Dual-Line Mass
    # =========================================================================
    px, py = coords[0]
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live Statevector Shor 2D QFT Mass (12/12 Exact Recovery)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 98
    x_min, x_max = math.log10(11.0), math.log10(230.0)
    y_min, y_max = 0.0, 1.08

    def ax_a(n_val: float) -> float:
        return gx0 + (math.log10(n_val) - x_min) / (x_max - x_min) * gw

    def ay_a(yv: float) -> float:
        return gy0 + gh - (yv - y_min) / (y_max - y_min) * gh

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ay_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for nv in [13, 23, 41, 67, 101, 157, 199]:
        xx = ax_a(nv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{nv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference 4/pi^2 line
    y_4pi2 = ay_a(4.0 / (math.pi * math.pi))
    svg.append(
        f'<line x1="{gx0}" y1="{y_4pi2:.1f}" x2="{gx0+gw}" y2="{y_4pi2:.1f}" stroke="#94a3b8" stroke-width="1.0" stroke-dasharray="5,3"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_4pi2-4:.1f}" text-anchor="end" class="note">4/pi^2 = 0.405</text>'
    )

    series_a = [
        ("Exact QFT_N dual line (1.000)", "#0f766e", [(r["n"], r["qft_n_dual_line_mass"]) for r in p1_rows]),
        ("QFT_2m +-1 near-ridge (>=0.873)", "#2563eb", [(r["n"], r["qft_2m_near_ridge_pm1_mass"]) for r in p1_rows]),
        ("QFT_2m exact rounded (>=0.815)", "#7c3aed", [(r["n"], r["qft_2m_exact_rounded_ridge_mass"]) for r in p1_rows]),
        ("Classical uniform floor (1/N)", "#dc2626", [(r["n"], 1.0 / r["n"]) for r in p1_rows]),
    ]
    for _, col, pts in series_a:
        poly = " ".join(f"{ax_a(x):.1f},{ay_a(y):.1f}" for x, y in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{poly}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{ax_a(x):.1f}" cy="{ay_a(y):.1f}" r="3.0" fill="{col}"/>')

    # Legend A
    lx, ly = gx0 + 14, gy0 + 82
    svg.append(f'<rect x="{lx}" y="{ly}" width="218" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (lbl, col, _) in enumerate(series_a):
        yy = ly + 15 + idx * 16
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="leg">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Curve Order N (log scale)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Dual-Line Probability Mass</text>'
    )

    # =========================================================================
    # PANEL B: Panel 2A — Global Depolarizing & Per-Qubit Exponential Decoherence
    # =========================================================================
    px, py = coords[1]
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Phase-Decoherence Cliff (N=199, m=8: Linear vs (1-2p)^m)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 98

    def ax_b(xv: float) -> float:
        return gx0 + xv * gw

    def ay_b(yv: float) -> float:
        return gy0 + gh - yv * gh

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = ay_b(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for xv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        xx = ax_b(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    r199 = p2_rows[-1]
    mi0 = r199["depol_sweep"][0]["mutual_info_bits"]
    depol_vis = [(d["gamma"], d["visibility"]) for d in r199["depol_sweep"]]
    depol_mi = [(d["gamma"], d["mutual_info_bits"] / mi0) for d in r199["depol_sweep"]]
    # Plot per-qubit dephasing on x = 2 * p_z in [0, 1] so gamma=1 and p_z=0.5 align at x=1.0!
    pq_live = [(2.0 * d["p_z"], d["coset_visibility"]) for d in r199["per_qubit_sweep"]]
    pq_th = [(2.0 * d["p_z"], d["parity_coherence_theory"]) for d in r199["per_qubit_sweep"]]

    series_b = [
        ("Global depol visibility (1-gamma)", "#0f766e", depol_vis, False),
        ("Global depol MI / MI_0 (0 at 1.0)", "#0284c7", depol_mi, False),
        ("Per-qubit live coset vis (x=2 p_z)", "#dc2626", pq_live, False),
        ("Exact (1-2 p_z)^8 parity decay", "#9333ea", pq_th, True),
    ]
    for _, col, pts, dashed in series_b:
        poly = " ".join(f"{ax_b(x):.1f},{ay_b(y):.1f}" for x, y in pts)
        dash_attr = ' stroke-dasharray="5,3"' if dashed else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0"{dash_attr} points="{poly}"/>')
        if not dashed:
            for x, y in pts:
                svg.append(f'<circle cx="{ax_b(x):.1f}" cy="{ay_b(y):.1f}" r="3.0" fill="{col}"/>')

    lx, ly = gx0 + gw - 232, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="224" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for idx, (lbl, col, _, dashed) in enumerate(series_b):
        yy = ly + 15 + idx * 16
        dash_attr = ' stroke-dasharray="4,2"' if dashed else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"{dash_attr}/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="leg">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized Decoherence Parameter (gamma or 2 p_z; 1.0 = Classical)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Visibility / Normalized MI</text>'
    )

    # =========================================================================
    # PANEL C: Panel 2B — Classical MC Sign-Problem & L^1-Norm Explosion
    # =========================================================================
    px, py = coords[2]
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Classical Sign-Problem L1 Explosion &amp; MC Sample Scaling</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 98
    cx_min, cx_max = math.log10(11.0), math.log10(230.0)
    cy_min, cy_max = math.log10(2.5), math.log10(600.0)

    def ax_c(nv: float) -> float:
        return gx0 + (math.log10(nv) - cx_min) / (cx_max - cx_min) * gw

    def ay_c(yv: float) -> float:
        return gy0 + gh - (math.log10(yv) - cy_min) / (cy_max - cy_min) * gh

    for yv in [3, 10, 30, 100, 300]:
        yy = ay_c(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for nv in [13, 23, 41, 67, 101, 157, 199]:
        xx = ax_c(nv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{nv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    s1_sl = p2_sum["ols_single_bin_mc_mean"]["slope"]
    sb_sl = p2_sum["ols_birthday_mc_mean"]["slope"]
    series_c = [
        (f"Single-bin MC S_req (slope {s1_sl:.2f})", "#dc2626", [(r["n"], r["single_bin_mc_s_req_mean"]) for r in p2_rows]),
        ("2D QFT L1/L2 = N (slope 1.00)", "#ea580c", [(r["n"], r["qft_2d_l1_over_l2"]) for r in p2_rows]),
        (f"Birthday U-stat S_req (slope {sb_sl:.2f})", "#2563eb", [(r["n"], r["birthday_mc_s_req_mean"]) for r in p2_rows]),
        ("1D QFT L1/L2 = sqrt(N) (0.50)", "#0f766e", [(r["n"], r["qft_1d_l1_over_l2"]) for r in p2_rows]),
    ]
    for _, col, pts in series_c:
        poly = " ".join(f"{ax_c(x):.1f},{ay_c(y):.1f}" for x, y in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{poly}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{ax_c(x):.1f}" cy="{ay_c(y):.1f}" r="2.9" fill="{col}"/>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="234" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for idx, (lbl, col, _) in enumerate(series_c):
        yy = ly + 15 + idx * 16
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="leg">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Curve Order N (log scale)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Classical Samples / L1/L2 Ratio (log)</text>'
    )

    # =========================================================================
    # PANEL D: Panel 3 — 3-Way Hierarchy (Shor O(1) vs Grover vs Pollard Rho)
    # =========================================================================
    px, py = coords[3]
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 3-Way Hierarchy: Shor O(1) vs Grover vs Pollard Rho (26 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 98
    dx_min, dx_max = math.log10(10.0), math.log10(1.5e6)
    dy_min, dy_max = math.log10(0.8), math.log10(3500.0)

    def ax_d(nv: float) -> float:
        return gx0 + (math.log10(nv) - dx_min) / (dx_max - dx_min) * gw

    def ay_d(yv: float) -> float:
        return gy0 + gh - (math.log10(yv) - dy_min) / (dy_max - dy_min) * gh

    for yv in [1, 3, 10, 30, 100, 300, 1000, 3000]:
        yy = ay_d(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for nv, nlbl in [(10, "10"), (100, "10^2"), (1000, "10^3"), (10000, "10^4"), (100000, "10^5"), (1000000, "10^6")]:
        xx = ax_d(nv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{nlbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    sorted_p3 = sorted(p3_rows, key=lambda r: r["n"])
    sh_sl = p3_sum["combined_ols_shor"]["slope"]
    gr_sl = p3_sum["combined_ols_grover"]["slope"]
    rh_sl = p3_sum["combined_ols_rho"]["slope"]
    ratio_m = p3_sum["ladder_mean_rho_over_grover"]

    series_d = [
        (f"W=16 Pollard Rho (slope {rh_sl:.3f}, {ratio_m:.2f}x Grover)", "#dc2626", [(r["n"], r["rho_mean_steps"]) for r in sorted_p3]),
        (f"Grover (pi/4)sqrt(N) (slope {gr_sl:.3f})", "#2563eb", [(r["n"], r["grover_expected_queries"]) for r in sorted_p3]),
        (f"Shor 2D QFT O(1) (slope {sh_sl:.4f})", "#0f766e", [(r["n"], r["shor_expected_queries"]) for r in sorted_p3]),
    ]
    for _, col, pts in series_d:
        poly = " ".join(f"{ax_d(x):.1f},{ay_d(y):.1f}" for x, y in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1" points="{poly}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{ax_d(x):.1f}" cy="{ay_d(y):.1f}" r="2.6" fill="{col}"/>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for idx, (lbl, col, _) in enumerate(series_d):
        yy = ly + 15 + idx * 17
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="leg">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Curve Order N (log scale, 4..20b)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Expected Oracle Queries / Steps (log)</text>'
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
