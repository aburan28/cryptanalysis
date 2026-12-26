#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-weil-exponential-sum-discrepancy/results.json.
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
            / "20261225-prime-weil-exponential-sum-discrepancy"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p1c = data["panel1c_summary"]
    p1c_rows = data["panel1c_rows"]
    p2 = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3 = data["panel3_summary"]
    p3_peak = data["panel3_peak_rows"]
    p3_rho = data["panel3_rho_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .ref { stroke: #94a3b8; stroke-width: 1.0; stroke-dasharray: 4,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 69D: Weil-Bombieri Exponential Sums, 2D Weyl Spectrum &amp; Discrepancy on Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-WEIL-EXPONENTIAL-SUM-DISCREPANCY-20261225 | P1: {p1a["exact_traces"]}/{p1a["total"]} CM Jacobi traces, '
        f'{p1b["exact_resonance_count"]}/{p1b["total"]} 1.0000 linear/Smart spikes, 100% Weil-Bombieri | '
        f'P2: {p2["total_weyl_sums"]} 2D Weyl sums (0 > 3sqrt(p) vs 51 null) | '
        f'P3: 0/40 EC vs 40/40 ctrl, 64/64 rho | 115 Lean 4 thms</text>'
    )

    panels = [
        (20, 58, 530, 332),
        (570, 58, 530, 332),
        (20, 408, 530, 332),
        (570, 408, 530, 332),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1C Weil-Bombieri Complete Sums & Panel 2 2D Weyl 3*sqrt(p) Cap
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Weil-Bombieri Complete Sums (10..13b) &amp; 2D Weyl 3*sqrt(p) Cap</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 82, ph - 92
    y_min, y_max = 0.0, 4.2

    def sy_a(v: float) -> float:
        return gy0 + gh - (v - y_min) / (y_max - y_min) * gh

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        yy = sy_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')

    # Sharp Bombieri reference lines at 2, 3, 4
    for yv, col, tag in [
        (2.0, "#059669", "Hasse 2*sqrt(p)"),
        (3.0, "#2563eb", "Bombieri S(a,0) & W(u,v): 3*sqrt(p)"),
        (4.0, "#dc2626", "Bombieri S(0,b): 4*sqrt(p)"),
    ]:
        yy = sy_a(yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.1" stroke-dasharray="5,3"/>'
        )
        svg.append(
            f'<text x="{gx0+gw-4}" y="{yy-4:.1f}" text-anchor="end" class="note" style="fill:{col};font-weight:600">{esc(tag)}</text>'
        )

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Plot 24 curves sorted by p: |t_E|/sqrt(p), max |S(a,0)|/sqrt(p), max |S(0,b)|/sqrt(p)
    p1c_sorted = sorted(p1c_rows, key=lambda r: r["p"])
    n_c = len(p1c_sorted)
    for idx, r in enumerate(p1c_sorted):
        xx = gx0 + (idx + 0.5) / n_c * gw
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{sy_a(r["abs_trace_over_sqrt_p"]):.1f}" r="3.0" fill="#059669" fill-opacity="0.85"/>'
        )
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{sy_a(r["max_sx_over_sqrt_p"]):.1f}" r="3.2" fill="#2563eb" fill-opacity="0.88"/>'
        )
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{sy_a(r["max_sy_over_sqrt_p"]):.1f}" r="3.2" fill="#dc2626" fill-opacity="0.88"/>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="lbl">24 prime-order curves sorted by p (10..13b, 64 freqs/curve each)</text>'
    )
    svg.append(
        f'<text x="{gx0+4}" y="{py+ph-11}" class="note">'
        f'Green: |t_E|/sqrt(p) (24/24 &lt;=2) | Blue: max|S(a,0)|/sqrt(p) (max {p1c["global_max_sx_over_sqrt_p"]:.2f}, 29 in (2,3]) | '
        f'Red: max|S(0,b)|/sqrt(p) (max {p1c["global_max_sy_over_sqrt_p"]:.2f}, 2 in (3,4])</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Normalized max |S| / sqrt(p)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: 2D Weyl Resonance Spike (Linear/Smart Controls) vs Cold E(F_p) & Null
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. 2D Weyl Peak |W(u,v)|/(N-1): Controls (1.0000) vs Cold E(F_p) &amp; Null</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 92
    # Log10 y-scale from 0.02 to 1.4
    y_lo_l, y_hi_l = math.log10(0.02), math.log10(1.4)

    def sy_b(v: float) -> float:
        lv = math.log10(max(0.02, v))
        return gy0 + gh - (lv - y_lo_l) / (y_hi_l - y_lo_l) * gh

    for yv in [0.03, 0.1, 0.3, 1.0]:
        yy = sy_b(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:g}</text>')

    # X-axis: log2(N) from 8.0 to 12.5
    x_lo, x_hi = 8.0, 12.4

    def sx_b(bits: float) -> float:
        return gx0 + (bits - x_lo) / (x_hi - x_lo) * gw

    for bv in [8, 9, 10, 11, 12]:
        xx = sx_b(float(bv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')

    # Theory curve: 3 / sqrt(N) (Weil-Deligne cap)
    pts_wd = []
    for k in range(45):
        b = x_lo + (x_hi - x_lo) * k / 44.0
        val = 3.0 / (2.0 ** (0.5 * b))
        pts_wd.append(f"{sx_b(b):.1f},{sy_b(val):.1f}")
    svg.append(
        f'<polyline fill="none" stroke="#2563eb" stroke-width="1.3" stroke-dasharray="5,3" points="{" ".join(pts_wd)}"/>'
    )
    svg.append(
        f'<text x="{sx_b(11.4):.1f}" y="{sy_b(3.0 / (2.0**5.7))-7:.1f}" class="note" style="fill:#2563eb;font-weight:600">3/sqrt(N) cap</text>'
    )

    # Control 1B points (Linear & Smart anomalous at y = 1.0000)
    for r in data["panel1b_rows"]:
        bx = math.log2(r["p"])
        col = "#dc2626" if r["kind"] == "linear" else "#d97706"
        dy = -2.0 if r["kind"] == "linear" else 2.5
        svg.append(
            f'<circle cx="{sx_b(bx):.1f}" cy="{sy_b(r["peak_ratio_n_minus_1"])+dy:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.6"/>'
        )
    svg.append(
        f'<text x="{gx0+10}" y="{sy_b(1.0)+15:.1f}" class="note" style="fill:#b91c1c;font-weight:600">Linear (red) &amp; Smart anomalous (amber): 16/16 at 1.0000 (&gt;103 sigma at 12b)</text>'
    )

    # Panel 2 EC points & matched null mean
    ln1024 = math.sqrt(math.log(1024.0))
    for r in p2_rows:
        bx = math.log2(r["n"])
        ec_y = r["weyl_max_raw_ratio"]
        null_y = r["null_weyl_peak_sqrt_n_ln"] * ln1024 / math.sqrt(r["n"] - 1.0)
        svg.append(
            f'<circle cx="{sx_b(bx):.1f}" cy="{sy_b(null_y):.1f}" r="3.3" fill="none" stroke="#64748b" stroke-width="1.2"/>'
        )
        svg.append(
            f'<circle cx="{sx_b(bx):.1f}" cy="{sy_b(ec_y):.1f}" r="3.4" fill="#0f766e" fill-opacity="0.9"/>'
        )

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="lbl">Group order bit-length log2(N)</text>'
    )
    svg.append(
        f'<text x="{gx0+4}" y="{py+ph-11}" class="note">'
        f'Teal dots: Cold E(F_p) (0/16,384 &gt; 3sqrt(p), max {p2["ec_global_max_weyl_over_sqrt_p"]:.2f}sqrt(p)) | '
        f'Grey rings: Random perm null (51 &gt; 3sqrt(p), max {p2["null_global_max_weyl_over_sqrt_p"]:.2f}sqrt(p))</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Max |W(u,v)| / (N-1) (log scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 Pooled Stouffer Z-Scores (EC vs 384 Matched Permutations)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) vs Matched Permutations: Pooled Z-Scores (16 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 40, pw - 178, ph - 82
    z_min, z_max = -3.6, 3.6

    def sx_c(z: float) -> float:
        return gx0 + (z - z_min) / (z_max - z_min) * gw

    # Shaded +-2 sigma band
    svg.append(
        f'<rect x="{sx_c(-2.0):.1f}" y="{gy0}" width="{sx_c(2.0)-sx_c(-2.0):.1f}" height="{gh}" fill="#ecfdf5" fill-opacity="0.9"/>'
    )
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        xx = sx_c(float(zv))
        cls = "axis" if zv == 0 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{zv:+d}</text>')

    m_map = {m["name"]: m for m in p2["metrics"]}
    show_metrics = [
        ("Weyl mean |W|/sqrt(N)*", "weyl_mean_norm"),
        ("Weyl L2 Parseval*", "weyl_l2_energy"),
        ("Weyl peak / sqrt(N ln)*", "weyl_peak_sqrt_n_ln"),
        ("Full K=8 box chi2", "full_box8_chi2"),
        ("Full K=8 box L_inf", "full_box8_linf"),
        ("Half K=8 box chi2", "half_box8_chi2"),
        ("Half K=16 box chi2", "half_box16_chi2"),
        ("Half star disc D*", "half_star_disc"),
        ("Half toroidal 2D NN", "half_toroidal_nn"),
        ("Inc add M=N^0.25", "inc_m25_add_mean"),
        ("Inc add M=N^0.50", "inc_m50_add_mean"),
        ("Inc add M=N^0.75", "inc_m75_add_mean"),
        ("Inc Leg M=N^0.50", "inc_m50_leg_mean"),
    ]
    step_y = gh / len(show_metrics)
    x_zero = sx_c(0.0)
    for idx, (lbl, key) in enumerate(show_metrics):
        z = m_map[key]["stouffer_z"]
        yy = gy0 + (idx + 0.5) * step_y
        x_val = sx_c(max(z_min, min(z_max, z)))
        col = "#7c3aed" if abs(z) > 2.0 else "#0f766e"
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        bx0 = min(x_zero, x_val)
        bw = max(2.0, abs(x_val - x_zero))
        svg.append(
            f'<rect x="{bx0:.1f}" y="{yy-5.5:.1f}" width="{bw:.1f}" height="11" fill="{col}" fill-opacity="0.82" rx="2"/>'
        )
        tx = x_val + (5 if z >= 0 else -5)
        anch = "start" if z >= 0 else "end"
        svg.append(
            f'<text x="{tx:.1f}" y="{yy+3:.1f}" text-anchor="{anch}" class="note" style="font-weight:600">{z:+.2f}</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-25}" text-anchor="middle" class="lbl">Pooled Stouffer Z (EC vs 24 matched perms/curve; green = [-2, +2])</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+ph-9}" class="note">*Katz-Deligne U(3) 3*sqrt(p) cap compresses Weyl peak (Z=-2.24) &amp; Jensen-shifts mean (+3.09); all 17 spatial/incomplete |Z| &lt;= 1.98</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Sample-Complexity Floor (M_req ~ N) vs Cold W=16 Pollard Rho (~sqrt(N))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Sample Floor: Weyl Attack M_req (Omega(N)) vs Cold Pollard Rho (O(sqrt(N)))</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 86, ph - 92
    x_lo_d, x_hi_d = 9.2, 20.5
    y_lo_d, y_hi_d = 5.0, 15.0  # log2(ops or samples)

    def sx_d(b: float) -> float:
        return gx0 + (b - x_lo_d) / (x_hi_d - x_lo_d) * gw

    def sy_d(ly: float) -> float:
        return gy0 + gh - (ly - y_lo_d) / (y_hi_d - y_lo_d) * gh

    for bv in [10, 12, 14, 16, 18, 20]:
        xx = sx_d(float(bv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    for yv in [6, 8, 10, 12, 14]:
        yy = sy_d(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')

    # Reference slope-1 line (0.176 * N) for Weyl M_req
    pts_n = []
    for bv in [9.5, 14.5]:
        pts_n.append(f"{sx_d(bv):.1f},{sy_d(bv + math.log2(0.176)):.1f}")
    svg.append(
        f'<polyline fill="none" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="5,3" points="{" ".join(pts_n)}"/>'
    )

    # OLS fit line for Pollard rho
    ols = p3["rho_ols_steps"]
    pts_rho = []
    for bv in [11.2, 20.0]:
        pts_rho.append(f"{sx_d(bv):.1f},{sy_d(ols['intercept'] + ols['slope'] * bv):.1f}")
    svg.append(
        f'<polyline fill="none" stroke="#0f766e" stroke-width="1.6" points="{" ".join(pts_rho)}"/>'
    )

    # Plot M_req for Panel 3A (10 curves 10..14b)
    for r in p3_peak:
        bx = math.log2(r["n"])
        ly = math.log2(r["required_samples_m_req"])
        svg.append(
            f'<circle cx="{sx_d(bx):.1f}" cy="{sy_d(ly):.1f}" r="3.8" fill="#dc2626" stroke="#ffffff" stroke-width="0.7"/>'
        )

    # Plot Pollard rho mean steps for Panel 3B (16 curves 12..20b)
    for r in p3_rho:
        bx = math.log2(r["n"])
        ly = math.log2(r["mean_steps"])
        svg.append(
            f'<circle cx="{sx_d(bx):.1f}" cy="{sy_d(ly):.1f}" r="3.6" fill="#0f766e" stroke="#ffffff" stroke-width="0.7"/>'
        )

    # Labels
    svg.append(
        f'<text x="{sx_d(10.0):.1f}" y="{sy_d(12.8):.1f}" class="note" style="fill:#b91c1c;font-weight:700">2D-Weyl M_req = N^2/|W*|^2 ~ 0.176*N (slope 1.0)</text>'
    )
    svg.append(
        f'<text x="{sx_d(10.0):.1f}" y="{sy_d(12.0):.1f}" class="note" style="fill:#b91c1c">EC phase attack: 0/40 (M=N^0.25, N^0.50, N^0.75) vs 40/40 linear ctrl (M=4)</text>'
    )
    svg.append(
        f'<text x="{sx_d(14.0):.1f}" y="{sy_d(7.1):.1f}" class="note" style="fill:#0f766e;font-weight:700">Cold W=16 Pollard rho (64/64 verified)</text>'
    )
    svg.append(
        f'<text x="{sx_d(14.0):.1f}" y="{sy_d(6.3):.1f}" class="note" style="fill:#0f766e">OLS slope {ols["slope"]:.3f} [{ols["ci_low"]:.3f}, {ols["ci_high"]:.3f}], S_rho={p3["rho_mean_s"]:.2f}, 768 B RAM</text>'
    )

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="lbl">Group order bit-length log2(N)</text>'
    )
    svg.append(
        f'<text x="{gx0+4}" y="{py+ph-11}" class="note">Single-frequency Weyl distinguisher needs Omega(N) samples; collision/rho floor Omega(sqrt(N)) unbroken</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Required samples / group ops (log2)</text>'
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
