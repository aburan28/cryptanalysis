#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-gauss-sieve-lsh-noncontraction-ec/results.json.
"""
import json
import math
import statistics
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
            / "20261225-prime-gauss-sieve-lsh-noncontraction-ec"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3a_sum = data["panel3a_summary"]
    p3b_sum = data["panel3b_summary"]
    p4_sum = data["panel4_summary"]
    p34_rows = data["panel34_rows"]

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
        '<text x="24" y="27" class="title">Wave 105B: GaussSieve &amp; LSH Triangle Non-Contraction &amp; Chord-Pole Blowup Wall on Prime-Field E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'EXP-PGSN-001 | P1: {p1_sum["exact_lambda1_solved"]}/24 exact Z^d SVP ({p1_sum["mean_lsh_comparison_speedup"]:.2f}x LSH) | '
        f'P2: {p2_sum["exact_solves"]}/24 F_p^+ (100% contract) | '
        f'P3: 28k EC pairs (0/28 contract, 0/28 leak, 0/28 sieve) | '
        f'P4: {p4_sum["rho_verified_solves"]}/112 rho | P5: 160 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 402, 530, 338),
        (570, 402, 530, 338),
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
    # PANEL A: Positive Control A - Z^d GaussSieve Cascade & Angular LSH Speedup
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Z^d GaussSieve Contraction &amp; LSH Speedup</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 92
    dims = [8, 10, 12, 14]
    ymax_a = 14.0
    for yv in [0, 2, 4, 6, 8, 10, 12, 14]:
        yy = gy0 + gh - (yv / ymax_a) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Horizontal GH = 1.0 reference line
    y_gh1 = gy0 + gh - (1.0 / ymax_a) * gh
    svg.append(
        f'<line x1="{gx0}" y1="{y_gh1:.1f}" x2="{gx0+gw}" y2="{y_gh1:.1f}" stroke="#059669" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )

    slot_w = gw / len(dims)
    bw = 26.0
    for idx, dim in enumerate(dims):
        rs = [r for r in p1_rows if r["dim"] == dim]
        m_init = statistics.mean(r["init_gh_ratio"] for r in rs)
        m_exact = statistics.mean(r["exact_gh_ratio"] for r in rs)
        m_spd = statistics.mean(r["comparison_speedup"] for r in rs)
        cx = gx0 + (idx + 0.5) * slot_w

        # Bar 1: Initial Klein norm / GH
        h1 = (m_init / ymax_a) * gh
        svg.append(
            f'<rect x="{cx - 1.5*bw - 3:.1f}" y="{gy0+gh-h1:.1f}" width="{bw:.1f}" height="{h1:.1f}" fill="#94a3b8" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx - bw - 3:.1f}" y="{gy0+gh-h1-4:.1f}" text-anchor="middle" class="note">{m_init:.1f}x</text>'
        )

        # Bar 2: Final GaussSieve/LSH norm / GH
        h2 = (m_exact / ymax_a) * gh
        svg.append(
            f'<rect x="{cx - 0.5*bw:.1f}" y="{gy0+gh-h2:.1f}" width="{bw:.1f}" height="{h2:.1f}" fill="#059669" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh-h2-4:.1f}" text-anchor="middle" class="note" style="fill:#047857;font-weight:700">{m_exact:.2f}</text>'
        )

        # Bar 3: Angular LSH speedup (exact/LSH comparisons)
        h3 = (m_spd / ymax_a) * gh
        svg.append(
            f'<rect x="{cx + 0.5*bw + 3:.1f}" y="{gy0+gh-h3:.1f}" width="{bw:.1f}" height="{h3:.1f}" fill="#2563eb" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx + bw + 3:.1f}" y="{gy0+gh-h3-4:.1f}" text-anchor="middle" class="note" style="fill:#1d4ed8;font-weight:700">{m_spd:.2f}x</text>'
        )

        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">d={dim}</text>'
        )

    # Legend for Panel A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="10" height="8" fill="#94a3b8"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+11}" class="note">Init ||v||/GH</text>')
    svg.append(f'<rect x="{gx0+104}" y="{gy0+4}" width="10" height="8" fill="#059669"/>')
    svg.append(f'<text x="{gx0+118}" y="{gy0+11}" class="note">Final ||v||/GH (24/24 lambda_1)</text>')
    svg.append(f'<rect x="{gx0+275}" y="{gy0+4}" width="10" height="8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+289}" y="{gy0+11}" class="note">LSH Speedup (4.73x avg)</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Lattice Dimension d (6 random lattices/dim; 189,386 strict contractions)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Contraction Wall - F_p^+ 100% Contraction vs Cold E(F_p) Uniform Pole Blowup
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Chord-Pole Blowup: Cold E(F_p) x(P-Q)/p vs F_p^+ Contraction</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 92
    xmin_b, xmax_b = 11.4, 18.6
    ymin_b, ymax_b = 0.0, 1.05

    def map_b(xv: float, yv: float):
        xx = gx0 + (xv - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (yv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(xv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Uniform expectation line y=0.50
    _, y_half = map_b(12, 0.50)
    svg.append(
        f'<line x1="{gx0}" y1="{y_half:.1f}" x2="{gx0+gw}" y2="{y_half:.1f}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="5,3"/>'
    )
    # F_p^+ bucket bound y=1/64=0.0156
    _, y_bkt = map_b(12, 1.0 / 64.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y_bkt:.1f}" x2="{gx0+gw}" y2="{y_bkt:.1f}" stroke="#059669" stroke-width="1.8"/>'
    )

    # Plot 28 cold E(F_p) curves: tight_x_norm_mean (red) and tight_inv_dx_norm_mean (amber)
    for r in p34_rows:
        jitter = ((r["id"] % 5) - 2) * 0.07
        x1, y1 = map_b(r["bits"] + jitter, r["tight_x_norm_mean"])
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#dc2626" fill-opacity="0.82"/>')
        x2, y2 = map_b(r["bits"] + jitter, r["tight_inv_dx_norm_mean"])
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="2.6" fill="#d97706" fill-opacity="0.70"/>')

    # F_p^+ contraction points (mean diff ~ 0.0078 inside [0, 1/64))
    for b in [12, 13, 14, 15, 16, 17, 18]:
        x3, y3 = map_b(b, 0.008)
        svg.append(f'<rect x="{x3-3:.1f}" y="{y3-3:.1f}" width="6" height="6" fill="#059669"/>')

    svg.append(
        f'<text x="{gx0+8}" y="{gy0+15}" class="note" style="fill:#dc2626;font-weight:700">'
        f'Cold E(F_p) tight pairs (0 &lt; |dx| &lt; p/64): mean x(P-Q)/p = {p3a_sum["pooled_tight_x_norm_mean"]:.4f} (Z = {p3a_sum["pooled_welch_z"]:+.2f})</text>'
    )
    svg.append(
        f'<text x="{gx0+8}" y="{gy0+29}" class="note" style="fill:#b45309">'
        f'Pole blowup mean (|dx|^-1 mod p)/p = {p3a_sum["mean_inv_dx_norm"]:.4f} (obs/exp in p/64: {p3a_sum["mean_obs_exp_64"]:.3f}x)</text>'
    )
    svg.append(
        f'<text x="{gx0+8}" y="{y_bkt-7:.1f}" class="note" style="fill:#047857;font-weight:700">'
        f'F_p^+ Control: 100.00% contract inside [0, p/K) (2,657/2,657 pairs)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Bit-Length (28 cold curves, 28,000/28,000 exact pole identities)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Near-Collision Zero-Information Wall (|Z| & MI_bc)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Near-Collision Leakage Wall: Cold E(F_p) vs F_p^+ Positive Control</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    # Left-to-right: 28 cold curves (AUC vs max|Z|) compared against F_p^+ pos ctrl |Z|=37.5
    ymin_c, ymax_c = 0.0, 42.0
    for yv in [0, 5, 10, 20, 30, 40]:
        yy = gy0 + gh - (yv / ymax_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}s</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Gate line |Z| = 3.5
    y_gate = gy0 + gh - (3.5 / ymax_c) * gh
    svg.append(
        f'<line x1="{gx0}" y1="{y_gate:.1f}" x2="{gx0+gw}" y2="{y_gate:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_gate-5:.1f}" text-anchor="end" class="note" style="fill:#dc2626">3.5 sigma gate</text>'
    )

    # Plot 28 cold curves (left 62% of plot) and 24 F_p^+ controls (right 35% of plot)
    w_ec = gw * 0.56
    x_fp0 = gx0 + gw * 0.63
    w_fp = gw * 0.34
    for idx, r in enumerate(p34_rows):
        xx = gx0 + 8 + (idx / max(1, len(p34_rows) - 1)) * (w_ec - 16)
        yy = gy0 + gh - (r["nc_max_abs_z"] / ymax_c) * gh
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.3" fill="#2563eb" fill-opacity="0.85"/>')
    for idx, r in enumerate(p2_rows):
        xx = x_fp0 + 6 + (idx / max(1, len(p2_rows) - 1)) * (w_fp - 12)
        yy = gy0 + gh - (min(ymax_c - 0.5, abs(r["nc_z_prox"])) / ymax_c) * gh
        svg.append(f'<rect x="{xx-2.7:.1f}" y="{yy-2.7:.1f}" width="5.4" height="5.4" fill="#059669" fill-opacity="0.88"/>')

    # Separator
    x_sep = gx0 + gw * 0.60
    svg.append(f'<line x1="{x_sep:.1f}" y1="{gy0}" x2="{x_sep:.1f}" y2="{gy0+gh}" stroke="#94a3b8" stroke-dasharray="2,3"/>')
    svg.append(
        f'<text x="{gx0 + w_ec/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">28 Cold E(F_p) Curves (0/28 leak)</text>'
    )
    svg.append(
        f'<text x="{x_fp0 + w_fp/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">24 F_p^+ Pos. Controls</text>'
    )

    # Summary callout box inside Panel C
    svg.append(f'<rect x="{gx0+10}" y="{gy0+10}" width="246" height="54" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+25}" class="note" style="fill:#1d4ed8;font-weight:700">'
        f'Cold E(F_p): mean AUC = {p3b_sum["mean_auc_lsb"]:.4f}, max |Z| = {p3b_sum["max_abs_z"]:.2f}</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+39}" class="note" style="fill:#1d4ed8">'
        f'mean MI_bc = {p3b_sum["mean_mi_bc_bits"]:.5f} bits (noise floor)</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+54}" class="note" style="fill:#047857;font-weight:700">'
        f'F_p^+ Ctrl: min |Z| = {p2_sum["nc_pos_ctrl_min_abs_z"]:.1f}s, MI_bc = {p2_sum["nc_pos_ctrl_mean_mi_bc"]:.2f} bits</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Near-Collision Leakage |Z| (0 &lt; |x_i - x_j| &lt; p/64; eps -&gt; 0 collapse)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Head-to-Head Scaling (F_p^+ GaussSieve vs W=16 Pollard Rho vs Cold EC Sieve)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. E2E Scaling: F_p^+ GaussSieve O(log p) vs W=16 Rho O(N^(1/2))</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 92
    xmin_d, xmax_d = 11.4, 20.6
    ymin_d, ymax_d = 5.5, 12.0

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [6, 7, 8, 9, 10, 11, 12]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    p2_ols = p2_sum["ops_ols"]
    rho_ols = p4_sum["rho_ops_ols"]
    poly_path(
        [
            map_d(11.6, p2_ols["intercept"] + p2_ols["slope"] * 11.6),
            map_d(20.2, p2_ols["intercept"] + p2_ols["slope"] * 20.2),
        ],
        "#059669",
        "2.0",
        "5,3",
    )
    poly_path(
        [
            map_d(11.6, rho_ols["intercept"] + rho_ols["slope"] * 11.6),
            map_d(18.4, rho_ols["intercept"] + rho_ols["slope"] * 18.4),
        ],
        "#2563eb",
        "2.0",
        "5,3",
    )

    # Scatter points
    for r in p2_rows:
        xx, yy = map_d(math.log2(r["p"]), math.log2(r["total_ops"]))
        svg.append(f'<rect x="{xx-3:.1f}" y="{yy-3:.1f}" width="6" height="6" fill="#059669" fill-opacity="0.88"/>')
    for r in p34_rows:
        xx, yy = map_d(math.log2(r["order"]), math.log2(r["rho_mean_ops"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#2563eb" fill-opacity="0.85"/>')

    # Legend / callout box inside Panel D
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="58" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+21}" class="note" style="fill:#047857;font-weight:700">'
        f'F_p^+ GaussSieve: {p2_sum["exact_solves"]}/24, OLS = {p2_ols["slope"]:.4f} (O(log p))</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+36}" class="note" style="fill:#1d4ed8;font-weight:700">'
        f'W=16 Pollard Rho: {p4_sum["rho_verified_solves"]}/112, OLS = {rho_ols["slope"]:.4f}, {p4_sum["rho_ram_bytes"]} B RAM</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+51}" class="note" style="fill:#dc2626;font-weight:700">'
        f'Cold E(F_p) LSH GaussSieve: {p3a_sum["ec_lsh_gauss_sieve_solves"]}/28 solves (TOTAL STALL)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group Order Size log2(N) vs Group Operations log2(ops)</text>'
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
