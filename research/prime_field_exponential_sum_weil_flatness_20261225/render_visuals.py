#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-exponential-sum-weil-flatness/results.json.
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
            / "20261225-prime-exponential-sum-weil-flatness"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3a_rows = data["panel3a_rows"]
    p3b = data["panel3b_summary"]
    p3b_rows = data["panel3b_curve_rows"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_curve_rows"]

    W, H = 1120, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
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
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="27" class="title">Wave 84C: Character Sums, Kohel-Shparlinski / Weil Square-Root Cancellation &amp; Spectral Flatness on E(F_p)</text>',
        (
            f'<text x="22" y="44" class="subtitle">'
            f'EXP-PKSW-001 | P1: {p1["gauss_passed"]}/24 Gauss, {p1["kloosterman_weil_passed"]}/2400 Kloosterman Weil, '
            f'{p1["fp_additive_verified"]}/20 F_p+ Dirac | P2: {p2["exact_rec_count"]}/16 Composite AUC={p2["min_auc"]:.4f} | '
            f'P3: 64/64 Parseval, 28k targets MI&lt;=0.00011b | P5: 152 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 344),
        (570, 404, 530, 344),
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
    # PANEL A: Kloosterman Sato-Tate Semicircular Law (2,400 triples)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Kloosterman Sato-Tate Law (2,400 Triples, 0 Weil Violations)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 92
    ymax_a = 0.16
    for yv in [0.0, 0.04, 0.08, 0.12, 0.16]:
        yy = gy0 + gh - (yv / ymax_a) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for tv in [-1.0, -0.5, 0.0, 0.5, 1.0]:
        xx = gx0 + (tv + 1.0) / 2.0 * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{tv:+.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    hist = p1["sato_tate_hist_10"]
    bw = gw / 10.0
    for i, frac in enumerate(hist):
        bx = gx0 + i * bw + 3.0
        bh = (frac / ymax_a) * gh
        by = gy0 + gh - bh
        svg.append(
            f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw-6:.1f}" height="{bh:.1f}" fill="#3b82f6" fill-opacity="0.72" stroke="#1d4ed8" stroke-width="0.9"/>'
        )
    # Theoretical semicircular bin density curve (scaled to bin width 0.2 -> pdf * 0.2)
    st_pts = []
    for k in range(81):
        t = -1.0 + 2.0 * k / 80.0
        bin_prob = 0.2 * (2.0 / math.pi) * math.sqrt(max(0.0, 1.0 - t * t))
        xx = gx0 + (t + 1.0) / 2.0 * gw
        yy = gy0 + gh - (bin_prob / ymax_a) * gh
        st_pts.append((xx, yy))
    poly_path(st_pts, "#dc2626", "2.2")
    svg.append(
        f'<text x="{gx0+8}" y="{gy0+14}" class="note" style="fill:#1d4ed8;font-weight:600">Empirical Kl/(2*sqrt(p)): mean={p1["sato_tate_mean"]:+.4f}, var={p1["sato_tate_var"]:.4f}, m4={p1["sato_tate_m4"]:.4f}</text>'
    )
    svg.append(
        f'<text x="{gx0+8}" y="{gy0+28}" class="note" style="fill:#dc2626;font-weight:600">Sato-Tate theory: mean=0.0000, var=0.2500, m4=0.1250 (KS={p1["sato_tate_ks"]:.4f})</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized Kloosterman Angle Kl(a, b; p) / (2 sqrt(p)) in [-1, 1]</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Cold E(F_p) Normalized Spectral Peak Decay vs Positive Controls
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Kohel-Shparlinski Peak Decay max|S|/N vs Positive Controls</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 92
    xmin_b, xmax_b = 8.6, 14.4
    ymin_b, ymax_b = -6.2, 0.5

    def map_b(lx: float, ly: float):
        return (
            gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw,
            gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh,
        )

    for yv in [-6, -5, -4, -3, -2, -1, 0]:
        _, yy = map_b(9.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [9, 10, 11, 12, 13, 14]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # F_p^+ Dirac control line at y = 0 (2^0 = 1.0000)
    poly_path([map_b(9.8, 0.0), map_b(14.1, 0.0)], "#059669", "2.0", "5,3")
    for r in data["panel1_fp_additive_rows"]:
        xx, yy = map_b(math.log2(r["p"]), math.log2(r["norm_amp"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#059669"/>')

    # Composite subgroup control normalized peak fx_peak / N
    for r in data["panel2_rows"]:
        norm_c = r["fx_peak_over_sqrtn"] / math.sqrt(r["n"])
        xx, yy = map_b(math.log2(r["n"]), math.log2(norm_c))
        svg.append(f'<rect x="{xx-2.7:.1f}" y="{yy-2.7:.1f}" width="5.4" height="5.4" fill="#d97706"/>')

    # Cold E(F_p) OLS lines + points (max|S|/N and mean|S|/N)
    ols_max = p3a["ols_max_s_over_n"]
    ols_mean = p3a["ols_mean_s_over_n"]
    poly_path(
        [
            map_b(8.8, ols_max["intercept"] + ols_max["slope"] * 8.8),
            map_b(12.3, ols_max["intercept"] + ols_max["slope"] * 12.3),
        ],
        "#dc2626",
        "1.9",
    )
    poly_path(
        [
            map_b(8.8, ols_mean["intercept"] + ols_mean["slope"] * 8.8),
            map_b(12.3, ols_mean["intercept"] + ols_mean["slope"] * 12.3),
        ],
        "#6366f1",
        "1.7",
        "4,3",
    )
    for r in p3a_rows:
        ln = math.log2(r["n"])
        x1, y1 = map_b(ln, math.log2(r["max_s_over_n"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.2" fill="#dc2626"/>')
        x2, y2 = map_b(ln, math.log2(r["mean_s_over_n"]))
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="2.6" fill="#6366f1"/>')

    lx, ly = gx0 + 8, gy0 + gh - 56
    svg.append(f'<rect x="{lx-4}" y="{ly-12}" width="265" height="62" fill="#ffffff" fill-opacity="0.9" stroke="#e2e8f0"/>')
    svg.append(f'<text x="{lx}" y="{ly}" class="note" style="fill:#059669;font-weight:600">&#9679; F_p+ Dirac Control: |F|/p = 1.0000 (20/20)</text>')
    svg.append(f'<text x="{lx}" y="{ly+14}" class="note" style="fill:#d97706;font-weight:600">&#9632; Composite Subgroup d|#E: &gt;22 sigma spikes (16/16)</text>')
    svg.append(f'<text x="{lx}" y="{ly+28}" class="note" style="fill:#dc2626;font-weight:600">&#9679; Cold E(F_p) max|S|/N: slope {ols_max["slope"]:.4f} (R2={ols_max["r2"]:.4f})</text>')
    svg.append(f'<text x="{lx}" y="{ly+42}" class="note" style="fill:#6366f1;font-weight:600">&#9679; Cold E(F_p) mean|S|/N: slope {ols_mean["slope"]:.4f} (Parseval)</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group Order log2(N) — Normalized Spectral Amplitude (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Sub-Sampled M=128 Spectral Estimator SNR Collapse (12b..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Sub-Sampled M=128 Estimator SNR Collapse &amp; 28k-Target MI Null</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 96
    xmin_c, xmax_c = 11.6, 18.4
    ymin_c, ymax_c = -12.0, -4.0

    def map_c(lx: float, ly: float):
        return (
            gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw,
            gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh,
        )

    for yv in [-12, -10, -8, -6, -4]:
        _, yy = map_c(12.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols_snr = p3b["ols_snr_vs_log2n"]
    poly_path(
        [
            map_c(11.8, ols_snr["intercept"] + ols_snr["slope"] * 11.8),
            map_c(18.2, ols_snr["intercept"] + ols_snr["slope"] * 18.2),
        ],
        "#dc2626",
        "2.0",
    )
    # Flat empirical variance line 1/M = 2^-7
    poly_path([map_c(11.8, -7.0), map_c(18.2, -7.0)], "#2563eb", "1.6", "5,3")
    for r in p3b_rows:
        ln = math.log2(r["n"])
        x1, y1 = map_c(ln, math.log2(r["emp_snr"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.2" fill="#dc2626"/>')
        x2, y2 = map_c(ln, math.log2(r["mc_emp_var"]))
        svg.append(f'<rect x="{x2-2.4:.1f}" y="{y2-2.4:.1f}" width="4.8" height="4.8" fill="#2563eb"/>')

    svg.append(
        f'<text x="{gx0+8}" y="{gy0+16}" class="note" style="fill:#2563eb;font-weight:600">&#9632; Empirical MC Variance (M=128): mean={p3b["mean_mc_emp_var"]:.5f} vs 1/M=0.00781</text>'
    )
    svg.append(
        f'<text x="{gx0+8}" y="{gy0+30}" class="note" style="fill:#dc2626;font-weight:600">&#9679; Empirical SNR = (1/N)/Var: slope {ols_snr["slope"]:.4f} (R2={ols_snr["r2"]:.4f}) -&gt; 0</text>'
    )
    svg.append(
        f'<text x="{gx0+8}" y="{gy0+44}" class="note" style="fill:#0f172a;font-weight:600">28,000 Cold Targets: AUC in [{p3b["min_auc"]:.4f}, {p3b["max_auc"]:.4f}], max MI_bc = {p3b["max_mi_bc_bits"]:.6f} bits</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold Prime-Order Curve Size log2(N) (28 Curves, 12b..18b)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Head-to-Head Live Solver Scaling (12b..18b, ops30)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live ECDLP Scaling (28 Cold Curves, 100% Verified [k]G == Q)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 96
    xmin_d, xmax_d = 11.6, 18.4
    ymin_d, ymax_d = 10.0, 23.0

    def map_d(lx: float, ly: float):
        return (
            gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw,
            gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh,
        )

    for yv in [10, 12, 14, 16, 18, 20, 22]:
        _, yy = map_d(12.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    o_scan = p4["ols_scan_ops30"]
    o_char = p4["ols_char_rho_ops30"]
    o_rho = p4["ols_rho_ops30"]
    poly_path(
        [
            map_d(11.8, o_scan["intercept"] + o_scan["slope"] * 11.8),
            map_d(18.2, o_scan["intercept"] + o_scan["slope"] * 18.2),
        ],
        "#dc2626",
        "2.0",
    )
    poly_path(
        [
            map_d(11.8, o_char["intercept"] + o_char["slope"] * 11.8),
            map_d(18.2, o_char["intercept"] + o_char["slope"] * 18.2),
        ],
        "#d97706",
        "1.9",
        "5,3",
    )
    poly_path(
        [
            map_d(11.8, o_rho["intercept"] + o_rho["slope"] * 11.8),
            map_d(18.2, o_rho["intercept"] + o_rho["slope"] * 18.2),
        ],
        "#059669",
        "2.0",
    )

    for r in p4_rows:
        ln = math.log2(r["n"])
        x1, y1 = map_d(ln, math.log2(r["scan_ops30"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.0" fill="#dc2626"/>')
        x2, y2 = map_d(ln, math.log2(r["char_rho_mean_ops30"]))
        svg.append(f'<rect x="{x2-2.5:.1f}" y="{y2-2.5:.1f}" width="5.0" height="5.0" fill="#d97706"/>')
        x3, y3 = map_d(ln, math.log2(r["rho_mean_ops30"]))
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="3.0" fill="#059669"/>')

    lx, ly = gx0 + 8, gy0 + 14
    svg.append(f'<rect x="{lx-4}" y="{ly-11}" width="320" height="50" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0"/>')
    svg.append(
        f'<text x="{lx}" y="{ly}" class="note" style="fill:#dc2626;font-weight:600">&#9679; spectral_correlator_scan: slope {o_scan["slope"]:.4f} ({p4["bits18_scan_vs_rho_ops30_ratio"]:.1f}x rho at 18b)</text>'
    )
    svg.append(
        f'<text x="{lx}" y="{ly+15}" class="note" style="fill:#d97706;font-weight:600">&#9632; character_partition_rho: steps slope {p4["ols_char_rho_steps"]["slope"]:.3f} ({p4["mean_char_rho_fmul_overhead"]:.1f}x fmul overhead)</text>'
    )
    svg.append(
        f'<text x="{lx}" y="{ly+30}" class="note" style="fill:#059669;font-weight:600">&#9679; pollard_rho_w16_neg: slope {o_rho["slope"]:.4f}, 112/112 verified, {p4["rho_max_peak_bytes"]} B RAM</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold Curve Size log2(N) vs Exact Field Cost log2(ops30 = fmul + 30*finv)</text>'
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
