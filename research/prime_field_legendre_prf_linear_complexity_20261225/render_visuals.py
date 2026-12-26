#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-legendre-prf-linear-complexity/results.json.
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
            / "20261225-prime-legendre-prf-linear-complexity"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_lfsr = data["panel2_lfsr_rows"]
    p2_ec = data["panel2_ec_rows"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 86D: Shifted Legendre PRF Equivariance &amp; LFSR Collapse vs Prime-Order E(F_p) Legendre Complexity</text>',
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225 | P1: 24/24 PRF (OLS {p1_sum["tmd_online_ops_ols"]["slope"]:.3f}) | '
        f'P2: 16/16 LFSR vs 16/16 EC LC/N={p2_sum["ec_mean_lc_over_n"]:.4f} | '
        f'P3: 0/14k neg1, 28k W_24 AUC=[{p3_sum["min_window_auc"]:.4f},{p3_sum["max_window_auc"]:.4f}] | '
        f'P4: 112/112 rho vs 28/28 win-BSGS ({p4_sum["mean_fmul_overhead_vs_rho"]:.1f}x fmul) | P5: 146 Lean 4 thms [pcc:unverified]</text>',
    ]

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 Shifted Legendre PRF Sub-sqrt(p) TMD vs Naive Scan
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Shifted Legendre PRF Key Recovery (12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 11.4, 20.4
    ymin, ymax = 7.0, 20.0

    def map_a(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [8, 10, 12, 14, 16, 18, 20]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    tmd_ols = p1_sum["tmd_online_ops_ols"]
    naive_ols = p1_sum["naive_ops_ols"]
    poly_path(
        [map_a(11.6, tmd_ols["intercept"] + tmd_ols["slope"] * 11.6),
         map_a(20.1, tmd_ols["intercept"] + tmd_ols["slope"] * 20.1)],
        "#059669", "1.9", "5,3"
    )
    poly_path(
        [map_a(11.6, naive_ols["intercept"] + naive_ols["slope"] * 11.6),
         map_a(20.1, naive_ols["intercept"] + naive_ols["slope"] * 20.1)],
        "#dc2626", "1.9", "5,3"
    )

    for r in p1_rows:
        lp = math.log2(r["p"])
        x1, y1 = map_a(lp, math.log2(max(1.0, r["tmd_mean_ops"])))
        x2, y2 = map_a(lp, math.log2(max(1.0, r["naive_scan_ops"])))
        x3, y3 = map_a(lp, math.log2(max(1.0, r["khov_total_ops"])))
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.0" fill="#dc2626" fill-opacity="0.82"/>')
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="2.7" fill="#d97706" fill-opacity="0.78"/>')
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.2" fill="#059669" fill-opacity="0.90"/>')

    lx, ly = gx0 + 8, gy0 + 12
    svg.append(f'<circle cx="{lx}" cy="{ly}" r="3.2" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+8}" y="{ly+3}" class="note">Naive O(p) scan (OLS {naive_ols["slope"]:.3f}, 24/24)</text>')
    svg.append(f'<circle cx="{lx}" cy="{ly+15}" r="3.0" fill="#d97706"/>')
    svg.append(f'<text x="{lx+8}" y="{ly+18}" class="note">Khovratovich zero-precomp (24/24)</text>')
    svg.append(f'<circle cx="{lx}" cy="{ly+30}" r="3.2" fill="#059669"/>')
    svg.append(
        f'<text x="{lx+8}" y="{ly+33}" class="note" style="font-weight:700">TMD square-shift online (OLS {tmd_ols["slope"]:.3f} &lt; 0.38, {p1_sum["bits_20_mean_speedup_tmd_vs_naive"]:.0f}x at 20b)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length log2(p) (24 primes, 2400/2400 equivariance)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 F_2 Berlekamp-Massey LFSR Collapse vs E(F_p) Maximal LC
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: F_2 Berlekamp-Massey Linear Complexity</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 8.8, 11.2
    ymin, ymax = 2.0, 11.0

    def map_b(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [2, 4, 6, 8, 10]:
        _, yy = map_b(9, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [9.0, 9.5, 10.0, 10.5, 11.0]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical N/2 line
    poly_path([map_b(8.9, 7.9), map_b(11.1, 10.1)], "#2563eb", "1.8", "5,3")

    for r in p2_ec:
        xx, yy = map_b(math.log2(r["order"]), math.log2(r["lc_full"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#2563eb" fill-opacity="0.88"/>')

    for idx, r in enumerate(p2_lfsr):
        # All LFSR seq_len = 1024 (log2 = 10.0), tiny deterministic horizontal spread for visibility
        jx = 10.0 + ((idx % 4) - 1.5) * 0.045
        xx, yy = map_b(jx, math.log2(r["bm_lc"]))
        svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626" fill-opacity="0.88"/>')

    lx, ly = gx0 + 8, gy0 + 14
    svg.append(f'<circle cx="{lx}" cy="{ly}" r="3.6" fill="#2563eb"/>')
    svg.append(
        f'<text x="{lx+8}" y="{ly+3}" class="note" style="font-weight:700">E(F_p) full-period Legendre: LC/N={p2_sum["ec_mean_lc_over_n"]:.4f} (OLS {p2_sum["ec_lc_ols"]["slope"]:.4f}, 16/16)</text>'
    )
    svg.append(f'<rect x="{lx-3}" y="{ly+12}" width="6" height="6" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+8}" y="{ly+18}" class="note">LFSR d in {{8,12,16,20}}: LC=d=O(1), 16/16 exact, AUC=1.0000</text>'
    )
    svg.append(
        f'<text x="{lx+8}" y="{ly+33}" class="note">E(F_p) half-split prediction AUC={p2_sum["ec_mean_half_split_auc"]:.4f} (0 collapses)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Sequence length / group order log2(N) vs log2(LC)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 Equivariance Collapse & W_24(Q) Zero-Leakage Audit
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Audit: Equivariance Collapse &amp; W_24(Q) Zero-Leakage</text>'
    )
    gx0, gy0, gw, gh = px + 168, py + 44, pw - 196, ph - 94

    bars = [
        ("PRF mult equivariance", 1.0000, "#059669", "100.0% (2,400/2,400)"),
        ("PRF square invariance", 1.0000, "#10b981", "100.0% (2,400/2,400)"),
        ("EC c=-1 (p==3 mod 4)", 0.0000, "#dc2626", "0.0% (0/14,000, exact!)"),
        ("EC rand-c agreement", p3_sum["pooled_rand_c_rate"], "#2563eb", f'{100*p3_sum["pooled_rand_c_rate"]:.2f}% (Z={p3_sum["pooled_rand_c_z"]:+.2f})'),
        ("W_24 HW vs k_msb AUC", p3_sum["auc_hw_vs_kmsb"], "#475569", f'AUC={p3_sum["auc_hw_vs_kmsb"]:.4f}'),
        ("W_24 Pfx8 vs k_msb AUC", p3_sum["auc_prefix8_vs_kmsb"], "#64748b", f'AUC={p3_sum["auc_prefix8_vs_kmsb"]:.4f}'),
        ("W_24 Trans vs k_lsb AUC", p3_sum["auc_trans_vs_klsb"], "#334155", f'AUC={p3_sum["auc_trans_vs_klsb"]:.4f}'),
    ]

    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = gx0 + xv * gw
        dash = "4,2" if abs(xv - 0.5) < 1e-6 else "3,3"
        col = "#94a3b8" if abs(xv - 0.5) < 1e-6 else "#e2e8f0"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 21.0
    gap = gh / len(bars)
    for idx, (lbl, val, col, txt) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(3.0, val * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        tx = gx0 + bw + 6.0 if val < 0.72 else gx0 + 6.0
        tcol = "#18212b" if val < 0.72 else "#ffffff"
        svg.append(f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="fill:{tcol};font-weight:600">{esc(txt)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Agreement rate / ROC AUC (MI_bc max={p3_sum["max_window_mi_bc"]:.6f} bits &lt;= 0.0002b)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Head-to-Head Live E2E Benchmark (28 Cold Curves 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Live Cold E(F_p) Cost (28 Curves, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 11.4, 18.4
    ymin, ymax = 7.0, 19.0

    def map_d(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [8, 10, 12, 14, 16, 18]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    rho_ols = p4_sum["rho_fmul_ols"]
    wb_ols = p4_sum["win_bsgs_fmul_ols"]
    poly_path(
        [map_d(11.6, rho_ols["intercept"] + rho_ols["slope"] * 11.6),
         map_d(18.1, rho_ols["intercept"] + rho_ols["slope"] * 18.1)],
        "#059669", "1.9", "5,3"
    )
    poly_path(
        [map_d(11.6, wb_ols["intercept"] + wb_ols["slope"] * 11.6),
         map_d(18.1, wb_ols["intercept"] + wb_ols["slope"] * 18.1)],
        "#dc2626", "1.9", "5,3"
    )

    for r in p4_rows:
        ln = math.log2(r["order"])
        xr, yr = map_d(ln, math.log2(max(1.0, r["rho_mean_fmul"])))
        xw, yw = map_d(ln, math.log2(max(1.0, r["win_bsgs_total_fmul"])))
        svg.append(f'<circle cx="{xw:.1f}" cy="{yw:.1f}" r="3.2" fill="#dc2626" fill-opacity="0.82"/>')
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.4" fill="#059669" fill-opacity="0.90"/>')

    lx, ly = gx0 + 8, gy0 + 12
    svg.append(f'<circle cx="{lx}" cy="{ly}" r="3.2" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+8}" y="{ly+3}" class="note">ec_legendre_window_bsgs (28/28, OLS {wb_ols["slope"]:.3f}, {p4_sum["mean_fmul_overhead_vs_rho"]:.1f}x fmul, 21.1 KiB)</text>'
    )
    svg.append(f'<circle cx="{lx}" cy="{ly+15}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{lx+8}" y="{ly+18}" class="note" style="font-weight:700">pollard_rho_w16_neg (112/112, OLS {rho_ols["slope"]:.3f}, 800 B O(1) RAM)</text>'
    )
    svg.append(
        f'<text x="{lx+8}" y="{ly+33}" class="note">ec_mult_equivariance_probe: 0/28 cold recoveries vs 24/24 PRF</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N) vs counted field multiplications log2(fmul)</text>')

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
