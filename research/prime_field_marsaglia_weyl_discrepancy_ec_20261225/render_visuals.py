#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-marsaglia-weyl-discrepancy-ec/results.json.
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
            / "20261225-prime-marsaglia-weyl-discrepancy-ec"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p4_sum = data["panel4_summary"]
    c_rows = data["curve_rows"]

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
        '<text x="24" y="28" class="title">Wave 96A: Marsaglia Hyperplane Collapse &amp; Weyl Spectral Test vs Prime-Order E(F_p) S_3 Equidistribution</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225 | '
        f'P1: 24/24 F_p+ &amp; LCG |W|=1.0000 | P2: 28,000/28,000 S_3=0 &amp; roots | '
        f'P3: 0/28 EC peaks (83.6/101.4 sigma), AUC={p3_sum["p3c_pooled_auc_w2d_minus_hi"]:.4f} | '
        f'P5: 140 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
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
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Dual-Lattice Weyl Spectral Peak |W(h)| vs Bit-Length
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Dual-Lattice Weyl Spectral Peak |W(h)| (Controls vs Cold E(F_p))</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 92
    xmin, xmax = 11.4, 22.6
    ymin, ymax = 0.0, 1.08

    def map_a(bx: float, wy: float):
        xx = gx0 + (bx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (wy - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        _, yy = map_a(12, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>'
        )
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(xv, 0.0)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    # Threshold line |W| = 0.50
    _, y_thr = map_a(12, 0.5)
    svg.append(
        f'<line x1="{gx0}" y1="{y_thr:.1f}" x2="{gx0+gw}" y2="{y_thr:.1f}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="5,4"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_thr-4:.1f}" text-anchor="end" class="note">Marsaglia peak gate (0.50)</text>'
    )

    # Control line |W| = 1.0000 for 24 primes (F_p^+ & LCG small/rand)
    for r in p1_rows:
        xx, yy = map_a(math.log2(r["p"]), r["lcg_small"]["w_dual"])
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#dc2626" fill-opacity="0.85"/>'
        )

    # Cold E(F_p) 2D max |W| (288 vectors) & 3D max |W| (728 vectors)
    for r in c_rows:
        lb = math.log2(r["p"])
        x2, y2 = map_a(lb, r["p3b"]["max_w2d"])
        x3, y3 = map_a(lb, r["p3b"]["max_w3d"])
        svg.append(
            f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.1" fill="#0284c7" fill-opacity="0.85"/>'
        )
        svg.append(
            f'<rect x="{x3-2.6:.1f}" y="{y3-2.6:.1f}" width="5.2" height="5.2" fill="#059669" fill-opacity="0.82"/>'
        )

    # Legend inside Panel A
    lx, ly = gx0 + 10, gy0 + 42
    svg.append(
        f'<rect x="{lx}" y="{ly}" width="252" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>'
    )
    svg.append(f'<circle cx="{lx+12}" cy="{ly+14}" r="3.5" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+22}" y="{ly+17}" class="note">F_p+ &amp; LCG Controls (24/24): |W|=1.0000</text>'
    )
    svg.append(f'<circle cx="{lx+12}" cy="{ly+31}" r="3.2" fill="#0284c7"/>')
    svg.append(
        f'<text x="{lx+22}" y="{ly+34}" class="note">Cold EC 2D (288 vecs): mean {p3_sum["p3b_max_w2d_mean"]:.4f} (83.6σ)</text>'
    )
    svg.append(
        f'<rect x="{lx+9}" y="{ly+44}" width="6" height="6" fill="#059669"/>'
    )
    svg.append(
        f'<text x="{lx+22}" y="{ly+50}" class="note">Cold EC 3D (728 vecs): mean {p3_sum["p3b_max_w3d_mean"]:.4f} (101.4σ)</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime modulus bit-length log2(p)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: 2D 16x16 Box-Grid Occupancy (%) & Chi-Square Collapse
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. 2D [0,1)^2 Grid Occupancy (16x16) &amp; Pearson Chi-Square</text>'
    )
    gx0, gy0, gw, gh = px + 132, py + 48, pw - 166, ph - 102
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>'
        )

    # Poisson uniform line at 98.0%
    x_pois = gx0 + 0.9799 * gw
    svg.append(
        f'<line x1="{x_pois:.1f}" y1="{gy0}" x2="{x_pois:.1f}" y2="{gy0+gh}" stroke="#059669" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )

    bars_b = [
        (
            "F_p+ Additive (24)",
            p1_sum["fp_plus_mean_occ16"] * 100.0,
            f'{p1_sum["fp_plus_mean_occ16"]*100:.1f}% (χ²={p1_sum["fp_plus_mean_chi2_16"]:.0f})',
            "#dc2626",
        ),
        (
            "LCG small-a (24)",
            p1_sum["lcg_small_mean_occ16"] * 100.0,
            f'{p1_sum["lcg_small_mean_occ16"]*100:.1f}% (χ²={p1_sum["lcg_small_mean_chi2_16"]:.0f})',
            "#ea580c",
        ),
        (
            "Cold EC 16x16 (28)",
            p3_sum["p3a_occ16_mean"] * 100.0,
            f'{p3_sum["p3a_occ16_mean"]*100:.1f}% (χ²={p3_sum["p3a_chi2_16_mean"]:.1f})',
            "#0284c7",
        ),
        (
            "Cold EC 8x8 (28)",
            p3_sum["p3a_occ8_mean"] * 100.0,
            f'{p3_sum["p3a_occ8_mean"]*100:.1f}% (χ²={p3_sum["p3a_chi2_8_mean"]:.1f})',
            "#059669",
        ),
    ]
    bh = 28.0
    gap = gh / len(bars_b)
    for idx, (lbl, pct, txt, col) in enumerate(bars_b):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, (pct / 100.0) * gw)
        svg.append(
            f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>'
        )
        svg.append(
            f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>'
        )
        tx = gx0 + bw + 6 if pct < 65 else gx0 + bw - 6
        anch = "start" if pct < 65 else "end"
        tcol = "#18212b" if pct < 65 else "#ffffff"
        svg.append(
            f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="{anch}" class="note" style="font-weight:700;fill:{tcol}">{esc(txt)}</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">2D grid cell occupancy (%) vs Poisson uniform 98.0% (df=255 / df=63)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) 1D Discrepancy D_M^* & Pure-(G,Q) Zero k-Leakage
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) 1D/2D Discrepancy &amp; Pure-(G,Q) S_3 Zero-Leakage</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 100
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 0.0, 0.070

    def map_c(bx: float, dy: float):
        xx = gx0 + (bx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (dy - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.0, 0.015, 0.030, 0.045, 0.060]:
        _, yy = map_c(12, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.3f}</text>'
        )
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, 0.0)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    # KS alpha=0.01 line (1.63 / sqrt(1000) = 0.0515) & uniform mean (0.0274)
    _, y_ks = map_c(12, 0.0515)
    _, y_unif = map_c(12, 0.0274)
    svg.append(
        f'<line x1="{gx0}" y1="{y_ks:.1f}" x2="{gx0+gw}" y2="{y_ks:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="5,3"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_ks-4:.1f}" text-anchor="end" class="note">KS α=0.01 critical (0.0515)</text>'
    )
    svg.append(
        f'<line x1="{gx0}" y1="{y_unif:.1f}" x2="{gx0+gw}" y2="{y_unif:.1f}" stroke="#059669" stroke-width="1.1" stroke-dasharray="4,3"/>'
    )

    for r in c_rows:
        lb = math.log2(r["p"])
        x1, y1 = map_c(lb, r["p3a"]["d1"])
        x2, y2 = map_c(lb, r["p3a"]["d2_16"])
        svg.append(
            f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#0284c7" fill-opacity="0.88"/>'
        )
        svg.append(
            f'<rect x="{x2-2.6:.1f}" y="{y2-2.6:.1f}" width="5.2" height="5.2" fill="#7c3aed" fill-opacity="0.78"/>'
        )

    # Summary callout box inside Panel C
    bx, by = gx0 + 8, gy0 + 4
    svg.append(
        f'<rect x="{bx}" y="{by}" width="268" height="46" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>'
    )
    svg.append(
        f'<text x="{bx+8}" y="{by+14}" class="note" style="font-weight:700">S_3=0 &amp; roots: {p2_sum["s3_zero_verified"]:,}/{p2_sum["total_pairs"]:,} (100.0%) | Pure-(G,Q) sim: 28,000/28,000</text>'
    )
    svg.append(
        f'<text x="{bx+8}" y="{by+28}" class="note">Mean D1*={p3_sum["p3a_d1_mean"]:.4f} (unif 0.0274) | Mean D2*={p3_sum["p3a_d2_16_mean"]:.4f}</text>'
    )
    svg.append(
        f'<text x="{bx+8}" y="{by+41}" class="note">Zero k-leak: AUC(high)={p3_sum["p3c_pooled_auc_w2d_minus_hi"]:.4f}, MI_bc={p3_sum["p3c_pooled_mi_2d_bits"]:.5f} bits</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold E(F_p) modulus log2(p) (blue=1D D_M*, purple=2D 16x16 D_M*)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: End-to-End Live Benchmarks (ops30 Scaling: O(1) vs O(sqrt(N)))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live Benchmarks: O(1) Controls vs O(sqrt(N)) Rho &amp; 0/28 Cold Probes</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 100
    xmin, xmax = 11.4, 22.6
    ymin, ymax = 3.5, 17.5

    def map_d(bx: float, ly: float):
        xx = gx0 + (bx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12, 14, 16]:
        _, yy = map_d(12, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_d(xv, ymin)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    # OLS trend lines: F_p^+/LCG (slope 0.000) and Pollard rho (slope 0.5165)
    rho_ols = p4_sum["rho_ops30_ols"]
    poly_path(
        [map_d(11.8, 5.0), map_d(22.2, 5.0)],
        "#dc2626",
        "1.8",
        "5,3",
    )
    poly_path(
        [
            map_d(11.8, rho_ols["intercept"] + rho_ols["slope"] * 11.8),
            map_d(18.4, rho_ols["intercept"] + rho_ols["slope"] * 18.4),
        ],
        "#0284c7",
        "2.0",
        "5,3",
    )

    # Plot P1 O(1) controls (ops30 = 31..32 -> log2 ~ 5.0)
    for r in p1_rows:
        xx, yy = map_d(math.log2(r["p"]), math.log2(r["lcg_small"]["ops30"]))
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="#dc2626" fill-opacity="0.85"/>'
        )
    # Plot P4 Pollard rho curve means (112/112 verified)
    for r in c_rows:
        xx, yy = map_d(math.log2(r["order"]), math.log2(r["p4"]["rho_mean_ops30"]))
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#0284c7" fill-opacity="0.88"/>'
        )

    # Legend / verdict box inside Panel D
    lx, ly = gx0 + 168, gy0 + 4
    svg.append(
        f'<rect x="{lx}" y="{ly}" width="222" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>'
    )
    svg.append(f'<circle cx="{lx+11}" cy="{ly+14}" r="3.3" fill="#0284c7"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+17}" class="note">Pollard rho W=16 (112/112): slope {rho_ols["slope"]:.3f}</text>'
    )
    svg.append(f'<circle cx="{lx+11}" cy="{ly+30}" r="3.3" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+33}" class="note">LCG &amp; F_p+ O(1) (48/48): slope 0.000</text>'
    )
    svg.append(
        f'<text x="{lx+10}" y="{ly+49}" class="note" style="font-weight:700;fill:#7c3aed">Cold Spectral Probe: 0/28 solves</text>'
    )
    svg.append(
        f'<text x="{lx+10}" y="{ly+63}" class="note" style="font-weight:700;fill:#7c3aed">Cold S_3 Orbit Probe: 0/28 (1556/1556 steps)</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group order / modulus log2(N) vs exact ops30 (log2 scale)</text>'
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
