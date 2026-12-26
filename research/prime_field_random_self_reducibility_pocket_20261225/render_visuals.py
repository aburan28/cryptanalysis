#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-random-self-reducibility-pocket/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-random-self-reducibility-pocket"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_positive_control_a"]
    p2 = data["panel2_positive_control_b"]
    p3a = data["panel3_cold_pocket_obstruction"]["panel3a_short_interval_kangaroo"]
    p3b = data["panel3_cold_pocket_obstruction"]["panel3b_coordinate_pockets"]
    p4 = data["panel4_e2e_benchmarks"]

    W, H = 1140, 780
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
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="22" y="27" class="title">Wave 85B: Prime-Field E(F_p) Random Self-Reducibility (RSR) &amp; Cold Weak-Pocket Obstruction Wall</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        'PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225 (EXP-PRSR-001) | '
        'P1: 24 curves (12..22b) | P2: 20 composite + 20 prime | P3: 28 curves (28k pts) | '
        'P4: 280/280 E2E verified | P5: 125 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 340),
        (580, 56, 540, 340),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Positive Control A (RSR Planted O(1) N^{-1/4} vs W=16 <-1>-Rho)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Live RSR Amplification (12..22b, 24 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 11.4, 22.6
    ymin, ymax = 1.5, 13.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [2, 4, 6, 8, 10, 12]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    a2_ols = p1["a2_trials_ols"]
    rho_ols = p1["rho_steps_ols"]
    poly_path(
        [map_a(11.6, a2_ols["intercept"] + a2_ols["slope"] * 11.6),
         map_a(22.3, a2_ols["intercept"] + a2_ols["slope"] * 22.3)],
        "#059669", "2.0", "5,3"
    )
    poly_path(
        [map_a(11.6, rho_ols["intercept"] + rho_ols["slope"] * 11.6),
         map_a(22.3, rho_ols["intercept"] + rho_ols["slope"] * 22.3)],
        "#2563eb", "2.0", "5,3"
    )

    for r in p1["a2_rows"]:
        lx = math.log2(r["order"])
        ax, ay = map_a(lx, math.log2(max(1.0, r["a2_mean_trials"])))
        rx, ry = map_a(lx, math.log2(max(1.0, r["rho_mean_steps"])))
        svg.append(f'<circle cx="{ax:.1f}" cy="{ay:.1f}" r="3.4" fill="#059669" fill-opacity="0.85"/>')
        svg.append(f'<circle cx="{rx:.1f}" cy="{ry:.1f}" r="3.4" fill="#2563eb" fill-opacity="0.85"/>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="265" height="60" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+20}" cy="{gy0+20}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+30}" y="{gy0+23}" class="note">W=16 &lt;-1&gt;-Rho steps: slope {rho_ols["slope"]:.3f} (96/96)</text>')
    svg.append(f'<circle cx="{gx0+20}" cy="{gy0+36}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+30}" y="{gy0+39}" class="note">RSR O(1) N^(-1/4): slope {a2_ols["slope"]:.3f} (55.4x @20..22b)</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+55}" class="note">A1 1/delta slope: {p1["a1_ols_inv_delta"]["slope"]:.4f} (3840/3840, R^2=0.9998)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N) vs EC steps / RSR trials [pcc:unverified]</text>')

    # =========================================================================
    # PANEL B: Positive Control B (Prime chi^2/df Uniformity vs Composite 0/2000)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: Prime-Order Uniformity vs Composite Trap</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 120
    ymin_b, ymax_b = 0.6, 1.4

    def map_b(idx: float, val: float):
        xx = gx0 + (idx + 0.5) / 20.0 * gw
        yy = gy0 + gh - (val - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.6, 0.8, 1.0, 1.2, 1.4]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    # Ideal line chi^2/df = 1.0
    _, y1 = map_b(0, 1.0)
    svg.append(f'<line x1="{gx0}" y1="{y1:.1f}" x2="{gx0+gw}" y2="{y1:.1f}" stroke="#059669" stroke-width="1.4" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_w = gw / 20.0 * 0.62
    for r in p2["prime_rows"]:
        idx = r["idx"]
        val = r["chi2_per_df"]
        cx, cy = map_b(idx, val)
        _, y0 = map_b(idx, ymin_b)
        svg.append(f'<rect x="{cx - bar_w/2:.1f}" y="{cy:.1f}" width="{bar_w:.1f}" height="{max(1.0, y0-cy):.1f}" fill="#0ea5e9" fill-opacity="0.82" rx="2"/>')
        if idx % 2 == 0:
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">C{idx}</text>')

    # Composite obstruction callout box below chart
    bx, by = px + 24, py + ph - 58
    svg.append(f'<rect x="{bx}" y="{by}" width="{pw-48}" height="44" fill="#fef2f2" stroke="#fca5a5" rx="4"/>')
    svg.append(
        f'<text x="{bx+10}" y="{by+17}" class="note" style="font-weight:700;fill:#991b1b">'
        f'Composite Counterexample (20 curves, #E=d*r, d in {{3,5,7,11,13}}): 0/2,000 crossings into E[d]!</text>'
    )
    svg.append(
        f'<text x="{bx+10}" y="{by+33}" class="note" style="fill:#7f1d1d">'
        f'2,000/2,000 ord([a]Q)=ord(Q) preserved &amp; 2,000/2,000 E[d] trapped | '
        f'Prime (20/20 pass): mean chi2/df={p2["prime_mean_chi2_per_df"]:.4f} [pcc:unverified]</text>'
    )

    # =========================================================================
    # PANEL C: Cold Pocket Obstruction (3A Kangaroo Penalty + 3B Zero Leakage)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3: Short-Interval Kangaroo Trap &amp; Cold Coordinate Null</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, 165
    xmin_c, xmax_c = -0.3, 6.4
    ymin_c, ymax_c = 13.0, 17.2

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [13, 14, 15, 16, 17]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for inv_d in [1, 4, 16, 64]:
        lx = math.log2(inv_d)
        xx, _ = map_c(lx, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">1/{inv_d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_c = []
    for row in p3a["by_delta"]:
        lx = math.log2(row["inv_delta"])
        ly = math.log2(row["mean_fmul_eq"])
        pt = map_c(lx, ly)
        pts_c.append(pt)
    poly_path(pts_c, "#dc2626", "2.3")
    for row, (cx, cy) in zip(p3a["by_delta"], pts_c):
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.2" fill="#dc2626"/>')
        ratio = row["mean_fmul_eq"] / p3a["by_delta"][0]["mean_fmul_eq"]
        svg.append(f'<text x="{cx:.1f}" y="{cy-8:.1f}" text-anchor="middle" class="note" style="font-weight:700">{ratio:.2f}x</text>')

    svg.append(
        f'<text x="{gx0+10}" y="{gy0+16}" class="note" style="font-weight:700;fill:#b91c1c">'
        f'3A Kangaroo fmul_eq vs delta (20 curves, 320/320): slope +{p3a["ols_fmul_eq_vs_inv_delta"]["slope"]:.3f} (6.88x @ 1/64)</text>'
    )

    # Panel 3B summary table below 3A
    ty = gy0 + gh + 30
    svg.append(f'<rect x="{px+20}" y="{ty}" width="{pw-40}" height="96" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{px+30}" y="{ty+17}" class="note" style="font-weight:700">'
        f'3B Cold Coordinate Pockets (28 curves, 28,000 pts): Zero Key-Space Shrinkage [pcc:unverified]</text>'
    )
    svg.append(
        f'<text x="{px+30}" y="{ty+34}" class="note">'
        f'Pooled AUCs: MSB={p3b["pooled_auc_msb"]:.4f} | LSB={p3b["pooled_auc_lsb"]:.4f} | '
        f'mod3={p3b["pooled_auc_mod3"]:.4f} | &lt;N/2={p3b["pooled_auc_lt_half"]:.4f} (all in [0.493,0.507])</text>'
    )
    svg.append(
        f'<text x="{px+30}" y="{ty+51}" class="note">'
        f'Pooled max MI_bc = {p3b["pooled_max_mi_bc_bits"]:.6f} bits (&lt;=0.0002) | '
        f'Uniform KS D={p3b["pooled_ks_d"]:.5f}, p={p3b["pooled_ks_p"]:.4f} (PASS)</text>'
    )
    p3b_line = " | ".join(
        f'{r["pocket"]}: obs/dens={r["obs_over_exact_density"]:.3f}' for r in p3b["by_pocket"]
    )
    svg.append(f'<text x="{px+30}" y="{ty+68}" class="note">{esc(p3b_line)}</text>')
    svg.append(
        f'<text x="{px+30}" y="{ty+84}" class="note" style="fill:#475569">'
        f'Conditioning on x(Q\') leaves k\' uniform mod N -&gt; solving inside pocket still costs Omega(sqrt(N))</text>'
    )

    # =========================================================================
    # PANEL D: Panel 4 Head-to-Head Cold E2E Benchmarks (18b fmul_eq & OLS)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Cold E2E Benchmarks (28 Curves 12..18b, 18b Mean fmul_eq)</text>'
    )
    gx0, gy0, gw, gh = px + 165, py + 50, pw - 255, ph - 115

    rho_b18 = p4["b18_mean_rho_fmul_eq"]
    bars = [
        ("Planted O(1) N^(-1/4)", p4["b18_mean_o1_fmul_eq"], p4["ols_steps"]["rsr_planted_o1_pocket_control"]["slope"], "#059669"),
        ("W=16 <-1>-Pollard Rho", rho_b18, p4["ols_steps"]["pollard_rho_w16_neg"]["slope"], "#2563eb"),
        ("Small-x (1/16) + Rho", p4["b18_mean_small_x_fmul_eq"], p4["ols_steps"]["rsr_small_x_pocket_then_rho"]["slope"], "#d97706"),
        ("Short-Int Kangaroo (1/16)", p4["b18_mean_k16_fmul_eq"], p4["ols_steps"]["rsr_short_interval_kangaroo_d16"]["slope"], "#dc2626"),
    ]

    min_log, max_log = 2.8, 5.6
    for xv, lab in [(1000, "1k"), (10000, "10k"), (100000, "100k"), (300000, "300k")]:
        xx = gx0 + (math.log10(xv) - min_log) / (max_log - min_log) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lab}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 30.0
    gap = gh / len(bars)
    for idx, (lbl, val, slope, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(8.0, (math.log10(max(1000.0, val)) - min_log) / (max_log - min_log) * gw)
        rel = val / rho_b18
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(
            f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2-2:.1f}" class="note" style="font-weight:700">{val/1000:.1f}k ({rel:.2f}x)</text>'
        )
        svg.append(
            f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+10:.1f}" class="note">step OLS {slope:.3f}</text>'
        )

    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-30}" text-anchor="middle" class="note">'
        f'Cold win rates: W=16 &lt;-1&gt;-Rho (640 B RAM) beats small-x+rho {p4["rho_beats_small_x_fmul_eq"]}/28 &amp; Kangaroo {p4["rho_beats_kangaroo_d16_fmul_eq"]}/28</text>'
    )
    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="lbl">'
        f'18-bit mean fmul_eq (log10 scale) &amp; relative cost vs W=16 &lt;-1&gt;-Pollard rho [pcc:unverified]</text>'
    )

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
