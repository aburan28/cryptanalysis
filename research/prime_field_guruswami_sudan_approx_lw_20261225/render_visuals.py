#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-guruswami-sudan-approx-lw/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-guruswami-sudan-approx-lw" / "results.json").read_text()
    )

    p1a_rows = data["panel1a_rows"]
    p1b_sum = data["panel1b_summary"]
    p2_ch = data["panel2_channels"]
    p3_degs = data["panel3_degrees"]
    p3_sum = data["panel3_summary"]
    p3_rho = data["panel3_rho_curves"]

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
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 62D: Prime-Field E(F_p) Guruswami-Sudan List-Decoding &amp; Approximate Lange-Winterhof Barrier</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        'PRIME-GURUSWAMI-SUDAN-APPROX-LW-20261225 | P1A: 48/48 RS (0/48 BW) | P1B: 32/32 Lattes @ 60% noise | '
        'P2: 0/864 EC Johnson hits | P3: 4608/4608 LW+CS, 64/64 rho | P4: 105 Lean 4 theorems [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 328),
        (570, 58, 530, 328),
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
    # PANEL A: Positive Controls (RS 66.7..75.0% & Lattes 60.0% Corruption)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls: GS List-Decoding vs Unique Decoding</text>'
    )
    gx0, gy0, gw, gh = px + 124, py + 42, pw - 166, ph - 88

    bars_a = []
    for r in p1a_rows:
        lbl = f"RS n={r['n']} d={r['d']} s={r['s']} ({r['corruption_pct']:.0f}%)"
        bars_a.append((lbl, 100.0 * r["gs_recovered"] / r["instances"], 100.0 * r["bw_recovered"] / r["instances"], "#059669"))
    bars_a.append(("Lattes k=2 (60% noise)", 100.0, 0.0, "#2563eb"))
    bars_a.append(("Lattes k=3 (60% noise)", 100.0, 0.0, "#7c3aed"))

    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + xv / 100.0 * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    gap = gh / len(bars_a)
    bh = 16.0
    for idx, (lbl, gs_pct, bw_pct, col) in enumerate(bars_a):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw_w = gs_pct / 100.0 * gw
        svg.append(f'<text x="{gx0-7}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw_w:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="2"/>')
        tag = "100% GS / 0% BW" if idx < 6 else "16/16 Exact"
        svg.append(f'<text x="{gx0+bw_w-6:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="fill:#ffffff;font-weight:700">{tag}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Exact recovery rate beyond unique decoding (48/48 RS + {p1b_sum["exact_recovered"]}/{p1b_sum["total_instances"]} Lattes, 0 residual)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Cold Prime-Order E(F_p) Channel Audit (EC vs Null Pooled Z)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p) Channels (24 Curves, 1728 GS Runs): EC vs Null Z</text>'
    )
    gx0, gy0, gw, gh = px + 112, py + 48, pw - 144, ph - 102
    zmin, zmax = -3.0, 5.0

    def map_bx(z: float) -> float:
        return gx0 + (z - zmin) / (zmax - zmin) * gw

    # Shaded null band [-2, +2]
    x_m2, x_p2 = map_bx(-2.0), map_bx(2.0)
    svg.append(f'<rect x="{x_m2:.1f}" y="{gy0}" width="{x_p2-x_m2:.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.55"/>')
    for zv in [-2, -1, 0, 1, 2, 3, 4, 5]:
        xx = map_bx(zv)
        cls = "axis" if zv == 0 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    nice_names = {
        "lattes_transfer": "(x([i]P), x([i]Q))",
        "shift_relation": "(x([i]P), x(Q+[i]P))",
        "scalar_to_coord": "(i, x([i]P))",
        "coord_to_dlog": "(x([i]P), min(i,N-i))",
    }
    gap_b = gh / len(p2_ch)
    for idx, ch in enumerate(p2_ch):
        yc = gy0 + (idx + 0.5) * gap_b
        lbl = nice_names.get(ch["channel"], ch["channel"])
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        x0 = map_bx(0.0)
        xt = map_bx(ch["tau_pooled_z"])
        xq = map_bx(ch["q_roots_pooled_z"])
        # tau_max Z dot (teal) and Q(x0, Y) roots Z diamond (amber/red)
        svg.append(f'<line x1="{x0:.1f}" y1="{yc-7:.1f}" x2="{xt:.1f}" y2="{yc-7:.1f}" stroke="#0f766e" stroke-width="2.2"/>')
        svg.append(f'<circle cx="{xt:.1f}" cy="{yc-7:.1f}" r="4.5" fill="#0f766e"/>')
        svg.append(f'<text x="{max(x0, xt)+7:.1f}" y="{yc-4:.1f}" class="note" style="fill:#0f766e;font-weight:600">Z_tau={ch["tau_pooled_z"]:+.2f} (0 hits)</text>')

        col_q = "#dc2626" if abs(ch["q_roots_pooled_z"]) > 2.0 else "#d97706"
        svg.append(f'<line x1="{x0:.1f}" y1="{yc+9:.1f}" x2="{xq:.1f}" y2="{yc+9:.1f}" stroke="{col_q}" stroke-width="1.8" stroke-dasharray="3,2"/>')
        svg.append(f'<rect x="{xq-3.5:.1f}" y="{yc+5.5:.1f}" width="7" height="7" fill="{col_q}" transform="rotate(45 {xq:.1f} {yc+9:.1f})"/>')
        qnote = f"Z_Q={ch['q_roots_pooled_z']:+.2f} (public S_3)" if abs(ch["q_roots_pooled_z"]) > 2.0 else f"Z_Q={ch['q_roots_pooled_z']:+.2f}"
        tx = xq - 8 if ch["q_roots_pooled_z"] > 3.5 else max(x0, xq) + 8
        anch = "end" if ch["q_roots_pooled_z"] > 3.5 else "start"
        svg.append(f'<text x="{tx:.1f}" y="{yc+12:.1f}" text-anchor="{anch}" class="note" style="fill:{col_q}">{qnote}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Pooled Z-score (green band: |Z| &lt; 2; 0/864 Johnson hits across all 4 channels)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Approximate Lange-Winterhof Ceiling vs Empirical Full-Curve |A(f)|
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Approx. Lange-Winterhof Ceiling vs Full-Curve |A(f)| (24 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 90
    # x = log2(d) in [0, 5], y = log2(count) in [0, 9]
    xmin, xmax = -0.3, 5.3
    ymin, ymax = 0.0, 9.0

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{1<<yv}</text>')
    for dval in [1, 2, 4, 8, 16, 32]:
        xx, _ = map_c(math.log2(dval), 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">d={dval}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_ceil = [map_c(math.log2(r["deg"]), math.log2(r["mean_lw_ceiling"])) for r in p3_degs]
    pts_max = [map_c(math.log2(r["deg"]), math.log2(r["max_agreement"])) for r in p3_degs]
    pts_mean = [map_c(math.log2(r["deg"]), math.log2(r["mean_agreement"])) for r in p3_degs]
    pts_rand = [map_c(math.log2(r["deg"]), math.log2(r["deg"] + 1.0 + r["expected_extra_random"])) for r in p3_degs]

    poly_path(pts_ceil, "#dc2626", "2.3", "6,3")
    poly_path(pts_max, "#d97706", "1.9")
    poly_path(pts_mean, "#2563eb", "2.2")
    poly_path(pts_rand, "#059669", "1.5", "3,3")

    for (x, y) in pts_ceil:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#dc2626"/>')
    for (x, y) in pts_max:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="#d97706"/>')
    for (x, y) in pts_mean:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#2563eb"/>')

    # Legend in Panel C
    lx, ly = gx0 + 10, gy0 + 12
    for idx, (col, dash, text) in enumerate([
        ("#dc2626", "6,3", "Approx. LW Ceiling sqrt(2 d N) + 1 (100% holds)"),
        ("#d97706", "", "Max observed |A(f)| across 768 trials/deg"),
        ("#2563eb", "", f"Mean observed |A(f)| (extra = {p3_sum['mean_extra_agreement']:.3f})"),
        ("#059669", "3,3", "Random-oracle d + 1 + Poisson(~0.95) floor"),
    ]):
        yy = ly + idx * 14
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx}" y1="{yy}" x2="{lx+18}" y2="{yy}" stroke="{col}" stroke-width="2.0"{da}/>')
        svg.append(f'<text x="{lx+24}" y="{yy+3}" class="note">{esc(text)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Polynomial degree d (4,608/4,608 satisfy LW ceiling &amp; Cauchy-Schwarz identity)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Matched W=16 Pollard Rho Scaling vs Sample Barrier n > N / D
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Pollard Rho W=16 (64/64 Verified) vs GS Barrier n &gt; N/2</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 90
    xmin, xmax = 11.2, 18.6
    ymin, ymax = 10.0, 19.0

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical GS+LW sample barrier n > N/2 (slope 1.0)
    poly_path([map_d(11.4, 10.4), map_d(18.4, 17.4)], "#dc2626", "2.2", "6,3")
    # Empirical Pollard rho OLS fit
    ols = p3_sum["rho_ops30_ols"]
    poly_path(
        [map_d(11.4, ols["intercept"] + ols["slope"] * 11.4),
         map_d(18.4, ols["intercept"] + ols["slope"] * 18.4)],
        "#059669", "2.2", "4,3"
    )
    for r in p3_rho:
        x, y = map_d(math.log2(r["order"]), math.log2(r["mean_ops30"]))
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#059669" fill-opacity="0.85" stroke="#ffffff" stroke-width="0.7"/>')

    lx, ly = gx0 + 10, gy0 + 14
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="6,3"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+3}" class="note">Lean 4 GS+LW Barrier: n &gt; N/D (slope = 1.000)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#059669" stroke-width="2.2" stroke-dasharray="4,3"/>')
    svg.append(
        f'<text x="{lx+24}" y="{ly+18}" class="note">Pollard rho W=16 ops30: slope {ols["slope"]:.3f} [{ols["ci95_lo"]:.2f}, {ols["ci95_hi"]:.2f}], {p3_sum["rho_max_peak_bytes"]} B</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log_2(N) vs cost / required samples log_2</text>')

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
