#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-parallel-collision-vw-multitarget/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-parallel-collision-vw-multitarget" / "results.json").read_text()
    )

    p1 = data["panel1"]
    p2 = data["panel2"]
    p3b = data["panel3b"]
    p4 = data["panel4"]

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
        '<text x="24" y="27" class="title">Wave 84D: VW P-Processor DP Collision Search, Multi-Target Dichotomy &amp; Single-Target Conservation</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225 (EXP-PPVW-001) | 28 prime-order E(F_p) curves (12..18b), 100% verified | '
        '123 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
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
    # PANEL A: Panel 1 — Wall Depth vs Total Work across P in {1,2,4,8,16,32}
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: VW Wall Depth vs Total Work (20 Curves, 14..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = -0.2, 5.2
    ymin, ymax = 2.5, 9.0

    def map_a(lx: float, ly: float):
        return gx0 + (lx - xmin) / (xmax - xmin) * gw, gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for yv in [3, 4, 5, 6, 7, 8, 9]:
        _, yy = map_a(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for idx, p_cnt in enumerate(p1["processors"]):
        xx, _ = map_a(idx, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">P={p_cnt}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    wall_d1_pts = [map_a(i, math.log2(v)) for i, v in enumerate(p1["d1_mean_wall_by_p"])]
    work_d1_pts = [map_a(i, math.log2(v)) for i, v in enumerate(p1["d1_mean_work_by_p"])]
    work_d3_pts = [map_a(i, math.log2(v)) for i, v in enumerate(p1["d3_mean_work_by_p"])]
    poly_path(wall_d1_pts, "#059669", "2.2")
    poly_path(work_d1_pts, "#dc2626", "2.2")
    poly_path(work_d3_pts, "#d97706", "1.9", "5,3")
    for x, y in wall_d1_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#059669" stroke="#fff" stroke-width="0.6"/>')
    for x, y in work_d1_pts:
        svg.append(f'<rect x="{x-3.2:.1f}" y="{y-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>')
    for x, y in work_d3_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#d97706" stroke="#fff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+112}" width="268" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+125}" r="3.5" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+128}" class="note">Wall depth T_wall (d=1): {p1["d1_p32_wall_speedup"]:.1f}x at P=32 (slope {p1["d1_wall_ols_in_p"]["slope"]:.3f})</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+137}" width="6" height="6" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+143}" class="note">Total work W (d=1): {p1["d1_p32_work_ratio"]:.2f}x at P=32 (VW R^2={p1["d1_bits_p_vw_formula_r2_direct"]:.3f})</text>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+156}" r="3.0" fill="#d97706"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+159}" class="note">Total work W (d=3): +P/theta tail (VW R^2={p1["d3_mean_vw_formula_r2"]:.3f})</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Parallel processors P (log2 scale)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Steps (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 — Multi-Target Scaling across M in {1, 4, 16, 64}
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: Multi-Target Dichotomy (M in {{1, 4, 16, 64}})</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = -0.3, 6.3
    ymin, ymax = -3.8, 3.6

    def map_b(lx: float, ly: float):
        return gx0 + (lx - xmin) / (xmax - xmin) * gw, gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for yv in [-3, -2, -1, 0, 1, 2, 3]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for m_cnt in p2["target_counts"]:
        lm = math.log2(m_cnt)
        xx, _ = map_b(lm, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">M={m_cnt}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    mxs = [math.log2(m) for m in p2["target_counts"]]
    pts_mofm_tot = [map_b(lx, math.log2(v)) for lx, v in zip(mxs, p2["mofm_norm_total_by_m"])]
    pts_mofm_per = [map_b(lx, math.log2(v)) for lx, v in zip(mxs, p2["mofm_norm_per_target_by_m"])]
    pts_pre_on = [map_b(lx, math.log2(v)) for lx, v in zip(mxs, p2["precomp_1ofm_norm_online_by_m"])]
    pts_cold = [map_b(lx, math.log2(v)) for lx, v in zip(mxs, p2["cold_1ofm_norm_total_by_m"])]

    poly_path(pts_mofm_tot, "#7c3aed", "2.1", "5,3")
    poly_path(pts_mofm_per, "#059669", "2.3")
    poly_path(pts_pre_on, "#0284c7", "2.1")
    poly_path(pts_cold, "#dc2626", "2.2")

    for pts, col in [(pts_mofm_tot, "#7c3aed"), (pts_mofm_per, "#059669"), (pts_pre_on, "#0284c7"), (pts_cold, "#dc2626")]:
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="{col}" stroke="#fff" stroke-width="0.6"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="286" height="68" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.3" fill="#7c3aed"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+21}" class="note">M-of-M total W/sqrt(N): slope +{p2["mofm_total_ols_in_m"]["slope"]:.3f} (O(sqrt(MN)))</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+33}" r="3.3" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+36}" class="note">Cold 1-of-M total: slope +{p2["cold_1ofm_total_ols_in_m"]["slope"]:.3f} ({p2["cold_1ofm_m64_work_ratio"]:.2f}x at M=64, NO win)</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+48}" r="3.3" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+51}" class="note">M-of-M per-target W/(M sqrt(N)): slope {p2["mofm_per_target_ols_in_m"]["slope"]:.3f} ({p2["mofm_m64_per_target_speedup"]:.1f}x win)</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+63}" r="3.3" fill="#0284c7"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+66}" class="note">Precomp 1-of-M online: slope {p2["precomp_1ofm_online_ols_in_m"]["slope"]:.3f} ({p2["precomp_1ofm_m64_online_speedup"]:.1f}x online)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Independent target count M (log2 scale)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Normalized work / sqrt(N) (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Panel 4 — 28-Curve Scaling Across 12..18b
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. E2E Scaling (28 Curves 12..18b): Conservation vs Multi-Target</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 1.0, 12.2

    def map_c(lx: float, ly: float):
        return gx0 + (lx - xmin) / (xmax - xmin) * gw, gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for yv in [2, 4, 6, 8, 10, 12]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_c = [
        ("fake64_steps", "ols_fake64_total", "#dc2626", "Fake M=64 shifted (total)"),
        ("p16_total_steps", "ols_p16_total", "#d97706", "P=16 DP (total work)"),
        ("p1_steps", "ols_p1_total", "#334155", "P=1 single-target"),
        ("mofm64_per_target", "ols_mofm64_per_target", "#059669", "Genuine 64-of-64 (per-tgt)"),
        ("p16_wall_depth", "ols_p16_wall", "#0284c7", "P=16 DP (wall depth)"),
    ]
    rows = p4["curve_rows"]
    for key, ols_key, col, _ in series_c:
        fit = p4[ols_key]
        poly_path(
            [map_c(11.7, fit["intercept"] + fit["slope"] * 11.7),
             map_c(18.3, fit["intercept"] + fit["slope"] * 18.3)],
            col, "1.8", "4,3"
        )
        for r in rows:
            xx, yy = map_c(math.log2(r["n"]), math.log2(max(1.0, r[key])))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.5" fill="{col}" fill-opacity="0.82"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="244" height="78" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, ols_key, col, label) in enumerate(series_c):
        fit = p4[ols_key]
        yy = gy0 + 16 + idx * 14
        svg.append(f'<circle cx="{gx0+15}" cy="{yy-3}" r="3.0" fill="{col}"/>')
        svg.append(f'<text x="{gx0+23}" y="{yy}" class="note">{esc(label)}: slope {fit["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Steps / wall depth (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3B & Panel 4 — Work Ratios vs P=1 & Fake k-Cancellation
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Relative Work vs P=1 &amp; Fake M=64 k-Cancellation Collapse</text>'
    )
    gx0, gy0, gw, gh = px + 168, py + 44, pw - 210, ph - 96

    bars = [
        ("P=16 wall depth (speedup)", 1.0 / p4["mean_p16_wall_speedup"], f'{p4["mean_p16_wall_speedup"]:.1f}x faster (wall)', "#0284c7"),
        ("Precomp 1-of-64 (online)", 1.0 / p4["mean_pre1of64_online_speedup"], f'{p4["mean_pre1of64_online_speedup"]:.1f}x online (tot 8x)', "#0ea5e9"),
        ("Genuine 64-of-64 (/target)", 1.0 / p4["mean_mofm64_per_target_speedup"], f'{p4["mean_mofm64_per_target_speedup"]:.2f}x per-tgt win', "#059669"),
        ("P=1 single-target baseline", 1.0, "1.00x baseline", "#475569"),
        ("P=16 DP (TOTAL work)", p4["mean_p16_work_ratio"], f'{p4["mean_p16_work_ratio"]:.2f}x (conserved)', "#d97706"),
        ("Cold 1-of-64 (TOTAL work)", p4["mean_cold1of64_work_ratio"], f'{p4["mean_cold1of64_work_ratio"]:.2f}x (0 speedup)', "#ea580c"),
        ("Fake M=64 bal (TOTAL)", p4["mean_fake64_work_ratio"], f'{p4["mean_fake64_work_ratio"]:.2f}x (100% x-cancel)', "#dc2626"),
        ("Fake M=64 unif (TOTAL)", p3b["uniform_mean_work_ratio_vs_m1"], f'{p3b["uniform_mean_work_ratio_vs_m1"]:.2f}x ({p3b["uniform_waste_fraction"]*100:.1f}% waste)', "#991b1b"),
    ]

    # Log10 ratio axis from 0.05x (-1.3) to 12x (+1.08)
    lo_log, hi_log = -1.35, 1.15
    def map_d_x(val: float):
        lv = max(lo_log, min(hi_log, math.log10(max(1e-3, val))))
        return gx0 + (lv - lo_log) / (hi_log - lo_log) * gw

    for tick_v, tick_lbl in [(0.1, "0.1x"), (0.25, "0.25x"), (1.0, "1.0x"), (2.0, "2x"), (8.0, "8x")]:
        xx = map_d_x(tick_v)
        cls = "axis" if tick_v == 1.0 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{tick_lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    x_one = map_d_x(1.0)
    gap = gh / len(bars)
    bh = 18.0
    for idx, (lbl, val, annot, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        xv = map_d_x(val)
        rx = min(x_one, xv)
        rw = max(4.0, abs(xv - x_one))
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{rx:.1f}" y="{yy:.1f}" width="{rw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        if val < 1.0:
            svg.append(f'<text x="{x_one+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600;fill:{col}">{esc(annot)}</text>')
        else:
            svg.append(f'<text x="{xv+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600;fill:{col}">{esc(annot)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Ratio relative to P=1 single-target (left &lt; 1x faster, right &gt; 1x slower)</text>'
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
