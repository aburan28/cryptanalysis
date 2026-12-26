#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-kangaroo-gpr-cheon-interval/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-kangaroo-gpr-cheon-interval" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2 = data["panel2_summary"]
    p2_wrows = data["panel2_width_rows"]
    p3 = data["panel3_summary"]

    W, H = 1120, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 64C: Prime-Field E(F_p) Bounded-Interval ECDLP — Live Cheon O(N^(1/3)) vs Kangaroo/GPR Frontier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225 | P1: 84/84 Cheon vs Rho (16..28b) | '
        f'P2: 768/768 Bounded-Interval Solves (W=2^12..2^24) | '
        f'P3: 16,384+1,047 Short-Exp Audit | P4: 95 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 332),
        (570, 56, 530, 332),
        (20, 404, 530, 344),
        (570, 404, 530, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 — Live Cheon d|(N-1) vs Cold W=16 Pollard Rho (16..28b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Live Cheon d|(N-1) vs Cold Pollard Rho (16..28b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 15.3, 29.2
    ymin, ymax = 5.0, 16.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14, 16]:
        _, yy = map_a(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [16, 18, 20, 22, 24, 26, 28]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    for ols, col, dash in [
        (p1["ols_rho_ec_ops"], "#dc2626", "5,3"),
        (p1["ols_cheon_ec_ops"], "#2563eb", "5,3"),
        (p1["ols_cheon_steps"], "#059669", "5,3"),
    ]:
        poly_path(
            [
                map_a(15.8, ols["intercept"] + ols["slope"] * 15.8),
                map_a(28.8, ols["intercept"] + ols["slope"] * 28.8),
            ],
            col,
            "1.8",
            dash,
        )

    for r in p1_rows:
        l2n = math.log2(r["order"])
        for key, col in [
            ("mean_rho_ec_ops", "#dc2626"),
            ("mean_cheon_ec_ops", "#2563eb"),
            ("mean_cheon_steps", "#059669"),
        ]:
            cx, cy = map_a(l2n, math.log2(r[key]))
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.1" fill="{col}" fill-opacity="0.85"/>')

    # Legend A
    lx, ly = gx0 + 10, gy0 + 12
    for idx, (col, txt) in enumerate([
        ("#dc2626", f'Cold W=16 Pollard Rho EC ops (alpha={p1["ols_rho_ec_ops"]["slope"]:.4f})'),
        ("#2563eb", f'Cheon d|(N-1) Raw EC ops (alpha={p1["ols_cheon_ec_ops"]["slope"]:.4f}, 3.87x at 28b)'),
        ("#059669", f'Cheon d|(N-1) Exp Steps (alpha={p1["ols_cheon_steps"]["slope"]:.4f}, 24.6x at 28b)'),
    ]):
        yy = ly + idx * 14
        svg.append(f'<circle cx="{lx}" cy="{yy-3}" r="3.2" fill="{col}"/>')
        svg.append(f'<text x="{lx+8}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime group order log2(N) — 21 curves, 84/84 verified [k_rec]G == Q</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 — Bounded-Interval Scaling log2(Steps) vs log2(W)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Bounded-Interval Scaling: All 4 Cold Solvers Locked at Omega(sqrt(W))</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 11.2, 24.8
    ymin, ymax = 5.5, 14.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 16, 20, 24]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    solver_styles = [
        ("pollard_2kangaroo", "Pollard 2-Kangaroo", "#dc2626"),
        ("four_kangaroo", "GPR 4-Kangaroo", "#d97706"),
        ("gpr_equivalence_kangaroo", "GPR Eq-Class Kangaroo", "#2563eb"),
        ("bsgs_centered_negation", "BSGS Centered Negation", "#059669"),
    ]
    slope_map = {s["solver"]: s["ols_w"]["slope"] for s in p2["solvers"]}
    for sname, disp, col in solver_styles:
        pts = []
        for r in p2_wrows:
            if r["solver"] == sname:
                pts.append(map_b(r["w_exp"], math.log2(r["mean_steps"])))
        poly_path(pts, col, "2.1")
        for cx, cy in pts:
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.5" fill="{col}"/>')

    # Reference 0.500 slope guide
    poly_path([map_b(12.0, 6.0), map_b(24.0, 12.0)], "#64748b", "1.1", "4,4")

    lx, ly = gx0 + 10, gy0 + 12
    for idx, (sname, disp, col) in enumerate(solver_styles):
        yy = ly + idx * 14
        svg.append(f'<line x1="{lx-4}" y1="{yy-3}" x2="{lx+8}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(
            f'<text x="{lx+12}" y="{yy}" class="note">{esc(disp)} (alpha_W={slope_map[sname]:.4f})</text>'
        )
    svg.append(
        f'<text x="{lx+12}" y="{ly+4*14}" class="note" style="fill:#64748b">Dashed guide: exact 1.00 * sqrt(W) (slope 0.5000)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Interval width W — 8 curves (24..32b), 768/768 verified solves</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 — Exact Normalized Step Constant S / sqrt(W) + Peak RAM
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Constant Hierarchy S / sqrt(W) &amp; Memory Separation (O(1) vs O(sqrt(W)))</text>'
    )
    gx0, gy0, gw, gh = px + 146, py + 44, pw - 178, ph - 98
    xmax_c = 2.45

    for xv in [0.0, 0.5, 1.0, 1.36, 1.71, 2.0]:
        xx = gx0 + (xv / xmax_c) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    s_info = {s["solver"]: s for s in p2["solvers"]}
    bars = [
        ("BSGS Centered Neg.", "bsgs_centered_negation", 1.000, "#059669", "O(sqrt(W))"),
        ("GPR Eq-Class Kang.", "gpr_equivalence_kangaroo", 1.361, "#2563eb", "O(1) DP"),
        ("GPR 4-Kangaroo", "four_kangaroo", 1.714, "#d97706", "O(1) DP"),
        ("Pollard 2-Kangaroo", "pollard_2kangaroo", 2.000, "#dc2626", "O(1) DP"),
    ]
    bh = 30.0
    gap = gh / len(bars)
    for idx, (lbl, key, th, col, mem_tag) in enumerate(bars):
        rec = s_info[key]
        val = rec["pooled_const"]
        se = rec["pooled_se"]
        ram_kb = rec["peak_ram_bytes"] / 1024.0
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = (val / xmax_c) * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2-2:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+10:.1f}" text-anchor="end" class="tick">{esc(mem_tag)} ({ram_kb:.1f} KiB)</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82" rx="3"/>')
        # Theory tick mark
        tx = gx0 + (th / xmax_c) * gw
        svg.append(f'<line x1="{tx:.1f}" y1="{yy-3:.1f}" x2="{tx:.1f}" y2="{yy+bh+3:.1f}" stroke="#0f172a" stroke-width="1.6"/>')
        # Error bar (+- 1.96 SE)
        ex1 = gx0 + ((val - 1.96 * se) / xmax_c) * gw
        ex2 = gx0 + ((val + 1.96 * se) / xmax_c) * gw
        my = yy + bh / 2.0
        svg.append(f'<line x1="{ex1:.1f}" y1="{my:.1f}" x2="{ex2:.1f}" y2="{my:.1f}" stroke="#0f172a" stroke-width="1.3"/>')
        svg.append(
            f'<text x="{ex2+5:.1f}" y="{my+3:.1f}" class="note" style="font-weight:600">{val:.3f} (th {th:.2f})</text>'
        )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Pooled S / sqrt(W) with 95% CI &amp; theoretical markers (black ticks)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 — Short-Exponent Indistinguishability |Z|-Score Profile
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Short-Exponent Indistinguishability: 6 Statistics (24 Curves, 16..24b)</text>'
    )
    gx0, gy0, gw, gh = px + 118, py + 44, pw - 150, ph - 98
    xmax_d = 3.5

    for xv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        xx = gx0 + (xv / xmax_d) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    # Threshold line at |Z| = 2.0
    x20 = gx0 + (2.0 / xmax_d) * gw
    svg.append(f'<line x1="{x20:.1f}" y1="{gy0}" x2="{x20:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{x20+4:.1f}" y="{gy0+10}" class="note" style="fill:#dc2626">|Z|=2.0 null band</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    wh = p3["w_half"]
    wq = p3["w_quarter"]
    stats_list = [
        ("Mean x(Q)/p", abs(wh["z_mean"]), abs(wq["z_mean"])),
        ("Var x(Q)/p", abs(wh["z_var"]), abs(wq["z_var"])),
        ("LSB / MSB", max(abs(wh["z_lsb"]), abs(wh["z_msb"])), max(abs(wq["z_lsb"]), abs(wq["z_msb"]))),
        ("Legendre (x|p)", abs(wh["z_leg"]), abs(wq["z_leg"])),
        ("16-Bin Chi^2", abs(wh["z_hist16"]), abs(wq["z_hist16"])),
        ("2-Sample KS", abs(wh["z_ks"]), abs(wq["z_ks"])),
        ("m=2 Smooth", abs(wh["z_m2"]), abs(wq["z_m2"])),
    ]
    gap_d = gh / len(stats_list)
    bh_d = 9.0
    for idx, (lbl, zh, zq) in enumerate(stats_list):
        yc = gy0 + idx * gap_d + gap_d / 2.0
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        w1 = max(2.0, (min(zh, xmax_d) / xmax_d) * gw)
        w2 = max(2.0, (min(zq, xmax_d) / xmax_d) * gw)
        svg.append(f'<rect x="{gx0}" y="{yc-bh_d-0.5:.1f}" width="{w1:.1f}" height="{bh_d:.1f}" fill="#2563eb" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<rect x="{gx0}" y="{yc+0.5:.1f}" width="{w2:.1f}" height="{bh_d:.1f}" fill="#0d9488" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<text x="{gx0+max(w1,w2)+5:.1f}" y="{yc+3:.1f}" class="tick">{zh:.2f} / {zq:.2f}</text>')

    # Legend D + Positive Control callout
    svg.append(f'<rect x="{gx0+145}" y="{gy0+gh-48}" width="180" height="42" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<rect x="{gx0+153}" y="{gy0+gh-39}" width="9" height="7" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+166}" y="{gy0+gh-33}" class="tick">W=N^0.50 (n=16,384; max {wh["max_abs_z"]:.2f})</text>')
    svg.append(f'<rect x="{gx0+153}" y="{gy0+gh-27}" width="9" height="7" fill="#0d9488"/>')
    svg.append(f'<text x="{gx0+166}" y="{gy0+gh-21}" class="tick">W=N^0.25 (n=1,047; max {wq["max_abs_z"]:.2f})</text>')
    svg.append(
        f'<text x="{gx0+153}" y="{gy0+gh-10}" class="tick" style="fill:#dc2626;font-weight:600">'
        f'Linear ctrl: |Z|={p3["linear_positive_control"]["max_abs_z"]:.1f} sigma</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">|Pooled Z|-score (short vs full-range; all 14 EC checks &lt; 2.0)</text>')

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
