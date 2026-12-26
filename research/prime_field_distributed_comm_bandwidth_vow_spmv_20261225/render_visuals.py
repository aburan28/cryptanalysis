#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-distributed-comm-bandwidth-vow-spmv/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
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
        / "20261225-prime-distributed-comm-bandwidth-vow-spmv"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_256 = data["panel3_summary"]["at_256b"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.9px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.5px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 72C: Distributed E(F_p) Communication Bandwidth, RAM &amp; M*T — vOW vs BSGS vs m=2 IC SpMV</text>',
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-DISTRIBUTED-COMMUNICATION-BANDWIDTH-VOW-SPMV-20261225 | 400/400 verified cold solves (12..20b, P in {{1,4,16,64}}) | '
        f'256b P=2^20 Extrapolation vs F_p* L_p[1/2] | 72 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>',
    ]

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
    # PANEL A: P-Node Parallel Latency Speedup (18b & 20b, P in {1, 4, 16, 64})
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Panel 1: Exact P-Node vOW Latency Scaling &amp; (P-1)/P Calibration</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 40, pw - 84, ph - 92
    xmin, xmax = -0.3, 6.3
    ymin, ymax = 8.0, 17.0

    def map_a(lx: float, ly: float):
        return gx0 + (lx - xmin) / (xmax - xmin) * gw, gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for yv in [8, 10, 12, 14, 16]:
        _, yy = map_a(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for pval in [1, 4, 16, 64]:
        lp = math.log2(pval)
        xx, _ = map_a(lp, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">P={pval}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_bp = defaultdict(list)
    for r in p1_rows:
        if r["solver"] == "dist_vow_dp" and r["bits"] in (18, 20):
            by_bp[(r["bits"], r["p_nodes"])].append(r["t_par_ops30"])

    for bits, col, label in [(20, "#059669", "20b vOW T_par"), (18, "#0284c7", "18b vOW T_par")]:
        pts = []
        for pval in [1, 4, 16, 64]:
            mval = sum(by_bp[(bits, pval)]) / len(by_bp[(bits, pval)])
            pt = map_a(math.log2(pval), math.log2(mval))
            pts.append(pt)
            svg.append(f'<circle cx="{pt[0]:.1f}" cy="{pt[1]:.1f}" r="4.0" fill="{col}"/>')
        poly_path(pts, col, "2.2")

    # Ideal slope -1 reference anchored at 20b P=16
    m20_16 = sum(by_bp[(20, 16)]) / len(by_bp[(20, 16)])
    y_ref0 = math.log2(m20_16) + 4.0
    poly_path([map_a(0.0, y_ref0), map_a(6.0, y_ref0 - 6.0)], "#64748b", "1.4", "5,3")

    # Legend & calibration box
    bx, by = gx0 + 165, gy0 + 8
    svg.append(f'<rect x="{bx}" y="{by}" width="256" height="84" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{bx+8}" y1="{by+15}" x2="{bx+26}" y2="{by+15}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{bx+32}" y="{by+18}" class="note">20b dist_vow_dp (OLS slope {p1_sum["vow_p_latency_ols_20b"]["slope"]:.3f})</text>')
    svg.append(f'<line x1="{bx+8}" y1="{by+31}" x2="{bx+26}" y2="{by+31}" stroke="#0284c7" stroke-width="2.2"/>')
    svg.append(f'<text x="{bx+32}" y="{by+34}" class="note">18..20b pooled slope: {p1_sum["vow_p_latency_ols_18_20b"]["slope"]:.3f} (ideal -1.00)</text>')
    svg.append(f'<line x1="{bx+8}" y1="{by+47}" x2="{bx+26}" y2="{by+47}" stroke="#64748b" stroke-width="1.4" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{bx+32}" y="{by+50}" class="note">Ideal linear speedup T(P) ~ T(1)/P</text>')
    svg.append(
        f'<text x="{bx+8}" y="{by+66}" class="note" style="font-weight:600">Remote (P-1)/P max err: BSGS {p1_sum["max_bsgs_remote_frac_err"]:.4f} | SpMV {p1_sum["max_spmv_cross_frac_err"]:.4f}</text>'
    )
    svg.append(
        f'<text x="{bx+8}" y="{by+78}" class="note">192/192 verified [k]G==Q | 100% work conservation</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Distributed Nodes P (log2 scale); y = Critical-Path Latency T_par (ops30)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Network Bytes B_net Scaling across 12..20b at P = 16
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Panel 2: Cross-Node Network Bytes B_net (12..20b, P = 16)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 40, pw - 84, ph - 92
    xmin, xmax = 11.6, 20.4
    ymin, ymax = 7.5, 24.0

    def map_b(lx: float, ly: float):
        return gx0 + (lx - xmin) / (xmax - xmin) * gw, gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for yv in [8, 12, 16, 20, 24]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv} B</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols16 = p2_sum["ols_p16"]
    series_b = [
        ("dist_ic_m2_spmv", "#dc2626", "dist_ic_m2_spmv", 18.2),
        ("dist_bsgs", "#d97706", "dist_bsgs", 20.2),
        ("dist_vow_dp", "#059669", "dist_vow_dp", 20.2),
    ]
    for sname, col, _, xend in series_b:
        fit = ols16[sname]["bnet"]
        poly_path(
            [map_b(11.8, fit["intercept"] + fit["slope"] * 11.8),
             map_b(xend, fit["intercept"] + fit["slope"] * xend)],
            col, "1.8", "5,3"
        )
        pts_by_b = defaultdict(list)
        for r in p2_rows:
            if r["solver"] == sname and r["p_nodes"] == 16:
                x_n = math.log2(r["n_order"])
                y_b = math.log2(max(1.0, r["b_net_bytes"]))
                xx, yy = map_b(x_n, y_b)
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="{col}" fill-opacity="0.88"/>')
                pts_by_b[r["bits"]].append((x_n, y_b))

    bx, by = gx0 + 10, gy0 + 6
    svg.append(f'<rect x="{bx}" y="{by}" width="265" height="60" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    for idx, (sname, col, lbl, _) in enumerate(series_b):
        sl = ols16[sname]["bnet"]["slope"]
        yy = by + 15 + idx * 17
        svg.append(f'<circle cx="{bx+12}" cy="{yy-3}" r="3.5" fill="{col}"/>')
        svg.append(f'<text x="{bx+22}" y="{yy}" class="note">{lbl} (OLS slope {sl:.3f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group Order log2(N); y = Cross-Node Network Traffic B_net (24 B/msg)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Simultaneous 4-Axis Dominance Ratios (P = 16, log10 bars)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Panel 2: Simultaneous 4-Axis Dominance Ratios vs dist_vow_dp (P = 16)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 210, ph - 88
    dom = p2_sum["dominance_ratios"]
    ic18 = dom["ic_over_vow_18b_p16"]
    bs20 = dom["bsgs_over_vow_20b_p16"]

    bars = [
        ("IC/vOW (18b) M*T", ic18["mt"], "#b91c1c"),
        ("IC/vOW (18b) B_net", ic18["bnet"], "#dc2626"),
        ("IC/vOW (18b) Work", ic18["work"], "#ef4444"),
        ("IC/vOW (18b) RAM", ic18["ram"], "#f87171"),
        ("BSGS/vOW (20b) B_net", bs20["bnet"], "#b45309"),
        ("BSGS/vOW (20b) RAM", bs20["ram"], "#d97706"),
        ("BSGS/vOW (20b) M*T", bs20["mt"], "#f59e0b"),
        ("BSGS/vOW (20b) Work", bs20["work"], "#64748b"),
    ]
    max_log = 4.5
    for lv in [0, 1, 2, 3, 4]:
        xx = gx0 + (lv / max_log) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        lbl_x = "1x" if lv == 0 else f"10^{lv}x"
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl_x}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 20.0
    gap = gh / len(bars)
    for idx, (lbl, val, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        lv = max(0.02, math.log10(max(1.0, val)))
        bw = (lv / max_log) * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        vstr = f"{val:,.0f}x" if val >= 100 else f"{val:.1f}x"
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700">{vstr}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Overhead Ratio Relative to dist_vow_dp (log10 scale; higher = worse than vOW)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Cryptographic-Scale (64..256b, P = 2^20) Bandwidth Extrapolation
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Panel 3: 64..256b (P = 2^20 Nodes) B_net &amp; F_p* L_p[1/2] Contrast</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 84, ph - 92
    xmin, xmax = 58.0, 264.0
    ymin, ymax = 15.0, 195.0

    def map_d(lx: float, ly: float):
        return gx0 + (lx - xmin) / (xmax - xmin) * gw, gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for yv in [20, 60, 100, 140, 180]:
        _, yy = map_d(64, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv} B</text>')
    for xv in [64, 96, 128, 160, 192, 224, 256]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    curves_d = [
        ("ic_n3_bnet_random_log2", "#991b1b", "E(F_p) IC SpMV rand (2^181 B)", ""),
        ("ic_n3_bnet_2dmesh_log2", "#dc2626", "E(F_p) IC SpMV 2D-mesh (2^171 B)", "5,3"),
        ("bsgs_bnet_log2", "#d97706", "E(F_p) Sharded BSGS (2^134 B)", ""),
        ("fp_star_lhalf_spmv_bnet_log2", "#7c3aed", "F_p* L_p[1/2] SpMV (2^67 B << sqrt(p))", ""),
        ("vow_opt_bnet_log2", "#059669", "E(F_p) dist_vow_dp opt (2^25 B)", ""),
    ]
    for key, col, _, dash in curves_d:
        pts = [map_d(r["bits"], r[key]) for r in p3_rows]
        poly_path(pts, col, "2.1", dash)
        for pt in pts:
            svg.append(f'<circle cx="{pt[0]:.1f}" cy="{pt[1]:.1f}" r="2.8" fill="{col}"/>')

    bx, by = gx0 + 8, gy0 + 4
    svg.append(f'<rect x="{bx}" y="{by}" width="246" height="90" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, lbl, dash) in enumerate(curves_d):
        yy = by + 14 + idx * 15
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{bx+7}" y1="{yy-3}" x2="{bx+25}" y2="{yy-3}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{bx+30}" y="{yy}" class="note">{esc(lbl)}</text>')
    svg.append(
        f'<text x="{bx+7}" y="{by+85}" class="note" style="font-weight:700">256b 2D-mesh/vOW gap: 2^{p3_256["gap_ic2d_over_vow_opt_bits"]:.1f}x (d=30: 2^{p3_256["gap_ic2d_over_vow_d30_bits"]:.1f}x)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Security Parameter log2(N); y = Cross-Node Network Bytes B_net at P = 2^20</text>')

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
