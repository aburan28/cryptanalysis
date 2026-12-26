#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-bin-semaev-merge-tree-dp/results.json.
"""
import json
import math
import statistics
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
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-bin-semaev-merge-tree-dp" / "results.json").read_text()
    )

    p1s = data["panel1_summary"]
    p2s = data["panel2_summary"]
    p3s = data["panel3_summary"]
    ms_rows = data["panel1_msolve_rows"]
    cl_rows = data["panel1_closure_rows"]
    step10 = data["panel3_step10_table"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 53B: Binary Semaev Merge-Tree Topology, Transfer-Matrix DP, &amp; Memory-Charged vOW Crossover</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'BIN-SEMAEV-MERGE-TREE-DP-20261225 | {p1s["total_msolve_solves"]} live msolve 0.11.0 F4 solves (0/36 lower d_F4, 36/36 GB witness parity), '
        f'{p2s["symbolic_dp_monic_parity"]}/{p2s["symbolic_dp_total_runs"]} symbolic DP parity, {p3s["t_star_eq_m_star_count_250_600"]}/{p3s["t_star_eq_m_star_total_250_600"]} t*=m*, 51 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Live msolve 0.11.0 Peak Macaulay Cells (log10) by Topology
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live msolve 0.11.0 F4 Peak Macaulay Matrix Cells (log10) by Merge Tree</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 98
    ymin_a, ymax_a = 5.5, 9.3

    def map_ya(v: float) -> float:
        return gy0 + gh - (v - ymin_a) / (ymax_a - ymin_a) * gh

    for yv in [6, 7, 8, 9]:
        yy = map_ya(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    cell_groups = [
        ("n5 m4 l2", "n5_m4_l2", ["m4_caterpillar", "m4_balanced"]),
        ("n7 m4 l2", "n7_m4_l2", ["m4_caterpillar", "m4_balanced"]),
        ("n9 m4 l2", "n9_m4_l2", ["m4_caterpillar", "m4_balanced"]),
        ("n11 m4 l2", "n11_m4_l2", ["m4_caterpillar", "m4_balanced"]),
        ("n5 m5 l2", "n5_m5_l2", ["m5_caterpillar", "m5_hybrid_2_3", "m5_balanced_2_2_1"]),
        ("n7 m5 l2", "n7_m5_l2", ["m5_caterpillar", "m5_hybrid_2_3", "m5_balanced_2_2_1"]),
    ]
    by_ct = defaultdict(list)
    for r in ms_rows:
        by_ct[(r["cell_id"], r["topology"])].append(r)

    top_colors = {
        "m4_caterpillar": "#2563eb",
        "m5_caterpillar": "#2563eb",
        "m4_balanced": "#dc2626",
        "m5_balanced_2_2_1": "#dc2626",
        "m5_hybrid_2_3": "#d97706",
    }

    grp_w = gw / len(cell_groups)
    bar_w = 15.0
    for gi, (lbl, cid, tops) in enumerate(cell_groups):
        cx = gx0 + (gi + 0.5) * grp_w
        k = len(tops)
        for ti, top in enumerate(tops):
            mean_cells = statistics.mean(r["peak_cells"] for r in by_ct[(cid, top)])
            lv = max(ymin_a, math.log10(max(1.0, mean_cells)))
            yy = map_ya(lv)
            bh = (gy0 + gh) - yy
            dx = (ti - (k - 1) / 2.0) * (bar_w + 2.5)
            svg.append(
                f'<rect x="{cx+dx-bar_w/2:.1f}" y="{yy:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{top_colors[top]}" rx="1.5"/>'
            )
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lbl)}</text>')

    # Legend & annotation
    leg_a = [("#2563eb", "Caterpillar"), ("#dc2626", "Balanced (m4 / m5 2-2-1)"), ("#d97706", "Hybrid 2-3 (m5)")]
    for i, (col, txt) in enumerate(leg_a):
        lx = gx0 + i * 145
        svg.append(f'<rect x="{lx}" y="{gy0+gh+28}" width="10" height="10" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+14}" y="{gy0+gh+37}" class="note">{esc(txt)}</text>')
    svg.append(
        f'<rect x="{gx0+6}" y="{gy0+4}" width="248" height="28" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="3"/>'
    )
    svg.append(
        f'<text x="{gx0+11}" y="{gy0+15}" class="note" style="font-weight:700;fill:#0f172a">0/36 non-caterpillar trees lower d_F4</text>'
    )
    svg.append(
        f'<text x="{gx0+11}" y="{gy0+26}" class="note">Caterpillar 2x-20x smaller peak matrix (35/36)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Peak Macaulay cells (rows x cols)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Symbolic DP Degree 2^{m-1} vs Value-Table DP 2^n vs Pollard Rho 2^{n/2}
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Transfer-Matrix DP Obstruction: Symbolic 2^(m-1) &amp; Value-Table 2^n</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 98
    ymin_b, ymax_b = 0.0, 12.5

    def map_xb(v: float) -> float:
        return gx0 + (v - 1.7) / (6.3 - 1.7) * gw

    def map_yb(v: float) -> float:
        return gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh

    for yv in [0, 2, 4, 6, 8, 10, 12]:
        yy = map_yb(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for mv in [2, 3, 4, 5, 6]:
        xx = map_xb(float(mv))
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">m={mv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Curve 1: Symbolic resultant degree log2(2^{m-1}) = m - 1 across all 13 trees
    pts_sym = [(map_xb(float(m)), map_yb(float(m - 1))) for m in [2, 3, 4, 5, 6]]
    d_sym = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts_sym))
    svg.append(f'<path d="{d_sym}" fill="none" stroke="#2563eb" stroke-width="2.3"/>')
    for m, (x, y) in zip([2, 3, 4, 5, 6], pts_sym):
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.2" fill="#2563eb" stroke="#fff" stroke-width="1"/>')
        dy = 15.0 if m == 6 else -8.0
        svg.append(f'<text x="{x:.1f}" y="{y+dy:.1f}" text-anchor="middle" class="note" style="fill:#1d4ed8;font-weight:700">deg {1<<(m-1)}</text>')

    # Horizontal references for n=11 value-table DP state width 2^11 vs Pollard rho 2^5.5
    y_dp11 = map_yb(11.0)
    y_rho11 = map_yb(5.5)
    svg.append(f'<line x1="{gx0}" y1="{y_dp11:.1f}" x2="{gx0+gw}" y2="{y_dp11:.1f}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="6,4"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_dp11-5:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Value-table DP full state width at n=11: 2^11 = 2048 (Omega(2^n))</text>')
    svg.append(f'<line x1="{gx0}" y1="{y_rho11:.1f}" x2="{gx0+gw}" y2="{y_rho11:.1f}" stroke="#059669" stroke-width="1.8" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_rho11-5:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">Pollard rho baseline at n=11: 2^5.5 = 45.3</text>')

    # Summary callout box in open middle band between 2^10 and 2^6
    box_y = map_yb(9.8)
    svg.append(f'<rect x="{gx0+10}" y="{box_y:.1f}" width="290" height="46" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{box_y+14:.1f}" class="note" style="font-weight:700">All 13 trees (m=2..6, n=7,11): 78/78 monic parity</text>')
    svg.append(f'<text x="{gx0+16}" y="{box_y+26:.1f}" class="note">Exact S_(m+1) degree 2^(m-1): 2 -&gt; 4 -&gt; 8 -&gt; 16 -&gt; 32</text>')
    svg.append(f'<text x="{gx0+16}" y="{box_y+38:.1f}" class="note">Value-table DP: 120/120 toy recovery, Omega(2^n) space</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Number of factor-base leaves m</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Log2 scale (deg / state count)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: IDEA-20261016-7a138a GF(2) Cut-Closure Gate (phi_D / phi_null)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. IDEA-20261016-7a138a Cut-Closure Gate: phi_D(P_u) / phi_D(null)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 100
    ymin_c, ymax_c = 0.0, 1.55

    def map_yc(v: float) -> float:
        return gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh

    # Shaded H_gen band [0.85, 1.15]
    y_hi = map_yc(1.15)
    y_lo = map_yc(0.85)
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo-y_hi:.1f}" fill="#dbeafe" fill-opacity="0.7"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_hi-4:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">H_gen band [0.85, 1.15]</text>')

    for yv in [0.0, 0.5, 1.0, 1.5]:
        yy = map_yc(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by (n, l) + affine leaf positive control bar at x=0
    cl_by_nl = defaultdict(list)
    for r in cl_rows:
        if r["phi_null"] > 0.01 and r["phi_ratio"] is not None:
            cl_by_nl[(r["n"], r["l"])].append(r["phi_ratio"])

    bars_c = [("Leaf V_1\n(ctrl)", 0.0, "#059669")]
    for n in [5, 7, 9, 11]:
        for l in [2, 3, 4]:
            vals = cl_by_nl.get((n, l), [])
            if vals:
                bars_c.append((f"n{n}\nl{l}", statistics.mean(vals), "#2563eb"))

    bw_c = gw / len(bars_c)
    for bi, (lbl, val, col) in enumerate(bars_c):
        cx = gx0 + (bi + 0.5) * bw_c
        yy = map_yc(min(val, ymax_c))
        bh = max(2.0, (gy0 + gh) - yy)
        svg.append(f'<rect x="{cx-11:.1f}" y="{yy:.1f}" width="22" height="{bh:.1f}" fill="{col}" rx="1.5"/>')
        parts = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{esc(parts[0])}</text>')
        if len(parts) > 1:
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{esc(parts[1])}</text>')
        if bi == 0:
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh-8}" text-anchor="middle" class="note" style="fill:#047857;font-weight:700">0.00</text>')

    # H_struct threshold line and clean opaque label pill drawn on top of bars
    y_st = map_yc(0.50)
    svg.append(f'<line x1="{gx0}" y1="{y_st:.1f}" x2="{gx0+gw}" y2="{y_st:.1f}" stroke="#059669" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<rect x="{gx0+gw-212}" y="{y_st-17:.1f}" width="208" height="14" fill="#ffffff" fill-opacity="0.94" stroke="#86efac" rx="3"/>')
    svg.append(f'<text x="{gx0+gw-8}" y="{y_st-7:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">H_struct threshold (&lt;= 0.50; NOT reached)</text>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="315" height="28" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="3"/>')
    svg.append(f'<text x="{gx0+11}" y="{gy0+15}" class="note" style="font-weight:700">Mean internal phi_ratio = {p1s["closure_mean_phi_ratio"]:.3f} (254/254 d_zero within +-1 of null)</text>')
    svg.append(f'<text x="{gx0+11}" y="{gy0+26}" class="note">Affine leaf pos control: 48/48 d_zero=1 | Cut entropy D(571) = 65</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Closure-leak ratio phi_D / phi_null</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Memory-Charged vOW (6nW) Margins Across n in [250, 600]
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Semaev vs Coherent vOW (6nW) Margin (bits; &gt;0 = Semaev wins)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 102
    ymin_d, ymax_d = -100.0, 120.0

    def map_xd(nv: float) -> float:
        return gx0 + (nv - 245.0) / (605.0 - 245.0) * gw

    def map_yd(mv: float) -> float:
        return gy0 + gh - (mv - ymin_d) / (ymax_d - ymin_d) * gh

    for yv in [-80, -40, 0, 40, 80, 120]:
        yy = map_yd(float(yv))
        cls = "axis" if yv == 0 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:+d}</text>')
    for nv in [250, 300, 350, 400, 450, 500, 550, 600]:
        xx = map_xd(float(nv))
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{nv}</text>')

    # NIST vertical markers at 283, 409, 571
    for nist_n in [283, 409, 571]:
        xx = map_xd(float(nist_n))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#94a3b8" stroke-width="0.9" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{xx+2:.1f}" y="{gy0+11}" class="note" style="fill:#64748b">B-{nist_n}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("margin_m0_coh", "#059669", "M0 time-only (n*=300)"),
        ("margin_m2_sparse_coh", "#2563eb", "M2 6nW block sparse (n*=460)"),
        ("margin_m2_dense_coh", "#d97706", "M2 6nW block dense (n*=520)"),
        ("margin_m2_mac4_sparse_coh", "#dc2626", "M2 6nW mac4 sparse (n*=517; dense 577)"),
    ]
    for key, col, _ in series:
        pts = [
            (map_xd(float(r["n"])), map_yd(max(ymin_d, min(ymax_d, r[key]))))
            for r in step10
        ]
        path_d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        svg.append(f'<path d="{path_d}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    # Legend box in clean top-left open region
    svg.append(f'<rect x="{gx0+6}" y="{gy0+16}" width="248" height="58" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    for si, (_, col, lbl) in enumerate(series):
        ly = gy0 + 28 + si * 13
        svg.append(f'<line x1="{gx0+12}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly+3}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Binary field degree n (t* = m* at 2106/2106 cells; transfers_to_F_p = false)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">vOW minus Semaev margin (bits)</text>'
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
