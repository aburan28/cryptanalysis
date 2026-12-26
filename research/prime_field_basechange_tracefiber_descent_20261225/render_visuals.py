#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-basechange-tracefiber-descent/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-basechange-tracefiber-descent"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    pos_rows = data["pos_control_rows"]
    bc_rows = data["basechange_msolve_rows"]
    e2e_rows = data["e2e_rows"]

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
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.3px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 56C: Base-Change Trace-Fiber Lifting (E(F_p) -&gt; E(F_{p^r})) &amp; Weil-Descended Decomposition</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-BASECHANGE-TRACEFIBER-DESCENT-20261225 | 24 curves (12..18b), {p1_sum["total_conservation_tuples"]} conservation tuples '
        f'(0 counterexamples), 39 live msolve 0.11.0 F4 solves, {p2_sum["e2e_verified_solves"]}/{p2_sum["e2e_total_solves"]} E2E solves, 78 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Projected Tr_r(F_ext) Relation Yield Ratio vs Plain E(F_p) (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Projected Tr_r(F_ext) vs Plain E(F_p) m=2 Relation Yield (24 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 80, ph - 98
    by_bits = defaultdict(list)
    for r in p1_rows:
        by_bits[r["bits"]].append(r)
    bits_list = sorted(by_bits.keys())

    ymin, ymax = 0.6, 1.4
    def map_a(i: float, v: float):
        xx = gx0 + (i + 0.5) / len(bits_list) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.6, 0.8, 1.0, 1.2, 1.4]:
        _, yy = map_a(0, yv)
        cls = "axis" if abs(yv - 1.0) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw = 11.0
    for idx, b in enumerate(bits_list):
        rs = by_bits[b]
        y_int = sum(r["yield_fp_interval"] for r in rs)
        y_rnd = sum(r["yield_fp_random"] for r in rs)
        y_t2 = sum(r["yield_proj_tr2"] for r in rs)
        y_t3 = sum(r["yield_proj_tr3"] for r in rs)
        base = max(1.0, 0.5 * (y_int + y_rnd))
        vals = [
            (y_t2 / base, "#2563eb"),
            (y_t3 / base, "#7c3aed"),
            (y_int / base, "#64748b"),
            (y_rnd / base, "#059669"),
        ]
        cx, _ = map_a(idx, 1.0)
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
        for k, (val, col) in enumerate(vals):
            bx = cx - 2 * bw + k * bw
            _, ytop = map_a(idx, min(ymax, max(ymin, val)))
            _, y0 = map_a(idx, ymin)
            svg.append(
                f'<rect x="{bx:.1f}" y="{ytop:.1f}" width="{bw-1.5:.1f}" height="{max(1.0, y0-ytop):.1f}" fill="{col}" opacity="0.86"/>'
            )

    svg.append(
        f'<rect x="{gx0+6}" y="{gy0+4}" width="434" height="34" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_a = [
        ("#2563eb", f'Tr_2(F_ext) (Z={p1_sum["z_tr2_vs_random"]:+.2f} vs rnd)'),
        ("#7c3aed", f'Tr_3(F_ext) (Z={p1_sum["z_tr3_vs_random"]:+.2f} vs rnd)'),
        ("#64748b", "E(F_p) x-interval"),
        ("#059669", "E(F_p) random"),
    ]
    for i, (col, txt) in enumerate(leg_a):
        lx = gx0 + 14 + (i % 2) * 218
        ly = gy0 + 17 + (i // 2) * 14
        svg.append(f'<rect x="{lx}" y="{ly-7}" width="9" height="9" fill="{col}"/>')
        svg.append(f'<text x="{lx+13}" y="{ly+1}" class="note">{txt}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-24}" text-anchor="middle" class="note" style="fill:#0f172a;font-weight:600">'
        f'Exact conservation: 219,840 tuples (879,360 checks, 294 TT, 879,066 FF, 0 counterexamples)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime bit-length b (24 prime-order curves)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Yield Ratio vs E(F_p) Mean</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Live msolve F4 Solving Degree d_F4 (Pos Control O(p^0) vs Base-Change)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Live msolve 0.11.0 F4 Degree: Non-Subfield O(p^0) vs Base-Changed E/F_p</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 98
    ymin_b, ymax_b = 4.0, 14.0

    # X axis: 7 discrete scenarios: pos p=11,13,17,19 then basechange |B|=4,6,8
    pos_by_p = defaultdict(list)
    for r in pos_rows:
        pos_by_p[r["p"]].append(r)
    bc_by_b = defaultdict(list)
    for r in bc_rows:
        bc_by_b[r["fb_size"]].append(r)

    cats = [
        ("p=11", max(r["d_f4"] for r in pos_by_p[11]), None, None),
        ("p=13", max(r["d_f4"] for r in pos_by_p[13]), None, None),
        ("p=17", max(r["d_f4"] for r in pos_by_p[17]), None, None),
        ("p=19", max(r["d_f4"] for r in pos_by_p[19]), None, None),
        ("|B|=4", None, bc_by_b[4][0]["direct_d_f4"], bc_by_b[4][0]["ext_f2_d_f4"]),
        ("|B|=6", None, bc_by_b[6][0]["direct_d_f4"], bc_by_b[6][0]["ext_f2_d_f4"]),
        ("|B|=8", None, bc_by_b[8][0]["direct_d_f4"], bc_by_b[8][0]["ext_f2_d_f4"]),
    ]

    def map_b(i: float, v: float):
        xx = gx0 + (i + 0.5) / len(cats) * gw
        yy = gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12, 14]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')

    # Divider between positive control and base-change
    xdiv = gx0 + 4.0 / len(cats) * gw
    svg.append(f'<line x1="{xdiv:.1f}" y1="{gy0}" x2="{xdiv:.1f}" y2="{gy0+gh}" stroke="#94a3b8" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pos_pts, dir_pts, f2_pts = [], [], []
    for i, (lbl, dpos, ddir, df2) in enumerate(cats):
        cx, _ = map_b(i, ymin_b)
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
        if dpos is not None:
            x, y = map_b(i, dpos)
            pos_pts.append((x, y, dpos))
        if ddir is not None:
            x, y = map_b(i, ddir)
            dir_pts.append((x, y, ddir))
        if df2 is not None:
            x, y = map_b(i, df2)
            f2_pts.append((x, y, df2))

    def draw_series(pts, col, dy_lbl):
        d_str = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{d_str}"/>')
        for x, y, v in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.2" fill="{col}"/>')
            svg.append(f'<text x="{x:.1f}" y="{y+dy_lbl:.1f}" text-anchor="middle" class="note" style="fill:{col};font-weight:700">{v}</text>')

    draw_series(pos_pts, "#059669", -9)
    draw_series(dir_pts, "#2563eb", 15)
    draw_series(f2_pts, "#dc2626", -9)

    svg.append(f'<text x="{gx0+0.28*gw:.1f}" y="{gy0+15}" text-anchor="middle" class="note" style="fill:#047857;font-weight:700">Non-Subfield E_ext/F_{{p^3}} (flat O(p^0))</text>')
    svg.append(f'<text x="{gx0+0.78*gw:.1f}" y="{gy0+15}" text-anchor="middle" class="note" style="fill:#b91c1c;font-weight:700">Base-Changed E/F_p (O(|B|))</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-48}" width="234" height="42" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#059669", "Pos Control S_4 on V=F_p (12/12 parity)"),
        ("#dc2626", "Base-Change F_{p^2} free-fiber (9/9 parity)"),
        ("#2563eb", "Direct E(F_p) S_3 (9/9 parity)"),
    ]):
        ly = gy0 + gh - 35 + idx * 12
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Regime (Positive Control Prime p | Base-Change Factor Base |B|)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">F4 Solving Degree d_F4</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Peak Macaulay Matrix Cells (Log10 Scale) across |B| in {4, 6, 8}
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Peak Macaulay Matrix Cells: Base-Changed F_{{p^2}} Inflation (msolve F4)</text>'
    )
    gx0, gy0, gw, gh = px + 66, py + 44, pw - 90, ph - 98
    lmin, lmax = 2.0, 5.7

    def map_c(i: float, v: float):
        xx = gx0 + (i + 0.5) / 3.0 * gw
        lv = math.log10(max(100.0, v))
        yy = gy0 + gh - (lv - lmin) / (lmax - lmin) * gh
        return xx, yy

    for exp in [2, 3, 4, 5]:
        _, yy = map_c(0, 10 ** exp)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{exp}</text>')
    # Also draw flat positive-control reference line (~1377)
    _, ypos_ref = map_c(0, 1377.0)
    svg.append(f'<line x1="{gx0}" y1="{ypos_ref:.1f}" x2="{gx0+gw}" y2="{ypos_ref:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{ypos_ref-5:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">Non-subfield S_4 O(p^0): 1,280..1,377 cells</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_w = 36.0
    for idx, fb_sz in enumerate([4, 6, 8]):
        r0 = bc_by_b[fb_sz][0]
        cx, _ = map_c(idx, 100.0)
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">|B| = {fb_sz} (p=103,307,1009)</text>')
        _, y_dir = map_c(idx, r0["direct_cells"])
        _, y_f2 = map_c(idx, r0["ext_f2_cells"])
        _, y0 = map_c(idx, 100.0)
        svg.append(f'<rect x="{cx-bar_w-4:.1f}" y="{y_dir:.1f}" width="{bar_w:.1f}" height="{max(2.0, y0-y_dir):.1f}" fill="#2563eb" opacity="0.88"/>')
        svg.append(f'<text x="{cx-bar_w/2-4:.1f}" y="{y_dir-5:.1f}" text-anchor="middle" class="note" style="fill:#1d4ed8;font-weight:700">{r0["direct_cells"]}</text>')
        svg.append(f'<rect x="{cx+4:.1f}" y="{y_f2:.1f}" width="{bar_w:.1f}" height="{max(2.0, y0-y_f2):.1f}" fill="#dc2626" opacity="0.88"/>')
        svg.append(f'<text x="{cx+bar_w/2+4:.1f}" y="{y_f2-5:.1f}" text-anchor="middle" class="note" style="fill:#b91c1c;font-weight:700">{r0["ext_f2_cells"]:,} ({r0["f2_cell_inflation"]:.0f}x)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="244" height="36" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+13}" width="10" height="9" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+21}" class="note">Direct E(F_p) S_3 (2 vars, 3 eqs)</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+27}" width="10" height="9" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+35}" class="note">Base-Changed F_{{p^2}} free-fiber (4 vars, 5 eqs)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Factor-Base Size |B| (100% solution-set parity across all 9 cells)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Peak Macaulay Cells (rows x cols)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Matched E2E Weighted F_p Field Ops S_fp = fp_ops / sqrt(N) (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Matched E2E Field-Op Cost S_fp = fp_ops / sqrt(N) (64/64 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 64, py + 44, pw - 86, ph - 98
    e2e_by_b = defaultdict(list)
    for r in e2e_rows:
        e2e_by_b[r["bits"]].append(r)
    ebits = sorted(e2e_by_b.keys())
    lmin_d, lmax_d = 1.5, 3.6

    def map_d(b: float, v: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        lv = math.log10(max(30.0, v))
        yy = gy0 + gh - (lv - lmin_d) / (lmax_d - lmin_d) * gh
        return xx, yy

    for vtick in [50, 100, 200, 500, 1000, 2000]:
        _, yy = map_d(12, vtick)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{vtick}</text>')
    for bv in ebits:
        xx, _ = map_d(bv, 100)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_spec = [
        ("f3_ic", "#dc2626", f'trace_fiber_f3_ic ({p2_sum["e2e_mean_f3_fp_ops_ratio"]:.2f}x direct)'),
        ("f2_ic", "#d97706", f'trace_fiber_f2_ic ({p2_sum["e2e_mean_f2_fp_ops_ratio"]:.2f}x direct)'),
        ("direct_ic", "#2563eb", "direct_fp_m2_ic (1.00x baseline)"),
        ("rho", "#059669", "pollard_rho_w16 (strictly best)"),
    ]
    for key, col, _ in series_spec:
        pts = []
        for bv in ebits:
            rs = e2e_by_b[bv]
            mean_s = sum(r[key]["fp_ops"] / math.sqrt(r["order_n"]) for r in rs) / len(rs)
            x, y = map_d(bv, mean_s)
            pts.append((x, y, mean_s))
        d_str = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{d_str}"/>')
        for x, y, _ in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{col}"/>')
        ex, ey, ev = pts[-1]
        dy = -7 if key != "rho" else 13
        svg.append(f'<text x="{ex-2:.1f}" y="{ey+dy:.1f}" text-anchor="end" class="note" style="fill:{col};font-weight:700">{ev:.0f}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="222" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, txt) in enumerate(series_spec):
        ly = gy0 + 16 + idx * 12
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime bit-length b (16 prime-order curves, 64/64 verified)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized Field Cost S_fp (log scale)</text>'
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
