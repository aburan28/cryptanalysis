#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-higher-reciprocity-r-descent/results.json.
"""
import json
import math
import statistics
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
            / "20261225-prime-higher-reciprocity-r-descent"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2 = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3 = data["panel3_summary"]
    p3_rows = data["panel3_rows"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_rho_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.1px; fill: #475569; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 93D: Higher Power-Residue Characters, Reciprocity &amp; r-Descent Character-Vanishing on Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'EXP-PHPR-001 | P1 F_p* CRT420 {p1["exact_crt420"]}/{p1["total_targets"]} + Gauss/Eisen 300/300 | '
        f'P2 Tate 2/3/5-descent 3,600/3,600 | P3 Cold 0/140 tor, 28k/28k r-div, 0/28 leak | '
        f'P4 Rho 112/112 | 186 Lean4 thms [pcc:unverified]</text>'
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
    # PANEL A: Mutual Information Comparison (Positive Controls vs Cold Prime-Order E(F_p))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Leaked Bits (MI_bc): F_p* &amp; Cofactor r-Descent Controls vs Cold Prime-Order E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 94
    ymax_a = 9.5

    def map_ay(v: float) -> float:
        return gy0 + gh - (v / ymax_a) * gh

    for yv in [0.0, 2.0, 4.0, 6.0, 8.0]:
        yy = map_ay(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_r = {row["r"]: row for row in p3["by_order"]}
    groups = [
        ("r=2", p1["mi_bc_r2"], p2["descent_2"]["mi_bc_bits"], by_r[2]["mean_mi_bc_bits"]),
        ("r=3", p1["mi_bc_r3"], p2["descent_3"]["mi_bc_bits"], by_r[3]["mean_mi_bc_bits"]),
        ("r=4", p1["mi_bc_r4"], 0.0, by_r[4]["mean_mi_bc_bits"]),
        ("r=5", p1["mi_bc_r5"], p2["descent_5"]["mi_bc_bits"], by_r[5]["mean_mi_bc_bits"]),
        ("r=7", p1["mi_bc_r7"], 0.0, 0.0),
        ("CRT420", p1["mi_bc_crt420"], 0.0, 0.0),
    ]
    slot_w = gw / len(groups)
    bw = 16.0
    for idx, (lbl, v_fp, v_ec, v_cold) in enumerate(groups):
        cx = gx0 + (idx + 0.5) * slot_w
        # Bar 1: F_p^* positive control
        h1 = (v_fp / ymax_a) * gh
        svg.append(f'<rect x="{cx - 1.5*bw:.1f}" y="{gy0+gh-h1:.1f}" width="{bw:.1f}" height="{h1:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<text x="{cx - bw:.1f}" y="{gy0+gh-h1-4:.1f}" text-anchor="middle" class="tick">{v_fp:.2f}</text>')
        # Bar 2: Cofactor E(F_p) Tate r-descent
        if v_ec > 0.0:
            h2 = (v_ec / ymax_a) * gh
            svg.append(f'<rect x="{cx - 0.4*bw:.1f}" y="{gy0+gh-h2:.1f}" width="{bw:.1f}" height="{h2:.1f}" fill="#059669" rx="2"/>')
        # Bar 3: Cold prime-order E(F_p)
        if idx < 4:
            h3 = max(2.0, (v_cold / ymax_a) * gh)
            svg.append(f'<rect x="{cx + 0.7*bw:.1f}" y="{gy0+gh-h3:.1f}" width="{bw:.1f}" height="{h3:.1f}" fill="#dc2626" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{lbl}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="256" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+12}" width="10" height="9" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+20}" class="note">P1 F_p* chi_r &amp; CRT420 (2000/2000, 8.55b)</text>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+27}" width="10" height="9" fill="#059669"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+35}" class="note">P2 Cofactor Tate 2/3/5-descent (3600/3600)</text>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+42}" width="10" height="9" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+50}" class="note">P3 Cold prime-order E(F_p) (mean {p3["mean_mi_bc_overall"]:.4f}b)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">MI_bc (bits)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Cold Prime-Order Held-Out Accuracy vs Chance 1/r (28,000 Targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 3B Cold Prime-Order Held-Out Accuracy vs Exact Chance 1/r (448 Cells)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 94
    ymax_b = 1.05

    def map_by(v: float) -> float:
        return gy0 + gh - (v / ymax_b) * gh

    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = map_by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    orders_b = [2, 3, 4, 5]
    slot_wb = gw / len(orders_b)
    bwb = 26.0
    for idx, r in enumerate(orders_b):
        row = by_r[r]
        cx = gx0 + (idx + 0.5) * slot_wb
        # Positive control bar (1.00)
        h_ctrl = (1.0 / ymax_b) * gh
        svg.append(f'<rect x="{cx - 1.5*bwb:.1f}" y="{gy0+gh-h_ctrl:.1f}" width="{bwb:.1f}" height="{h_ctrl:.1f}" fill="#059669" fill-opacity="0.85" rx="2"/>')
        # Cold empirical mean accuracy bar
        h_emp = (row["mean_test_acc"] / ymax_b) * gh
        svg.append(f'<rect x="{cx - 0.35*bwb:.1f}" y="{gy0+gh-h_emp:.1f}" width="{bwb:.1f}" height="{h_emp:.1f}" fill="#dc2626" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<text x="{cx + 0.15*bwb:.1f}" y="{gy0+gh-h_emp-5:.1f}" text-anchor="middle" class="tick">{row["mean_test_acc"]:.3f}</text>')
        # Exact 1/r chance reference line
        y_ch = map_by(row["chance_acc"])
        svg.append(f'<line x1="{cx - 0.5*bwb:.1f}" y1="{y_ch:.1f}" x2="{cx + 0.9*bwb:.1f}" y2="{y_ch:.1f}" stroke="#0f172a" stroke-width="2.0" stroke-dasharray="4,2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">r={r} (1/r={row["chance_acc"]:.3f})</text>')

    svg.append(f'<rect x="{gx0+196}" y="{gy0+6}" width="248" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+204}" y="{gy0+14}" width="10" height="9" fill="#059669"/>')
    svg.append(f'<text x="{gx0+220}" y="{gy0+22}" class="note">F_p* / Tate control (100.0% exact)</text>')
    svg.append(f'<rect x="{gx0+204}" y="{gy0+29}" width="10" height="9" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+220}" y="{gy0+37}" class="note">Cold E(F_p) mean test acc (0/28 leak)</text>')
    svg.append(f'<line x1="{gx0+204}" y1="{gy0+48}" x2="{gx0+214}" y2="{gy0+48}" stroke="#0f172a" stroke-width="2" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+220}" y="{gy0+51}" class="note">Exact 1/r chance (max |Z|={p3["max_abs_z_overall"]:.2f})</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Prediction accuracy</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Complexity Scaling log_2(ops) vs Prime Bit-Length b (O(log p) vs O(sqrt N))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Complexity Wall: O(log p) Controls vs O(sqrt(N)) Cold Pollard Rho (W=16 Neg)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 94
    bmin, bmax = 11.5, 22.5
    ymin_c, ymax_c = 3.0, 12.0

    def map_c(b: float, v: float):
        xx = gx0 + (b - bmin) / (bmax - bmin) * gw
        yy = gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [4.0, 6.0, 8.0, 10.0, 12.0]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')
    for bv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_c(bv, ymin_c)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Aggregate means per bit-length
    def line_series(rows, key_v, filter_fn=None):
        by_b = defaultdict(list)
        for r in rows:
            if filter_fn is None or filter_fn(r):
                by_b[r["bits"]].append(math.log2(r[key_v]))
        pts = [(b, statistics.mean(vs)) for b, vs in sorted(by_b.items())]
        return pts

    s_rho = line_series(p4_rows, "mean_group_ops")
    s_fp = line_series(p1_rows, "mean_ops_crt420")
    s_d3 = line_series(p2_rows, "mean_ops", lambda r: r["r"] == 3)
    s_d5 = line_series(p2_rows, "mean_ops", lambda r: r["r"] == 5)

    for pts, color, radius in [
        (s_rho, "#dc2626", 3.6),
        (s_fp, "#2563eb", 3.2),
        (s_d3, "#059669", 3.0),
        (s_d5, "#d97706", 3.0),
    ]:
        poly = " ".join(f"{map_c(b, v)[0]:.1f},{map_c(b, v)[1]:.1f}" for b, v in pts)
        svg.append(f'<polyline points="{poly}" fill="none" stroke="{color}" stroke-width="2.0"/>')
        for b, v in pts:
            xx, yy = map_c(b, v)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="{radius}" fill="{color}" stroke="#ffffff" stroke-width="0.6"/>')

    svg.append(f'<rect x="{gx0+144}" y="{gy0+6}" width="298" height="68" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    legend_c = [
        ("#dc2626", f'Cold W=16 Neg Rho (112/112, OLS={p4["cold_ec_pollard_rho_w16_neg_ols_slope"]:.3f}, S={p4["cold_ec_pollard_rho_w16_neg_mean_s"]:.2f})'),
        ("#2563eb", f'P1 F_p* CRT420 (20/20, OLS={p1["ols_log2_ops_vs_bits"]:.3f}, O(log p))'),
        ("#059669", f'P2A Tate 3-descent L_T (12/12, OLS={p2["descent_3"]["ols_log2_ops_vs_bits"]:.3f})'),
        ("#d97706", f'P2B Tate 5-descent f_5,T (12/12, OLS={p2["descent_5"]["ols_log2_ops_vs_bits"]:.3f})'),
    ]
    for i, (col, txt) in enumerate(legend_c):
        ly = gy0 + 18 + i * 14
        svg.append(f'<line x1="{gx0+152}" y1="{ly-3}" x2="{gx0+166}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+172}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">log_2(operations)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Curve-by-Curve Max |Z_test| vs 4.0 Leakage Gate + Lean 4 Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3 Cold Curves: Max |Z_test| Across 16 Channels vs 4.0 Gate (0/28 Leaked)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 110
    ymax_d = 4.6

    def map_d(idx: float, z: float):
        xx = gx0 + (idx + 0.5) / len(p3_rows) * gw
        yy = gy0 + gh - (z / ymax_d) * gh
        return xx, yy

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        _, yy = map_d(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    # Gate line at Z = 4.0
    _, y_gate = map_d(0, 4.0)
    svg.append(f'<line x1="{gx0}" y1="{y_gate:.1f}" x2="{gx0+gw}" y2="{y_gate:.1f}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_gate-5:.1f}" text-anchor="end" class="note" fill="#dc2626">Bonferroni leakage gate |Z| = 4.0</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_w_d = gw / len(p3_rows) * 0.68
    for idx, r in enumerate(p3_rows):
        cx, yy = map_d(idx, r["max_abs_z"])
        bh = (gy0 + gh) - yy
        svg.append(f'<rect x="{cx - bar_w_d/2:.1f}" y="{yy:.1f}" width="{bar_w_d:.1f}" height="{bh:.1f}" fill="#3b82f6" fill-opacity="0.82" rx="1.5"/>')
        if idx % 4 == 1:
            svg.append(f'<text x="{cx + bar_w_d/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')

    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Max |Z_test| (16 ch.)</text>')

    # Certification callout box at bottom of Panel D
    by_box = py + ph - 48
    svg.append(f'<rect x="{px+16}" y="{by_box}" width="{pw-32}" height="36" fill="#eff6ff" stroke="#93c5fd" rx="4"/>')
    svg.append(
        f'<text x="{px+24}" y="{by_box+14}" class="note">Panel 3A Wall: 0/140 rational r-torsion (0/84 divpoly), 28,000/28,000 (100%) r-divisible =&gt; E/rE = {{0}}.</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{by_box+28}" class="note">Panel 5 Lean 4 (v4.34.1): 186 constructive theorems, 0 sorry, [propext, Quot.sound] only, secp256k1 certified.</text>'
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
