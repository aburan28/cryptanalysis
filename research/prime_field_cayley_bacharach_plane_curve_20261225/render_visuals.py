#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-cayley-bacharach-plane-curve/results.json.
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
            / "20261225-prime-cayley-bacharach-plane-curve"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3b = data["panel3b_summary"]
    p3c = data["panel3c_summary"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_rows"]

    W, H = 1140, 770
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
  .ref { stroke: #64748b; stroke-width: 1.1; stroke-dasharray: 5,4; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 87B: Projective Plane-Curve Interpolation (d = 1, 2, 3), Cayley-Bacharach Rigidity, &amp; Omega(p) / S_3 Wall</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225 | P1: {p1["d1_pass"]}/{p1["d1_total"]} lines, '
        f'{p1["d2_pass"]}/{p1["d2_total"]} conics, {p1["d3_pass"]}/{p1["d3_total"]} cubics, {p1["cb_uniqueness_pass"]}/{p1["cb_uniqueness_total"]} CB unique | '
        f'P2: {p2["total_verified"]}/36 dense-FB | P4: 112/112 rho + 84/84 IC | Lean 4: 130 thms (0 sorry) [pcc:unverified]</text>'
    )

    # Panel A (top-left): Degree-Invariant Hit Rate obs/thy (1-residual & 2-residual pencil)
    ax, ay, aw, ah = 24, 62, 536, 330
    svg.append(f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" class="card"/>')
    svg.append(
        f'<text x="{ax+14}" y="{ay+22}" class="ptitle">A. Degree-Invariant Hit Rate (obs/thy ~ 1.00) vs Per-Trial Cost</text>'
    )
    gx0, gy0, gw, gh = ax + 70, ay + 44, aw - 100, ah - 94

    # Y axis: obs/thy in [0.80, 1.20]
    y_min, y_max = 0.80, 1.20
    for tick in [0.80, 0.90, 1.00, 1.10, 1.20]:
        yy = gy0 + gh - (tick - y_min) / (y_max - y_min) * gh
        cls = "ref" if abs(tick - 1.0) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tick:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    items_a = [
        ("d=1 Line\n(1-res)", p3a["degrees"][0]["obs_over_thy_p"], f'Z={p3a["degrees"][0]["z_score"]:+.2f}\n33 ops', "#2563eb"),
        ("d=2 Conic\n(1-res)", p3a["degrees"][1]["obs_over_thy_p"], f'Z={p3a["degrees"][1]["z_score"]:+.2f}\n369 ops', "#d97706"),
        ("d=3 Cubic\n(1-res)", p3a["degrees"][2]["obs_over_thy_p"], f'Z={p3a["degrees"][2]["z_score"]:+.2f}\n769 ops', "#dc2626"),
        ("d=2 Pencil\n(S_3 2-res)", p3b["degrees"][0]["obs_over_thy"], f'Z={p3b["degrees"][0]["z_score"]:+.2f}\n(|B|/p)^2/2', "#0891b2"),
        ("d=3 Pencil\n(S_3 2-res)", p3b["degrees"][1]["obs_over_thy"], f'Z={p3b["degrees"][1]["z_score"]:+.2f}\n(|B|/p)^2/2', "#7c3aed"),
    ]
    slot = gw / len(items_a)
    bw = 44.0
    for idx, (lbl, val, sub, col) in enumerate(items_a):
        cx = gx0 + (idx + 0.5) * slot
        yy = gy0 + gh - (val - y_min) / (y_max - y_min) * gh
        bh = gy0 + gh - yy
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82" rx="3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{yy-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{val:.3f}</text>')
        for li, ln in enumerate(lbl.split("\n")):
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14+li*11:.1f}" text-anchor="middle" class="tick">{esc(ln)}</text>')
        for li, ln in enumerate(sub.split("\n")):
            svg.append(f'<text x="{cx:.1f}" y="{yy+14+li*10:.1f}" text-anchor="middle" style="font-size:8px;fill:#ffffff;font-weight:600">{esc(ln)}</text>')

    svg.append(f'<text x="{ax+18}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {ax+18} {gy0+gh/2:.1f})" text-anchor="middle" class="lbl">Observed / Theoretical Hit Ratio</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{ay+ah-10}" text-anchor="middle" class="note">P3A: 84,000 1-res trials (max|Z|={p3a["max_abs_z"]:.3f}) | P3B: 112,000 pencil trials (2,800/2,800 S_3=0)</text>')

    # Panel B (top-right): Exact 3d Row Weight & Rigid 2-Core Survival Penalty
    bx, by, bw_c, bh_c = 580, 62, 536, 330
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw_c}" height="{bh_c}" class="card"/>')
    svg.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">B. Sparse F_N Linear Algebra Penalty: 3d Weight &amp; 2-Core Lock-In</text>'
    )
    gx0, gy0, gw, gh = bx + 68, by + 44, bw_c - 102, bh_c - 94

    for pct in [0, 25, 50, 75, 100]:
        yy = gy0 + gh - (pct / 100.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{pct}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot_b = gw / 3.0
    cols_b = ["#2563eb", "#d97706", "#dc2626"]
    names_b = ["d = 1 Secant\n(weight 3)", "d = 2 Conic\n(weight 6)", "d = 3 Cubic\n(weight 9)"]
    for i, deg_obj in enumerate(p3c["degrees"]):
        cx = gx0 + (i + 0.5) * slot_b
        surv = deg_obj["mean_col_survival"] * 100.0
        w_pct = (deg_obj["mean_row_weight"] / 9.0) * 100.0
        # Two grouped bars: 2-core col survival (%) and normalized row weight (w/9 %)
        barw = 36.0
        h1 = (surv / 100.0) * gh
        h2 = (w_pct / 100.0) * gh
        svg.append(f'<rect x="{cx-barw-4:.1f}" y="{gy0+gh-h1:.1f}" width="{barw:.1f}" height="{h1:.1f}" fill="{cols_b[i]}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{cx-barw/2-4:.1f}" y="{gy0+gh-h1-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{surv:.1f}%</text>')
        svg.append(f'<rect x="{cx+4:.1f}" y="{gy0+gh-h2:.1f}" width="{barw:.1f}" height="{h2:.1f}" fill="#475569" fill-opacity="0.72" rx="3"/>')
        svg.append(f'<text x="{cx+barw/2+4:.1f}" y="{gy0+gh-h2-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{deg_obj["mean_row_weight"]:.0f} nnz</text>')
        for li, ln in enumerate(names_b[i].split("\n")):
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14+li*11:.1f}" text-anchor="middle" class="tick">{esc(ln)}</text>')

    # Mini legend for Panel B
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="10" height="10" fill="#2563eb" rx="2"/>')
    svg.append(f'<text x="{gx0+20}" y="{gy0+12}" class="tick">2-core column survival (%)</text>')
    svg.append(f'<rect x="{gx0+175}" y="{gy0+4}" width="10" height="10" fill="#475569" fill-opacity="0.72" rx="2"/>')
    svg.append(f'<text x="{gx0+189}" y="{gy0+12}" class="tick">Row weight 3d (scaled to 9)</text>')
    svg.append(f'<text x="{bx+18}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {bx+18} {gy0+gh/2:.1f})" text-anchor="middle" class="lbl">2-Core Survival / Relative Row Density</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{by+bh_c-10}" text-anchor="middle" class="note">Matched M=128, R/M=0.85 across 28 curves: higher d locks 95.8%-99.6% into rigid 2-core</text>')

    # Panel C (bottom-left): End-to-End Log-Log Scaling (28 Cold Curves 12b..18b)
    cx_p, cy_p, cw_p, ch_p = 24, 410, 536, 340
    svg.append(f'<rect x="{cx_p}" y="{cy_p}" width="{cw_p}" height="{ch_p}" class="card"/>')
    svg.append(
        f'<text x="{cx_p+14}" y="{cy_p+22}" class="ptitle">C. End-to-End Cold E(F_p) Scaling (28 Curves, 12b..18b, ops30)</text>'
    )
    gx0, gy0, gw, gh = cx_p + 68, cy_p + 44, cw_p - 96, ch_p - 94

    x_min, x_max = 11.2, 18.4
    y_min_l, y_max_l = 10.5, 27.5
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx = gx0 + (xv - x_min) / (x_max - x_min) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [12, 15, 18, 21, 24, 27]:
        yy = gy0 + gh - (yv - y_min_l) / (y_max_l - y_min_l) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("pollard_rho_w16_neg", "rho_ops30", "#059669", "<-1>-Rho W=16"),
        ("line_d1_ic", "d1_ops30", "#2563eb", "d=1 Line IC"),
        ("conic_d2_ic", "d2_ops30", "#d97706", "d=2 Conic IC"),
        ("cubic_d3_cayley_bacharach_ic", "d3_ops30", "#dc2626", "d=3 CB Cubic IC"),
    ]
    ols_ops = p4["ols_ops30"]
    for key, col_name, color, short_lbl in series:
        fit = ols_ops[key]
        # OLS line from x=11.5 to x=18.0
        x1, x2 = 11.4, 18.1
        y1 = fit["slope"] * x1 + fit["intercept"]
        y2 = fit["slope"] * x2 + fit["intercept"]
        px1 = gx0 + (x1 - x_min) / (x_max - x_min) * gw
        px2 = gx0 + (x2 - x_min) / (x_max - x_min) * gw
        py1 = gy0 + gh - (y1 - y_min_l) / (y_max_l - y_min_l) * gh
        py2 = gy0 + gh - (y2 - y_min_l) / (y_max_l - y_min_l) * gh
        svg.append(f'<line x1="{px1:.1f}" y1="{py1:.1f}" x2="{px2:.1f}" y2="{py2:.1f}" stroke="{color}" stroke-width="2.0" opacity="0.9"/>')
        for r in p4_rows:
            lx = math.log2(r["order"])
            ly = math.log2(r[col_name])
            px = gx0 + (lx - x_min) / (x_max - x_min) * gw
            py = gy0 + gh - (ly - y_min_l) / (y_max_l - y_min_l) * gh
            svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="2.6" fill="{color}" fill-opacity="0.82"/>')

    # Legend inside Panel C (top-left)
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="212" height="66" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (key, _, color, short_lbl) in enumerate(series):
        fit = ols_ops[key]
        ly = gy0 + 18 + idx * 14
        svg.append(f'<circle cx="{gx0+16}" cy="{ly-3}" r="3.2" fill="{color}"/>')
        svg.append(
            f'<text x="{gx0+24}" y="{ly}" class="tick" style="font-weight:600">'
            f'{esc(short_lbl)}: {fit["slope"]:.3f} [{fit["ci_low"]:.2f},{fit["ci_high"]:.2f}]</text>'
        )

    svg.append(f'<text x="{cx_p+18}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {cx_p+18} {gy0+gh/2:.1f})" text-anchor="middle" class="lbl">Total Field Cost (fmul_eq = ops30)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{cy_p+ch_p-10}" text-anchor="middle" class="lbl">log2(group order N) across 28 cold prime-order curves</text>')

    # Panel D (bottom-right): 18-bit Penalty Ratio Bar Chart (log scale vs <-1>-Rho)
    dx_p, dy_p, dw_p, dh_p = 580, 410, 536, 340
    svg.append(f'<rect x="{dx_p}" y="{dy_p}" width="{dw_p}" height="{dh_p}" class="card"/>')
    svg.append(
        f'<text x="{dx_p+14}" y="{dy_p+22}" class="ptitle">D. 18-Bit Cold ECDLP Penalty vs &lt;-1&gt;-Pollard Rho (28/28 Ordered)</text>'
    )
    gx0, gy0, gw, gh = dx_p + 132, dy_p + 52, dw_p - 210, dh_p - 110

    b18 = p4["bits18_mean_ops30"]
    bars = [
        ("<-1>-Rho W=16", 1.0, "768 B RAM", "#059669"),
        ("d=1 Line IC", b18["d1_over_rho"], "3 nnz/row", "#2563eb"),
        ("d=2 Conic IC", b18["d2_over_rho"], "6 nnz/row", "#d97706"),
        ("d=3 CB Cubic IC", b18["d3_over_rho"], "9 nnz/row", "#dc2626"),
    ]
    max_log = math.log10(max(r for _, r, _, _ in bars)) * 1.12
    for tick in [1, 10, 100, 1000]:
        tx = gx0 + (math.log10(tick) / max_log) * gw
        svg.append(f'<line x1="{tx:.1f}" y1="{gy0}" x2="{tx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{tx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{tick}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 28.0
    gap = gh / len(bars)
    for idx, (lbl, ratio, tag, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw_bar = max(8.0, (math.log10(max(1.0, ratio)) / max_log) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw_bar:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(
            f'<text x="{gx0+bw_bar+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700">{ratio:,.1f}x ({esc(tag)})</text>'
        )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{dy_p+dh_p-26}" text-anchor="middle" class="lbl">18-bit mean ops30 ratio relative to &lt;-1&gt;-Pollard Rho (log10 scale)</text>')
    svg.append(f'<text x="{dx_p+dw_p/2:.1f}" y="{dy_p+dh_p-10}" text-anchor="middle" class="note">Strict ordering rho &lt; d=1 &lt; d=2 &lt; d=3 on {p4["strict_ordering_rho_lt_d1_lt_d2_lt_d3"]}/28 curves | All 196/196 solves verified</text>')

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
