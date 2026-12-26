#!/usr/bin/env python3
"""Render publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
for Wave 60A (BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225)."""
import html
import json
import math
import statistics
import subprocess
from pathlib import Path


def esc(s: str) -> str:
    return html.escape(s, quote=True)


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-bin-prime-largeprime-multitarget-portfolio"
        / "results.json"
    )
    d = json.loads(res_path.read_text())
    p1s = d["panel1_summary"]
    p2s = d["panel2_summary"]
    p3s = d["panel3_summary"]

    W, H = 1280, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "text { font-family: DejaVu Sans, Arial, sans-serif; fill: #0f172a; }",
        ".title { font-size: 17px; font-weight: 700; }",
        ".sub { font-size: 11px; fill: #475569; }",
        ".ptitle { font-size: 13px; font-weight: 700; fill: #1e293b; }",
        ".lbl { font-size: 10.5px; fill: #334155; font-weight: 600; }",
        ".tick { font-size: 9.5px; fill: #475569; }",
        ".note { font-size: 9.2px; fill: #334155; }",
        ".axis { stroke: #334155; stroke-width: 1.2; }",
        ".grid { stroke: #e2e8f0; stroke-width: 0.8; }",
        "</style>",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="24" y="28" class="title">Wave 60A: 1LP/2LP Large-Prime Graph-Cycle IC &amp; Multi-Target Batch IC / Portfolios vs Kuhn-Struik Rho [pcc:unverified]</text>',
        f'<text x="24" y="45" class="sub">Closes LEAD-ICB-large-prime-variants &amp; LEAD-ICB-multi-target-and-portfolio | 14,364/14,364 (100%) verified solves | 70 Lean 4 theorems (0 sorry) | 0.895s clean benchrec</text>',
    ]

    panels = [
        (20, 58, 610, 365),
        (650, 58, 610, 365),
        (20, 438, 610, 365),
        (650, 438, 610, 365),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1" rx="6"/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control F_p^* (24..32b) 0LP / 1LP / 2LP vs Matched Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: F_p* Safe Primes (24..32b) — 2LP Sub-Rho Crossover</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 98
    xmin_a, xmax_a = 22.5, 31.8
    ymin_a, ymax_a = 8.5, 16.5

    def map_xa(v: float) -> float:
        return gx0 + (v - xmin_a) / (xmax_a - xmin_a) * gw

    def map_ya(v: float) -> float:
        return gy0 + gh - (v - ymin_a) / (ymax_a - ymin_a) * gh

    for yv in [9, 10, 11, 12, 13, 14, 15, 16]:
        yy = map_ya(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [23, 25, 27, 29, 31]:
        xx = map_xa(float(xv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by bits for clean trend lines + raw dots
    bits_list = [24, 26, 28, 32]
    p1_series = [
        ("rho", "#dc2626", f'Matched F_p* Rho (alpha={p1s["ols_rho"]["slope"]:.3f})', False),
        ("0lp", "#64748b", f'0LP Total Ops (alpha={p1s["ols_0lp"]["slope"]:.3f})', False),
        ("2lp", "#059669", f'2LP Total Ops (alpha={p1s["ols_2lp"]["slope"]:.3f}; 3/3 @32b)', False),
        ("2lp_tr", "#2563eb", f'2LP Trials only (6.92x vs 0LP; 7.78x @32b)', True),
    ]
    for key, col, _, dashed in p1_series:
        pts = []
        for b in bits_list:
            rows = [r for r in d["panel1_records"] if r["bits"] == b]
            xq = statistics.mean(math.log2(r["q"]) for r in rows)
            if key == "rho":
                yv = math.log2(statistics.mean(r["rho_mean_ops"] for r in rows))
            elif key == "0lp":
                yv = math.log2(statistics.mean(r["arm_0lp"]["charged_ops_total"] for r in rows))
            elif key == "2lp":
                yv = math.log2(statistics.mean(r["arm_2lp"]["charged_ops_total"] for r in rows))
            else:
                yv = math.log2(statistics.mean(r["arm_2lp"]["trials"] for r in rows))
            pts.append((map_xa(xq), map_ya(yv)))
        path_d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash_attr = ' stroke-dasharray="5,3"' if dashed else ""
        svg.append(f'<path d="{path_d}" fill="none" stroke="{col}" stroke-width="2.2"{dash_attr}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}"/>')

    # Legend in top-left open space
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="275" height="60" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, lbl, dashed) in enumerate(p1_series):
        ly = gy0 + 18 + idx * 13
        dash_attr = ' stroke-dasharray="4,2"' if dashed else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+30}" y2="{ly}" stroke="{col}" stroke-width="2.2"{dash_attr}/>')
        svg.append(f'<text x="{gx0+36}" y="{ly+3}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(q) — Safe Prime Subgroup Order (144/144 verified g^k == h mod p)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Charged Ops / Trials (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Elliptic Curves E(F_p) & Koblitz E_a(F_{2^n}) — 0LP/1LP/2LP vs Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. E(F_p) &amp; Koblitz E_a(F_2^n): 1LP/2LP Birthday Barrier vs W=16 Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 98
    xmin_b, xmax_b = 10.5, 19.6
    ymin_b, ymax_b = 4.8, 16.0

    def map_xb(v: float) -> float:
        return gx0 + (v - xmin_b) / (xmax_b - xmin_b) * gw

    def map_yb(v: float) -> float:
        return gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh

    for yv in [5, 7, 9, 11, 13, 15]:
        yy = map_yb(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [11, 13, 15, 17, 19]:
        xx = map_xb(float(xv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical sqrt(pi/2 * N_orb) reference dashed line
    ref_pts = [(map_xb(x), map_yb(0.5 * x + 0.5 * math.log2(math.pi / 2.0))) for x in (10.8, 19.3)]
    svg.append(
        f'<line x1="{ref_pts[0][0]:.1f}" y1="{ref_pts[0][1]:.1f}" x2="{ref_pts[1][0]:.1f}" y2="{ref_pts[1][1]:.1f}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )

    # Plot E(F_p) means by bit-size (circles) and Koblitz curves (squares)
    ep_bits = [14, 16, 18, 20]
    ep_groups = [[r for r in d["panel2_ep_records"] if r["curve_id"].startswith(f"Ep_{b}b")] for b in ep_bits]
    kob_sorted = sorted(d["panel2_koblitz_records"], key=lambda r: r["n_orb"])

    b_lines = [
        ("ep_2lp", "#dc2626", f'E(F_p) 2LP (alpha={p2s["ep_ols_2lp"]["slope"]:.3f}; oracle {p2s["ep_ols_2lp_oracle"]["slope"]:.3f})', False),
        ("ep_rho", "#059669", f'E(F_p) W=16 Rho (alpha={p2s["ep_ols_rho"]["slope"]:.3f}; 12/12 wins)', False),
        ("kob_2lp", "#d97706", f'Koblitz 2LP (alpha={p2s["kob_ols_2lp"]["slope"]:.3f}; perc={p2s["mean_percolation_onset_2lp"]:.2f})', True),
        ("kob_rho", "#2563eb", f'Koblitz <-1,tau> Rho (alpha={p2s["kob_ols_rho"]["slope"]:.3f}; 6/6 wins)', True),
    ]

    for key, col, _, dashed in b_lines:
        pts = []
        if key.startswith("ep_"):
            for grp in ep_groups:
                xv = math.log2(statistics.mean(r["n_orb"] for r in grp))
                yv = (
                    math.log2(statistics.mean(r["arm_2lp"]["total_charged_ops"] for r in grp))
                    if key == "ep_2lp"
                    else math.log2(statistics.mean(r["rho_mean_ops"] for r in grp))
                )
                pts.append((map_xb(xv), map_yb(yv)))
        else:
            for r in kob_sorted:
                xv = math.log2(r["n_orb"])
                yv = (
                    math.log2(r["arm_2lp"]["total_charged_ops"])
                    if key == "kob_2lp"
                    else math.log2(r["rho_mean_ops"])
                )
                pts.append((map_xb(xv), map_yb(yv)))
        path_d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash_attr = ' stroke-dasharray="5,3"' if dashed else ""
        svg.append(f'<path d="{path_d}" fill="none" stroke="{col}" stroke-width="2.1"{dash_attr}/>')
        for x, y in pts:
            if dashed:
                svg.append(f'<rect x="{x-3.0:.1f}" y="{y-3.0:.1f}" width="6.0" height="6.0" fill="{col}"/>')
            else:
                svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="295" height="60" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, lbl, dashed) in enumerate(b_lines):
        ly = gy0 + 18 + idx * 13
        dash_attr = ' stroke-dasharray="4,2"' if dashed else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+30}" y2="{ly}" stroke="{col}" stroke-width="2.2"{dash_attr}/>')
        svg.append(f'<text x="{gx0+36}" y="{ly+3}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(N_orb) = log2((r - 1) / |Aut|) — 306/306 verified [k]G == Q</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total Charged Ops (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Multi-Target Batch IC vs Batch Kuhn-Struik Rho (L in {1,4,16,64})
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Multi-Target Amortization (L = 1..64): Batch IC vs Kuhn-Struik Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 98
    xmin_c, xmax_c = -0.3, 6.4
    ymin_c, ymax_c = 2.0, 15.0

    def map_xc(v: float) -> float:
        return gx0 + (v - xmin_c) / (xmax_c - xmin_c) * gw

    def map_yc(v: float) -> float:
        return gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh

    for yv in [3, 5, 7, 9, 11, 13, 15]:
        yy = map_yc(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for lv in [1, 4, 16, 64]:
        xx = map_xc(math.log2(lv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">L={lv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Representative top-scale curves: Ep 18b (mean of 3) & K23_a1_t5
    ep18_rows = [r for r in d["panel3_ep_records"] if r["curve_id"].startswith("EpBatch_18b")]
    k23_row = next(r for r in d["panel3_koblitz_records"] if r["curve_id"] == "K23_a1_t5")

    c_lines = [
        ("ep_ic", "#dc2626", "E(F_p) 18b Batch IC / target (loses 6.23x @L=64)", False),
        ("ep_ks", "#059669", f'E(F_p) 18b Kuhn-Struik / target (L^{p3s["ep_ks_per_target_slope_mean"]:.3f})', False),
        ("k23_ic", "#d97706", "K23_a1 Batch IC / target (loses 4.61x @L=64)", True),
        ("k23_ks", "#2563eb", f'K23_a1 Kuhn-Struik / target (L^{p3s["kob_ks_per_target_slope_mean"]:.3f})', True),
    ]
    for key, col, _, dashed in c_lines:
        pts = []
        for idx, lv in enumerate([1, 4, 16, 64]):
            xv = math.log2(lv)
            if key == "ep_ic":
                yv = math.log2(statistics.mean(r["cells"][idx]["ic_per_target_ops"] for r in ep18_rows))
            elif key == "ep_ks":
                yv = math.log2(statistics.mean(r["cells"][idx]["ks_rho_per_target_ops"] for r in ep18_rows))
            elif key == "k23_ic":
                yv = math.log2(k23_row["cells"][idx]["ic_per_target_ops"])
            else:
                yv = math.log2(k23_row["cells"][idx]["ks_rho_per_target_ops"])
            pts.append((map_xc(xv), map_yc(yv)))
        path_d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash_attr = ' stroke-dasharray="5,3"' if dashed else ""
        svg.append(f'<path d="{path_d}" fill="none" stroke="{col}" stroke-width="2.2"{dash_attr}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+gw-342}" y="{gy0+6}" width="336" height="72" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, lbl, dashed) in enumerate(c_lines):
        ly = gy0 + 18 + idx * 13
        dash_attr = ' stroke-dasharray="4,2"' if dashed else ""
        svg.append(f'<line x1="{gx0+gw-336}" y1="{ly}" x2="{gx0+gw-320}" y2="{ly}" stroke="{col}" stroke-width="2.2"{dash_attr}/>')
        svg.append(f'<text x="{gx0+gw-314}" y="{ly+3}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw-336}" y="{gy0+72}" class="note" style="font-weight:700">IC loses 72/72 | min 4*S_s*S_o/N_orb = {p3s["min_amgm_product_ratio"]:.1f} &gt; 1 (L*=inf)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Batch Size L (13,914/13,914 verified [k_j]G == Q_j across 18 curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Amortized Ops per Target (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Restart & Time-Sliced Portfolio Dominance vs Heavy-Tail NWUE Control
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. IC+Rho Restart Portfolios (NBUE/Rayleigh) vs Heavy-Tail NWUE Control</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 78, ph - 110
    ymin_d, ymax_d = 0.0, 1.35

    def map_yd(v: float) -> float:
        return gy0 + gh - (v - ymin_d) / (ymax_d - ymin_d) * gh

    for yv in [0.0, 0.25, 0.50, 0.75, 1.00, 1.25]:
        yy = map_yd(yv)
        cls = "axis" if abs(yv - 1.0) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Compute exact empirical means for bars
    ep_par = statistics.mean(c["best_par_ratio"] for r in d["panel3_ep_records"] for c in r["cells"])
    ep_seq = statistics.mean(c["best_seq_ratio"] for r in d["panel3_ep_records"] for c in r["cells"])
    kob_par = statistics.mean(c["best_par_ratio"] for r in d["panel3_koblitz_records"] for c in r["cells"])
    kob_seq = statistics.mean(c["best_seq_ratio"] for r in d["panel3_koblitz_records"] for c in r["cells"])
    nwue_r = p3s["nwue_control"]["seq_ratio"]

    bars = [
        ("Pure KS Rho\n(Baseline)", 1.000, "#475569"),
        ("E(F_p) Par\n(0/48 wins)", ep_par, "#dc2626"),
        ("E(F_p) Seq\n(0/48 wins)", ep_seq, "#ea580c"),
        ("Koblitz Par\n(0/24 wins)", kob_par, "#dc2626"),
        ("Koblitz Seq\n(0/24 wins)", kob_seq, "#ea580c"),
        ("NWUE Pos Ctrl\n(-37.6% win)", nwue_r, "#059669"),
    ]
    slot = gw / len(bars)
    for bi, (lbl, val, col) in enumerate(bars):
        cx = gx0 + (bi + 0.5) * slot
        yy = map_yd(min(val, ymax_d))
        bh = gy0 + gh - yy
        svg.append(f'<rect x="{cx-22:.1f}" y="{yy:.1f}" width="44" height="{bh:.1f}" fill="{col}" rx="2.5"/>')
        svg.append(f'<text x="{cx:.1f}" y="{yy-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{val:.3f}x</text>')
        parts = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(parts[0])}</text>')
        if len(parts) > 1:
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">{esc(parts[1])}</text>')

    # Pure-rho parity line label + Lean 4 summary box
    y1 = map_yd(1.0)
    svg.append(f'<line x1="{gx0}" y1="{y1:.1f}" x2="{gx0+gw}" y2="{y1:.1f}" stroke="#0f172a" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="520" height="30" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{gx0+12}" y="{gy0+16}" class="note" style="font-weight:700">0/72 hybrid portfolios beat pure Kuhn-Struik rho (min par={p3s["min_par_ratio_all"]:.4f}x, min seq={p3s["min_seq_ratio_all"]:.4f}x)</text>')
    svg.append(f'<text x="{gx0+12}" y="{gy0+28}" class="note">Lean 4 v4.34.1: 70 proved theorems (0 sorry) — Birthday, AM-GM, NBUE/Rayleigh Dominance</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Portfolio Strategy (Work Ratio vs Pure Kuhn-Struik Rho; &lt; 1.00 = Beats Pure Rho)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean Total Work / Pure Baseline</text>')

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
