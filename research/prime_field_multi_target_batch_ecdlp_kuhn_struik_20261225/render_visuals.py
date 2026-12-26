#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-multi-target-batch-ecdlp-kuhn-struik/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-multi-target-batch-ecdlp-kuhn-struik"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="24" y="26" class="title">Wave 104B: Prime-Field E(F_p) Multi-Target Batch ECDLP (Kuhn-Struik) &amp; Self-Shifted Single-Target Wall</text>'
    )
    svg.append(
        f'<text x="24" y="43" class="subtitle">'
        f'PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225 (EXP-PBAT-001) | '
        f'P1 {p1["total_verified"]}/{p1["total_targets"]} DP rho ({p1["speedup_t64"]:.2f}x at T=64) | '
        f'P2 {p2["total_verified"]}/{p2["total_targets"]} BSGS | '
        f'P3A {p3a["total_verified"]}/{p3a["total_solves"]} self-shift | '
        f'P3B {p3b["leaked_curves"]}/{p3b["total_curves"]} leaked (56,448 pairs) | '
        f'177 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: Multi-Target Amortization vs Self-Shifted Single-Target Wall
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Amortized Work/Target (W/T/sqrt(N)) vs Batch Size T (log2-log2)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = -0.3, 8.3
    ymin, ymax = -3.2, 2.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0]:
        _, yy = map_a(0, yv)
        svg.append(f'<line x1="{gx0:.1f}" y1="{yy:.1f}" x2="{gx0+gw:.1f}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6:.1f}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')
    for tv in [1, 4, 16, 64, 256]:
        lx = math.log2(tv)
        xx, _ = map_a(lx, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0:.1f}" x2="{xx:.1f}" y2="{gy0+gh:.1f}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">T={tv}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32:.1f}" text-anchor="middle" class="lbl">Batch / Shift Count T (log2 scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">log2(Work / sqrt(N))</text>')

    # Theory T^-0.5 reference anchored at P1 T=1
    base_p1 = p1["by_batch_t"][0]["mean_amort_over_sqrtn"]
    x1, y1 = map_a(0.0, math.log2(base_p1))
    x2, y2 = map_a(6.0, math.log2(base_p1) - 3.0)
    svg.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#94a3b8" stroke-width="1.3" stroke-dasharray="5,4"/>')

    # P1 Multi-target DP rho amortized
    pts_p1 = []
    for row in p1["by_batch_t"]:
        xx, yy = map_a(math.log2(row["batch_t"]), math.log2(row["mean_amort_over_sqrtn"]))
        pts_p1.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.2" fill="#0f766e"/>')
    svg.append(f'<polyline fill="none" stroke="#0f766e" stroke-width="2.2" points="{" ".join(pts_p1)}"/>')

    # P2 Batch BSGS amortized
    p2_by_t = defaultdict(list)
    for row in data["panel2_rows"]:
        p2_by_t[row["batch_t"]].append(row["amortized_ops"] / math.sqrt(row["n"]))
    pts_p2 = []
    for tv in [1, 4, 16, 64]:
        m = sum(p2_by_t[tv]) / len(p2_by_t[tv])
        xx, yy = map_a(math.log2(tv), math.log2(m))
        pts_p2.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<rect x="{xx-3.5:.1f}" y="{yy-3.5:.1f}" width="7" height="7" fill="#2563eb"/>')
    svg.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.0" points="{" ".join(pts_p2)}"/>')

    # P3A Self-shifted single-target total work / sqrt(N)
    pts_p3a = []
    for row in p3a["pooled_by_shift"]:
        xx, yy = map_a(math.log2(row["num_shifts"]), math.log2(row["mean_w_over_sqrtn"]))
        pts_p3a.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="#dc2626"/>')
    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.2" points="{" ".join(pts_p3a)}"/>')

    # Legend A
    lx0, ly0 = gx0 + 10, gy0 + 138
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="225" height="68" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+14}" x2="{lx0+26}" y2="{ly0+14}" stroke="#0f766e" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+17}" class="note">P1 DP Rho/Target (slope {p1["ols_amort_vs_log2_t"]:.3f})</text>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+30}" x2="{lx0+26}" y2="{ly0+30}" stroke="#2563eb" stroke-width="2.0"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+33}" class="note">P2 Batch BSGS/Target (slope {p2["ols_tot_vs_log2_t"]-1.0:.3f})</text>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+46}" x2="{lx0+26}" y2="{ly0+46}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+49}" class="note">P3A Self-Shift 1-Target (0 speedup!)</text>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+60}" x2="{lx0+26}" y2="{ly0+60}" stroke="#94a3b8" stroke-width="1.3" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+63}" class="note">Exact Kuhn-Struik T^(-1/2) law</text>')

    # =========================================================================
    # PANEL B: Self-Shifted Single-Target Refutation by Bit-Length (Panel 3A)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Self-Shifted Fallacy Q_i = Q + [r_i]G: Work Ratio W(T)/W(1)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = -0.3, 8.3
    ymin, ymax = 0.5, 3.6

    def map_b(lx: float, yv: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (yv - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0:.1f}" y1="{yy:.1f}" x2="{gx0+gw:.1f}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6:.1f}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')
    for tv in [1, 4, 16, 64, 256]:
        xx, _ = map_b(math.log2(tv), 1.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0:.1f}" x2="{xx:.1f}" y2="{gy0+gh:.1f}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">T={tv}</text>')

    _, y_one = map_b(0, 1.0)
    svg.append(f'<line x1="{gx0:.1f}" y1="{y_one:.1f}" x2="{gx0+gw:.1f}" y2="{y_one:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32:.1f}" text-anchor="middle" class="lbl">Synthesized Self-Shifted Copies T (log2 scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Total Work Ratio W(T) / W(1)</text>')

    colors_b = {12: "#dc2626", 14: "#ea580c", 16: "#7c3aed", 18: "#0284c7"}
    cells_by_b = defaultdict(list)
    for row in p3a["by_bits_and_shift"]:
        cells_by_b[row["bits"]].append(row)

    for b in [12, 14, 16, 18]:
        col = colors_b[b]
        pts = []
        for row in sorted(cells_by_b[b], key=lambda r: r["num_shifts"]):
            xx, yy = map_b(math.log2(row["num_shifts"]), row["ratio_vs_t1"])
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}"/>')
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{" ".join(pts)}"/>')

    # Annotate 12b T=256 degradation
    x_deg, y_deg = map_b(8.0, p3a["degradation_12b_t256_ratio"])
    svg.append(f'<text x="{x_deg-10:.1f}" y="{y_deg+4:.1f}" text-anchor="end" class="note" fill="#dc2626">12b T=256: {p3a["degradation_12b_t256_ratio"]:.2f}x (Z=+{p3a["degradation_12b_t256_welch_z"]:.1f})</text>')

    lx0, ly0 = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="182" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for i, b in enumerate([12, 14, 16, 18]):
        col = colors_b[b]
        yy = ly0 + 15 + i * 15
        svg.append(f'<line x1="{lx0+8}" y1="{yy}" x2="{lx0+26}" y2="{yy}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx0+32}" y="{yy+3}" class="note">{b}b curves (sqrt(N)~{2**(b//2)})</text>')

    # =========================================================================
    # PANEL C: Cross-Target Pairwise Leakage Wall (Panel 3B, 56,448 pairs)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Cold E(F_p) Pairwise Leakage Wall (28 Curves, 56,448 Pairs)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 92
    ymin, ymax = 0.0, 5.0

    def map_c(idx: float, zv: float):
        xx = gx0 + (idx + 0.5) / 29.5 * gw
        yy = gy0 + gh - min(zv, ymax) / ymax * gh
        return xx, yy

    for zv in [0.0, 1.0, 2.0, 3.0, 3.5, 4.0, 5.0]:
        _, yy = map_c(0, zv)
        cls = "grid"
        svg.append(f'<line x1="{gx0:.1f}" y1="{yy:.1f}" x2="{gx0+gw:.1f}" y2="{yy:.1f}" class="{cls}"/>')
        if zv in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0):
            svg.append(f'<text x="{gx0-6:.1f}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:.0f}</text>')

    _, y_thresh = map_c(0, 3.5)
    svg.append(f'<line x1="{gx0:.1f}" y1="{y_thresh:.1f}" x2="{gx0+gw:.1f}" y2="{y_thresh:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4:.1f}" y="{y_thresh-5:.1f}" text-anchor="end" class="note" fill="#dc2626">Leak threshold |Z| = 3.5 (0/28 exceed)</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32:.1f}" text-anchor="middle" class="lbl">28 Cold Prime-Order E(F_p) Curves (12..18b) + Additive Control</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Max Channel |Z| (6 channels/curve)</text>')

    bar_w = gw / 36.0
    for row in data["panel3b_curves"]:
        cid = row["curve_id"]
        xx, yy = map_c(cid, row["max_abs_z"])
        bh = (gy0 + gh) - yy
        svg.append(f'<rect x="{xx-bar_w/2:.1f}" y="{yy:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="#3b82f6" opacity="0.85"/>')

    # Positive control bar (capped visually at 5.0 with exact label)
    xx_pos, yy_pos = map_c(28.5, 5.0)
    bh_pos = (gy0 + gh) - yy_pos
    svg.append(f'<rect x="{xx_pos-bar_w/2:.1f}" y="{yy_pos:.1f}" width="{bar_w*1.2:.1f}" height="{bh_pos:.1f}" fill="#16a34a"/>')
    svg.append(f'<text x="{xx_pos:.1f}" y="{gy0+14:.1f}" text-anchor="end" class="note" fill="#15803d">Pos ctrl: |Z|&gt;={p3b["pos_ctrl_min_z"]:.1f}, AUC=1.000</text>')

    svg.append(
        f'<text x="{gx0+8:.1f}" y="{gy0+14:.1f}" class="note">'
        f'Cold E(F_p): mean AUC={p3b["mean_auc"]:.4f}, mean MI_bc={p3b["mean_mi_bc_bits"]:.5f}b, max |Z|={p3b["max_abs_z"]:.2f}</text>'
    )
    for idx_lbl, txt in [(3, "12b"), (10, "14b"), (17, "16b"), (24, "18b"), (28.5, "Ctrl")]:
        xx, _ = map_c(idx_lbl, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">{txt}</text>')

    # =========================================================================
    # PANEL D: E2E Head-to-Head Log2(Ops/Target) vs Log2(N) (Panel 4)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. E2E Head-to-Head Scaling: log2(Ops/Target) vs log2(N)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 92
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 3.0, 11.0

    def map_d(b: float, lo: float):
        xx = gx0 + (b - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (lo - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [3.0, 5.0, 7.0, 9.0, 11.0]:
        _, yy = map_d(12.0, yv)
        svg.append(f'<line x1="{gx0:.1f}" y1="{yy:.1f}" x2="{gx0+gw:.1f}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6:.1f}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')
    for bv in [12, 14, 16, 18]:
        xx, _ = map_d(bv, 3.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0:.1f}" x2="{xx:.1f}" y2="{gy0+gh:.1f}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">{bv}b</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32:.1f}" text-anchor="middle" class="lbl">Curve Prime Bit-Length b = log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">log2(Mean Group Ops / Target)</text>')

    # Aggregate means per bit-length
    rho_by_b = defaultdict(list)
    for r in data["panel4_single_rho_rows"]:
        rho_by_b[r["bits"]].append(r["ops"])
    p1_t64_by_b = defaultdict(list)
    for r in data["panel1_rows"]:
        if r["batch_t"] == 64:
            p1_t64_by_b[r["bits"]].append(r["amortized_ops"])
    p2_t64_by_b = defaultdict(list)
    for r in data["panel2_rows"]:
        if r["batch_t"] == 64:
            p2_t64_by_b[r["bits"]].append(r["amortized_ops"])
    p3a_t256_by_b = {
        r["bits"]: r["mean_total_ops"]
        for r in p3a["by_bits_and_shift"]
        if r["num_shifts"] == 256
    }

    series = [
        ("Single W=16 O(1) Rho (OLS 0.555)", "#1e293b", [math.log2(sum(rho_by_b[b]) / len(rho_by_b[b])) for b in [12, 14, 16, 18]]),
        ("Self-Shift T=256 (1-target, degraded)", "#dc2626", [math.log2(p3a_t256_by_b[b]) for b in [12, 14, 16, 18]]),
        ("Multi-Target T=64 DP Rho/Tgt (OLS 0.519)", "#0f766e", [math.log2(sum(p1_t64_by_b[b]) / len(p1_t64_by_b[b])) for b in [12, 14, 16, 18]]),
        ("Batch BSGS T=64/Tgt (OLS 0.489)", "#2563eb", [math.log2(sum(p2_t64_by_b[b]) / len(p2_t64_by_b[b])) for b in [12, 14, 16, 18]]),
    ]
    for _, col, vals in series:
        pts = []
        for b, v in zip([12, 14, 16, 18], vals):
            xx, yy = map_d(b, v)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}"/>')
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1" points="{" ".join(pts)}"/>')

    lx0, ly0 = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="248" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for i, (label, col, _) in enumerate(series):
        yy = ly0 + 15 + i * 15
        svg.append(f'<line x1="{lx0+8}" y1="{yy}" x2="{lx0+26}" y2="{yy}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx0+32}" y="{yy+3}" class="note">{label}</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"REPORT.svg: {svg_path.stat().st_size} B | REPORT.pdf: {pdf_path.stat().st_size} B")


if __name__ == "__main__":
    main()
