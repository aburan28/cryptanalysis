#!/usr/bin/env python3
"""Generate 4-panel REPORT.svg (< 32 KiB) from results/measurements.json."""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text())
OUT = ROOT / "REPORT.svg"


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> None:
    w, h = 960, 620
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<style>',
        'text { font-family: Helvetica, Arial, sans-serif; fill: #0f172a; }',
        '.title { font-size: 15px; font-weight: bold; }',
        '.ptitle { font-size: 11.5px; font-weight: bold; fill: #1e3a5f; }',
        '.lbl { font-size: 9.2px; fill: #334155; }',
        '.val { font-size: 8.5px; fill: #0f172a; font-weight: bold; }',
        '.sub { font-size: 9px; fill: #475569; }',
        '</style>',
        f'<text x="480" y="24" text-anchor="middle" class="title">Prime-Field E(F_p) Pollard-Rho Walk Triple Resolution (PRIME-RHO-WALK-TRIPLE-20261225)</text>',
        f'<text x="480" y="40" text-anchor="middle" class="sub">1,176 Panel-1 + 504 Panel-2 + 1,280 Panel-3 verified DLP solves | 162,000 DP trap starts | 58 Core Lean 4 theorems [pcc:unverified]</text>',
    ]

    # Panel boxes: 2x2 grid
    boxes = [
        (20, 56, 450, 260, "Panel 1: Best-of-k Net ops30 Ratio vs Batch Width W (24b)"),
        (490, 56, 450, 260, "Panel 2: Correlated & Shared-Sum Walks (24b, W=16, M=64)"),
        (20, 336, 450, 260, "Panel 3A: Short-Cycle Trap Rate (162,000 Starts, 2^-10..2^-13)"),
        (490, 336, 450, 260, "Panel 3B: Quotient Scaling (1,280 Solves, 20..28b, OLS ~0.50)"),
    ]
    for bx, by, bw, bh, title in boxes:
        lines.append(
            f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="6" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>'
        )
        lines.append(f'<text x="{bx + 12}" y="{by + 19}" class="ptitle">{esc(title)}</text>')

    # --- Panel 1: Grouped bars of net_ops30_ratio at W=1, 16, 64 for key variants ---
    p1_vars = ["shared_pm_k2", "indep_k2", "shared_pm_k4", "indep_k4", "indep_k8"]
    p1_labels = ["pm k=2", "ind k=2", "pm k=4", "ind k=4", "ind k=8"]
    p1_map = {(r["variant"], r["batch_w"]): r["net_ops30_ratio"] for r in DATA["panel1"]["pricing_rows"]}
    gx, gy, gw, gh = 62, 92, 385, 178
    ymax1 = 4.0
    # Baseline y=1.0 line
    y_one = gy + gh - (1.0 / ymax1) * gh
    lines.append(f'<line x1="{gx}" y1="{gy + gh}" x2="{gx + gw}" y2="{gy + gh}" stroke="#94a3b8"/>')
    lines.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy + gh}" stroke="#94a3b8"/>')
    lines.append(f'<line x1="{gx}" y1="{y_one:.1f}" x2="{gx + gw}" y2="{y_one:.1f}" stroke="#dc2626" stroke-dasharray="4,3" stroke-width="1.1"/>')
    lines.append(f'<text x="{gx + gw - 4}" y="{y_one - 4:.1f}" text-anchor="end" class="sub" fill="#dc2626">1.00x break-even</text>')
    for tick in [0, 1, 2, 3, 4]:
        yt = gy + gh - (tick / ymax1) * gh
        lines.append(f'<text x="{gx - 6}" y="{yt + 3:.1f}" text-anchor="end" class="lbl">{tick}.0x</text>')
    w_colors = {1: "#38bdf8", 16: "#2563eb", 64: "#1e3a8a"}
    group_w = gw / len(p1_vars)
    for gi, (v, lbl) in enumerate(zip(p1_vars, p1_labels)):
        cx = gx + gi * group_w + 10
        for wi, bw_val in enumerate([1, 16, 64]):
            val = p1_map[(v, bw_val)]
            bh_bar = min(val, ymax1) / ymax1 * gh
            bx_bar = cx + wi * 17
            by_bar = gy + gh - bh_bar
            lines.append(
                f'<rect x="{bx_bar:.1f}" y="{by_bar:.1f}" width="15" height="{bh_bar:.1f}" fill="{w_colors[bw_val]}"/>'
            )
            if wi == 2:
                lines.append(f'<text x="{bx_bar + 7.5:.1f}" y="{by_bar - 3:.1f}" text-anchor="middle" class="val">{val:.2f}</text>')
        lines.append(f'<text x="{cx + 25:.1f}" y="{gy + gh + 14}" text-anchor="middle" class="lbl">{lbl}</text>')
    # Legend for Panel 1
    for i, (bw_val, col) in enumerate([(1, "#38bdf8"), (16, "#2563eb"), (64, "#1e3a8a")]):
        lx = gx + 10 + i * 75
        lines.append(f'<rect x="{lx}" y="{gy + gh + 22}" width="10" height="8" fill="{col}"/>')
        lines.append(f'<text x="{lx + 14}" y="{gy + gh + 30}" class="lbl">W={bw_val}</text>')

    # --- Panel 2: Horizontal bars of 24b ops30_ratio_vs_plain ---
    p2_24 = {c["arm"]: c["ops30_ratio_vs_plain"] for c in DATA["panel2"]["cells"] if c["bits"] == 24}
    p2_order = [
        ("negation_fixed_ref", "Negation fixed (ref)", "#16a34a"),
        ("plain_v2_rho", "Plain v2 rho (1.00x)", "#64748b"),
        ("pair_table_ri_rj", "Pair table R_i+R_j", "#0284c7"),
        ("batched_shared_sum_lookahead", "Batched lookahead", "#0369a1"),
        ("epoch_rule_rotation", "Epoch rule rotation", "#d97706"),
        ("shared_index_seq", "Shared index (0 inter)", "#dc2626"),
    ]
    px, py, pw = 640, 96, 270
    xmax2 = 8.0
    x_one2 = px + (1.0 / xmax2) * pw
    lines.append(f'<line x1="{x_one2:.1f}" y1="{py - 4}" x2="{x_one2:.1f}" y2="{py + 180}" stroke="#94a3b8" stroke-dasharray="4,3"/>')
    for idx, (arm, lbl, col) in enumerate(p2_order):
        val = p2_24[arm]
        by_row = py + idx * 30
        bw_bar = min(val, xmax2) / xmax2 * pw
        lines.append(f'<text x="{px - 8}" y="{by_row + 13}" text-anchor="end" class="lbl">{esc(lbl)}</text>')
        lines.append(f'<rect x="{px}" y="{by_row + 2}" width="{bw_bar:.1f}" height="16" rx="2" fill="{col}"/>')
        lines.append(f'<text x="{px + bw_bar + 5:.1f}" y="{by_row + 13}" class="val">{val:.2f}x</text>')
    lines.append(f'<text x="{px + 125}" y="{py + 196}" text-anchor="middle" class="sub">24b ops30 ratio vs plain_v2_rho (lower is better; shared_index 24,240/24,240 diff inv)</text>')

    # --- Panel 3A: Short-cycle trap rate by family & mode at dp=2^-10 and 2^-13 ---
    agg = defaultdict(lambda: [0, 0])
    for c in DATA["panel3"]["trap_cells"]:
        if c["dp_bits"] == 13:
            k = (c["family"], c["mode"])
            agg[k][0] += c["starts"]
            agg[k][1] += c["trapped_2cycle"] + c["trapped_short_3_to_16"]
    fams = [("generic_neg2", "Neg-2 (j gen)"), ("j1728_glv4", "GLV-4 (j=1728)"), ("j0_glv6", "GLV-6 (j=0)")]
    modes = [("raw", "raw", "#dc2626"), ("escape_1step", "esc_1step", "#f59e0b"), ("escape_full", "esc_full (0.0%)", "#16a34a")]
    ax, ay, aw, ah = 62, 372, 385, 174
    lines.append(f'<line x1="{ax}" y1="{ay + ah}" x2="{ax + aw}" y2="{ay + ah}" stroke="#94a3b8"/>')
    lines.append(f'<line x1="{ax}" y1="{ay}" x2="{ax}" y2="{ay + ah}" stroke="#94a3b8"/>')
    for pct in [0, 25, 50, 75, 100]:
        yt = ay + ah - (pct / 100.0) * ah
        lines.append(f'<text x="{ax - 6}" y="{yt + 3:.1f}" text-anchor="end" class="lbl">{pct}%</text>')
    gw3 = aw / len(fams)
    for fi, (fk, flbl) in enumerate(fams):
        cx = ax + fi * gw3 + 18
        for mi, (mk, _, col) in enumerate(modes):
            st, tr = agg[(fk, mk)]
            pct = 100.0 * tr / max(st, 1)
            bh_bar = max(pct / 100.0 * ah, 2.0 if pct == 0 else 0.0)
            bx_bar = cx + mi * 28
            by_bar = ay + ah - bh_bar
            lines.append(f'<rect x="{bx_bar:.1f}" y="{by_bar:.1f}" width="24" height="{bh_bar:.1f}" fill="{col}"/>')
            lines.append(f'<text x="{bx_bar + 12:.1f}" y="{by_bar - 3:.1f}" text-anchor="middle" class="val">{pct:.1f}%</text>')
        lines.append(f'<text x="{cx + 40:.1f}" y="{ay + ah + 14}" text-anchor="middle" class="lbl">{flbl}</text>')
    for i, (_, mlbl, col) in enumerate(modes):
        lx = ax + 8 + i * 118
        lines.append(f'<rect x="{lx}" y="{ay + ah + 23}" width="10" height="8" fill="{col}"/>')
        lines.append(f'<text x="{lx + 14}" y="{ay + ah + 31}" class="lbl">{mlbl} (dp=2^-13)</text>')

    # --- Panel 3B: log2(mean_steps) vs log2(r) for 4 variants (20..28b) ---
    bx4, by4, bw4, bh4 = 545, 372, 370, 174
    lines.append(f'<line x1="{bx4}" y1="{by4 + bh4}" x2="{bx4 + bw4}" y2="{by4 + bh4}" stroke="#94a3b8"/>')
    lines.append(f'<line x1="{bx4}" y1="{by4}" x2="{bx4}" y2="{by4 + bh4}" stroke="#94a3b8"/>')
    xmin4, xmax4 = 18.0, 28.0
    ymin4, ymax4 = 8.0, 15.0
    for xv in [18, 20, 22, 24, 26, 28]:
        xp = bx4 + (xv - xmin4) / (xmax4 - xmin4) * bw4
        lines.append(f'<text x="{xp:.1f}" y="{by4 + bh4 + 13}" text-anchor="middle" class="lbl">{xv}</text>')
    for yv in [8, 10, 12, 14]:
        yp = by4 + bh4 - (yv - ymin4) / (ymax4 - ymin4) * bh4
        lines.append(f'<text x="{bx4 - 6}" y="{yp + 3:.1f}" text-anchor="end" class="lbl">{yv}</text>')
    lines.append(f'<text x="{bx4 + bw4 / 2:.1f}" y="{by4 + bh4 + 27}" text-anchor="middle" class="sub">log2(r) [prime subgroup order bits] | y = log2(mean steps)</text>')

    v_styles = [
        ("plain_v2", "plain_v2", "#475569"),
        ("negation_esc", "negation (0.72x)", "#2563eb"),
        ("glv4_esc", "GLV-4 (0.57x)", "#7c3aed"),
        ("glv6_esc", "GLV-6 (0.44x)", "#16a34a"),
    ]
    ols_map = {f["variant"]: f["slope_steps"] for f in DATA["panel3"]["ols_fits"]}
    import math
    for vi, (vk, vlbl, col) in enumerate(v_styles):
        pts_v = [c for c in DATA["panel3"]["e2e_cells"] if c["variant"] == vk]
        pts_v.sort(key=lambda c: c["r"])
        coords = []
        for c in pts_v:
            lx = math.log2(c["r"])
            ly = math.log2(c["mean_steps"])
            xp = bx4 + (lx - xmin4) / (xmax4 - xmin4) * bw4
            yp = by4 + bh4 - (ly - ymin4) / (ymax4 - ymin4) * bh4
            coords.append((xp, yp))
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in coords)
        lines.append(f'<polyline points="{poly}" fill="none" stroke="{col}" stroke-width="2.0"/>')
        for x, y in coords:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')
        ly_leg = by4 + 12 + vi * 14
        lines.append(f'<line x1="{bx4 + 12}" y1="{ly_leg - 3}" x2="{bx4 + 28}" y2="{ly_leg - 3}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(f'<text x="{bx4 + 33}" y="{ly_leg}" class="lbl">{vlbl}, m={ols_map[vk]:.3f}</text>')

    lines.append("</svg>\n")
    OUT.write_text("\n".join(lines))
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
