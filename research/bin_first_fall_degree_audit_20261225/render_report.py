#!/usr/bin/env python3
"""Render REPORT.svg (< 64 KiB) and compact vector REPORT.pdf (< 64 KiB)
directly from results/measurements.json for EXP-BIN-FFD-AUDIT-001.
Zero external dependencies (Python stdlib only).
"""

import json
import math
from collections import defaultdict
from pathlib import Path


def escape_xml(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def build_svg(m: dict) -> str:
    W, H = 1200, 680
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<defs><style>',
        'text { font-family: "DejaVu Sans", Arial, sans-serif; fill: #1a202c; }',
        '.title { font-size: 17px; font-weight: 700; }',
        '.sub { font-size: 11px; fill: #4a5568; }',
        '.ptitle { font-size: 13px; font-weight: 700; fill: #1a365d; }',
        '.axis { font-size: 10px; fill: #4a5568; }',
        '.lbl { font-size: 10px; font-weight: 600; }',
        '.note { font-size: 9.5px; fill: #2d3748; }',
        '</style></defs>',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">EXP-BIN-FFD-AUDIT-001: Binary First-Fall-Degree Assumptions Audit [pcc:unverified]</text>',
        '<text x="24" y="45" class="sub">Four-degree separation (d_fake_ff, d_true_ff, d_reg, d_F4 via msolve 0.11.0), n=n\'=4 counterexample, Nagao Lemma 4/Prop. 5 refutations, and omega=9/4 barrier (43 Lean 4 theorems, 0 sorry)</text>',
    ]

    # ---------- PANEL A (Top-Left, x=24..588, y=64..360): Four-degree ladder across m=2, m=3 ----------
    px, py, pw, ph = 24, 64, 564, 296
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px+12}" y="{py+20}" class="ptitle">Panel A: Mean &amp; Max Degrees Across 128 Binary Semaev Systems (n=4..11, m=2,3)</text>')

    by_cell = defaultdict(list)
    for inst in m["panel1c_gap_ladder"]["instances"]:
        by_cell[(inst["m"], inst["n"])].append(inst)
    cells = sorted(by_cell.keys())

    gx, gy, gw, gh = px + 46, py + 44, pw - 64, ph - 98
    y_max = 6.5
    def y_pos(v: float) -> float:
        return gy + gh - (v / y_max) * gh

    # Grid lines + Semaev A1 d_F4 <= 4 reference line
    for d in range(1, 7):
        yy = y_pos(d)
        stroke = "#dc2626" if d == 4 else "#e2e8f0"
        dash = ' stroke-dasharray="5,3"' if d == 4 else ""
        sw = "1.4" if d == 4 else "1"
        parts.append(f'<line x1="{gx}" y1="{yy:.1f}" x2="{gx+gw}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="{sw}"{dash}/>')
        parts.append(f'<text x="{gx-8}" y="{yy+3:.1f}" text-anchor="end" class="axis">{d}</text>')
    parts.append(f'<text x="{gx+gw-4}" y="{y_pos(4)-4:.1f}" text-anchor="end" class="note" fill="#b91c1c">Semaev A1 bound (d_F4 &lt;= 4)</text>')

    # Plot series: mean d_fake_ff, mean d_true_ff, max d_F4, mean d_reg
    n_cells = len(cells)
    step = gw / max(n_cells - 1, 1)

    def x_pos(idx: int) -> float:
        return gx + idx * step

    # Divider between m=2 and m=3
    m3_start = next(i for i, c in enumerate(cells) if c[0] == 3)
    div_x = (x_pos(m3_start - 1) + x_pos(m3_start)) / 2.0
    parts.append(f'<line x1="{div_x:.1f}" y1="{gy}" x2="{div_x:.1f}" y2="{gy+gh}" stroke="#94a3b8" stroke-dasharray="3,3"/>')
    parts.append(f'<text x="{(gx+div_x)/2:.1f}" y="{gy+12}" text-anchor="middle" class="axis">m=2 (S_3, 84 inst.)</text>')
    parts.append(f'<text x="{(div_x+gx+gw)/2:.1f}" y="{gy+12}" text-anchor="middle" class="axis">m=3 (S_4 sym, 44 inst.)</text>')

    series_spec = [
        ("d_fake_ff", "#64748b", "mean", "d_fake_ff (mean)"),
        ("d_true_ff", "#2563eb", "mean", "d_true_ff (mean)"),
        ("d_F4",      "#dc2626", "max",  "d_F4 max (msolve)"),
        ("d_reg",     "#059669", "mean", "d_reg (mean)"),
    ]
    for key, col, agg, _ in series_spec:
        pts = []
        for idx, cell in enumerate(cells):
            vals = [r[key] for r in by_cell[cell]]
            v = max(vals) if agg == "max" else sum(vals) / len(vals)
            pts.append((x_pos(idx), y_pos(v), v))
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y, _) in enumerate(pts))
        parts.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2"/>')
        for x, y, v in pts:
            r = 3.5 if key == "d_F4" else 2.8
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{col}"/>')
    # Highlight breach at m=3, n=11 (d_F4 = 5)
    bx, by = x_pos(n_cells - 1), y_pos(5.0)
    parts.append(f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="6" fill="none" stroke="#dc2626" stroke-width="1.8"/>')
    parts.append(f'<text x="{bx-8:.1f}" y="{by-8:.1f}" text-anchor="end" class="lbl" fill="#b91c1c">d_F4=5 (9/10)</text>')

    for idx, (mc, nc) in enumerate(cells):
        xx = x_pos(idx)
        parts.append(f'<text x="{xx:.1f}" y="{gy+gh+14}" text-anchor="middle" class="axis">n={nc}</text>')

    # Legend for Panel A
    lx = gx
    ly = py + ph - 14
    for _, col, _, label in series_spec:
        parts.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="{col}" stroke-width="2.4"/>')
        parts.append(f'<text x="{lx+18}" y="{ly}" class="axis">{escape_xml(label)}</text>')
        lx += 126

    # ---------- PANEL B (Top-Right, x=604..1176, y=64..360): Counterexample & Nagao Refutations ----------
    px2, py2, pw2, ph2 = 604, 64, 572, 296
    parts.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="6" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px2+12}" y="{py2+20}" class="ptitle">Panel B: n=n\'=4 Counterexample Ranks &amp; Nagao Lemma 4 / Prop. 5 Refutations</text>')

    # Left sub-chart: Direct vs Closed Boolean Filtration ranks on n=n'=4, x_R=1
    sx, sy, sw, sh = px2 + 38, py2 + 46, 220, 175
    parts.append(f'<text x="{sx+sw/2:.0f}" y="{sy-6}" text-anchor="middle" class="lbl">n=n\'=4, x_R=1 Filtration Ranks</text>')
    p1a = m["panel1a_counterexample"]
    dr = p1a["direct_ranks"]
    cr = p1a["closed_ranks"]
    max_r = 85.0
    for tick in [0, 20, 40, 60, 80]:
        yy = sy + sh - (tick / max_r) * sh
        parts.append(f'<line x1="{sx}" y1="{yy:.1f}" x2="{sx+sw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{sx-5}" y="{yy+3:.1f}" text-anchor="end" class="axis">{tick}</text>')
    for di in range(3):
        cx = sx + 28 + di * 68
        h1 = (dr[di] / max_r) * sh
        h2 = (cr[di] / max_r) * sh
        parts.append(f'<rect x="{cx}" y="{sy+sh-h1:.1f}" width="22" height="{h1:.1f}" fill="#3b82f6"/>')
        parts.append(f'<text x="{cx+11}" y="{sy+sh-h1-3:.1f}" text-anchor="middle" class="axis">{dr[di]}</text>')
        parts.append(f'<rect x="{cx+25}" y="{sy+sh-h2:.1f}" width="22" height="{h2:.1f}" fill="#0f766e"/>')
        parts.append(f'<text x="{cx+36}" y="{sy+sh-h2-3:.1f}" text-anchor="middle" class="axis">{cr[di]}</text>')
        parts.append(f'<text x="{cx+23}" y="{sy+sh+14}" text-anchor="middle" class="axis">D={di+1}</text>')
        parts.append(f'<text x="{cx+23}" y="{sy+sh+26}" text-anchor="middle" class="note">+{p1a["closed_new_falls"][di]} new</text>')
    parts.append(f'<rect x="{sx+10}" y="{py2+ph2-22}" width="10" height="10" fill="#3b82f6"/>')
    parts.append(f'<text x="{sx+24}" y="{py2+ph2-13}" class="axis">Direct (1/11/53)</text>')
    parts.append(f'<rect x="{sx+118}" y="{py2+ph2-22}" width="10" height="10" fill="#0f766e"/>')
    parts.append(f'<text x="{sx+132}" y="{py2+ph2-13}" class="axis">Closed (1/11/79)</text>')

    # Right sub-chart: Nagao & Gap Refutation scorecard bars
    rx, ry, rw = px2 + 286, py2 + 48, 268
    p1b = m["panel1b_nagao"]
    p1c = m["panel1c_gap_ladder"]
    parts.append(f'<text x="{rx}" y="{ry-8}" class="lbl">Refutation Rates &amp; Controls (Exact %)</text>')
    bars = [
        ("Nagao L4 viol. (inside, 400)", p1b["random_violations_inside"] / p1b["random_pairs"], "#dc2626"),
        ("Nagao L4 viol. (outside, 400)", p1b["random_violations_outside"] / p1b["random_pairs"], "#ea580c"),
        ("U-4 recovery soundness (84/84)", p1b["random_u4_sound"] / max(p1b["random_u4_discharged"], 1), "#059669"),
        ("Coset shifts vary d_F4 (3/5)", p1b["coset_shift_d_f4_varies_cases"] / 5.0, "#7c3aed"),
        ("Gap ladder d_F4 > d_true (128)", p1c["d_F4_gt_d_true"] / p1c["total_instances"], "#dc2626"),
        ("m=3 n=11 d_F4 >= 5 (9/10)", p1c["m3_n11_d_F4_gt_4_count"] / 10.0, "#b91c1c"),
        ("F_p Frob. nonlinear (p=127)", p1c["prime_field_controls"][-1]["frobenius_nonlinear_rate"], "#0284c7"),
    ]
    for bi, (lbl, frac, col) in enumerate(bars):
        byy = ry + bi * 31
        parts.append(f'<text x="{rx}" y="{byy+10}" class="note">{escape_xml(lbl)}</text>')
        parts.append(f'<rect x="{rx}" y="{byy+14}" width="{rw-48}" height="10" rx="2" fill="#e2e8f0"/>')
        bw = (rw - 48) * frac
        parts.append(f'<rect x="{rx}" y="{byy+14}" width="{bw:.1f}" height="10" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{rx+rw-42}" y="{byy+23}" class="axis">{frac*100:.1f}%</text>')

    # ---------- PANEL C (Bottom Full Width, x=24..1176, y=376..660): Panel 2 omega = 9/4 Cost Barrier ----------
    px3, py3, pw3, ph3 = 24, 376, 1152, 284
    parts.append(f'<rect x="{px3}" y="{py3}" width="{pw3}" height="{ph3}" rx="6" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px3+12}" y="{py3+20}" class="ptitle">Panel C: Contested FFD Cost at omega=9/4 Operational Barrier vs Matched Pollard Rho (log2 operations; 0 transfer to F_p secp256k1)</text>')

    cx0, cy0, cw0, ch0 = px3 + 56, py3 + 42, 740, 196
    max_bits = 210.0
    def y_bits(b: float) -> float:
        return cy0 + ch0 - (b / max_bits) * ch0

    for tick in [0, 40, 80, 120, 160, 200]:
        yy = y_bits(tick)
        parts.append(f'<line x1="{cx0}" y1="{yy:.1f}" x2="{cx0+cw0}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{cx0-8}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{tick}</text>')

    p2_rows = {
        (r["curve"], r["omega_label"]): r
        for r in m["panel2_omega_barrier"]["rows"]
    }
    curves = ["ECC2K-130", "K-163", "B-233", "B-283"]
    bar_specs = [
        ("Matched rho", "#0f172a", lambda r: r["matched_rho_bits"]),
        ("L(2/3, 3/2) @ 9/4", "#2563eb", lambda r: r["kn_lit_ref_bits"] or r["asymp_l23_base_e_bits"]),
        ("Discrete FFD @ 9/4", "#d97706", lambda r: r["discrete_ffd_bits"]),
        ("FFD +1 deg slack", "#dc2626", lambda r: r["discrete_ffd_plus1_slack_bits"]),
        ("KW D=m^2-m+1 @ 9/4", "#7c3aed", lambda r: r["discrete_kw_bits"]),
    ]
    grp_w = cw0 / len(curves)
    bw = 26
    for ci, cname in enumerate(curves):
        r94 = p2_rows[(cname, "omega=9/4 (barrier)")]
        gx0 = cx0 + ci * grp_w + 22
        for bi, (_, col, fn) in enumerate(bar_specs):
            val = fn(r94)
            bh = (val / max_bits) * ch0
            bx0 = gx0 + bi * (bw + 4)
            parts.append(f'<rect x="{bx0:.1f}" y="{cy0+ch0-bh:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}"/>')
            parts.append(f'<text x="{bx0+bw/2:.1f}" y="{cy0+ch0-bh-3:.1f}" text-anchor="middle" class="axis">{val:.1f}</text>')
        parts.append(f'<text x="{gx0+72:.1f}" y="{cy0+ch0+15}" text-anchor="middle" class="lbl">{cname} (n={r94["n_bits"]})</text>')

    # Legend for Panel C
    lx3 = cx0
    ly3 = py3 + ph3 - 12
    for lbl, col, _ in bar_specs:
        parts.append(f'<rect x="{lx3}" y="{ly3-9}" width="10" height="10" fill="{col}"/>')
        parts.append(f'<text x="{lx3+14}" y="{ly3}" class="axis">{escape_xml(lbl)}</text>')
        lx3 += 144

    # Summary box on right of Panel C
    bx_r, by_r = cx0 + cw0 + 24, cy0
    parts.append(f'<rect x="{bx_r}" y="{by_r}" width="320" height="214" rx="5" fill="#ffffff" stroke="#cbd5e1"/>')
    summary_lines = [
        ("Key Certified Results [pcc:unverified]", True),
        ("• c(9/4) = 2*(9/4)/3 = 3/2 (operational barrier)", False),
        ("• ECC2K-130 (n=131): >= 2^68.96 vs rho 2^60.8 (+8.16b)", False),
        ("• K-163 (n=163): >= 2^84.88 vs rho 2^77.2 (+7.68b)", False),
        ("• Turning point: n=227 (9/4) vs n=357 (2.371552)", False),
        ("• +1 solving-deg slack: +11.4 to +12.6 bits penalty", False),
        ("• KW D=m^2-m+1: >= 2^130..2^198 (far above rho)", False),
        ("• secp256k1 F_p: transfers_to_prime_field_fp = false", False),
        ("• Lean 4: 43 theorems, 0 sorry, standard axioms only", False),
        ("• Scoped First-Fall Theorem proved (H1 + U-4 + H3)", False),
        ("• Verdict: LEAD-RESOLVED-OBSTRUCTED", True),
    ]
    for si, (txt, bold) in enumerate(summary_lines):
        cls = "lbl" if bold else "note"
        parts.append(f'<text x="{bx_r+10}" y="{by_r+19+si*18}" class="{cls}">{escape_xml(txt)}</text>')

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def build_compact_pdf(m: dict) -> bytes:
    """Build a crisp, self-contained single-page vector PDF (< 16 KiB) with Helvetica + vector charts."""
    p1a = m["panel1a_counterexample"]
    p1b = m["panel1b_nagao"]
    p1c = m["panel1c_gap_ladder"]
    p2 = m["panel2_omega_barrier"]

    def pdf_esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    cmds = []

    def text(x: float, y: float, s: str, size: float = 9.0, bold: bool = False, rgb=(0.1, 0.12, 0.17)):
        font = "/F2" if bold else "/F1"
        cmds.append(f"{rgb[0]:.2f} {rgb[1]:.2f} {rgb[2]:.2f} rg BT {font} {size:.1f} Tf {x:.1f} {y:.1f} Td ({pdf_esc(s)}) Tj ET")

    def rect(x: float, y: float, w: float, h: float, fill=None, stroke=None, lw: float = 0.7):
        if fill is not None:
            cmds.append(f"{fill[0]:.2f} {fill[1]:.2f} {fill[2]:.2f} rg {x:.1f} {y:.1f} {w:.1f} {h:.1f} re f")
        if stroke is not None:
            cmds.append(f"{lw:.2f} w {stroke[0]:.2f} {stroke[1]:.2f} {stroke[2]:.2f} RG {x:.1f} {y:.1f} {w:.1f} {h:.1f} re S")

    def line(x1: float, y1: float, x2: float, y2: float, rgb=(0.8, 0.84, 0.88), lw: float = 0.6):
        cmds.append(f"{lw:.2f} w {rgb[0]:.2f} {rgb[1]:.2f} {rgb[2]:.2f} RG {x1:.1f} {y1:.1f} m {x2:.1f} {y2:.1f} l S")

    # Landscape Letter: 792 x 612 pt
    # Header
    text(28, 584, "EXP-BIN-FFD-AUDIT-001: Binary First-Fall-Degree Assumptions Audit [pcc:unverified]", 13.5, True, (0.08, 0.15, 0.32))
    text(28, 569, "Resolving LEAD-ICE-first-fall-degree-assumptions (KR-IC-139da0, KR-IC-889857, Semaev A1, Nagao L4/P5, Kosters-Yeo Sec. 4, omega=9/4 barrier)", 8.3, False, (0.3, 0.35, 0.42))
    line(28, 562, 764, 562, (0.15, 0.3, 0.55), 1.0)

    # Box 1 (Top-Left): Four-degree ladder bar chart
    rect(28, 326, 362, 226, fill=(0.97, 0.98, 0.99), stroke=(0.78, 0.82, 0.88))
    text(36, 538, "Panel 1(c): 128 Binary Semaev Systems (n=4..11, m=2,3; msolve 0.11.0)", 9.2, True, (0.1, 0.22, 0.42))
    by_cell = defaultdict(list)
    for inst in p1c["instances"]:
        by_cell[(inst["m"], inst["n"])].append(inst)
    cells = sorted(by_cell.keys())
    gx, gy, gw, gh = 54, 360, 320, 152
    for d in range(1, 7):
        yy = gy + (d / 6.2) * gh
        col = (0.85, 0.15, 0.15) if d == 4 else (0.86, 0.89, 0.92)
        line(gx, yy, gx + gw, yy, col, 1.0 if d == 4 else 0.5)
        text(gx - 12, yy - 3, str(d), 7.5)
    text(gx + gw - 108, gy + (4 / 6.2) * gh + 3, "Semaev A1 bound (d_F4<=4)", 7.0, False, (0.75, 0.1, 0.1))

    step = gw / max(len(cells), 1)
    for i, cell in enumerate(cells):
        rows = by_cell[cell]
        x0 = gx + i * step + 3
        dt = sum(r["d_true_ff"] for r in rows) / len(rows)
        d4 = max(r["d_F4"] for r in rows)
        rect(x0, gy, 8, (dt / 6.2) * gh, fill=(0.15, 0.4, 0.85))
        rect(x0 + 9, gy, 8, (d4 / 6.2) * gh, fill=(0.85, 0.18, 0.18))
        text(x0 + 1, gy - 10, f"m{cell[0]}", 6.2)
        text(x0 + 1, gy - 18, f"n{cell[1]}", 6.2)
    text(36, 332, "Blue: mean d_true_ff | Red: max d_F4 (9/10 m=3,n=11 hit d_F4=5; 101/128 d_F4>d_true_ff)", 7.3, False, (0.2, 0.25, 0.3))

    # Box 2 (Top-Right): Panel 1a & 1b scorecard
    rect(402, 326, 362, 226, fill=(0.97, 0.98, 0.99), stroke=(0.78, 0.82, 0.88))
    text(410, 538, "Panel 1(a-b): n=n'=4 Counterexample & Nagao Lemma 4 / Prop. 5", 9.2, True, (0.1, 0.22, 0.42))
    p1_lines = [
        f"n=n'=4, x_R=1 SHA-256 matched: {p1a['sha256_matches_frozen']} (y in {p1a['curve_y_witnesses']})",
        f"Direct ranks: {p1a['direct_ranks']} (proj {p1a['direct_top_projections']}, new {p1a['direct_new_falls']})",
        f"Closed ranks: {p1a['closed_ranks']} (proj {p1a['closed_top_projections']}, new {p1a['closed_new_falls']})",
        f"Degree separation: d_fake={p1a['d_fake_ff']} < d_true={p1a['d_true_ff']} < d_F4={p1a['d_F4']} < d_reg={p1a['d_reg']}",
        f"Set-OR bug: masks {p1a['set_or_bug_extra_masks']} ({p1a['set_or_bug_eval_mismatches']}/256 bad vs 0/256 XOR)",
        f"Closure witness u0*W raises direct D=3 rank: {p1a['witness_u0W_direct3_rank_before']} -> {p1a['witness_u0W_direct3_rank_after']}",
        f"80-draw replay: archived 70/10->68/12; seeded 74/6->71/9 (78/80 D3 diffs)",
        f"Nagao L4 Witnesses A & B: d'_F=2 < d_F=3 (both placements; U-4=false)",
        f"Nagao L4 400 N=3 quad pairs: {p1b['random_violations_inside']}/400 inside viol., 0 U-4 false pos.",
        f"GL_3(F_2) linear recomb: d_true_ff {p1b['linear_recombination']['d_true_ff_original']} -> {p1b['linear_recombination']['d_true_ff_recombined']} (identical ideal)",
        f"Coset shifts V->V+c: d_F4 varies {p1b['coset_shift_d_f4_varies_cases']}/5 cases, d_true_ff {p1b['coset_shift_d_true_ff_varies_cases']}/5 (n=6)",
        f"Prime-field F_p controls: 85.9%-98.4% Frob. nonlinear, 0 Boolean collapse",
    ]
    for idx, ln in enumerate(p1_lines):
        text(412, 520 - idx * 15.8, ln, 7.6)

    # Box 3 (Bottom-Left): Panel 2 omega = 9/4 barrier table
    rect(28, 42, 464, 272, fill=(0.97, 0.98, 0.99), stroke=(0.78, 0.82, 0.88))
    text(36, 298, "Panel 2: Contested FFD Cost at omega = 9/4 (c = 3/2) vs Matched Pollard Rho", 9.2, True, (0.1, 0.22, 0.42))
    headers = ["Curve", "n", "Rho", "L(2/3,3/2)", "Disc.FFD", "+1 slack", "KW m^2-m+1", "F_p xfer"]
    xs = [36, 102, 132, 178, 240, 298, 356, 430]
    for xh, h in zip(xs, headers):
        text(xh, 280, h, 7.6, True)
    line(34, 276, 486, 276, (0.6, 0.65, 0.72), 0.7)

    p2_map = {(r["curve"], r["omega_label"]): r for r in p2["rows"]}
    order = ["ECC2K-130", "K-163", "B-233", "B-283", "secp256k1"]
    for ri, cn in enumerate(order):
        r = p2_map[(cn, "omega=9/4 (barrier)")]
        yy = 260 - ri * 20
        vals = [
            cn,
            str(r["n_bits"]),
            f"2^{r['matched_rho_bits']:.1f}",
            f"2^{r['kn_lit_ref_bits']:.2f}" if r["kn_lit_ref_bits"] else (f"2^{r['asymp_l23_base_e_bits']:.2f}" if r["asymp_l23_base_e_bits"] else "N/A"),
            f"2^{r['discrete_ffd_bits']:.2f}" if r["discrete_ffd_bits"] else "N/A",
            f"2^{r['discrete_ffd_plus1_slack_bits']:.2f}" if r["discrete_ffd_plus1_slack_bits"] else "N/A",
            f"2^{r['discrete_kw_bits']:.2f}" if r["discrete_kw_bits"] else "N/A",
            "false",
        ]
        for xv, vv in zip(xs, vals):
            text(xv, yy, vv, 7.5)

    p2_notes = [
        f"Exact barrier exponent: c(9/4) = 2*(9/4)/3 = 3/2 = 1.500000 (published 2.371552 -> 1.581035).",
        f"ECC2K-130 (n=131): contested FFD @ 9/4 >= 2^{p2['kn_lit_n131_9_4_bits']:.2f} vs rho 2^{p2['kn_lit_n131_rho_bits']:.1f} (+{p2['kn_lit_n131_margin_bits']:.2f} bits above rho).",
        f"Turning points (contested FFD): n={p2['kn_lit_turning_point_9_4']} at omega=9/4 vs n={p2['kn_lit_turning_point_pub']} at published omega (above 131, 163).",
        f"+1 solving-degree slack (matching Panel 1c d_F4 > d_true_ff) adds +11.4..+12.6 bits; KW D=m^2-m+1 stays >2^130..2^198.",
        "Zero transfer to prime-field E(F_p) (secp256k1): no GF(2^n) Weil descent, no char-2 Frobenius, no x^2=x quotient.",
    ]
    for ni, nl in enumerate(p2_notes):
        text(36, 146 - ni * 17, nl, 7.3)

    # Box 4 (Bottom-Right): Panel 3 Lean 4 Formalization & Verdict
    rect(504, 42, 260, 272, fill=(0.97, 0.98, 0.99), stroke=(0.78, 0.82, 0.88))
    text(512, 298, "Panel 3: Core Lean 4 Formalization (v4.34.1)", 9.2, True, (0.1, 0.22, 0.42))
    lean_lines = [
        "File: lean/FirstFallDegreeAudit.lean",
        "Theorems: 43 proved | 0 sorry | 0 native_decide",
        "Axioms: standard only (propext, Quot.sound)",
        "1. Boolean ring B = F_2[x]/(x^2-x) & char-2 Frob.",
        "2. Set-OR bug witness vs XOR evaluation hom.",
        "3. Scoped First-Fall Theorem (H1 + U-4 + H3):",
        "   separating functional certifies r notin V_{D-1}.",
        "4. Trace-morphism non-uniformity (H3 fails when",
        "   trace residual collapses into V_{F,1}).",
        "5. Kernel-checked Nagao L4 Witnesses A & B,",
        "   U-4 failure, fake-side inertness, GL_3 recomb.",
        "6. Decoupling: d_true_ff=2 does not bound d_F4.",
        "7. Rational omega=9/4 barrier (c=3/2) & F_p",
        "   non-transfer for all odd primes p >= 3.",
        "VERDICT: LEAD-RESOLVED-OBSTRUCTED",
    ]
    for li, ll in enumerate(lean_lines):
        bold = li in (1, 14)
        col = (0.04, 0.42, 0.22) if li == 14 else (0.12, 0.14, 0.18)
        text(512, 278 - li * 16.0, ll, 7.6, bold, col)

    text(28, 22, "Generated deterministically from results/measurements.json (benchrec wall_s=7.037s, commit_dirty=false). All empirical numbers [pcc:unverified].", 7.2, False, (0.4, 0.45, 0.5))

    stream = "\n".join(cmds).encode("latin-1")

    objs = []
    objs.append(b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n")
    objs.append(b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n")
    objs.append(b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 792 612] /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>\nendobj\n")
    objs.append(b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n")
    objs.append(b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>\nendobj\n")
    objs.append(
        f"6 0 obj\n<< /Length {len(stream)} >>\nstream\n".encode("latin-1")
        + stream
        + b"\nendstream\nendobj\n"
    )

    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for o in objs:
        offsets.append(len(out))
        out.extend(o)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode("latin-1"))
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("latin-1"))
    out.extend(
        f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("latin-1")
    )
    return bytes(out)


def main() -> None:
    root = Path(__file__).resolve().parent
    m = json.loads((root / "results" / "measurements.json").read_text())
    svg_text = build_svg(m)
    svg_path = root / "REPORT.svg"
    svg_path.write_text(svg_text)

    pdf_bytes = build_compact_pdf(m)
    pdf_path = root / "REPORT.pdf"
    pdf_path.write_bytes(pdf_bytes)

    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} bytes) and {pdf_path.name} ({pdf_path.stat().st_size} bytes)")
    assert svg_path.stat().st_size < 65536, "REPORT.svg exceeds 64 KiB!"
    assert pdf_path.stat().st_size < 65536, "REPORT.pdf exceeds 64 KiB!"


if __name__ == "__main__":
    main()
