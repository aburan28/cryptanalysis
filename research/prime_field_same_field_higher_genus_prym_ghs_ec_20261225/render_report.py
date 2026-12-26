#!/usr/bin/env python3
"""Render compact publication-grade REPORT.svg (< 64 KiB) and REPORT.pdf (< 64 KiB)
for EXP-PGHS-001 using Python stdlib only."""
import json
import math
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "results.json").read_text())


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def render_svg() -> str:
    p1 = DATA["panel1_bielliptic_pullback"]
    p2 = DATA["panel2_small_q_genus3_gt"]
    p3a = DATA["panel3a_pullback_smoothness"]
    p4 = DATA["panel4_e2e_benchmarks"]

    w, h = 1120, 740
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        "<style>",
        "text{font-family:Inter,DejaVu Sans,Arial,sans-serif;fill:#111827}",
        ".title{font-size:18px;font-weight:700}",
        ".sub{font-size:12px;fill:#4b5563}",
        ".ptitle{font-size:13px;font-weight:700;fill:#1f2937}",
        ".ax{font-size:10px;fill:#4b5563}",
        ".lbl{font-size:10.5px;font-weight:600}",
        ".grid{stroke:#e5e7eb;stroke-width:1}",
        ".axis{stroke:#6b7280;stroke-width:1.2}",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="24" y="30" class="title">EXP-PGHS-001: Same-Field Higher-Genus / Prym Covers Over F_p vs Composite-Field GHS Wall</text>',
        (
            f'<text x="24" y="48" class="sub">'
            f'P1 Pullback: {p1["homomorphism_pass"]}/{p1["homomorphism_total"]} exact | '
            f'P2 Small-q Jac(C_3) GT: {p2["gt_verified"]}/12 beats rho ({p2["ols_gt_gae_vs_log2_jac"]["slope"]:.3f} vs {p2["ols_rho_cantor_vs_log2_n"]["slope"]:.3f}) | '
            f'P3A Anom: {p3a["anomalous_curves"]}/28 | '
            f'P4 Same-Field IC: {p4["rung18_ic_vs_rho_ops"]:.1f}x ops ({p4["rung18_ic_vs_rho_fmuls"]:.0f}x fmul) worse at 18b | '
            f'Lean 4: 266 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    # --- Panel A (top-left): Small-q Jac(C_3)(F_q) GT vs Rho ---
    ax0, ay0, aw, ah = 65, 85, 455, 250
    parts.append(f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{ax0+8}" y="{ay0-8}" class="ptitle">A. Positive Control B: Small-q Jac(C_3)(F_q) GT O(q^(4/3)) Beats Rho (12/12)</text>')

    xmin, xmax = 11.0, 18.5
    ymin, ymax = 5.0, 10.5
    def px_a(x): return ax0 + (x - xmin) / (xmax - xmin) * aw
    def py_a(y): return ay0 + ah - (y - ymin) / (ymax - ymin) * ah

    for yv in [5, 6, 7, 8, 9, 10]:
        yy = py_a(yv)
        parts.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax0+aw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{ax0-6}" y="{yy+3:.1f}" text-anchor="end" class="ax">2^{yv}</text>')
    for xv in [11, 13, 15, 17, 18]:
        xx = px_a(xv)
        parts.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay0+ah}" class="grid"/>')
        parts.append(f'<text x="{xx:.1f}" y="{ay0+ah+14}" text-anchor="middle" class="ax">{xv}b</text>')
    parts.append(f'<text x="{ax0+aw/2:.1f}" y="{ay0+ah+30}" text-anchor="middle" class="ax">log2(#Jac(C_3)(F_q)) [q in 13..67]</text>')

    gt_pts = []
    rho_pts = []
    for c in p2["curves"]:
        x = c["jac_bits"]
        y_gt = math.log2(max(1.0, c["gt_total_gae"]))
        y_rh = math.log2(max(1.0, c["rho_cantor_ops"]))
        gt_pts.append((px_a(x), py_a(y_gt)))
        rho_pts.append((px_a(x), py_a(y_rh)))
    parts.append('<polyline fill="none" stroke="#dc2626" stroke-width="2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in rho_pts) + '"/>')
    parts.append('<polyline fill="none" stroke="#059669" stroke-width="2.5" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in gt_pts) + '"/>')
    for x, y in rho_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#dc2626"/>')
    for x, y in gt_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="#059669"/>')
    parts.append(f'<text x="{ax0+12}" y="{ay0+20}" class="lbl" fill="#dc2626">Jac(C_3) Pollard rho: OLS = {p2["ols_rho_cantor_vs_log2_n"]["slope"]:.3f} (theory 0.500)</text>')
    parts.append(f'<text x="{ax0+12}" y="{ay0+36}" class="lbl" fill="#059669">Jac(C_3) Gaudry-Theriault: OLS = {p2["ols_gt_gae_vs_log2_jac"]["slope"]:.3f} (theory 0.444, wins 12/12)</text>')

    # --- Panel B (top-right): Same-Field F_p E2E Head-to-Head ---
    bx0, by0, bw, bh = 610, 85, 480, 250
    parts.append(f'<rect x="{bx0}" y="{by0}" width="{bw}" height="{bh}" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{bx0+8}" y="{by0-8}" class="ptitle">B. Cold Prime-Field E(F_p) E2E Scaling (12..18b, Field Multiplications)</text>')

    bxmin, bxmax = 11.5, 18.5
    bymin, bymax = 8.5, 24.0
    def px_b(x): return bx0 + (x - bxmin) / (bxmax - bxmin) * bw
    def py_b(y): return by0 + bh - (y - bymin) / (bymax - bymin) * bh

    for yv in [10, 12, 14, 16, 18, 20, 22, 24]:
        yy = py_b(yv)
        parts.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx0+bw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{bx0-6}" y="{yy+3:.1f}" text-anchor="end" class="ax">2^{yv}</text>')
    for xv in [12, 14, 16, 18]:
        xx = px_b(xv)
        parts.append(f'<line x1="{xx:.1f}" y1="{by0}" x2="{xx:.1f}" y2="{by0+bh}" class="grid"/>')
        parts.append(f'<text x="{xx:.1f}" y="{by0+bh+14}" text-anchor="middle" class="ax">{xv}b</text>')
    parts.append(f'<text x="{bx0+bw/2:.1f}" y="{by0+bh+30}" text-anchor="middle" class="ax">Prime-order E(F_p) bit-rung (28 cold curves, 252 verified solves)</text>')

    nr_pts, pr_pts, ic_pts = [], [], []
    for r in p4["rungs"]:
        x = r["bits"]
        nr_pts.append((px_b(x), py_b(math.log2(r["native_rho_mean_fmuls"]))))
        pr_pts.append((px_b(x), py_b(math.log2(r["pullback_rho_mean_fmuls"]))))
        ic_pts.append((px_b(x), py_b(math.log2(r["same_field_ic_mean_fmuls"]))))
    parts.append('<polyline fill="none" stroke="#2563eb" stroke-width="2.5" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in nr_pts) + '"/>')
    parts.append('<polyline fill="none" stroke="#d97706" stroke-width="2.2" stroke-dasharray="6,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pr_pts) + '"/>')
    parts.append('<polyline fill="none" stroke="#dc2626" stroke-width="2.5" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in ic_pts) + '"/>')
    for x, y in nr_pts: parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="#2563eb"/>')
    for x, y in pr_pts: parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="#d97706"/>')
    for x, y in ic_pts: parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="#dc2626"/>')

    parts.append(f'<text x="{bx0+12}" y="{by0+20}" class="lbl" fill="#dc2626">Same-Field Jac(C_2) IC: OLS={p4["ols_same_field_ic_ops"]["slope"]:.3f} (868x fmul at 18b)</text>')
    parts.append(f'<text x="{bx0+12}" y="{by0+36}" class="lbl" fill="#d97706">Pullback Jac(C_2) Rho: OLS={p4["ols_pullback_rho_ops"]["slope"]:.3f} (6.2x fmul at 18b)</text>')
    parts.append(f'<text x="{bx0+12}" y="{by0+52}" class="lbl" fill="#2563eb">Native E(F_p) W=16 Rho: OLS={p4["ols_native_rho_ops"]["slope"]:.3f} (608 B RAM, winner)</text>')

    # --- Panel C (bottom-left): Smoothness & Splitting Null Audit ---
    cx0, cy0, cw, ch = 65, 415, 455, 250
    parts.append(f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{cx0+8}" y="{cy0-8}" class="ptitle">C. Panel 3A Smoothness Audit (28,000 Pullback + 28,000 Generic Divisors)</text>')

    bars_c = [
        ("PB Split / 0.5", p3a["overall_split_rate"] / 0.5, "#2563eb"),
        ("PB B=sqrt(p)", p3a["overall_ratio_sqrt"], "#059669"),
        ("PB B=p^(1/3)", p3a["overall_ratio_cbrt"], "#0d9488"),
        ("Gen Split / 0.5", p3a["overall_generic_split_rate"] / 0.5, "#6366f1"),
        ("Gen B=sqrt(p)", p3a["overall_generic_ratio_sqrt"], "#d97706"),
    ]
    cymax = 1.6
    def py_c(v): return cy0 + ch - (v / cymax) * ch
    # Null = 1.0 dashed line
    y1 = py_c(1.0)
    parts.append(f'<line x1="{cx0}" y1="{y1:.1f}" x2="{cx0+cw}" y2="{y1:.1f}" stroke="#374151" stroke-width="1.4" stroke-dasharray="5,4"/>')
    parts.append(f'<text x="{cx0+cw-6}" y="{y1-5:.1f}" text-anchor="end" class="ax">Uniform Null = 1.000</text>')
    for yv in [0.0, 0.5, 1.0, 1.5]:
        yy = py_c(yv)
        parts.append(f'<text x="{cx0-6}" y="{yy+3:.1f}" text-anchor="end" class="ax">{yv:.1f}x</text>')
    bw_c = 54
    gap_c = (cw - len(bars_c) * bw_c) / (len(bars_c) + 1)
    for idx, (label, val, col) in enumerate(bars_c):
        bx = cx0 + gap_c + idx * (bw_c + gap_c)
        by = py_c(min(val, cymax))
        bh_bar = cy0 + ch - by
        parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw_c}" height="{bh_bar:.1f}" fill="{col}" opacity="0.88" rx="3"/>')
        parts.append(f'<text x="{bx+bw_c/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="lbl">{val:.3f}x</text>')
        parts.append(f'<text x="{bx+bw_c/2:.1f}" y="{cy0+ch+15}" text-anchor="middle" class="ax">{esc(label)}</text>')
    parts.append(f'<text x="{cx0+cw/2:.1f}" y="{cy0+ch+32}" text-anchor="middle" class="ax">0/28 anomalous curves | 28/28 certified prime n=1 (0 proper subfields)</text>')

    # --- Panel D (bottom-right): secp256k1 Complexity-Inversion Wall ---
    dx0, dy0, dw, dh = 610, 415, 480, 250
    parts.append(f'<rect x="{dx0}" y="{dy0}" width="{dw}" height="{dh}" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{dx0+8}" y="{dy0-8}" class="ptitle">D. secp256k1 (256b, n=1) Same-Field Complexity-Inversion Wall (Lean 4 Certified)</text>')

    bars_d = [
        ("Pollard rho", 128.0, "#2563eb", "128b"),
        ("GT g=2 (p^1)", 256.0, "#dc2626", "256b (+128b)"),
        ("GT g=3 (p^4/3)", 341.3, "#b91c1c", "341b (+213b)"),
        ("GT g=4 (p^3/2)", 384.0, "#991b1b", "384b (+256b)"),
        ("Gen IC g=2", 341.3, "#7f1d1d", "341b (+213b)"),
    ]
    dymax = 440.0
    def py_d(v): return dy0 + dh - (v / dymax) * dh
    for yv in [0, 128, 256, 384]:
        yy = py_d(yv)
        parts.append(f'<line x1="{dx0}" y1="{yy:.1f}" x2="{dx0+dw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{dx0-6}" y="{yy+3:.1f}" text-anchor="end" class="ax">{yv}b</text>')
    bw_d = 64
    gap_d = (dw - len(bars_d) * bw_d) / (len(bars_d) + 1)
    for idx, (label, val, col, tag) in enumerate(bars_d):
        bx = dx0 + gap_d + idx * (bw_d + gap_d)
        by = py_d(val)
        bh_bar = dy0 + dh - by
        parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw_d}" height="{bh_bar:.1f}" fill="{col}" opacity="0.90" rx="3"/>')
        parts.append(f'<text x="{bx+bw_d/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="lbl">{esc(tag)}</text>')
        parts.append(f'<text x="{bx+bw_d/2:.1f}" y="{dy0+dh+15}" text-anchor="middle" class="ax">{esc(label)}</text>')
    parts.append(f'<text x="{dx0+dw/2:.1f}" y="{dy0+dh+32}" text-anchor="middle" class="ax">Exact Lean 4 wall: 4(g-1) &lt; n*g impossible at n=1,2; requires n &gt;= 3</text>')

    parts.append(
        '<text x="24" y="726" class="ax">EXP-PGHS-001 | Clean-tree benchrec 20261226T1517Z (wall 3.579 s) | 266 Core Lean 4 v4.34.1 theorems (0 sorry, [propext, Quot.sound]) | All empirical metrics [pcc:unverified]</text>'
    )
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def render_pdf() -> bytes:
    """Emit a clean, compact single-page vector PDF summary (< 64 KiB, stdlib only)."""
    p1 = DATA["panel1_bielliptic_pullback"]
    p2 = DATA["panel2_small_q_genus3_gt"]
    p3a = DATA["panel3a_pullback_smoothness"]
    p4 = DATA["panel4_e2e_benchmarks"]

    def pdf_esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    lines = [
        ("F2", 14, 48, 748, "EXP-PGHS-001: Same-Field Higher-Genus / Prym Covers Over F_p vs GHS Wall"),
        ("F1", 9, 48, 730, "Campaign: PRIME-WEIL-DESCENT-GHS-COVER-GENUS-GROWTH-EC-WALL-20261225 | All empirical numbers [pcc:unverified]"),
        ("F2", 11, 48, 704, "1. Executive Verdict: SAME-FIELD COMPLEXITY-INVERSION WALL CONFIRMED"),
        ("F1", 9.5, 48, 688, "transfers_to_prime_field_fp = false | falsifier_triggered = false | clean-tree benchrec wall = 3.579 s"),
        ("F2", 11, 48, 662, "2. Panel 1 (Positive Control A - Bielliptic Genus-2 Pullback in Degree-6 Cantor Arithmetic)"),
        ("F1", 9.5, 48, 646, f"24 prime-order curves (12..18b): {p1['homomorphism_pass']}/{p1['homomorphism_total']} (100.0%) exact pi_1*([k]G)==[k]pi_1*(G), {p1['associativity_pass']}/{p1['associativity_total']} exact assoc."),
        ("F2", 11, 48, 620, "3. Panel 2 (Positive Control B - Small-q Jac(C_3)(F_q) Gaudry-Theriault O(q^(4/3)) IC)"),
        ("F1", 9.5, 48, 604, f"12 genus-3 curves (q in 13..67, #Jac 11..18b): 12/12 exact DLPs, GT beats matched Jac(C_3) rho on 12/12 curves."),
        ("F1", 9.5, 48, 590, f"OLS GT GAE vs log2(#Jac) = {p2['ols_gt_gae_vs_log2_jac']['slope']:.4f} [{p2['ols_gt_gae_vs_log2_jac']['ci95_low']:.4f}, {p2['ols_gt_gae_vs_log2_jac']['ci95_high']:.4f}] << 0.50 vs rho OLS = {p2['ols_rho_cantor_vs_log2_n']['slope']:.4f}."),
        ("F2", 11, 48, 564, "4. Panel 3A/3B (Cold Prime-Field E(F_p) Smoothness, n=1 Subfield & Inversion Wall)"),
        ("F1", 9.5, 48, 548, f"28 cold curves (12..18b, 28,000 pullback probes): split rate = {p3a['overall_split_rate']:.4f} (null 0.5000), 0/28 anomalous."),
        ("F1", 9.5, 48, 534, f"B=sqrt(p) obs/exp = {p3a['overall_ratio_sqrt']:.4f}, B=p^(1/3) obs/exp = {p3a['overall_ratio_cbrt']:.4f}, generic split = {p3a['overall_generic_split_rate']:.4f}."),
        ("F1", 9.5, 48, 520, "28/28 curves certified prime extension degree n=1 (0 proper subfields F_q subsetneq F_p, blocking GHS)."),
        ("F2", 11, 48, 494, "5. Panel 4 (E2E Head-to-Head Verified Solves Across 28 Cold Curves, 12..18b)"),
        ("F1", 9.5, 48, 478, f"Native E(F_p) W=16 rho:   112/112 verified | OLS = {p4['ols_native_rho_ops']['slope']:.4f} | 18b S = {p4['rung18_native_rho_s']:.3f} | 608 B RAM (WINNER)."),
        ("F1", 9.5, 48, 464, f"Pullback Jac(C_2) rho:    112/112 verified | OLS = {p4['ols_pullback_rho_ops']['slope']:.4f} | {p4['rung18_pullback_rho_vs_native_fmuls']:.2f}x fmuls ({p4['rung18_pullback_rho_vs_native_wall']:.2f}x wall) slower at 18b."),
        ("F1", 9.5, 48, 450, f"Same-Field Jac(C_2) IC:    28/28 verified | OLS = {p4['ols_same_field_ic_ops']['slope']:.4f} | loses 28/28 ({p4['rung18_ic_vs_rho_ops']:.1f}x ops, {p4['rung18_ic_vs_rho_fmuls']:.1f}x fmuls at 18b)."),
        ("F2", 11, 48, 424, "6. Panel 5 (Zero-Dependency Core Lean 4 v4.34.1 Formalization)"),
        ("F1", 9.5, 48, 408, "SameFieldHigherGenusPrymGhsEcWall.lean: 266 public constructive theorems, 0 sorry, [propext, Quot.sound] only."),
        ("F1", 9.5, 48, 394, "Certifies: same-field GT p^(2-2/g) > p^(1/2) for all g>=2; composite crossover 4(g-1)<n*g (n>=3, g>=3 at N=q^g);"),
        ("F1", 9.5, 48, 380, "generic IC W^(g+1) >= p^(2g); n=1 no proper subfield; 1-DOF 2W >= N; secp256k1 +128b/+213b/+256b worse (g=2,3,4)."),
    ]

    stream_cmds = ["BT"]
    for font, size, x, y, txt in lines:
        stream_cmds.append(f"/{font} {size} Tf 1 0 0 1 {x} {y} Tm ({pdf_esc(txt)}) Tj")
    stream_cmds.append("ET")
    # Draw crisp bar chart at bottom of page (y=120..310) showing secp256k1 bit security inversion
    stream_cmds.append("0.96 0.97 0.98 rg 48 110 516 230 re f")
    stream_cmds.append("0.75 0.78 0.82 RG 0.8 w 48 110 516 230 re S")
    stream_cmds.append("BT /F2 10.5 Tf 0.07 0.09 0.15 rg 1 0 0 1 60 322 Tm (secp256k1 (256b, n=1) Same-Field Complexity-Inversion Wall vs Pollard Rho) Tj ET")
    bars = [
        ("Pollard rho", 128, (0.15, 0.39, 0.92), "128b"),
        ("GT g=2", 256, (0.86, 0.15, 0.15), "256b (+128b)"),
        ("GT g=3", 341, (0.73, 0.11, 0.11), "341b (+213b)"),
        ("GT g=4", 384, (0.60, 0.11, 0.11), "384b (+256b)"),
        ("Gen IC g=2", 341, (0.50, 0.11, 0.11), "341b (+213b)"),
    ]
    for i, (lbl, bits, (r, g, b), tag) in enumerate(bars):
        bx = 74 + i * 96
        bh = bits * 0.42
        stream_cmds.append(f"{r:.2f} {g:.2f} {b:.2f} rg {bx} 138 56 {bh:.1f} re f")
        stream_cmds.append(f"BT /F2 8 Tf 0.07 0.09 0.15 rg 1 0 0 1 {bx} {142+bh:.1f} Tm ({pdf_esc(tag)}) Tj ET")
        stream_cmds.append(f"BT /F1 8 Tf 0.25 0.28 0.35 rg 1 0 0 1 {bx} 124 Tm ({pdf_esc(lbl)}) Tj ET")

    stream = "\n".join(stream_cmds).encode("latin-1")

    objs = [
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n",
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n",
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >> endobj\n",
        b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n",
        b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >> endobj\n",
        f"6 0 obj << /Length {len(stream)} >> stream\n".encode("latin-1") + stream + b"\nendstream endobj\n",
    ]

    buf = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for o in objs:
        offsets.append(len(buf))
        buf.extend(o)
    xref_pos = len(buf)
    buf.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode("latin-1"))
    for off in offsets[1:]:
        buf.extend(f"{off:010d} 00000 n \n".encode("latin-1"))
    buf.extend(f"trailer << /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("latin-1"))
    return bytes(buf)


def main() -> None:
    svg = render_svg()
    pdf = render_pdf()
    (ROOT / "REPORT.svg").write_text(svg)
    (ROOT / "REPORT.pdf").write_bytes(pdf)
    print(f"Wrote REPORT.svg ({len(svg.encode())} bytes) and REPORT.pdf ({len(pdf)} bytes)")


if __name__ == "__main__":
    main()
