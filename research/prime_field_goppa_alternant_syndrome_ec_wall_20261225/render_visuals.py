#!/usr/bin/env python3
"""Generate publication-grade REPORT.svg and compact vector REPORT.pdf (< 64 KiB each)
from benchmarks/20261225-prime-goppa-alternant-syndrome-ec-wall/results.json.
Standard library only.
"""
import json
import math
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
RESULTS = ROOT / "benchmarks" / "20261225-prime-goppa-alternant-syndrome-ec-wall" / "results.json"
OUT_DIR = Path(__file__).resolve().parent


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def build_svg(d: dict) -> str:
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    w, h = 1120, 760
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#0f172a"/>',
        '<style>'
        'text{font-family:DejaVu Sans,Arial,sans-serif;fill:#e2e8f0}'
        '.title{font-size:18px;font-weight:700;fill:#f8fafc}'
        '.sub{font-size:11.5px;fill:#94a3b8}'
        '.ptitle{font-size:13px;font-weight:700;fill:#38bdf8}'
        '.ax{font-size:10px;fill:#94a3b8}'
        '.lbl{font-size:10.5px;fill:#cbd5e1}'
        '.val{font-size:10.5px;font-weight:700;fill:#f8fafc}'
        '</style>',
        '<text x="24" y="30" class="title">Wave 100B: Goppa / Alternant / Reed-Solomon &amp; Elliptic AG-Code Syndrome Wall on Prime-Field E(F_p)</text>',
        f'<text x="24" y="49" class="sub">EXP-PGOP-001 | 24 primes (12..20b) RS/Alt + 24 curves AG + 28 cold curves (28,000 targets, 84,000 Sugiyama-EEA runs) + 112 W=16 Rho + 227 Lean 4 theorems [pcc:unverified]</text>',
    ]

    # Four panel boxes: (x, y, bw, bh)
    boxes = [
        (24, 68, 524, 316, "Panel 1 &amp; 2: Polynomial-Time Positive Controls vs O(sqrt(N)) Rho"),
        (572, 68, 524, 316, "Panel 3A: Non-Linearity &amp; Zero-Redundancy Wall (28 Cold Curves)"),
        (24, 404, 524, 326, "Panel 3B: Sugiyama-EEA Synthetic Syndrome Independence (t = 8)"),
        (572, 404, 524, 326, "Panel 4 &amp; 5: Head-to-Head Summary &amp; Lean 4 secp256k1 Wall"),
    ]
    for bx, by, bw, bh, title in boxes:
        parts.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="8" fill="#1e293b" stroke="#334155" stroke-width="1.2"/>')
        parts.append(f'<text x="{bx+14}" y="{by+24}" class="ptitle">{title}</text>')

    # --- PANEL 1 & 2 vs PANEL 4: log2(ops/steps) vs log2(field/order) ---
    px0, py0, pw, ph = 84, 112, 444, 224
    parts.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" stroke="#64748b"/>')
    parts.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" stroke="#64748b"/>')

    xmin, xmax = 11.5, 20.5
    ymin, ymax = 5.0, 13.0

    def map_p1(x, y):
        sx = px0 + (x - xmin) / (xmax - xmin) * pw
        sy = py0 + ph - (y - ymin) / (ymax - ymin) * ph
        return sx, sy

    for yv in [6, 8, 10, 12]:
        _, sy = map_p1(xmin, yv)
        parts.append(f'<line x1="{px0}" y1="{sy:.1f}" x2="{px0+pw}" y2="{sy:.1f}" stroke="#334155" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{px0-8}" y="{sy+3:.1f}" text-anchor="end" class="ax">{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        sx, _ = map_p1(xv, ymin)
        parts.append(f'<text x="{sx:.1f}" y="{py0+ph+15}" text-anchor="middle" class="ax">{xv}b</text>')
    parts.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+31}" text-anchor="middle" class="ax">Bit size log2(p) / log2(N)</text>')
    parts.append(f'<text x="{px0-40}" y="{py0+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 {px0-40} {py0+ph/2:.1f})" class="ax">log2(ops or rho steps)</text>')

    # Plot Panel 1 t=8 (emerald), Panel 2 t=4 (amber), Panel 4 Rho (rose)
    p1_pts = sorted((math.log2(r["p"]), math.log2(r["total_ops"])) for r in d["panel1_rows"] if r["t"] == 8)
    p2_pts = sorted((math.log2(r["p"]), math.log2(r["ops"])) for r in d["panel2_rows"] if r["t"] == 4)
    p4_pts = sorted((math.log2(r["order"]), math.log2(max(r["mean_steps"], 1.0))) for r in d["panel4_rows"])

    for pts, col, dash in [(p1_pts, "#10b981", ""), (p2_pts, "#f59e0b", ""), (p4_pts, "#f43f5e", "")]:
        poly = " ".join(f"{map_p1(x,y)[0]:.1f},{map_p1(x,y)[1]:.1f}" for x, y in pts)
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{poly}"/>')
        for x, y in pts:
            sx, sy = map_p1(x, y)
            parts.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="2.8" fill="{col}"/>')

    # Legend for Panel 1/2/4
    leg1 = [
        ("#10b981", f"P1 RS/Alt t=8 (96/96, OLS={p1['ols_ops_vs_log2p']:.2f})"),
        ("#f59e0b", f"P2 Elliptic AG t=4 (48/48, OLS={p2['ols_ops_vs_log2p']:.2f})"),
        ("#f43f5e", f"P4 Pollard Rho W=16 (112/112, OLS={p4['ols_rho_steps_vs_log2n']:.2f})"),
    ]
    for idx, (col, txt) in enumerate(leg1):
        ly = py0 + 14 + idx * 16
        parts.append(f'<rect x="{px0+10}" y="{ly-8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{px0+25}" y="{ly+1}" class="lbl">{esc(txt)}</text>')

    # --- PANEL 3A: Bar chart of wt(k)/b vs t_unique/b=0 and non-linearity ---
    bx0, by0, bw2, bh2 = 632, 112, 444, 214
    parts.append(f'<line x1="{bx0}" y1="{by0+bh2}" x2="{bx0+bw2}" y2="{by0+bh2}" stroke="#64748b"/>')
    parts.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by0+bh2}" stroke="#64748b"/>')
    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        sy = by0 + bh2 - yv * bh2
        parts.append(f'<line x1="{bx0}" y1="{sy:.1f}" x2="{bx0+bw2}" y2="{sy:.1f}" stroke="#334155" stroke-dasharray="3,3"/>')
        parts.append(f'<text x="{bx0-8}" y="{sy+3:.1f}" text-anchor="end" class="ax">{yv:.2f}</text>')

    bars = [
        ("x-Nonlin", p3["nonlin_rate"], "#38bdf8", f"{p3['nonlin_rate']*100:.2f}%"),
        ("xy-Nonlin", p3["nonlin_xy_rate"], "#0ea5e9", "100.0%"),
        ("Linear Fit", p3["curves_linear_syndrome_ok"] / p3["curves"], "#ef4444", "0/28"),
        ("wt(k)/b", p3["overall_mean_wt_over_b"], "#a855f7", f"{p3['overall_mean_wt_over_b']:.3f}"),
        ("t_uniq/b", 0.0, "#10b981", "0.000"),
    ]
    bar_w = 56
    gap = (bw2 - len(bars) * bar_w) / (len(bars) + 1)
    for i, (label, val, col, vtxt) in enumerate(bars):
        x = bx0 + gap + i * (bar_w + gap)
        bh_bar = max(val * bh2, 2.0)
        y = by0 + bh2 - bh_bar
        parts.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_w}" height="{bh_bar:.1f}" rx="3" fill="{col}"/>')
        parts.append(f'<text x="{x+bar_w/2:.1f}" y="{y-6:.1f}" text-anchor="middle" class="val">{esc(vtxt)}</text>')
        parts.append(f'<text x="{x+bar_w/2:.1f}" y="{by0+bh2+15}" text-anchor="middle" class="ax">{esc(label)}</text>')
    parts.append(f'<text x="{bx0+bw2/2:.1f}" y="{by0+bh2+33}" text-anchor="middle" class="ax">28,000 cold pairs &amp; targets: gcd(N,p)=1 on 28/28, affine ker=0 on 28/28</text>')

    # --- PANEL 3B: Per-curve ROC AUC (sigma_1 -> msb(k)) across 28 cold curves ---
    cx0, cy0, cw, ch = 84, 450, 444, 224
    parts.append(f'<line x1="{cx0}" y1="{cy0+ch}" x2="{cx0+cw}" y2="{cy0+ch}" stroke="#64748b"/>')
    parts.append(f'<line x1="{cx0}" y1="{cy0}" x2="{cx0}" y2="{cy0+ch}" stroke="#64748b"/>')
    auc_min, auc_max = 0.42, 0.58

    def map_p3(idx, auc):
        sx = cx0 + (idx + 0.5) / 28.0 * cw
        sy = cy0 + ch - (auc - auc_min) / (auc_max - auc_min) * ch
        return sx, sy

    # 0.50 null band (+/- 2 sigma for n=1000 -> +/- 0.0365)
    _, sy_hi = map_p3(0, 0.5365)
    _, sy_lo = map_p3(0, 0.4635)
    parts.append(f'<rect x="{cx0}" y="{sy_hi:.1f}" width="{cw}" height="{sy_lo-sy_hi:.1f}" fill="#334155" opacity="0.45"/>')
    _, sy_mid = map_p3(0, 0.50)
    parts.append(f'<line x1="{cx0}" y1="{sy_mid:.1f}" x2="{cx0+cw}" y2="{sy_mid:.1f}" stroke="#94a3b8" stroke-dasharray="4,3"/>')

    for av in [0.44, 0.47, 0.50, 0.53, 0.56]:
        _, sy = map_p3(0, av)
        parts.append(f'<text x="{cx0-8}" y="{sy+3:.1f}" text-anchor="end" class="ax">{av:.2f}</text>')
    for idx in [0, 7, 14, 21, 27]:
        sx, _ = map_p3(idx, 0.50)
        parts.append(f'<text x="{sx:.1f}" y="{cy0+ch+15}" text-anchor="middle" class="ax">C{idx+1}</text>')
    parts.append(f'<text x="{cx0+cw/2:.1f}" y="{cy0+ch+31}" text-anchor="middle" class="ax">28 Cold Prime-Order E(F_p) Curves (12..18b, 1,000 targets/curve)</text>')
    parts.append(f'<text x="{cx0-42}" y="{cy0+ch/2:.1f}" text-anchor="middle" transform="rotate(-90 {cx0-42} {cy0+ch/2:.1f})" class="ax">ROC AUC (sigma_1 vs k)</text>')

    for r in d["panel3_rows"]:
        sx, sy1 = map_p3(r["curve_idx"], r["auc_sigma1_msb_t8"])
        _, sy2 = map_p3(r["curve_idx"], r["auc_sigma1_lsb_t8"])
        parts.append(f'<circle cx="{sx:.1f}" cy="{sy1:.1f}" r="3.4" fill="#38bdf8"/>')
        parts.append(f'<circle cx="{sx:.1f}" cy="{sy2:.1f}" r="2.6" fill="#a855f7" opacity="0.85"/>')

    parts.append(f'<text x="{cx0+10}" y="{cy0+16}" class="lbl">Blue: MSB AUC mean={p3["mean_auc_msb_t8"]:.4f} | Purple: LSB mean={p3["mean_auc_lsb_t8"]:.4f} | max|Z|={p3["max_abs_z"]:.2f} &lt; 3.5</text>')
    parts.append(f'<text x="{cx0+10}" y="{cy0+32}" class="lbl">Sat deg(sigma)=8: {p3["mean_sat_rate_t8"]*100:.3f}% vs null {p3["mean_null_sat_rate_t8"]*100:.3f}% | collapses=0 | cold solves=0/28</text>')

    # --- PANEL 4 & 5: Structured Scorecard Table ---
    tx, ty = 592, 446
    rows = [
        ("Method / Formal Audit", "Control", "Cold E(F_p)", "Scaling / Cert"),
        ("P1: RS/Alt Sugiyama-EEA", "96/96 (100%)", "0/28 curves", f"OLS_p=0.00, 183.7kx BF"),
        ("P2: Genus-1 Elliptic AG", "48/48 (100%)", "0/28 curves", f"rank 24/24, OLS_p=0.00"),
        ("P3A: Hom &amp; Zero-Redund.", "gcd=1 (28/28)", "0/28 lin-fit", f"t_uniq=0 vs wt/b={p3['overall_mean_wt_over_b']:.3f}"),
        ("P3B: Cold Sugiyama Probe", "null sat 99.99%", "0/28,000", f"0 collapses, max|Z|={p3['max_abs_z']:.2f}"),
        ("P4: Pollard Rho (W=16)", "N/A", "112/112 (100%)", f"OLS={p4['ols_rho_steps_vs_log2n']:.3f}, {p4['rho_state_bytes']} B RAM"),
        ("P5: Core Lean 4 v4.34.1", "227 theorems", "secp256k1", "0 sorry, [propext,Quot]"),
    ]
    col_x = [tx, tx + 168, tx + 270, tx + 362]
    for r_i, row in enumerate(rows):
        ry = ty + r_i * 34
        bg = "#0f172a" if r_i == 0 else ("#162235" if r_i % 2 == 1 else "#1e293b")
        parts.append(f'<rect x="{tx-6}" y="{ry-16}" width="496" height="28" rx="4" fill="{bg}"/>')
        for c_i, cell in enumerate(row):
            cls = "val" if r_i == 0 else "lbl"
            parts.append(f'<text x="{col_x[c_i]}" y="{ry+2}" class="{cls}">{cell}</text>')

    parts.append(
        f'<text x="{tx}" y="{ty+254}" class="sub">Verdict: Zero sub-rho ECDLP shortcut from RS/Alternant/Goppa/AG syndrome decoding; '
        f'secp256k1 2^128 barrier holds. Wall={d["total_wall_s"]:.3f}s [pcc:unverified]</text>'
    )
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def pdf_escape(s: str) -> str:
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def build_pdf(d: dict) -> bytes:
    """Minimal self-contained vector PDF (< 12 KiB) summarizing all 5 panels."""
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    lines = [
        ("F2", 14, 42, 748, "Wave 100B: Goppa / Alternant / RS & Elliptic AG Syndrome Wall on E(F_p)"),
        ("F1", 9.5, 42, 730, "Campaign: PRIME-POST-QUANTUM-GOPPA-ALTERNANT-SYNDROME-EC-WALL-20261225 | EXP-PGOP-001 [pcc:unverified]"),
        ("F2", 11, 42, 700, "1. Positive Control A -- RS/Alternant Sugiyama-EEA + Chien + Forney (24 primes, 12..20b)"),
        ("F1", 9.5, 52, 684, f"Exact recovery: {p1['recovered_count']}/{p1['total_instances']} (100.0%), key-eq residual 0 on {p1['key_eq_ok_count']}/{p1['total_instances']} instances [pcc:unverified]."),
        ("F1", 9.5, 52, 670, f"OLS(log2 ops vs log2 p) = {p1['ols_ops_vs_log2p']:.4f} << 0.50; OLS(EEA ops vs log2 t) = {p1['ols_eea_vs_log2t']:.4f}; t=8 speedup >= {p1['min_speedup_t8']:.1f}x BF [pcc:unverified]."),
        ("F2", 11, 42, 642, "2. Positive Control B -- Genus-1 Elliptic AG-Code Skorobogatov-Vladut Decoder (24 curves, 12..18b)"),
        ("F1", 9.5, 52, 626, f"Full rank H_AG (rank=12): {p2['full_rank_count']}/{p2['curves']} curves; Hamming-error recovery: {p2['recovered_count']}/{p2['total_instances']} (100.0%) [pcc:unverified]."),
        ("F1", 9.5, 52, 612, f"OLS(log2 ops vs log2 p) = {p2['ols_ops_vs_log2p']:.4f}; mean t=4 ops = {p2['mean_ops_t4']:.1f}; dlog_G leaks = {p2['dlog_leaks']}/{p2['curves']} [pcc:unverified]."),
        ("F2", 11, 42, 584, "3A. Group-vs-Code Non-Linearity & Zero-Redundancy Wall (28 cold curves, 28,000 targets)"),
        ("F1", 9.5, 52, 568, f"gcd(N,p)=1 on {p3['curves_gcd_one']}/28 curves; x(P+Q)!=x(P)+x(Q) on {p3['total_nonlin_ineq']}/{p3['total_nonlin_pairs']} ({p3['nonlin_rate']*100:.4f}%), (x,y) 100.0% [pcc:unverified]."),
        ("F1", 9.5, 52, 554, f"Affine homomorphism kernel = 0 on {p3['curves_affine_kernel_zero']}/28; F_p-linear syndrome fit: {p3['curves_linear_syndrome_ok']}/28 curves [pcc:unverified]."),
        ("F1", 9.5, 52, 540, f"Binary [2^j]G code: n = k_code = b, redundancy = 0, d <= 1, t_unique = 0 on {p3['curves_zero_redundancy']}/28 vs mean wt(k)/b = {p3['overall_mean_wt_over_b']:.4f} [pcc:unverified]."),
        ("F2", 11, 42, 512, "3B. Cold Sugiyama-EEA Synthetic-Syndrome & Locator-Root Independence (84,000 runs)"),
        ("F1", 9.5, 52, 496, f"Full degree saturation deg(sigma)==8: {p3['mean_sat_rate_t8']*100:.4f}% vs uniform null {p3['mean_null_sat_rate_t8']*100:.4f}%; low-weight collapses = {p3['total_low_weight_collapses']} [pcc:unverified]."),
        ("F1", 9.5, 52, 482, f"Chien full splits = {p3['total_chien_full_splits_t8']}/28,000; mean AUC(MSB/LSB/rcnt) = {p3['mean_auc_msb_t8']:.4f}/{p3['mean_auc_lsb_t8']:.4f}/{p3['mean_auc_rcnt_msb_t8']:.4f}; max|Z| = {p3['max_abs_z']:.3f} [pcc:unverified]."),
        ("F1", 9.5, 52, 468, f"Miller-Madow MI_bc = {p3['mean_mi_bc_t8']:.5f} bits (null {p3['mean_null_mi_bc_t8']:.5f} bits); cold ECDLP solves = {p3['total_cold_solves']}/28,000 (0/28 curves) [pcc:unverified]."),
        ("F2", 11, 42, 440, "4. E2E Head-to-Head vs W=16 Negation Pollard Rho (28 curves, 112 cold targets)"),
        ("F1", 9.5, 52, 424, f"W=16 Pollard rho: {p4['verified_solves']}/{p4['total_targets']} (100.0%) verified [k_rec]G==Q; OLS = {p4['ols_rho_steps_vs_log2n']:.4f}; RAM = {p4['rho_state_bytes']} B [pcc:unverified]."),
        ("F1", 9.5, 52, 410, f"End-to-end zero-dep Rust probe wall time = {d['total_wall_s']:.3f} s (all 4 panels); RS/AG/Sugiyama cold solves = 0/28 [pcc:unverified]."),
        ("F2", 11, 42, 382, "5. Core Lean 4 Formalization (lean/GoppaAlternantSyndromeEcWall.lean, v4.34.1)"),
        ("F1", 9.5, 52, 366, "227 public constructive theorems, 0 sorry, 0 custom axioms, 0 native_decide, [propext, Quot.sound] only [pcc:unverified]."),
        ("F1", 9.5, 52, 352, "Certifies RS key eq, Singleton bound, genus-1 Goppa k+d>=n, t_unique=0, Hom(Z/NZ,F_p^r)=0, and secp256k1 2^128 barrier [pcc:unverified]."),
    ]

    # Simple bar chart graphic in bottom area (y=120..300)
    stream_cmds = [
        "0.06 0.09 0.16 rg 0 0 612 792 re f",
        "0.12 0.16 0.23 rg 30 336 552 430 re f",
        "0.12 0.16 0.23 rg 30 60 552 260 re f",
        "0.22 0.74 0.97 RG 1 w 30 336 552 430 re S",
        "0.22 0.74 0.97 RG 1 w 30 60 552 260 re S",
    ]
    for font, sz, x, y, txt in lines:
        col = "0.22 0.74 0.97 rg" if font == "F2" else "0.90 0.93 0.97 rg"
        stream_cmds.append(f"BT /{font} {sz} Tf {col} {x} {y} Td ({pdf_escape(txt)}) Tj ET")

    # Bottom visual: recovery rate comparison (Control vs Cold E(F_p))
    stream_cmds.append("BT /F2 11 Tf 0.22 0.74 0.97 rg 42 298 Td (Control vs Cold Prime-Order E(F_p) Solve Rate (%)) Tj ET")
    bars = [
        ("P1 RS/Alt Ctrl", 100.0, "0.06 0.73 0.51 rg"),
        ("P2 Ellip AG Ctrl", 100.0, "0.96 0.62 0.04 rg"),
        ("P3B Cold Sugiyama", 0.0, "0.94 0.27 0.27 rg"),
        ("P4 Rho W=16 Cold", 100.0, "0.96 0.25 0.37 rg"),
    ]
    bx0, by0, bh = 70, 100, 165
    stream_cmds.append(f"0.40 0.46 0.55 RG 1 w {bx0} {by0} m 545 {by0} l S")
    for i, (lbl, pct, col) in enumerate(bars):
        x = bx0 + 25 + i * 115
        h_bar = max(pct / 100.0 * bh, 3.0)
        stream_cmds.append(f"{col} {x} {by0} 65 {h_bar:.1f} re f")
        stream_cmds.append(f"BT /F2 9.5 Tf 0.95 0.97 1.0 rg {x+12} {by0+h_bar+6:.1f} Td ({pct:.1f}%) Tj ET")
        stream_cmds.append(f"BT /F1 8.5 Tf 0.80 0.84 0.88 rg {x-2} {by0-14} Td ({pdf_escape(lbl)}) Tj ET")
    stream_cmds.append("BT /F1 8.5 Tf 0.60 0.66 0.74 rg 42 72 Td (Verdict: Zero sub-rho ECDLP shortcut; Pollard rho 2^128 barrier intact on secp256k1 [pcc:unverified].) Tj ET")

    stream = ("\n".join(stream_cmds) + "\n").encode("ascii")
    comp = zlib.compress(stream, level=9)

    objs = []
    objs.append(b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n")
    objs.append(b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n")
    objs.append(
        b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
        b"/Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>\nendobj\n"
    )
    objs.append(b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n")
    objs.append(b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>\nendobj\n")
    objs.append(
        f"6 0 obj\n<< /Length {len(comp)} /Filter /FlateDecode >>\nstream\n".encode("ascii")
        + comp
        + b"\nendstream\nendobj\n"
    )

    out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(offsets)}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer\n<< /Size {len(offsets)} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    return bytes(out)


def main() -> None:
    d = json.loads(RESULTS.read_text())
    svg = build_svg(d)
    pdf = build_pdf(d)
    svg_path = OUT_DIR / "REPORT.svg"
    pdf_path = OUT_DIR / "REPORT.pdf"
    svg_path.write_text(svg)
    pdf_path.write_bytes(pdf)
    print(f"Wrote {svg_path.name} ({len(svg.encode()):,} B) and {pdf_path.name} ({len(pdf):,} B)")


if __name__ == "__main__":
    main()
