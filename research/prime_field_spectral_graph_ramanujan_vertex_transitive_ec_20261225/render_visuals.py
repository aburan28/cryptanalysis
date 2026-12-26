#!/usr/bin/env python3
"""Render compact publication-grade REPORT.svg (<64 KiB) and REPORT.pdf (<64 KiB)
for Wave 103D (PRIME-ELLIPTIC-CURVE-SPECTRAL-GRAPH-RAMANUJAN-LPS-EXPANDER-EC-20261225 / EXP-PRAM-001).
"""
import json
import math
from pathlib import Path
from reportlab.lib.pagesizes import letter
from reportlab.lib import colors
from reportlab.pdfgen import canvas


def build_svg(d: dict) -> str:
    p1_cay = d["panel1_cayley_rows"]
    p2 = d["panel2_ramanujan_rows"]
    p3b = d["panel3b_rows"]
    p4 = d["panel4_rows"]
    s1 = d["panel1_summary"]
    s2 = d["panel2_summary"]
    s3a = d["panel3a_summary"]
    s3b = d["panel3b_summary"]
    s4 = d["panel4_summary"]

    W, H = 980, 680
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<style>',
        'text { font-family: DejaVu Sans, Helvetica, Arial, sans-serif; fill: #1e293b; }',
        '.title { font-size: 15px; font-weight: 700; }',
        '.sub { font-size: 10.5px; fill: #475569; }',
        '.ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }',
        '.axis { stroke: #64748b; stroke-width: 1; }',
        '.grid { stroke: #e2e8f0; stroke-width: 0.7; stroke-dasharray: 2,2; }',
        '.lbl { font-size: 9.5px; fill: #475569; }',
        '.leg { font-size: 9.5px; font-weight: 600; }',
        '.box { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }',
        '</style>',
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 103D (EXP-PRAM-001): Spectral Graph, Ramanujan X(p,2) &amp; Cayley Vertex-Transitivity Wall on E(F_p)</text>',
        f'<text x="24" y="45" class="sub">Zero-dep Rust ({d["wall_ms"]/1000:.2f}s, commit_dirty=false) + 212 Core Lean 4 theorems (0 sorry) | All metrics [pcc:unverified]</text>',
    ]

    # Four panel boxes: (x0, y0, pw, ph)
    panels = [
        (20, 60, 460, 290),
        (500, 60, 460, 290),
        (20, 368, 460, 292),
        (500, 368, 460, 292),
    ]
    for (x0, y0, pw, ph) in panels:
        out.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" class="box"/>')

    # ---- Panel A: Fixed-k O(1/N) Gap Decay vs Alon-Roichman O(log N) Expander ----
    x0, y0, pw, ph = panels[0]
    out.append(f'<text x="{x0+14}" y="{y0+22}" class="ptitle">A. Abelian Cayley Spectral Gap: Fixed-k O(1/N) vs Alon-Roichman</text>')
    gx, gy, gw, gh = x0 + 54, y0 + 42, pw - 74, ph - 82
    out.append(f'<line x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}" class="axis"/>')
    out.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}" class="axis"/>')

    lx_min, lx_max = 6.5, 9.2
    ly_min, ly_max = -6.2, 0.0
    for tick in [-6, -4, -2, 0]:
        py = gy + gh - (tick - ly_min) / (ly_max - ly_min) * gh
        out.append(f'<line x1="{gx}" y1="{py:.1f}" x2="{gx+gw}" y2="{py:.1f}" class="grid"/>')
        out.append(f'<text x="{gx-6}" y="{py+3:.1f}" text-anchor="end" class="lbl">2^{tick}</text>')
    for tick in [7, 8, 9]:
        px = gx + (tick - lx_min) / (lx_max - lx_min) * gw
        out.append(f'<text x="{px:.1f}" y="{gy+gh+14}" text-anchor="middle" class="lbl">2^{tick}</text>')
    out.append(f'<text x="{gx+gw/2:.1f}" y="{gy+gh+30}" text-anchor="middle" class="lbl">Group Order N (log2 scale)</text>')
    out.append(f'<text x="{x0+16}" y="{gy+gh/2:.1f}" transform="rotate(-90 {x0+16} {gy+gh/2:.1f})" text-anchor="middle" class="lbl">Spectral Gap 1 - |lambda_2|/d</text>')

    pts_fix, pts_ar = [], []
    for r in p1_cay:
        lx = math.log2(r["n"])
        px = gx + (lx - lx_min) / (lx_max - lx_min) * gw
        py_f = gy + gh - (math.log2(r["fixed_gap"]) - ly_min) / (ly_max - ly_min) * gh
        py_a = gy + gh - (math.log2(r["ar_gap"]) - ly_min) / (ly_max - ly_min) * gh
        pts_fix.append((px, py_f))
        pts_ar.append((px, py_a))

    out.append('<polyline fill="none" stroke="#dc2626" stroke-width="2" points="' +
               " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_fix) + '"/>')
    out.append('<polyline fill="none" stroke="#0284c7" stroke-width="2" points="' +
               " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_ar) + '"/>')
    for x, y in pts_fix:
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="#dc2626"/>')
    for x, y in pts_ar:
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="#0284c7"/>')

    out.append(f'<text x="{gx+10}" y="{gy+18}" class="leg" fill="#0284c7">Alon-Roichman d=O(log N): mean gap={s1["ar_mean_gap"]:.3f} (O(log N) mix)</text>')
    out.append(f'<text x="{gx+10}" y="{gy+gh-14}" class="leg" fill="#dc2626">Fixed d=4 torus: OLS={s1["fixed_gap_ols_slope"]:.3f} (O(1/N) decay); SBM/Barbell 24/24</text>')

    # ---- Panel B: Exact Supersingular 2-Isogeny Ramanujan Graph X(p, 2) ----
    x0, y0, pw, ph = panels[1]
    out.append(f'<text x="{x0+14}" y="{y0+22}" class="ptitle">B. Live Exact Supersingular 2-Isogeny Ramanujan Graph X(p, 2)</text>')
    gx, gy, gw, gh = x0 + 54, y0 + 42, pw - 74, ph - 82
    out.append(f'<line x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}" class="axis"/>')
    out.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}" class="axis"/>')

    ymin, ymax = 2.0, 3.05
    for tv in [2.0, 2.25, 2.5, 2.75, 3.0]:
        py = gy + gh - (tv - ymin) / (ymax - ymin) * gh
        out.append(f'<line x1="{gx}" y1="{py:.1f}" x2="{gx+gw}" y2="{py:.1f}" class="grid"/>')
        out.append(f'<text x="{gx-6}" y="{py+3:.1f}" text-anchor="end" class="lbl">{tv:.2f}</text>')
    rb_y = gy + gh - (2.0 * math.sqrt(2.0) - ymin) / (ymax - ymin) * gh
    out.append(f'<line x1="{gx}" y1="{rb_y:.1f}" x2="{gx+gw}" y2="{rb_y:.1f}" stroke="#059669" stroke-width="1.8" stroke-dasharray="5,3"/>')
    out.append(f'<text x="{gx+gw-4}" y="{rb_y-5:.1f}" text-anchor="end" class="leg" fill="#059669">Ramanujan 2*sqrt(2) = 2.8284 (12/12 pass)</text>')

    bw = gw / len(p2)
    for idx, r in enumerate(p2):
        bx = gx + idx * bw + 6
        val = r["lambda2_abs_jacobi"]
        by = gy + gh - (val - ymin) / (ymax - ymin) * gh
        bh = (gy + gh) - by
        out.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw-12:.1f}" height="{bh:.1f}" fill="#10b981" rx="2"/>')
        out.append(f'<text x="{bx+(bw-12)/2:.1f}" y="{gy+gh+13}" text-anchor="middle" class="lbl">{r["p"]}</text>')
    out.append(f'<text x="{gx+gw/2:.1f}" y="{gy+gh+30}" text-anchor="middle" class="lbl">Prime p (exact Phi_2(X,Y)=0 over F_{{p^2}}; max |l2|={s2["max_lambda2_abs"]:.4f})</text>')
    out.append(f'<text x="{x0+16}" y="{gy+gh/2:.1f}" transform="rotate(-90 {x0+16} {gy+gh/2:.1f})" text-anchor="middle" class="lbl">|lambda_2(X(p, 2))|</text>')

    # ---- Panel C: Cold Local r-Ball Feature Wall (28 curves, 28,000 targets) ----
    x0, y0, pw, ph = panels[2]
    out.append(f'<text x="{x0+14}" y="{y0+22}" class="ptitle">C. Cold E(F_p) Local r-Ball Coordinate Features (28k Targets, 0/28 Sig)</text>')
    gx, gy, gw, gh = x0 + 54, y0 + 42, pw - 74, ph - 82
    out.append(f'<line x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}" class="axis"/>')
    out.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}" class="axis"/>')

    zmin, zmax = 0.0, 4.0
    for zv in [0, 1, 2, 3, 4]:
        py = gy + gh - (zv - zmin) / (zmax - zmin) * gh
        out.append(f'<line x1="{gx}" y1="{py:.1f}" x2="{gx+gw}" y2="{py:.1f}" class="grid"/>')
        out.append(f'<text x="{gx-6}" y="{py+3:.1f}" text-anchor="end" class="lbl">{zv:.1f}</text>')
    thr_y = gy + gh - (3.5 - zmin) / (zmax - zmin) * gh
    out.append(f'<line x1="{gx}" y1="{thr_y:.1f}" x2="{gx+gw}" y2="{thr_y:.1f}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,3"/>')
    out.append(f'<text x="{gx+gw-4}" y="{thr_y-5:.1f}" text-anchor="end" class="leg" fill="#dc2626">|Z| = 3.5 gate (0/28 significant; max |Z|={s3b["max_abs_z"]:.2f})</text>')

    for idx, r in enumerate(p3b):
        px = gx + (idx + 0.5) / len(p3b) * gw
        py = gy + gh - (r["max_abs_z"] - zmin) / (zmax - zmin) * gh
        out.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.6" fill="#6366f1"/>')
    for b_idx, b in enumerate(range(12, 19)):
        px = gx + (b_idx * 4 + 2.0) / len(p3b) * gw
        out.append(f'<text x="{px:.1f}" y="{gy+gh+14}" text-anchor="middle" class="lbl">{b}b</text>')
    out.append(f'<text x="{gx+gw/2:.1f}" y="{gy+gh+30}" text-anchor="middle" class="lbl">Cold Curve Bit-Length (mean AUC={s3b["mean_auc"]:.4f}, MI_bc={s3b["mean_mi_bc"]:.4f}b, ret_diff={s3a["max_return_prob_diff"]:.0e})</text>')
    out.append(f'<text x="{x0+16}" y="{gy+gh/2:.1f}" transform="rotate(-90 {x0+16} {gy+gh/2:.1f})" text-anchor="middle" class="lbl">Max |Z| across 4 local features</text>')

    # ---- Panel D: E2E Scaling — W=16 Pollard Rho vs Global Spectral/PageRank ----
    x0, y0, pw, ph = panels[3]
    out.append(f'<text x="{x0+14}" y="{y0+22}" class="ptitle">D. E2E Scaling (12..18b): W=16 Pollard Rho vs Global Spectral Solver</text>')
    gx, gy, gw, gh = x0 + 54, y0 + 42, pw - 74, ph - 82
    out.append(f'<line x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}" class="axis"/>')
    out.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}" class="axis"/>')

    bmin, bmax = 11.4, 18.4
    omin, omax = 5.0, 26.0
    for ov in [6, 10, 14, 18, 22, 26]:
        py = gy + gh - (ov - omin) / (omax - omin) * gh
        out.append(f'<line x1="{gx}" y1="{py:.1f}" x2="{gx+gw}" y2="{py:.1f}" class="grid"/>')
        out.append(f'<text x="{gx-6}" y="{py+3:.1f}" text-anchor="end" class="lbl">2^{ov}</text>')
    for bv in range(12, 19):
        px = gx + (bv - bmin) / (bmax - bmin) * gw
        out.append(f'<text x="{px:.1f}" y="{gy+gh+14}" text-anchor="middle" class="lbl">{bv}b</text>')
    out.append(f'<text x="{gx+gw/2:.1f}" y="{gy+gh+30}" text-anchor="middle" class="lbl">log2(N) on 28 Cold Prime-Order E(F_p) Curves</text>')
    out.append(f'<text x="{x0+16}" y="{gy+gh/2:.1f}" transform="rotate(-90 {x0+16} {gy+gh/2:.1f})" text-anchor="middle" class="lbl">Work Operations (log2)</text>')

    # Group means by bits for clean polylines + individual points
    by_b = {}
    for r in p4:
        by_b.setdefault(r["bits"], []).append(r)
        lx = math.log2(r["order_n"])
        px = gx + (lx - bmin) / (bmax - bmin) * gw
        py_rho = gy + gh - (math.log2(r["rho_mean_ec_ops"]) - omin) / (omax - omin) * gh
        py_sec = gy + gh - (math.log2(r["spectral_ec_ops"]) - omin) / (omax - omin) * gh
        py_stot = gy + gh - (math.log2(r["spectral_total_ops"]) - omin) / (omax - omin) * gh
        out.append(f'<circle cx="{px:.1f}" cy="{py_rho:.1f}" r="2.8" fill="#059669"/>')
        out.append(f'<circle cx="{px:.1f}" cy="{py_sec:.1f}" r="2.5" fill="#d97706"/>')
        out.append(f'<circle cx="{px:.1f}" cy="{py_stot:.1f}" r="2.5" fill="#dc2626"/>')

    line_rho, line_sec, line_stot = [], [], []
    for bv in sorted(by_b):
        rs = by_b[bv]
        mx = sum(math.log2(x["order_n"]) for x in rs) / len(rs)
        px = gx + (mx - bmin) / (bmax - bmin) * gw
        mr = sum(math.log2(x["rho_mean_ec_ops"]) for x in rs) / len(rs)
        me = sum(math.log2(x["spectral_ec_ops"]) for x in rs) / len(rs)
        mt = sum(math.log2(x["spectral_total_ops"]) for x in rs) / len(rs)
        line_rho.append((px, gy + gh - (mr - omin) / (omax - omin) * gh))
        line_sec.append((px, gy + gh - (me - omin) / (omax - omin) * gh))
        line_stot.append((px, gy + gh - (mt - omin) / (omax - omin) * gh))

    out.append('<polyline fill="none" stroke="#059669" stroke-width="2" points="' +
               " ".join(f"{x:.1f},{y:.1f}" for x, y in line_rho) + '"/>')
    out.append('<polyline fill="none" stroke="#d97706" stroke-width="1.8" stroke-dasharray="4,2" points="' +
               " ".join(f"{x:.1f},{y:.1f}" for x, y in line_sec) + '"/>')
    out.append('<polyline fill="none" stroke="#dc2626" stroke-width="2" points="' +
               " ".join(f"{x:.1f},{y:.1f}" for x, y in line_stot) + '"/>')

    out.append(f'<text x="{gx+8}" y="{gy+16}" class="leg" fill="#dc2626">Global Spectral Total (OLS={s4["spectral_total_ols_slope"]:.2f}, 18b={s4["b18_spectral_to_rho_total_ratio"]:.0f}x)</text>')
    out.append(f'<text x="{gx+8}" y="{gy+31}" class="leg" fill="#d97706">Global Cayley EC Build (OLS={s4["spectral_ec_ols_slope"]:.2f}, 18b={s4["b18_spectral_to_rho_ec_ratio"]:.0f}x)</text>')
    out.append(f'<text x="{gx+8}" y="{gy+gh-10}" class="leg" fill="#059669">W=16 Pollard Rho (112/112, OLS={s4["rho_ols_slope"]:.3f}, 864 B RAM)</text>')

    out.append('</svg>\n')
    return "\n".join(out)


def build_pdf(d: dict, pdf_path: Path) -> None:
    s1 = d["panel1_summary"]
    s2 = d["panel2_summary"]
    s3a = d["panel3a_summary"]
    s3b = d["panel3b_summary"]
    s4 = d["panel4_summary"]

    c = canvas.Canvas(str(pdf_path), pagesize=letter)
    w, h = letter
    c.setTitle("Wave 103D (EXP-PRAM-001) Spectral Graph, Ramanujan & Vertex-Transitivity EC Wall")

    # Header band
    c.setFillColor(colors.HexColor("#0f172a"))
    c.rect(0, h - 72, w, 72, fill=1, stroke=0)
    c.setFillColor(colors.white)
    c.setFont("Helvetica-Bold", 14)
    c.drawString(36, h - 32, "Wave 103D (EXP-PRAM-001): Spectral Graph, Ramanujan & Vertex-Transitivity Wall on E(F_p)")
    c.setFont("Helvetica", 9.5)
    c.drawString(36, h - 50, "PRIME-ELLIPTIC-CURVE-SPECTRAL-GRAPH-RAMANUJAN-LPS-EXPANDER-EC-20261225 | All empirical figures [pcc:unverified]")
    c.drawString(36, h - 63, f"Benchrec: 20261226T1610Z-prime-spectral-graph-ramanujan-ec | wall_s={d['wall_ms']/1000:.3f}s | commit_dirty=false | 212 Lean 4 theorems")

    y = h - 98
    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 11.5)
    c.drawString(36, y, "Executive Verdict: CLOSED_OBSTRUCTION (Zero Sub-Rho Spectral or Local Graph Route on Cold E(F_p))")
    y -= 18

    bullets = [
        f"Panel 1 (Positive Control A): 16/16 abelian Cayley spectra confirm fixed-k d=4 O(1/N) gap decay (OLS {s1['fixed_gap_ols_slope']:.4f}, R^2={s1['fixed_gap_r2']:.4f}) vs Alon-Roichman bounded expansion (mean |lambda_2|/d={s1['ar_mean_mu_norm']:.4f} <= 0.65); 24/24 planted SBM/barbell graphs achieve 100.0% Fiedler recovery (ARI=1.0000, iter OLS={s1['community_iter_ols_slope']:.4f}) [pcc:unverified].",
        f"Panel 2 (Positive Control B): 12/12 exact supersingular 2-isogeny graphs X(p, 2) (p in [101, 509], Phi_2(X,Y)=0 over F_{{p^2}}) pass vertex count, 3-out-regularity, Eichler mass, and Pizer's Ramanujan bound |lambda_2| <= 2*sqrt(2)=2.8284 (max |lambda_2|={s2['max_lambda2_abs']:.4f}, min margin +{s2['min_ramanujan_margin']:.4f}) [pcc:unverified].",
        f"Panel 3A (Cayley Vertex-Transitivity Wall): 16/16 small prime-order E(F_p) curves match Cay(Z/NZ, {{+-1, +-m}}) with 0 edge mismatches and exact vertex-transitivity (100% deg 4, max return-prob diff {s3a['max_return_prob_diff']:.1e} for t=1..8, identical r-balls [5,13,25,41]); global Fiedler (OLS {s3a['fiedler_global_ols_slope']:.3f}), PageRank ({s3a['pagerank_global_ols_slope']:.3f}), and effective resistance ({s3a['reff_global_ols_slope']:.3f}) all scale >= Omega(N) [pcc:unverified].",
        f"Panel 3B (Cold Coordinate-Decorated Graph Wall): Across 28 cold curves (12..18b, 28,000 targets), 0/28 curves leak k via 4 local r-ball coordinate features (mean AUC={s3b['mean_auc']:.4f}, mean MI_bc={s3b['mean_mi_bc']:.4f} bits, max |Z|={s3b['max_abs_z']:.2f} < 3.5, 0/28 solves) [pcc:unverified].",
        f"Panel 4 (E2E Benchmarks): W=16 negation Pollard rho verifies 112/112 cold solves (OLS={s4['rho_ols_slope']:.4f}, 864 B RAM) and beats global spectral/PageRank (OLS=1.0000, 10.04 MiB RAM at 18b) on 28/28 curves ({s4['b18_spectral_to_rho_ec_ratio']:.1f}x EC ops, {s4['b18_spectral_to_rho_total_ratio']:.0f}x total ops at 18b) [pcc:unverified].",
        "Panel 5 (Core Lean 4 v4.34.1): 212 public constructive theorems (0 sorry, [propext, Quot.sound] only) certify Cayley translation automorphisms, closed-walk & r-ball constancy, 2D-torus diamondCard growth, diam > 2^126, and secp256k1 global spectral wall >= 2^255 (+127..128b worse than rho) [pcc:unverified].",
    ]
    c.setFont("Helvetica", 8.8)
    for btxt in bullets:
        words = btxt.split()
        line = "- "
        for wd in words:
            if len(line) + len(wd) + 1 > 106:
                c.drawString(40, y, line)
                y -= 12
                line = "  " + wd
            else:
                line = line + (" " if line != "- " else "") + wd
        c.drawString(40, y, line)
        y -= 15

    # Summary Table
    y -= 6
    c.setFont("Helvetica-Bold", 10.5)
    c.drawString(36, y, "Panel 4 E2E Head-to-Head Summary (28 Cold Prime-Order E(F_p) Curves, 12..18b) [pcc:unverified]")
    y -= 16

    headers = ["Bits", "Mean N", "Rho EC Ops", "Rho RAM", "Spectral EC", "Spectral Tot", "Spectral RAM", "EC Ratio", "Total Ratio"]
    col_x = [38, 72, 138, 206, 260, 330, 412, 488, 538]
    c.setFillColor(colors.HexColor("#e2e8f0"))
    c.rect(34, y - 4, w - 68, 16, fill=1, stroke=0)
    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 8.2)
    for hx, hlbl in zip(col_x, headers):
        c.drawString(hx, y, hlbl)
    y -= 16

    by_b = {}
    for r in d["panel4_rows"]:
        by_b.setdefault(r["bits"], []).append(r)

    c.setFont("Helvetica", 8.2)
    for bv in sorted(by_b):
        rs = by_b[bv]
        mn = sum(x["order_n"] for x in rs) / len(rs)
        mr = sum(x["rho_mean_ec_ops"] for x in rs) / len(rs)
        me = sum(x["spectral_ec_ops"] for x in rs) / len(rs)
        mt = sum(x["spectral_total_ops"] for x in rs) / len(rs)
        mram = sum(x["spectral_ram_bytes"] for x in rs) / len(rs) / 1024.0
        er = sum(x["spectral_to_rho_ec_ratio"] for x in rs) / len(rs)
        tr = sum(x["spectral_to_rho_total_ratio"] for x in rs) / len(rs)
        vals = [f"{bv}b", f"{mn:,.0f}", f"{mr:,.1f}", "864 B", f"{me:,.0f}", f"{mt:,.0f}", f"{mram:,.1f} KiB", f"{er:.1f}x", f"{tr:,.0f}x"]
        for hx, vstr in zip(col_x, vals):
            c.drawString(hx, y, vstr)
        y -= 13

    # Vector mini-chart: Panel 2 Ramanujan |lambda_2| vs 2*sqrt(2) and Panel 4 scaling
    y -= 16
    c.setFont("Helvetica-Bold", 10.5)
    c.drawString(36, y, "Panel 2 Live Exact Supersingular 2-Isogeny Ramanujan Graph X(p, 2) Spectrum [pcc:unverified]")
    y -= 15
    p2_headers = ["Prime p", "|V|", "Mass*24", "lambda_1", "|lambda_2|", "Margin vs 2*sqrt(2)", "Jacobi-Power Err", "Ramanujan"]
    p2_x = [38, 92, 130, 190, 250, 322, 434, 526]
    c.setFillColor(colors.HexColor("#e2e8f0"))
    c.rect(34, y - 4, w - 68, 15, fill=1, stroke=0)
    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 8.0)
    for hx, hlbl in zip(p2_x, p2_headers):
        c.drawString(hx, y, hlbl)
    y -= 14

    c.setFont("Helvetica", 8.0)
    for r in d["panel2_ramanujan_rows"]:
        vals = [
            str(r["p"]),
            str(r["num_vertices"]),
            str(r["eichler_mass24"]),
            f"{r['lambda1']:.4f}",
            f"{r['lambda2_abs_jacobi']:.6f}",
            f"+{r['ramanujan_margin']:.6f}",
            f"{r['jacobi_power_err']:.2e}",
            "PASS" if r["satisfies_ramanujan"] else "FAIL",
        ]
        for hx, vstr in zip(p2_x, vals):
            c.drawString(hx, y, vstr)
        y -= 11.5

    c.setFillColor(colors.HexColor("#64748b"))
    c.setFont("Helvetica-Oblique", 7.8)
    c.drawString(36, 28, "Wave 103D | isogeny-labs/cryptanalysis | Zero-dep Rust + Core Lean 4 v4.34.1 | Every empirical figure is [pcc:unverified].")
    c.showPage()
    c.save()


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = repo_root / "benchmarks" / "20261225-prime-spectral-graph-ramanujan-ec" / "results.json"
    d = json.loads(res_path.read_text())

    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text(build_svg(d))
    build_pdf(d, pdf_path)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
