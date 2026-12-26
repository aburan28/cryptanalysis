#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-cm-hilbert-brauer-siegel/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-cm-hilbert-brauer-siegel" / "results.json").read_text()
    )

    p1_ecpp = data["panel1_ecpp_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_cm_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_cold_rows"]
    p3_sum = data["panel3_summary"]
    p4_rows = data["panel4_bench_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.1px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 83A: CM Hilbert Class Polynomials H_D(X), Brauer-Siegel h(D_0) ~ sqrt(p), &amp; ECPP-vs-ECDLP Asymmetry</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225 | P1: 100/100 CM &amp; 20/20 ECPP (20..44b) | '
        f'P2: 24 CM curves (j=0/1728) | P3: 32 cold curves (0/32 small-|D|) | P5: 171 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.8", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Brauer-Siegel Growth on 32 Cold Curves (12..20b): |D|, h(D), h(D_0), Bits
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Cold E(F_p) Brauer-Siegel Growth (32 Curves, 12..20b, 0/32 |D|&lt;=163)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_a, xmax_a = 10.8, 20.5
    ymin_a, ymax_a = 2.0, 23.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (ly - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [4, 8, 12, 16, 20]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    o_d = p3_sum["ols_log2_abs_d_vs_log2_p"]
    o_hd = p3_sum["ols_log2_h_d_vs_log2_p"]
    o_v1h = p3_sum["ols_v1_h_d0_vs_log2_p"]
    o_bits = p3_sum["ols_log2_total_hilbert_bits_order_vs_log2_p"]

    poly_path([map_a(11.0, o_d["intercept"] + o_d["slope"] * 11.0),
               map_a(20.1, o_d["intercept"] + o_d["slope"] * 20.1)], "#dc2626", "1.7", "4,3")
    poly_path([map_a(11.0, o_bits["intercept"] + o_bits["slope"] * 11.0),
               map_a(20.1, o_bits["intercept"] + o_bits["slope"] * 20.1)], "#7c3aed", "1.7", "4,3")
    poly_path([map_a(11.0, o_hd["intercept"] + o_hd["slope"] * 11.0),
               map_a(20.1, o_hd["intercept"] + o_hd["slope"] * 20.1)], "#059669", "1.8", "")

    for r in p3_rows:
        lp = math.log2(r["p"])
        x1, y1 = map_a(lp, math.log2(-r["disc"]))
        x2, y2 = map_a(lp, math.log2(r["total_hilbert_bits_order"]))
        x3, y3 = map_a(lp, math.log2(r["h_d"]))
        x4, y4 = map_a(lp, math.log2(r["h_d0"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="2.7" fill="#dc2626" fill-opacity="0.80"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="2.7" fill="#7c3aed" fill-opacity="0.80"/>')
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="2.9" fill="#059669" fill-opacity="0.88"/>')
        if r["conductor"] > 1:
            svg.append(f'<rect x="{x4-2.4:.1f}" y="{y4-2.4:.1f}" width="4.8" height="4.8" fill="none" stroke="#d97706" stroke-width="1.0"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="248" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+15}" cy="{gy0+15}" r="3" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+23}" y="{gy0+18}" class="note">|D|=4p-t^2: slope {o_d["slope"]:.3f} (v=1 |D_0|: {p3_sum["ols_v1_abs_d0_vs_log2_p"]["slope"]:.3f})</text>')
    svg.append(f'<circle cx="{gx0+15}" cy="{gy0+29}" r="3" fill="#7c3aed"/>')
    svg.append(f'<text x="{gx0+23}" y="{gy0+32}" class="note">H_D bit-size: slope {o_bits["slope"]:.3f} (Omega(p log p))</text>')
    svg.append(f'<circle cx="{gx0+15}" cy="{gy0+43}" r="3" fill="#059669"/>')
    svg.append(f'<text x="{gx0+23}" y="{gy0+46}" class="note">h(D) slope {o_hd["slope"]:.3f} (v=1 h(D_0): {o_v1h["slope"]:.3f}; r={p3_sum["pearson_r_h_norm_vs_s_rho"]:+.2f})</text>')
    svg.append(f'<rect x="{gx0+12.5}" y="{gy0+52.5}" width="5" height="5" fill="none" stroke="#d97706" stroke-width="1.0"/>')
    svg.append(f'<text x="{gx0+23}" y="{gy0+58}" class="note">Conductor v&gt;1 curves (7/32; 2 with v=9 at 17..18b)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field size log2(p)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Quantity (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control A - Live Atkin-Morain ECPP (20..44b) vs H_D Degree
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control A: Live Atkin-Morain ECPP Chains (20/20 Verified, 20..44b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_b, xmax_b = 19.0, 45.2
    ymin_b, ymax_b = 0.0, 8.5

    def map_b(bx: float, by: float):
        xx = gx0 + (bx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (by - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8]:
        _, yy = map_b(20, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [20, 25, 30, 35, 40, 44]:
        xx, _ = map_b(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_depth = []
    pts_trials = []
    for r in p1_ecpp:
        x1, y1 = map_b(r["bits"], r["depth"])
        x2, y2 = map_b(r["bits"], r["mean_trials_per_step"])
        pts_depth.append((x1, y1))
        pts_trials.append((x2, y2))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.6" fill="#2563eb" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<rect x="{x2-3:.1f}" y="{y2-3:.1f}" width="6" height="6" fill="#059669" stroke="#fff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="265" height="54" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+21}" class="note">ECPP chain depth (O(log p)): mean {p1_sum["ecpp_mean_depth"]:.2f}, max {p1_sum["ecpp_max_depth"]}</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+29}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+35}" class="note">Mean CM curve trials/step: {p1_sum["ecpp_mean_trials_per_step"]:.2f} (h=1,2 only)</text>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+50}" class="note" style="fill:#0f766e;font-weight:700">100/100 CM builds + 80/80 ECPP links verified ({p1_sum["ecpp_mean_prove_ms"]:.2f} ms)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Certified prime size log2(p)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Chain depth / CM trials per step</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 4 Head-to-Head ECDLP Cost Scaling (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. End-to-End ECDLP &amp; CM-Cost Scaling (12..18b, 100% Verified Solves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin_c, xmax_c = 9.8, 18.6
    ymin_c, ymax_c = 7.5, 22.0

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [8, 11, 14, 17, 20]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 12, 14, 16, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    o_s3 = p4_sum["ols_s3_ic_m2"]
    o_neg = p4_sum["ols_cold_pollard_rho_w16_neg"]
    o_orb = p2_sum["ols_cm_orbit_rho_j0_32seed"]
    o_cg = p4_sum["ols_cm_class_group_form_enum_cost"]
    o_glv_s = p2_sum["ols_glv_short_fmul_eq"]

    for o, col, dash in [
        (o_s3, "#dc2626", ""),
        (o_neg, "#2563eb", ""),
        (o_orb, "#059669", ""),
        (o_cg, "#d97706", "4,3"),
        (o_glv_s, "#7c3aed", "3,3"),
    ]:
        poly_path([map_c(10.4, o["intercept"] + o["slope"] * 10.4),
                   map_c(18.2, o["intercept"] + o["slope"] * 18.2)], col, "1.6", dash)

    for r in p4_rows:
        ln = math.log2(r["order"])
        for val, col in [
            (r["s3_fmul_eq"], "#dc2626"),
            (r["neg_rho_fmul_eq"], "#2563eb"),
            (r["cg_tree_fmul_eq"], "#d97706"),
        ]:
            xx, yy = map_c(ln, math.log2(max(1.0, val)))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.5" fill="{col}" fill-opacity="0.78"/>')
    for r in p2_rows:
        ln = math.log2(r["prime_order"])
        xx, yy = map_c(ln, math.log2(r["orb_fmul_eq"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.5" fill="#059669" fill-opacity="0.78"/>')
        x2, y2 = map_c(ln, math.log2(max(1.0, r["glv_short_fmul_eq"])))
        svg.append(f'<rect x="{x2-2.2:.1f}" y="{y2-2.2:.1f}" width="4.4" height="4.4" fill="#7c3aed" fill-opacity="0.78"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="246" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    legend_c = [
        ("#dc2626", f's3_ic_m2 (28/28, loses 28/28): {o_s3["slope"]:.3f}'),
        ("#2563eb", f'cold_pollard_rho_neg (112/112): {o_neg["slope"]:.3f}'),
        ("#059669", f'cm_orbit_rho (32-seed j=0): {o_orb["slope"]:.3f}'),
        ("#d97706", f'cm_class_group_tree (0 DLP rels): {o_cg["slope"]:.3f}'),
        ("#7c3aed", f'2D-GLV planted short-box only: {o_glv_s["slope"]:.3f}'),
    ]
    for idx, (col, txt) in enumerate(legend_c):
        ly = gy0 + 15 + idx * 13.5
        svg.append(f'<line x1="{gx0+11}" y1="{ly-3:.1f}" x2="{gx0+23}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+27}" y="{ly:.1f}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime subgroup order log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted fmul_eq = fmul + 30*finv (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: OLS Scaling Exponents Forest Plot with Bootstrap 95% CIs
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Scaling Exponents (2000-Bootstrap 95% CIs): Constant Cap vs 0.50 Wall</text>'
    )
    gx0, gy0, gw, gh = px + 162, py + 40, pw - 196, ph - 82
    xmin_d, xmax_d = 0.15, 1.15

    def map_dx(v: float):
        return gx0 + (v - xmin_d) / (xmax_d - xmin_d) * gw

    for xv in [0.25, 0.50, 0.75, 1.00]:
        xx = map_dx(xv)
        col = "#dc2626" if xv == 0.50 else ("#7c3aed" if xv == 0.25 else "#cbd5e1")
        dash = "4,3" if xv in (0.25, 0.50) else "2,3"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.1" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    forest = [
        ("P2: 2D-GLV planted box", p2_sum["ols_glv_short_fmul_eq"], "#7c3aed"),
        ("P3: Cold h(D) (Brauer-Siegel)", p3_sum["ols_log2_h_d_vs_log2_p"], "#059669"),
        ("P2: 2D-GLV cold scalar", p2_sum["ols_glv_cold_fmul_eq"], "#0f766e"),
        ("P4: Cold rho W=16 (std)", p4_sum["ols_cold_pollard_rho_w16_std"], "#2563eb"),
        ("P4: Cold rho W=16 (neg)", p4_sum["ols_cold_pollard_rho_w16_neg"], "#1d4ed8"),
        ("P2: CM j=0 orb-rho (32-seed)", p2_sum["ols_cm_orbit_rho_j0_32seed"], "#10b981"),
        ("P4: CM class-grp tree (0 rel)", p4_sum["ols_cm_class_group_form_enum_cost"], "#d97706"),
        ("P4: S_3 m=2 IC (loses 28/28)", p4_sum["ols_s3_ic_m2"], "#dc2626"),
        ("P3: Cold H_D total bit-size", p3_sum["ols_log2_total_hilbert_bits_order_vs_log2_p"], "#9333ea"),
    ]
    step_y = gh / (len(forest) + 0.6)
    for idx, (lbl, o, col) in enumerate(forest):
        yy = gy0 + (idx + 0.8) * step_y
        x_lo = map_dx(max(xmin_d, o["ci95_lo"]))
        x_hi = map_dx(min(xmax_d, o["ci95_hi"]))
        x_pt = map_dx(o["slope"])
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy-3.8:.1f}" x2="{x_lo:.1f}" y2="{yy+3.8:.1f}" stroke="{col}" stroke-width="1.4"/>')
        svg.append(f'<line x1="{x_hi:.1f}" y1="{yy-3.8:.1f}" x2="{x_hi:.1f}" y2="{yy+3.8:.1f}" stroke="{col}" stroke-width="1.4"/>')
        svg.append(f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<text x="{x_hi+5:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:600">{o["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Empirical log-log scaling exponent alpha (metric ~ p^alpha or N^alpha)</text>')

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
