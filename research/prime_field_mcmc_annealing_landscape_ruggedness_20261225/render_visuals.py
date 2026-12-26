#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-mcmc-annealing-landscape-ruggedness/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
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
            / "20261225-prime-mcmc-annealing-landscape-ruggedness"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p2 = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3 = data["panel3_summary"]
    p3_exact = data["panel3_exact_rows"]
    p3_budget = data["panel3_budget_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 70A: Prime-Field E(F_p) MCMC, Simulated Annealing, &amp; Fitness-Landscape Ruggedness Audit</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-MCMC-ANNEALING-LANDSCAPE-RUGGEDNESS-20261225 | P1: 144/144 smooth + 40/40 Smart (0/10k traps) | '
        'P2: 24 cold E(F_p) curves | P3: 180/180 exact + 24/24 rho | 93 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Smooth/Smart Funnels vs Cold E(F_p) White-Noise Autocorrelation & r_FDC
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Landscape Geometry: Smooth/Smart Funnels vs Cold Prime-Order E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 132, py + 42, pw - 152, ph - 86
    xmin_a, xmax_a = -0.08, 1.25

    def map_ax(v: float) -> float:
        return gx0 + (v - xmin_a) / (xmax_a - xmin_a) * gw

    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = map_ax(xv)
        col = "#94a3b8" if xv == 0.0 else "#e2e8f0"
        dash = "" if xv == 0.0 else "3,3"
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0" stroke-dasharray="{dash}"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    pooled = p2["pooled_by_objective"]
    geom_rows = [
        ("Ctrl 1A: L_ham_k (32b)", p1a["bits_32_mean_rho1_ham"], p1a["min_r_fdc"], "#059669"),
        ("Ctrl 1B: Smart Lift (24b)", 0.9138, p1b["min_r_fdc"], "#10b981"),
        ("Cold E(F_p): L_abs", pooled["L_abs"]["mean_rho1_ham"], pooled["L_abs"]["mean_r_fdc_cyc"], "#2563eb"),
        ("Cold E(F_p): L_circ", pooled["L_circ"]["mean_rho1_ham"], pooled["L_circ"]["mean_r_fdc_cyc"], "#3b82f6"),
        ("Cold E(F_p): L_ham", pooled["L_ham"]["mean_rho1_ham"], pooled["L_ham"]["mean_r_fdc_cyc"], "#6366f1"),
        ("Cold E(F_p): L_xy", pooled["L_xy"]["mean_rho1_ham"], pooled["L_xy"]["mean_r_fdc_cyc"], "#dc2626"),
        ("Cold E(F_p): L_s3", pooled["L_s3"]["mean_rho1_ham"], pooled["L_s3"]["mean_r_fdc_cyc"], "#d97706"),
    ]
    step_a = gh / len(geom_rows)
    x_zero = map_ax(0.0)
    for idx, (lbl, rho1, fdc, col) in enumerate(geom_rows):
        yc = gy0 + (idx + 0.5) * step_a
        svg.append(
            f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>'
        )
        # Bar 1: rho(1)
        x_r = map_ax(rho1)
        bx = min(x_zero, x_r)
        bw = max(2.5, abs(x_r - x_zero))
        svg.append(
            f'<rect x="{bx:.1f}" y="{yc-9:.1f}" width="{bw:.1f}" height="7.5" fill="{col}" fill-opacity="0.88" rx="1.5"/>'
        )
        # Bar 2: r_FDC
        x_f = map_ax(fdc)
        bx2 = min(x_zero, x_f)
        bw2 = max(2.5, abs(x_f - x_zero))
        svg.append(
            f'<rect x="{bx2:.1f}" y="{yc+1:.1f}" width="{bw2:.1f}" height="7.5" fill="#0f172a" fill-opacity="0.72" rx="1.5"/>'
        )
        if idx < 2:
            svg.append(
                f'<text x="{max(x_r,x_f)+5:.1f}" y="{yc+3:.1f}" class="note" style="font-weight:700;fill:#047857">'
                f'{rho1:.3f} / {fdc:.2f}</text>'
            )
        else:
            svg.append(
                f'<text x="{x_zero+10:.1f}" y="{yc+3:.1f}" class="note">'
                f'rho1={rho1:+.4f}, r_FDC={fdc:+.4f}</text>'
            )

    # Legend box A
    svg.append(
        f'<rect x="{gx0+gw-142}" y="{gy0+gh-44}" width="138" height="38" fill="#ffffff" fill-opacity="0.95" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<rect x="{gx0+gw-134}" y="{gy0+gh-35}" width="10" height="7" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+gw-119}" y="{gy0+gh-29}" class="note">Weinberger rho(1)</text>')
    svg.append(f'<rect x="{gx0+gw-134}" y="{gy0+gh-20}" width="10" height="7" fill="#0f172a" fill-opacity="0.75"/>')
    svg.append(f'<text x="{gx0+gw-119}" y="{gy0+gh-14}" class="note">Jones-Forrest r_FDC</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-11}" text-anchor="middle" class="lbl">Correlation (1.0 = perfect funnel, 0.0 = white noise)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Exhaustive 10..13b Local-Minima Density vs 1/(b+1) & 1/3 + Basin Collapse
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Exhaustive Census (10..13b): Local-Minima Density &amp; Basin Collapse</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 88
    xmin_b, xmax_b = 9.5, 13.5
    ymin_b, ymax_b = 0.0, 0.38

    def map_b(xb: float, yb: float):
        xx = gx0 + (xb - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (yb - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.0, 0.08, 0.16, 0.24, 0.3333]:
        _, yy = map_b(10.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl_y = "1/3" if abs(yv - 0.3333) < 0.01 else f"{yv:.2f}"
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl_y}</text>')
    for xv in [10, 11, 12, 13]:
        xx, _ = map_b(xv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical lines: 1/3 cyclic line and 1/(b+1) hypercube
    poly_path([map_b(9.7, 1.0 / 3.0), map_b(13.3, 1.0 / 3.0)], "#dc2626", "1.6", "5,3")
    poly_path([map_b(b, 1.0 / (b + 1.0)) for b in [10, 11, 12, 13]], "#2563eb", "1.6", "5,3")

    # Empirical points averaged across the 4 continuous objectives (L_abs, L_circ, L_xy, L_s3)
    cont_objs = ["L_abs", "L_circ", "L_xy", "L_s3"]
    cyc_pts, hyp_pts, bas_pts = [], [], []
    for b in [10, 11, 12, 13]:
        rs = [r for r in p2_rows if r["bits"] == b]
        c_d = sum(r["objectives"][o]["exhaustive"]["cyc1_strict_density"] for r in rs for o in cont_objs) / (len(rs) * len(cont_objs))
        h_d = sum(r["objectives"][o]["exhaustive"]["hyp_strict_density"] for r in rs for o in cont_objs) / (len(rs) * len(cont_objs))
        b_f = sum(r["objectives"][o]["exhaustive"]["global_opt_basin_hyp"] / r["objectives"][o]["exhaustive"]["n_domain"] for r in rs for o in cont_objs) / (len(rs) * len(cont_objs))
        cyc_pts.append(map_b(b, c_d))
        hyp_pts.append(map_b(b, h_d))
        bas_pts.append(map_b(b, b_f))
        x1, y1 = cyc_pts[-1]
        x2, y2 = hyp_pts[-1]
        x3, y3 = bas_pts[-1]
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="4.0" fill="#dc2626" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<rect x="{x2-3.5:.1f}" y="{y2-3.5:.1f}" width="7" height="7" fill="#2563eb" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<polygon points="{x3:.1f},{y3-4.5:.1f} {x3-4.2:.1f},{y3+3.5:.1f} {x3+4.2:.1f},{y3+3.5:.1f}" fill="#059669" stroke="#fff" stroke-width="0.6"/>')
    poly_path(bas_pts, "#059669", "1.7", "")

    # Annotate 13b numbers
    x13, y13_b = bas_pts[-1]
    svg.append(
        f'<text x="{x13-6:.1f}" y="{y13_b-9:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'13b |B(k*)|/N = 0.31% (O(1) basin!)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw-4:.1f}" y="{cyc_pts[-1][1]-9:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">'
        f'Cyclic k+-1: 0.333 (2,650 traps @ 13b)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw-4:.1f}" y="{hyp_pts[-1][1]-10:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">'
        f'Hypercube: 1/(b+1) (593 traps @ 13b)</text>'
    )

    # Legend box B
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-122}" width="234" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+gh-109}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+gh-106}" class="note">Cyclic k+-1 traps vs 1/3 law (|Z|&lt;1.8)</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+gh-95}" width="6.5" height="6.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+gh-89}" class="note">Hypercube traps vs 1/(b+1) (|Z|&lt;1.6)</text>')
    svg.append(f'<polygon points="{gx0+18},{gy0+gh-78} {gx0+14},{gy0+gh-71} {gx0+22},{gy0+gh-71}" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+gh-73}" class="note">Global basin |B(k*)|/N (100% on ctrls)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-11}" text-anchor="middle" class="lbl">Cold prime-order curve size log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Density / fraction of domain</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Live Shootout ops30 Scaling (10..15b Exact + 16..18b Rho)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Live Metaheuristics Omega(N) vs Cold W=16 Pollard Rho O(sqrt N)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 88
    xmin_c, xmax_c = 9.5, 18.4
    ymin_c, ymax_c = 10.0, 24.5

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [11, 14, 17, 20, 23]:
        _, yy = map_c(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 12, 14, 16, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols3 = p3["ols_ops30"]
    series_c = [
        ("sa", "simulated_annealing", "Sim. Annealing", "#dc2626"),
        ("ga", "genetic_algorithm", "Genetic Alg.", "#7c3aed"),
        ("pt", "parallel_tempering", "Parallel Temp.", "#d97706"),
        ("hc", "hill_climb", "Hill-Climb", "#2563eb"),
        ("rho", "pollard_rho_w16_10_18b", "Pollard rho W=16", "#059669"),
    ]
    for rkey, okey, lbl, col in series_c:
        o = ols3[okey]
        x_end = 18.1 if rkey == "rho" else 15.3
        poly_path(
            [map_c(9.8, o["intercept"] + o["slope"] * 9.8),
             map_c(x_end, o["intercept"] + o["slope"] * x_end)],
            col, "1.8", ""
        )
        # Plot per-bit-length means for clean readability
        by_b = defaultdict(list)
        for r in p3_exact:
            by_b[r["bits"]].append((math.log2(r["order"]), math.log2(r[rkey]["ops30"])))
        if rkey == "rho":
            for r in p3_budget:
                by_b[r["bits"]].append((math.log2(r["order"]), math.log2(r["rho_mean_ops30"])))
        for b, pts_b in sorted(by_b.items()):
            mx = sum(u for u, _ in pts_b) / len(pts_b)
            my = sum(v for _, v in pts_b) / len(pts_b)
            xx, yy = map_c(mx, my)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.6"/>')

    # Reference smooth control line (Control 1A L_ham_k GA evals -> slope 0.059)
    o_ctrl = p1a["ols_ham_evals"]["ga"]
    poly_path(
        [map_c(10.0, 10.6 + o_ctrl["slope"] * (10.0 - 10.0)),
         map_c(18.0, 10.6 + o_ctrl["slope"] * (18.0 - 10.0))],
        "#0f766e", "1.4", "4,3"
    )
    x_cl, y_cl = map_c(17.9, 10.6 + o_ctrl["slope"] * 8.0)
    svg.append(
        f'<text x="{x_cl:.1f}" y="{y_cl-5:.1f}" text-anchor="end" class="note" style="fill:#0f766e;font-weight:600">'
        f'Smooth Ctrl 1A slope ~0.06</text>'
    )

    # Legend box C
    svg.append(f'<rect x="{gx0+6}" y="{gy0+5}" width="210" height="82" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, okey, lbl, col) in enumerate(series_c):
        ly = gy0 + 18 + idx * 14.5
        o = ols3[okey]
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3:.1f}" x2="{gx0+26}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly:.1f}" class="note">{esc(lbl)}: slope {o["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-11}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted ops30 = fmul + 30*finv (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: OLS Exponents Forest Plot (Smooth Controls vs Rho vs Cold Metaheuristics)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Scaling Exponent Separation (95% CIs): O(b) vs O(sqrt N) vs Omega(N)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 178, ph - 86
    xmin_d, xmax_d = 0.0, 1.72

    def map_dx(v: float) -> float:
        return gx0 + (v - xmin_d) / (xmax_d - xmin_d) * gw

    for xv in [0.0, 0.50, 1.00, 1.50]:
        xx = map_dx(xv)
        col = "#059669" if xv == 0.50 else ("#dc2626" if xv == 1.00 else "#cbd5e1")
        dash = "4,3" if xv in (0.50, 1.00) else "2,3"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.1" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    forest = [
        ("P1A: L_ham_k GA (16..32b)", p1a["ols_ham_evals"]["ga"], "#0f766e"),
        ("P1A: L_ham_k SA (16..32b)", p1a["ols_ham_evals"]["sa"], "#14b8a6"),
        ("P1B: Smart Lift SA (16..24b)", p1b["ols_sa_evals"], "#10b981"),
        ("P3: Pollard rho (10..18b)", ols3["pollard_rho_w16_10_18b"], "#059669"),
        ("P3: Parallel Temp. (10..15b)", ols3["parallel_tempering"], "#d97706"),
        ("P3: Hill-Climb (10..15b)", ols3["hill_climb"], "#2563eb"),
        ("P3: Genetic Alg. (10..15b)", ols3["genetic_algorithm"], "#7c3aed"),
        ("P3: Sim. Annealing (10..15b)", ols3["simulated_annealing"], "#dc2626"),
    ]
    step_d = gh / (len(forest) + 0.6)
    for idx, (lbl, o, col) in enumerate(forest):
        yy = gy0 + (idx + 0.8) * step_d
        x_lo = map_dx(max(xmin_d, o["ci95_lo"]))
        x_hi = map_dx(min(xmax_d, o["ci95_hi"]))
        x_pt = map_dx(o["slope"])
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy-4:.1f}" x2="{x_lo:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.5"/>')
        svg.append(f'<line x1="{x_hi:.1f}" y1="{yy-4:.1f}" x2="{x_hi:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.5"/>')
        svg.append(f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="3.9" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')
        svg.append(f'<text x="{x_hi+5:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:600">{o["slope"]:.3f}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-11}" text-anchor="middle" class="lbl">Empirical log-log scaling exponent alpha (cost ~ N^alpha)</text>'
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
