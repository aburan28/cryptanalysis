#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-quartic-humbert-g5-cover-vs-fp/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-quartic-humbert-g5-cover-vs-fp"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_sum = data["panel1_summary"]
    p1_fq4 = data["panel1_fq4_asymptotic"]
    p2_curves = data["panel2_curves"]
    p2_sum = data["panel2_summary"]
    p3_curves = data["panel3_curves"]
    p3_asymp = data["panel3_asymptotic_comparison"]
    p3_sum = data["panel3_summary"]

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
        '<text x="24" y="27" class="title">Wave 73A: Quartic-Extension Genus-5 Humbert Cover (F_{q^4}) vs Prime-Field E(F_p) Obstruction</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225 | P1: {p1_sum["smooth_verified"]:,} smooth H_5 pts, '
        f'{p1_sum["pushforward_hyperplanes_passed"]}/{p1_sum["pushforward_hyperplanes_total"]} 8-pt pushforwards | '
        f'P2: {p2_sum["total_hyperplane_trials"]:,} pencils (0 extra mod r_1 rank) | '
        f'P3: {p3_sum["total_rho_verified"]}/{p3_sum["total_rho_solves"]} W=16 rho | 86 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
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
    # PANEL A: Positive Control F_{q^4} O(q^1.60) < O(q^2.00) (n = 4)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control (n=4): F_{{q^4}} Genus-5 Humbert GTTD vs Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 82, ph - 88
    xmin_a, xmax_a = 6.0, 66.0
    ymin_a, ymax_a = 0.0, 140.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (ly - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [0, 32, 64, 96, 128]:
        _, yy = map_a(8, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [8, 16, 24, 32, 48, 64]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    rho_pts_a = [map_a(r["log2_q"], r["log2_fq4_rho"]) for r in p1_fq4]
    gttd_pts_a = [map_a(r["log2_q"], r["log2_g5_gttd"]) for r in p1_fq4]
    # Shaded advantage region
    poly_fill = (
        "M"
        + " L".join(f"{x:.1f},{y:.1f}" for x, y in rho_pts_a)
        + " L"
        + " L".join(f"{x:.1f},{y:.1f}" for x, y in reversed(gttd_pts_a))
        + " Z"
    )
    svg.append(f'<path d="{poly_fill}" fill="#10b981" fill-opacity="0.14"/>')
    poly_path(rho_pts_a, "#dc2626", "2.2")
    poly_path(gttd_pts_a, "#059669", "2.2")
    for x, y in rho_pts_a:
        svg.append(
            f'<rect x="{x-3:.1f}" y="{y-3:.1f}" width="6" height="6" fill="#dc2626" stroke="#fff" stroke-width="0.6"/>'
        )
    for x, y in gttd_pts_a:
        svg.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#059669" stroke="#fff" stroke-width="0.6"/>'
        )

    # Annotation at q = 2^64
    ax64, ay_rho = map_a(64, p1_fq4[-1]["log2_fq4_rho"])
    _, ay_g5 = map_a(64, p1_fq4[-1]["log2_g5_gttd"])
    svg.append(
        f'<line x1="{ax64:.1f}" y1="{ay_rho+4:.1f}" x2="{ax64:.1f}" y2="{ay_g5-4:.1f}" stroke="#047857" stroke-width="1.4" stroke-dasharray="2,2"/>'
    )
    svg.append(
        f'<text x="{ax64-8:.1f}" y="{(ay_rho+ay_g5)/2+11:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">q^0.40 win: 2^25.6x</text>'
    )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="248" height="44" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(
        f'<rect x="{gx0+15}" y="{gy0+16}" width="6" height="6" fill="#dc2626"/>'
    )
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+22}" class="note">E(F_{{q^4}}) Pollard rho: slope 2.000 in log2(q)</text>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+35}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+38}" class="note">H_5(F_q) g=5 GTTD 2LP: slope 1.600 (wins!)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Base field log2(q)  (quartic field F_{{q^4}} = 4*log2(q) bits)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Work exponent log2(ops)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 Same-Field F_p Hyperplane Residual Splitting Z-Scores
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Same-Field F_p (n=1): 360k Hyperplane Pencils Residual Z-Scores</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 80, ph - 88
    xmin_b, xmax_b = -0.6, 11.6
    ymin_b, ymax_b = -2.6, 3.6

    def map_b(idx_v: float, zv: float):
        xx = gx0 + (idx_v - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (zv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    # +/- 2 sigma band
    _, y_p2 = map_b(0, 2.0)
    _, y_m2 = map_b(0, -2.0)
    _, y_0 = map_b(0, 0.0)
    svg.append(
        f'<rect x="{gx0}" y="{y_p2:.1f}" width="{gw}" height="{y_m2-y_p2:.1f}" fill="#3b82f6" fill-opacity="0.08"/>'
    )
    for zv in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        _, yy = map_b(0, zv)
        col = "#475569" if zv == 0.0 else ("#dc2626" if abs(zv) == 2.0 else "#cbd5e1")
        dash = "" if zv == 0.0 else "3,3"
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="0.9"{da}/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+.0f}</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    for i, c in enumerate(p2_curves):
        xx, _ = map_b(i, 0.0)
        zc = c["z_score_cond"]
        zj = max(-2.4, min(2.35, c["z_score_hypergeom"]))
        _, yc = map_b(i, zc)
        _, yj = map_b(i, zj)
        # Bar for conditional membership Z-score (exact finite-population random null)
        top = min(y_0, yc)
        h_bar = max(1.5, abs(yc - y_0))
        svg.append(
            f'<rect x="{xx-8:.1f}" y="{top:.1f}" width="16" height="{h_bar:.1f}" fill="#2563eb" fill-opacity="0.72" rx="2"/>'
        )
        # Dot for unconditional Jac(H_5) Z-score (clamped if 8..9b tiny-fiber)
        col_j = "#059669" if abs(c["z_score_hypergeom"]) <= 2.0 else "#d97706"
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yj:.1f}" r="3.4" fill="{col_j}" stroke="#ffffff" stroke-width="0.7"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{c["bits"]}b</text>'
        )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+5}" width="318" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(
        f'<rect x="{gx0+14}" y="{gy0+14}" width="10" height="8" fill="#2563eb" fill-opacity="0.75"/>'
    )
    svg.append(
        f'<text x="{gx0+29}" y="{gy0+21}" class="note">Cond. B_H split Z (all 12/12 |Z|&lt;2.0, pooled {p2_sum["pooled_z_cond"]:+.2f})</text>'
    )
    svg.append(f'<circle cx="{gx0+19}" cy="{gy0+36}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+29}" y="{gy0+39}" class="note">Uncond. Jac null Z (10..13b all |Z|&lt;1.9, pooled {p2_sum["pooled_z_hypergeom"]:+.2f})</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">12 explicit smooth Humbert curves H_5(F_p) (8..13b, 30k pencils each)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Binomial Z-score vs random null</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Live 10..20b E(F_p) W=16 Pollard Rho vs H_5(F_p) g=5 Scaling
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Live 10..20b Prime Field (n=1): 64/64 W=16 Rho vs H_5(F_p) GTTD</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 82, ph - 88
    xmin_c, xmax_c = 9.0, 20.6
    ymin_c, ymax_c = 5.0, 40.0

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [8, 16, 24, 32, 40]:
        _, yy = map_c(10, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [10, 12, 14, 16, 18, 20]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    o_rho = p3_sum["ols_rho_ops30_vs_p"]
    o_wied = p3_sum["ols_g5_wiedemann_vs_p"]
    o_cal = p3_sum["ols_g5_calibrated_vs_p"]

    poly_path(
        [
            map_c(9.3, o_cal["intercept"] + o_cal["slope"] * 9.3),
            map_c(20.1, o_cal["intercept"] + o_cal["slope"] * 20.1),
        ],
        "#dc2626",
        "2.0",
        "",
    )
    poly_path(
        [
            map_c(9.3, o_wied["intercept"] + o_wied["slope"] * 9.3),
            map_c(20.1, o_wied["intercept"] + o_wied["slope"] * 20.1),
        ],
        "#d97706",
        "1.6",
        "5,3",
    )
    poly_path(
        [
            map_c(9.3, o_rho["intercept"] + o_rho["slope"] * 9.3),
            map_c(20.1, o_rho["intercept"] + o_rho["slope"] * 20.1),
        ],
        "#059669",
        "2.0",
        "",
    )

    for r in p3_curves:
        lp = math.log2(r["p"])
        xr, yr = map_c(lp, math.log2(r["rho_mean_ops30"]))
        xg, yg = map_c(lp, math.log2(r["g5_total_ops30"]))
        svg.append(
            f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.2" fill="#059669" stroke="#fff" stroke-width="0.6"/>'
        )
        svg.append(
            f'<rect x="{xg-2.8:.1f}" y="{yg-2.8:.1f}" width="5.6" height="5.6" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>'
        )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="60" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(
        f'<rect x="{gx0+15}" y="{gy0+15}" width="6" height="6" fill="#dc2626"/>'
    )
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+21}" class="note">H_5(F_p) calibrated GTTD: slope {o_cal["slope"]:.3f} (18.1Mx @20b)</text>'
    )
    svg.append(
        f'<line x1="{gx0+14}" y1="{gy0+34}" x2="{gx0+24}" y2="{gy0+34}" stroke="#d97706" stroke-width="2.0" stroke-dasharray="4,2"/>'
    )
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+37}" class="note">H_5(F_p) Wiedemann |B|^2 floor: slope {o_wied["slope"]:.3f}</text>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+51}" r="3.2" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+54}" class="note">E_1(F_p) W=16 rho (64/64, 1.5 KiB): slope {o_rho["slope"]:.3f}</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field size log2(p)  (16 curves, 4 blind targets/curve)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted ops30 (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Asymptotic n=4 Win vs n=1 Obstruction Through 256-Bit Groups
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Regime Asymmetry (32..256b Group): n=4 Win vs n=1 Obstruction</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 82, ph - 88
    xmin_d, xmax_d = 24.0, 266.0
    ymin_d, ymax_d = 0.0, 440.0

    def map_d(gb: float, lv: float):
        xx = gx0 + (gb - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (lv - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0, 100, 200, 300, 400]:
        _, yy = map_d(32, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [32, 64, 128, 192, 256]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    pts_fp_g5 = [map_d(r["group_bits"], r["fp_g5_gttd_log2"]) for r in p3_asymp]
    pts_rho = [map_d(r["group_bits"], r["fp_rho_log2"]) for r in p3_asymp]
    pts_fq4_g5 = [map_d(r["group_bits"], r["fq4_g5_gttd_log2"]) for r in p3_asymp]

    # Red loss shading (n=1 above rho) and green win shading (n=4 below rho)
    red_poly = (
        "M"
        + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts_fp_g5)
        + " L"
        + " L".join(f"{x:.1f},{y:.1f}" for x, y in reversed(pts_rho))
        + " Z"
    )
    grn_poly = (
        "M"
        + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts_rho)
        + " L"
        + " L".join(f"{x:.1f},{y:.1f}" for x, y in reversed(pts_fq4_g5))
        + " Z"
    )
    svg.append(f'<path d="{red_poly}" fill="#ef4444" fill-opacity="0.12"/>')
    svg.append(f'<path d="{grn_poly}" fill="#10b981" fill-opacity="0.18"/>')

    poly_path(pts_fp_g5, "#dc2626", "2.2")
    poly_path(pts_rho, "#1e293b", "2.0", "5,3")
    poly_path(pts_fq4_g5, "#059669", "2.2")

    for pts_set, col in [(pts_fp_g5, "#dc2626"), (pts_rho, "#1e293b"), (pts_fq4_g5, "#059669")]:
        for x, y in pts_set:
            svg.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="{col}" stroke="#fff" stroke-width="0.5"/>'
            )

    # 256-bit callouts
    x256, y_fpg5 = pts_fp_g5[-1]
    _, y_rho = pts_rho[-1]
    _, y_fq4 = pts_fq4_g5[-1]
    svg.append(
        f'<text x="{x256-6:.1f}" y="{(y_fpg5+y_rho)/2+14:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">n=1 LOSS: +281.6b (2^409.6 vs 2^128)</text>'
    )
    svg.append(
        f'<text x="{x256-4:.1f}" y="{y_fq4+18:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">n=4 WIN: -25.6b (2^102.4)</text>'
    )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="254" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(
        f'<line x1="{gx0+14}" y1="{gy0+18}" x2="{gx0+26}" y2="{gy0+18}" stroke="#dc2626" stroke-width="2.2"/>'
    )
    svg.append(
        f'<text x="{gx0+31}" y="{gy0+21}" class="note">n=1 F_p Humbert g=5 GTTD: 1.60 * b</text>'
    )
    svg.append(
        f'<line x1="{gx0+14}" y1="{gy0+34}" x2="{gx0+26}" y2="{gy0+34}" stroke="#1e293b" stroke-width="2.0" stroke-dasharray="4,2"/>'
    )
    svg.append(
        f'<text x="{gx0+31}" y="{gy0+37}" class="note">Pollard rho baseline: 0.50 * b</text>'
    )
    svg.append(
        f'<line x1="{gx0+14}" y1="{gy0+50}" x2="{gx0+26}" y2="{gy0+50}" stroke="#059669" stroke-width="2.2"/>'
    )
    svg.append(
        f'<text x="{gx0+31}" y="{gy0+53}" class="note">n=4 F_{{q^4}} Humbert g=5 GTTD: 0.40 * b</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Total elliptic group size b = log2(#E)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Asymptotic complexity log2(ops)</text>'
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
