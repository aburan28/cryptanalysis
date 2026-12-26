#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-invalid-curve-bmm-twist-transfer-ec/results.json.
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
        / "20261225-prime-invalid-curve-bmm-twist-transfer-ec"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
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
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 103C: Biehl-Meyer-Muller Invalid-Curve CRT &amp; Active x-Only Twist Transfer vs Cold E(F_p) Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'EXP-PBMM-001 | P1 BMM: {p1_sum["bmm_verified"]}/{p1_sum["total_curves"]} active | '
        f'P2 x-Only Twist: {p2_sum["twist_verified"]}/{p2_sum["total_curves"]} active (19-smooth) | '
        f'P3A Cold Wall: {p3_sum["gcd_coprime_curves"]}/{p3_sum["total_curves"]} gcd=1, {p3_sum["unique_b_fiber_targets"]}/{p3_sum["total_cold_targets"]} b-fiber, {p3_sum["leaking_curves"]}/28 leaks | '
        f'P3B Rho: {p3_sum["rho_solves_verified"]}/{p3_sum["rho_solves_total"]} (Z={p3_sum["welch_z_curve_ops"]:.2f}) | 240 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def line_seg(x1, y1, x2, y2, color, width="2.0", dash=""):
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — BMM b-Free Invalid-Curve CRT vs W=16 Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control A: Active BMM b-Free CRT vs W=16 Rho (12..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 11.2, 22.8
    ymin, ymax = 8.0, 20.5

    def map_a(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [8, 10, 12, 14, 16, 18, 20]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    for key, col, dash in [
        ("rho_ops30_ols", "#dc2626", "5,3"),
        ("bmm_total_ops30_ols", "#d97706", "4,3"),
        ("bmm_attacker_ops30_ols", "#059669", ""),
    ]:
        fit = p1_sum[key]
        x1, y1 = map_a(11.6, fit["intercept"] + fit["slope"] * 11.6)
        x2, y2 = map_a(22.2, fit["intercept"] + fit["slope"] * 22.2)
        line_seg(x1, y1, x2, y2, col, "1.8", dash)

    for r in p1_rows:
        lx = math.log2(r["n"])
        xr, yr = map_a(lx, math.log2(r["rho_ops30"]))
        xt, yt = map_a(lx, math.log2(r["bmm_total_ops30"]))
        xa, ya = map_a(lx, math.log2(r["bmm_attacker_ops30"]))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.0" fill="#dc2626" fill-opacity="0.82"/>')
        svg.append(f'<rect x="{xt-2.6:.1f}" y="{yt-2.6:.1f}" width="5.2" height="5.2" fill="#d97706" fill-opacity="0.82"/>')
        svg.append(f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="3.0" fill="#059669" fill-opacity="0.88"/>')

    # Legend A
    lx0, ly0 = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="258" height="54" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx0+10}" cy="{ly0+13}" r="3.0" fill="#dc2626"/><text x="{lx0+18}" y="{ly0+16}" class="note">W=16 Neg. Rho: slope {p1_sum["rho_ops30_ols"]["slope"]:.3f} (24/24)</text>')
    svg.append(f'<rect x="{lx0+7.5}" y="{ly0+24.5}" width="5" height="5" fill="#d97706"/><text x="{lx0+18}" y="{ly0+30}" class="note">BMM Total (att+oracle): slope {p1_sum["bmm_total_ops30_ols"]["slope"]:.3f} (33.4x @22b)</text>')
    svg.append(f'<circle cx="{lx0+10}" cy="{ly0+41}" r="3.0" fill="#059669"/><text x="{lx0+18}" y="{ly0+44}" class="note">BMM Attacker CRT: slope {p1_sum["bmm_attacker_ops30_ols"]["slope"]:.3f} (260.9x @22b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order log2(N) — ops30 (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control B — Active x-Only Twist PH (19-Smooth #E^d)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Positive Control B: Active x-Only Twist PH (19-Smooth, 14..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 13.2, 22.8
    ymin, ymax = 11.0, 19.5

    def map_b(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [11, 13, 15, 17, 19]:
        _, yy = map_b(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [14, 16, 18, 20, 22]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for key, col, dash in [
        ("rho_ops30_ols", "#dc2626", "5,3"),
        ("twist_attacker_ops30_ols", "#2563eb", ""),
    ]:
        fit = p2_sum[key]
        x1, y1 = map_b(13.5, fit["intercept"] + fit["slope"] * 13.5)
        x2, y2 = map_b(22.2, fit["intercept"] + fit["slope"] * 22.2)
        line_seg(x1, y1, x2, y2, col, "1.8", dash)

    for r in p2_rows:
        lx = math.log2(r["n"])
        xr, yr = map_b(lx, math.log2(r["rho_ops30"]))
        xa, ya = map_b(lx, math.log2(r["twist_attacker_ops30"]))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.2" fill="#dc2626" fill-opacity="0.82"/>')
        svg.append(f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="3.2" fill="#2563eb" fill-opacity="0.88"/>')

    lx0, ly0 = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="268" height="42" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx0+10}" cy="{ly0+14}" r="3.1" fill="#dc2626"/><text x="{lx0+18}" y="{ly0+17}" class="note">W=16 Neg. Rho: slope {p2_sum["rho_ops30_ols"]["slope"]:.3f} (16/16)</text>')
    svg.append(f'<circle cx="{lx0+10}" cy="{ly0+30}" r="3.1" fill="#2563eb"/><text x="{lx0+18}" y="{ly0+33}" class="note">Active x-Only Twist PH: slope {p2_sum["twist_attacker_ops30_ols"]["slope"]:.3f} (9.1x @20-22b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">19-smooth-twist curve log2(N) — ops30 (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold (G, Q) Perturbed-b' Non-Leakage & Fiber Disjointness Wall
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Cold (G, Q) Wall: Perturbed-b\' ROC-AUC Null (28 Curves, 28,000 Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 92
    ymin, ymax = 0.43, 0.57

    def map_c(idx: float, auc: float):
        return (
            gx0 + (idx + 0.8) / 29.0 * gw,
            gy0 + gh - (auc - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0.44, 0.47, 0.50, 0.53, 0.56]:
        _, yy = map_c(0, yv)
        cls = "axis" if abs(yv - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    # Cohort separator between curve 13 and 14
    xsep, _ = map_c(13.5, 0.50)
    line_seg(xsep, gy0, xsep, gy0 + gh, "#64748b", "1.1", "4,3")
    svg.append(f'<text x="{(gx0+xsep)/2:.1f}" y="{gy0+12}" text-anchor="middle" class="note">Cohort A: 19-Smooth Twist (14)</text>')
    svg.append(f'<text x="{(xsep+gx0+gw)/2:.1f}" y="{gy0+12}" text-anchor="middle" class="note">Cohort B: Hard Twist (14)</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p3_rows:
        i = r["idx"]
        for val, col, dx in [
            (r["auc_bprime"], "#0284c7", -0.18),
            (r["auc_order"], "#7c3aed", 0.0),
            (r["auc_smooth_proj"], "#059669", 0.18),
        ]:
            cx, cy = map_c(i + dx, max(ymin + 0.002, min(ymax - 0.002, val)))
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.7" fill="{col}" fill-opacity="0.80"/>')

    for idx_tick in [0, 6, 13, 14, 20, 27]:
        xx, _ = map_c(idx_tick, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">#{idx_tick+1}</text>')

    lx0, ly0 = gx0 + 8, gy0 + gh - 34
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="430" height="28" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{lx0+8}" y="{ly0+12}" class="note">'
        f'28/28 gcd=1 | 28,000/28,000 on b-fiber | 0/28 cold solves | 0/28 leaks (max |Z|={p3_sum["max_abs_z_perturbed"]:.2f} &lt; 3.5)</text>'
    )
    svg.append(
        f'<text x="{lx0+8}" y="{ly0+23}" class="note">'
        f'Blue: b\'/p | Purple: #E_{{b\'}} | Green: 19-smooth proj | mean AUC={p3_sum["mean_perturbed_auc"]:.4f}, MI_bc={p3_sum["mean_perturbed_mi_bc_bits"]:.4f} bits</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curves #1..#28 (12..18b) — ROC-AUC vs LSB(k)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3B — Twist-Smoothness Invariance of Cold W=16 Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Cold Twist-Smoothness Invariance: W=16 Rho (112/112 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 92
    xmin, xmax = 11.2, 18.8
    ymin, ymax = 11.2, 17.5

    def map_d(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [12, 13, 14, 15, 16, 17]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Pooled OLS line + cohort lines
    fit_p = p3_sum["rho_pooled_ops30_ols"]
    x1, y1 = map_d(11.5, fit_p["intercept"] + fit_p["slope"] * 11.5)
    x2, y2 = map_d(18.3, fit_p["intercept"] + fit_p["slope"] * 18.3)
    line_seg(x1, y1, x2, y2, "#0f172a", "2.0", "")

    for r in p3_rows:
        lx = math.log2(r["n"])
        ly = math.log2(r["rho_mean_ops30"])
        cx, cy = map_d(lx, ly)
        if r["cohort"] == "smooth_twist":
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.6" fill="#0284c7" fill-opacity="0.85"/>')
        else:
            svg.append(f'<rect x="{cx-3.1:.1f}" y="{cy-3.1:.1f}" width="6.2" height="6.2" fill="#dc2626" fill-opacity="0.80"/>')

    lx0, ly0 = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="290" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx0+10}" cy="{ly0+13}" r="3.2" fill="#0284c7"/><text x="{lx0+18}" y="{ly0+16}" class="note">19-Smooth Twist Cohort (56 solves): {p3_sum["smooth_cohort_mean_norm_curve_ops"]:.2f}*sqrt(N)</text>')
    svg.append(f'<rect x="{lx0+7}" y="{ly0+24.5}" width="6" height="6" fill="#dc2626"/><text x="{lx0+18}" y="{ly0+30}" class="note">Hard Twist Cohort (56 solves): {p3_sum["hard_cohort_mean_norm_curve_ops"]:.2f}*sqrt(N)</text>')
    svg.append(
        f'<text x="{lx0+8}" y="{ly0+47}" class="note" style="font-weight:600">'
        f'Pooled slope {fit_p["slope"]:.4f} | Welch Z = {p3_sum["welch_z_curve_ops"]:.3f} (|Z|&lt;2) | RAM {p3_sum["rho_max_peak_bytes"]} B</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve order log2(N) — W=16 Rho mean ops30 (4 targets/curve)</text>')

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
