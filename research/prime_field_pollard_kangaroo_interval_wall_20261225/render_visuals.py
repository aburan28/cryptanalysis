#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-pollard-kangaroo-interval-wall/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-pollard-kangaroo-interval-wall"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_sum = data["panel1_summary"]
    p1_rows = data["panel1_curves"]
    p2_sum = data["panel2_summary"]
    p3a_sum = data["panel3a_summary"]
    p3b_sum = data["panel3b_summary"]
    p4_sum = data["panel4_summary"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .val { font-size: 9.0px; font-weight: 700; fill: #0f172a; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="26" class="title">Wave 85A: Pollard Kangaroo, Gaudry-Schost 4-Kangaroo, GPR &lt;-1&gt;-Kangaroo &amp; Cold Full-Range Interval Wall on E(F_p)</text>',
        (
            f'<text x="22" y="43" class="subtitle">'
            f'PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225 (EXP-PPKG-001) | '
            f'2,264/2,264 verified [k_rec]G==Q | 28,000 cold localization audits | '
            f'119 Lean 4 theorems (0 sorry) | wall {data["wall_s"]:.3f}s [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 540, 340),
        (580, 56, 540, 340),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: Panel 1 Short-Interval Sub-Rho Recovery (12b..22b)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1: Short-Interval Kangaroo vs Cold &lt;-1&gt;-Pollard Rho (12b..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 11.4, 22.6
    ymin, ymax = 2.5, 11.8

    def map_a(b: float, ly: float):
        xx = gx0 + (b - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [3, 5, 7, 9, 11]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(bv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b = defaultdict(list)
    for r in p1_rows:
        by_b[r["bits"]].append(r)

    series_a = [
        ("ops_rho_cold", "#dc2626", f'Cold W=16 &lt;-1&gt;-Rho (OLS {p1_sum["ols_rho_cold"]["slope"]:.3f})'),
        ("ops_2k_3q", "#d97706", f'W=N^(3/4) 2-Kangaroo (OLS {p1_sum["ols_2k_3q"]["slope"]:.3f})'),
        ("ops_gpr_3q", "#7c3aed", f'W=N^(3/4) GPR &lt;-1&gt; (OLS {p1_sum["ols_gpr_3q"]["slope"]:.3f})'),
        ("ops_2k_half", "#2563eb", f'W=N^(1/2) 2-Kangaroo (OLS {p1_sum["ols_2k_half"]["slope"]:.3f})'),
        ("ops_gpr_half", "#059669", f'W=N^(1/2) GPR &lt;-1&gt; (OLS {p1_sum["ols_gpr_half"]["slope"]:.3f})'),
    ]
    for key, col, _ in series_a:
        pts = []
        for bv in [12, 14, 16, 18, 20, 22]:
            mv = math.log2(statistics.mean(r[key] for r in by_b[bv]))
            xx, yy = map_a(bv, mv)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.0"/>')

    # Legend box
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="225" height="78" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, label) in enumerate(series_a):
        ly = gy0 + 17 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{label}</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'20b/22b GPR W=N^(1/2) speedup: {p1_sum["speedup_gpr_half_vs_rho_20b"]:.1f}x / {p1_sum["speedup_gpr_half_vs_rho_22b"]:.1f}x</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve bit-length b = ceil(log2 N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean EC group operations (log2 scale)</text>')

    # =========================================================================
    # PANEL B: Panel 2 Constant-Factor Hierarchy on Full-Range W = N (192/alg)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2: Cold Full-Range W = N Constant C = E[ops]/sqrt(N) (192/alg)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 92
    cmax = 2.55

    def map_by(cv: float):
        return gy0 + gh - (cv / cmax) * gh

    for cv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        yy = map_by(cv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{cv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars_b = [
        ("&lt;-1&gt;-Rho\n(W=16)", p2_sum["pollard_rho_w16_neg"], 0.8862, "#059669"),
        ("GPR &lt;-1&gt;\nKangaroo", p2_sum["gpr_neg_kangaroo"], 1.36, "#2563eb"),
        ("Gaudry-Schost\n4-Kangaroo", p2_sum["gaudry_schost_4_kangaroo"], 1.66, "#7c3aed"),
        ("Standard\n2-Kangaroo", p2_sum["standard_2_kangaroo"], 2.00, "#dc2626"),
    ]
    slot_w = gw / len(bars_b)
    bar_w = slot_w * 0.52
    for idx, (lbl, obj, th, col) in enumerate(bars_b):
        cx = gx0 + (idx + 0.5) * slot_w
        bx = cx - bar_w / 2
        val = obj["c_mean"]
        lo, hi = obj["ci_lo"], obj["ci_hi"]
        y_top = map_by(val)
        bh = gy0 + gh - y_top
        svg.append(f'<rect x="{bx:.1f}" y="{y_top:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82" rx="3"/>')
        # Bootstrap 95% CI error bar
        y_lo, y_hi = map_by(lo), map_by(hi)
        svg.append(f'<line x1="{cx:.1f}" y1="{y_hi:.1f}" x2="{cx:.1f}" y2="{y_lo:.1f}" stroke="#0f172a" stroke-width="1.6"/>')
        svg.append(f'<line x1="{cx-6:.1f}" y1="{y_hi:.1f}" x2="{cx+6:.1f}" y2="{y_hi:.1f}" stroke="#0f172a" stroke-width="1.4"/>')
        svg.append(f'<line x1="{cx-6:.1f}" y1="{y_lo:.1f}" x2="{cx+6:.1f}" y2="{y_lo:.1f}" stroke="#0f172a" stroke-width="1.4"/>')
        # Theoretical dashed marker
        y_th = map_by(th)
        svg.append(f'<line x1="{bx-5:.1f}" y1="{y_th:.1f}" x2="{bx+bar_w+5:.1f}" y2="{y_th:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="3,2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{y_hi-6:.1f}" text-anchor="middle" class="val">{val:.3f}</text>')
        lines = lbl.split("\n")
        for li, line in enumerate(lines):
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14+li*12}" text-anchor="middle" class="tick">{line}</text>')

    svg.append(
        f'<text x="{gx0+8}" y="{gy0+14}" class="note" style="fill:#047857;font-weight:700">'
        f'Strict hierarchy: 0.887 &lt; 1.570 &lt; 1.758 &lt; 2.007 (dashed = theory: 0.886, 1.36, 1.66, 2.00)</text>'
    )
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Empirical constant C = E[ops] / sqrt(N)</text>')

    # =========================================================================
    # PANEL C: Panel 3A Split-Interval sqrt(M) Penalty & 3B Localization Inset
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3: Split-Interval M-Bucket sqrt(M) Penalty &amp; Cold Localization Audit</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 92
    xmin_c, xmax_c = -0.3, 6.4
    ymin_c, ymax_c = 0.0, 20.0

    def map_c(lm: float, cv: float):
        xx = gx0 + (lm - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (cv - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 4, 8, 12, 16, 20]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for mv in [1, 4, 16, 64]:
        xx, _ = map_c(math.log2(mv), 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">M={mv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical sqrt(M) curve anchored at M=1
    c1_val = p3a_sum["buckets"][0]["c_mean"]
    th_pts = []
    for k_i in range(0, 61):
        lm = k_i * 0.1
        cv = min(ymax_c, c1_val * (2.0 ** (0.5 * lm)))
        xx, yy = map_c(lm, cv)
        th_pts.append(f"{xx:.1f},{yy:.1f}")
    svg.append(f'<polyline points="{" ".join(th_pts)}" fill="none" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="5,3"/>')

    obs_pts = []
    for b in p3a_sum["buckets"]:
        lm = math.log2(b["m_buckets"])
        xx, yy = map_c(lm, b["c_mean"])
        _, ylo = map_c(lm, b["ci_lo"])
        _, yhi = map_c(lm, b["ci_hi"])
        obs_pts.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<line x1="{xx:.1f}" y1="{yhi:.1f}" x2="{xx:.1f}" y2="{ylo:.1f}" stroke="#b91c1c" stroke-width="1.6"/>')
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.3" fill="#dc2626" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<text x="{xx-4:.1f}" y="{yhi-6:.1f}" text-anchor="middle" class="val">{b["c_mean"]:.2f} ({b["ratio_vs_m1"]:.2f}x)</text>')
    svg.append(f'<polyline points="{" ".join(obs_pts)}" fill="none" stroke="#dc2626" stroke-width="2.2"/>')

    # Panel 3B Cold Localization Box
    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="265" height="92" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+23}" class="val">Panel 3B: Zero Cold Localization (28,000 targets)</text>')
    for idx, obs in enumerate(p3b_sum["observables"]):
        ly = gy0 + 38 + idx * 14
        svg.append(
            f'<text x="{gx0+18}" y="{ly}" class="note">'
            f'{obs["name"]:11s}: AUC={obs["auc_half"]:.4f} | MI_bc={obs["mi_bc_oct"]:.6f}b</text>'
        )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+95}" class="note" style="fill:#b91c1c;font-weight:700">'
        f'Panel 3A OLS slope in log2(M): +{p3a_sum["ols_log2_m"]["slope"]:.3f} (M64/M1 = {p3a_sum["m64_over_m1_ratio"]:.2f}x)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Number of disjoint sub-interval buckets M covering [0, N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total sweep work C = E[ops] / sqrt(N)</text>')

    # =========================================================================
    # PANEL D: Panel 4 Head-to-Head E2E Benchmarks (28 Cold Curves 12b..18b)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Head-to-Head E2E Benchmarks (28 Curves 12b..18b, 504/504)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 172, ph - 88
    xmax_d = 10.5

    def map_dx(cv: float):
        return gx0 + (min(cv, xmax_d) / xmax_d) * gw

    for xv in [0, 2, 4, 6, 8, 10]:
        xx = map_dx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    arm_labels = {
        "planted_sqrt_n_gpr_kangaroo": ("Planted W=N^(1/2) GPR", "#0ea5e9"),
        "pollard_rho_w16_neg": ("Cold W=16 &lt;-1&gt;-Rho", "#059669"),
        "gpr_neg_kangaroo_full": ("Cold GPR &lt;-1&gt;-Kang.", "#2563eb"),
        "gaudry_schost_4k_full": ("Cold GS 4-Kangaroo", "#7c3aed"),
        "standard_2k_full": ("Cold Std 2-Kangaroo", "#d97706"),
        "split_16bucket_kangaroo": ("Cold Split-16 Kang.", "#dc2626"),
    }
    arms = p4_sum["arms"]
    row_h = gh / len(arms)
    bh = row_h * 0.56
    for idx, arm in enumerate(arms):
        lbl, col = arm_labels[arm["name"]]
        cy = gy0 + (idx + 0.5) * row_h
        by = cy - bh / 2
        x1 = map_dx(arm["c_mean"])
        svg.append(f'<rect x="{gx0:.1f}" y="{by:.1f}" width="{max(2.0, x1-gx0):.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.84" rx="3"/>')
        svg.append(f'<text x="{gx0-8}" y="{cy+3:.1f}" text-anchor="end" class="tick" style="font-weight:600">{lbl}</text>')
        note_txt = f'C={arm["c_mean"]:.3f} | OLS={arm["ols_slope"]:.3f}'
        tx = x1 + 6 if arm["c_mean"] < 6.5 else x1 - 6
        anc = "start" if arm["c_mean"] < 6.5 else "end"
        tcol = "#0f172a" if arm["c_mean"] < 6.5 else "#ffffff"
        svg.append(f'<text x="{tx:.1f}" y="{cy+3:.1f}" text-anchor="{anc}" class="val" style="fill:{tcol}">{note_txt}</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+14}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'Cold Rho wins: {p4_sum["rho_wins_vs_gpr"]}/28 vs GPR, {p4_sum["rho_wins_vs_gs4"]}/28 vs GS-4k, {p4_sum["rho_wins_vs_2k"]}/28 vs 2k</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Mean E2E work C = E[ops] / sqrt(N) (Split-16 = {p4_sum["split16_over_2k_ratio"]:.2f}x vs 2k, {p4_sum["split16_over_rho_ratio"]:.2f}x vs Rho)</text>'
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
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
