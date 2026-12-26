#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-real-infrastructure-cf/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-real-infrastructure-cf" / "results.json").read_text()
    )

    p1_rows = data["panel1_curves"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    g3_rows = data["panel2_g3_curves"]
    e2e_rows = data["panel2_e2e_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 10px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.5px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.2px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 56A: Real-Quadratic Quartic CF Infrastructure (Y^2 = D_4(X)) vs g=3 Control &amp; Pollard Rho</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-REAL-INFRASTRUCTURE-CF-20261225 | 24 curves (10..18b), 12/12 exact R_CF=N, {p1_sum["total_reduced_ideals_g1"]} g=1 ideals (0 splits) vs '
        f'g=3 {p2_sum["g3_overall_split_rate"]*100:.2f}% splits, {p2_sum["e2e_total_verified"]}/{p2_sum["e2e_total_solves"]} E2E solves, 67 Lean 4 theorems [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Exact Regulator Rigidity R_CF vs Prime Order N (10..14b Exhaustive)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Exact CF Regulator R_CF vs Prime Order N (12 Exhaustive 10..14b Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 82, ph - 92
    lmin, lmax = 9.0, 14.5

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - lmin) / (lmax - lmin) * gw
        yy = gy0 + gh - (ly - lmin) / (lmax - lmin) * gh
        return xx, yy

    for v in [9, 10, 11, 12, 13, 14]:
        xx, yy = map_a(v, v)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{v}</text>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">2^{v}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Diagonal R_CF == N
    x0, y0 = map_a(lmin, lmin)
    x1, y1 = map_a(lmax, lmax)
    svg.append(
        f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#2563eb" stroke-width="1.6" stroke-dasharray="6,4"/>'
    )
    for r in p1_rows:
        if r["exact_regulator"] is not None:
            lx = math.log2(r["order"])
            ly = math.log2(r["exact_regulator"])
            xx, yy = map_a(lx, ly)
            col = "#059669" if r["family"] == "j0" else "#d97706"
            svg.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.4" fill="{col}" stroke="#ffffff" stroke-width="0.9"/>'
            )

    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="250" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+24}" class="note" style="font-weight:700;fill:#1d4ed8">Exact Identity: R_CF == N (12/12, L = N - 1)</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+39}" class="note">15..18b bounded: 12/12 ord(D_inf) == N</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+54}" class="note">Birational checks: 12,000/12,000 (100.0%)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Curve Order N (log2 scale)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact CF Regulator R_CF</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Smooth Ideal Splitting Rate: g=1 E(F_p) (0.0%) vs g=3 Control (~1/6)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Multi-Factor Smooth Ideal Splitting: g=1 E(F_p) vs g=3 Hyperelliptic Control</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 92
    ymax_b = 20.0

    def map_by(pct: float) -> float:
        return gy0 + gh - (pct / ymax_b) * gh

    for yv in [0, 5, 10, 15, 20]:
        yy = map_by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical 1/6 = 16.67% line
    y_16 = map_by(100.0 / 6.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y_16:.1f}" x2="{gx0+gw}" y2="{y_16:.1f}" stroke="#059669" stroke-width="1.2" stroke-dasharray="6,4"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_16-5:.1f}" text-anchor="end" class="note" style="fill:#047857">Asymptotic g=3 theory: 1/6 = 16.67%</text>'
    )

    by_p = defaultdict(list)
    for r in g3_rows:
        by_p[r["p"]].append(r)

    bars = [("g=1 E(F_p)\n(24 curves)", 0.0, 0.0, "#dc2626")]
    for p in sorted(by_p):
        rows = by_p[p]
        obs = 100.0 * sum(r["complete_3_linear_splits"] for r in rows) / sum(r["cf_steps"] for r in rows)
        th = 100.0 * rows[0]["theoretical_split_rate"]
        bars.append((f"g=3 p={p}", obs, th, "#2563eb"))

    slot_w = gw / len(bars)
    bar_w = slot_w * 0.52
    for idx, (label, obs, th, col) in enumerate(bars):
        cx = gx0 + (idx + 0.5) * slot_w
        y_top = map_by(obs)
        bh = max(2.0, gy0 + gh - y_top) if obs > 0 else 2.5
        svg.append(
            f'<rect x="{cx - bar_w/2:.1f}" y="{gy0 + gh - bh:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>'
        )
        txt = "0.00% (0/117k)" if obs == 0 else f"{obs:.2f}%"
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0 + gh - bh - 5:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:{col}">{txt}</text>'
        )
        if th > 0:
            yt = map_by(th)
            svg.append(
                f'<line x1="{cx - bar_w/2 - 3:.1f}" y1="{yt:.1f}" x2="{cx + bar_w/2 + 3:.1f}" y2="{yt:.1f}" stroke="#0f172a" stroke-width="1.6"/>'
            )
        lbl_clean = label.replace("\n", " ")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{lbl_clean}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Function Field Genus &amp; Base Prime</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Complete Multi-Factor Split Rate (%)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Matched E2E Scaling (log2 ops30 vs log2 N) across 12..18b
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Matched E2E Cost Scaling: log2(ops30) vs log2(N) (384/384 Verified Solves)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 94
    xmin_c, xmax_c = 11.4, 18.2
    ymin_c, ymax_c = 11.8, 18.5

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [12, 13, 14, 15, 16, 17, 18]:
        _, yy = map_c(xmin_c, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by bits for clean trendlines + scatter points
    by_eb = defaultdict(list)
    for r in e2e_rows:
        by_eb[r["bits"]].append(r)

    arms = [
        ("infra_rho_mean_ops30", "#dc2626", f"C_4 infra Pollard rho (exp={p2_sum['infra_rho_ops30_ols_exp']:.3f})"),
        ("bsgs_mean_ops30", "#d97706", f"C_4 infra BSGS (exp={p2_sum['bsgs_ops30_ols_exp']:.3f}, O(sqrt N) mem)"),
        ("weier_rho_mean_ops30", "#059669", f"Weierstrass W=16 rho (exp={p2_sum['weier_rho_ops30_ols_exp']:.3f})"),
    ]
    for key, col, _lbl in arms:
        pts = []
        for b in sorted(by_eb):
            rows = by_eb[b]
            lx = sum(math.log2(r["order"]) for r in rows) / len(rows)
            ly = sum(math.log2(r[key]) for r in rows) / len(rows)
            pts.append(map_c(lx, ly))
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        svg.append(f'<polyline points="{pstr}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.7"/>')

    # Legend box
    svg.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="292" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_k, col, lbl) in enumerate(arms):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+18}" y1="{ly}" x2="{gx0+34}" y2="{ly}" stroke="{col}" stroke-width="2.3"/>')
        svg.append(f'<text x="{gx0+40}" y="{ly+3}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Curve Order N (log2 scale)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean Total Cost ops30 (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Per-Arm Cost Overhead Ratios vs Matched Weierstrass W=16 Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Infrastructure Overhead Ratios vs Matched Weierstrass W=16 Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 94
    ymax_d = 26.0

    def map_dy(val: float) -> float:
        return gy0 + gh - (val / ymax_d) * gh

    for yv in [0, 5, 10, 15, 20, 25]:
        yy = map_dy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Baseline 1.0x parity line
    y1x = map_dy(1.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y1x:.1f}" x2="{gx0+gw}" y2="{y1x:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="5,3"/>'
    )

    ratios = [
        ("BSGS\nops30", p2_sum["mean_bsgs_over_weier_ops30"], "#d97706"),
        ("BSGS 16-18b\nops30", p2_sum["mean_bsgs_over_weier_ops30_16_18b"], "#b45309"),
        ("Infra Step\nops30", p2_sum["mean_infra_step_ops30"] / p2_sum["mean_weier_step_ops30"], "#2563eb"),
        ("Infra Rho\nops30", p2_sum["mean_infra_rho_over_weier_ops30"], "#dc2626"),
        ("Infra Rho\nwall time", p2_sum["mean_infra_rho_over_weier_wall"], "#991b1b"),
        ("Infra Rho\nfmul", p2_sum["mean_infra_rho_over_weier_fmul"], "#7f1d1d"),
    ]
    sw = gw / len(ratios)
    bw = sw * 0.56
    for idx, (lbl, val, col) in enumerate(ratios):
        cx = gx0 + (idx + 0.5) * sw
        yt = map_dy(val)
        bh = gy0 + gh - yt
        svg.append(f'<rect x="{cx - bw/2:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(
            f'<text x="{cx:.1f}" y="{yt - 5:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:{col}">{val:.2f}x</text>'
        )
        parts = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{parts[0]}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{parts[1]}</text>')

    svg.append(
        f'<text x="{gx0+10}" y="{gy0+18}" class="note" style="fill:#047857;font-weight:600">Parity baseline = 1.00x (Weierstrass W=16 rho: {p2_sum["mean_weier_step_ops30"]:.1f} ops30/step)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Overhead Multiplier vs Weierstrass Rho</text>'
    )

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
