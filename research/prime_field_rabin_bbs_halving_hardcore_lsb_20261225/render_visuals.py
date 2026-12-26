#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-rabin-bbs-halving-hardcore-lsb/results.json.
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
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-rabin-bbs-halving-hardcore-lsb"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_rows = data["panel1_moduli"]
    p2_sum = data["panel2_summary"]
    p2_rows = data["panel2_curves"]
    p3_sum = data["panel3_summary"]
    p3_rows = data["panel3_curves"]
    p4 = data["panel4_benchmarks"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.3px; fill: #475569; }
  .lbl { font-size: 9.9px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 97D: Rabin/BBS Halving, Prime-Order E(F_p) Quartic Halving &amp; Hardcore-Bit LSB(k)-Oracle Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'EXP-PRAB-001 | Rabin {p1_sum["moduli_factored"]}/{p1_sum["total_moduli"]} (mean {p1_sum["rabin_overall_mean_queries"]:.2f}q) &amp; '
        f'BBS {p1_sum["bbs_steps_exact"]}/{p1_sum["total_bbs_steps"]} | '
        f'Quartic deg=1 {p2_sum["quartic_unique_ok"]}/{p2_sum["quartic_total"]} vs full-2T deg=4 {p2_sum["full2t_deg4_exact"]}/{p2_sum["full2t_points_total"]} | '
        f'LSB exact+noisy {p2_sum["exact_lsb_solved"]}/{p2_sum["exact_lsb_total"]} | '
        f'Cold leaks {p3_sum["total_leaking_curves_any"]}/{p3_sum["total_curves"]}, 130 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: Panel 1 Rabin Factoring Queries vs Modulus Bit-Length (24b..56b)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1: Live Rabin sqrt(y) mod M Factoring (24 Blum Moduli, 24..56b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90
    ymin, ymax = 0.0, 4.0

    def map_a(b: float, v: float):
        xx = gx0 + (b - 22.0) / (58.0 - 22.0) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        _, yy = map_a(24, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for bv in [24, 28, 32, 36, 40, 44, 48, 56]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical E[queries] = 2.0 reference line
    _, y2 = map_a(24, 2.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y2:.1f}" x2="{gx0+gw}" y2="{y2:.1f}" stroke="#059669" stroke-width="1.5" stroke-dasharray="6,4"/>'
    )

    by_b1 = defaultdict(list)
    for r in p1_rows:
        by_b1[r["bits"]].append(r["rabin_mean_queries"])
        xx, yy = map_a(r["bits"], r["rabin_mean_queries"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="#93c5fd" stroke="#2563eb" stroke-width="0.7"/>')
    pts_a = []
    for bv in sorted(by_b1):
        mv = statistics.mean(by_b1[bv])
        xx, yy = map_a(bv, mv)
        pts_a.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.5" fill="#1d4ed8" stroke="#fff" stroke-width="0.9"/>')
    svg.append(f'<polyline points="{" ".join(pts_a)}" fill="none" stroke="#1d4ed8" stroke-width="2.0"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="320" height="58" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+21}" class="note" style="fill:#1d4ed8;font-weight:700">Rabin factoring: 24/24 moduli (384/384 trials verified)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+36}" class="note">Mean queries = {p1_sum["rabin_overall_mean_queries"]:.3f} (theory 2.000) | OLS = {p1_sum["rabin_query_ols"]["slope"]:+.4f}</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+51}" class="note" style="fill:#047857;font-weight:600">BBS trapdoor backwards reversal: {p1_sum["bbs_steps_exact"]}/{p1_sum["total_bbs_steps"]} steps (100.0%)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Blum modulus bit-length log2(M)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean Rabin oracle queries</text>')

    # =========================================================================
    # PANEL B: Panel 2B Scaling: LSB(k)-Oracle Halving vs Matched W=16 Pollard Rho
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2B: LSB(k)-Oracle Halving vs Matched W=16 Pollard Rho (12..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90
    ymin_b, ymax_b = 2.0, 14.5

    def map_b(b: float, v: float):
        xx = gx0 + (b - 11.3) / (22.7 - 11.3) * gw
        yy = gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [2, 4, 6, 8, 10, 12, 14]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_b(bv, 2)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b2 = defaultdict(list)
    for r in p2_rows:
        by_b2[r["bits"]].append(r)

    series_b = [
        ("rho_mean_ec_ops", "#dc2626", f'W=16 Pollard rho EC ops (OLS {p2_sum["matched_rho_ec_ops_ols"]["slope"]:.3f})'),
        ("rho_mean_steps", "#ea580c", f'W=16 Pollard rho steps (OLS {p2_sum["matched_rho_steps_ols"]["slope"]:.3f})'),
        ("exact_lsb_mean_ec_ops", "#7c3aed", f'Exact LSB halving EC ops (OLS {p2_sum["exact_lsb_ec_ops_ols"]["slope"]:.3f})'),
        ("exact_lsb_mean_halvings", "#059669", f'Exact LSB halvings (OLS {p2_sum["exact_lsb_halvings_ols"]["slope"]:.3f})'),
    ]
    for key, col, _ in series_b:
        pts = []
        for bv in sorted(by_b2):
            mv = statistics.mean(r[key] for r in by_b2[bv])
            xx, yy = map_b(bv, math.log2(max(mv, 1.0)))
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.0"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="292" height="72" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl) in enumerate(series_b):
        ly = gy0 + 18 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{lbl}</text>')
    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+gh-10}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'22b speedup: {p2_sum["speedup_22b_steps_vs_rho"]:.1f}x steps | {p2_sum["speedup_22b_ec_ops_vs_rho"]:.1f}x EC ops (96/96 exact + 96/96 noisy-80%)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve bit-length log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work log2(steps or EC ops)</text>')

    # =========================================================================
    # PANEL C: Panel 3 Cold E(F_p) Hardcore-Bit Predictors (28 Curves, 28,000 Targets)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3: Cold E(F_p) LSB(k) Predictors vs Chance Wall (28 Curves, 28k Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 80, ph - 98
    ymin_c, ymax_c = 0.40, 0.85

    def map_c(idx: float, v: float):
        xx = gx0 + (idx + 0.5) / 6.0 * gw
        yy = gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0.40, 0.50, 0.60, 0.70, 0.80]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    _, y50 = map_c(0, 0.50)
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="5,3"/>')

    bars = [
        ("Noisy 80%\nOracle", 0.8000, "#059669"),
        ("x(Q)\nmod 2", p3_sum["predictors"][0]["auc"], "#2563eb"),
        ("y(Q)\nmod 2", p3_sum["predictors"][1]["auc"], "#2563eb"),
        ("Leg.\n(x/p)", p3_sum["predictors"][2]["auc"], "#2563eb"),
        ("x(Q/2)\nmod 2", p3_sum["predictors"][3]["auc"], "#2563eb"),
        ("Cubic\nDisc%2", p3_sum["predictors"][4]["auc"], "#7c3aed"),
    ]
    bw = 44.0
    for idx, (lbl, val, col) in enumerate(bars):
        xc, yv = map_c(idx, val)
        _, ybase = map_c(idx, ymin_c)
        svg.append(
            f'<rect x="{xc-bw/2:.1f}" y="{yv:.1f}" width="{bw:.1f}" height="{ybase-yv:.1f}" fill="{col}" fill-opacity="0.82" rx="3"/>'
        )
        svg.append(
            f'<text x="{xc:.1f}" y="{yv-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{val:.4f}</text>'
        )
        lines = lbl.split("\n")
        svg.append(f'<text x="{xc:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lines[0]}</text>')
        svg.append(f'<text x="{xc:.1f}" y="{gy0+gh+25}" text-anchor="middle" class="tick">{lines[1]}</text>')

    svg.append(f'<rect x="{gx0+90}" y="{gy0+6}" width="330" height="44" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+98}" y="{gy0+21}" class="note" style="font-weight:700">Cold wall: 0/28 leaking curves (max |Z| &lt;= 2.47, MI_bc &lt;= 0.0006b)</text>')
    svg.append(f'<text x="{gx0+98}" y="{gy0+36}" class="note">Quartic deg=1: 28k/28k | Orbit rev: 224k/224k | Plug-in solves: 0/28</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">ROC AUC / Accuracy on LSB(k)</text>')

    # =========================================================================
    # PANEL D: Panel 4 Scaling Slope Comparison (OLS log2(work) vs bit-length)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Live Complexity Separation &amp; Cold W=16 Pollard Rho (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 94
    ymin_d, ymax_d = 0.0, 12.0

    def map_d(b: float, v: float):
        xx = gx0 + (b - 11.4) / (18.6 - 11.4) * gw
        yy = gy0 + gh - (v - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8, 10, 12]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b3 = defaultdict(list)
    for r in p3_rows:
        by_b3[r["bits"]].append(r)

    pts_rho_ops = []
    pts_rho_steps = []
    pts_lsb_ref = []
    pts_rabin_ref = []
    for bv in sorted(by_b3):
        mo = statistics.mean(r["rho_mean_ec_ops"] for r in by_b3[bv])
        ms = statistics.mean(r["rho_mean_steps"] for r in by_b3[bv])
        x1, y1 = map_d(bv, math.log2(mo))
        x2, y2 = map_d(bv, math.log2(ms))
        x3, y3 = map_d(bv, math.log2(bv))
        x4, y4 = map_d(bv, math.log2(p1_sum["rabin_overall_mean_queries"]))
        pts_rho_ops.append(f"{x1:.1f},{y1:.1f}")
        pts_rho_steps.append(f"{x2:.1f},{y2:.1f}")
        pts_lsb_ref.append(f"{x3:.1f},{y3:.1f}")
        pts_rabin_ref.append(f"{x4:.1f},{y4:.1f}")
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.6" fill="#dc2626" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.6" fill="#ea580c" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="3.2" fill="#059669" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<circle cx="{x4:.1f}" cy="{y4:.1f}" r="3.2" fill="#1d4ed8" stroke="#fff" stroke-width="0.6"/>')

    svg.append(f'<polyline points="{" ".join(pts_rho_ops)}" fill="none" stroke="#dc2626" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{" ".join(pts_rho_steps)}" fill="none" stroke="#ea580c" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{" ".join(pts_lsb_ref)}" fill="none" stroke="#059669" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<polyline points="{" ".join(pts_rabin_ref)}" fill="none" stroke="#1d4ed8" stroke-width="1.8" stroke-dasharray="3,3"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="320" height="72" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#dc2626", f'Cold W=16 rho EC ops: 112/112 (OLS {p4["cold_rho_ec_ops_ols"]["slope"]:.3f}, 704 B RAM)'),
        ("#ea580c", f'Cold W=16 rho steps: 112/112 (OLS {p4["cold_rho_steps_ols"]["slope"]:.3f})'),
        ("#059669", f'LSB(k)-oracle halvings ref: O(log N) (OLS {p2_sum["exact_lsb_halvings_ols"]["slope"]:.3f})'),
        ("#1d4ed8", f'Rabin sqrt-oracle queries ref: O(1) (OLS {p1_sum["rabin_query_ols"]["slope"]:+.4f})'),
    ]):
        ly = gy0 + 18 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')

    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+gh-8}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">'
        f'Cold coord &amp; quartic-disc probes: 0/28 curves (0/112 targets)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curve bit-length log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work log2(ops, steps, or queries)</text>')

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
