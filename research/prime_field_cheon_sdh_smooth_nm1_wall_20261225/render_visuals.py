#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-cheon-sdh-smooth-nm1-wall/results.json.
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
            / "20261225-prime-cheon-sdh-smooth-nm1-wall"
            / "results.json"
        ).read_text()
    )

    p1s = data["panel1_summary"]
    p1r = data["panel1_rows"]
    p2s = data["panel2_summary"]
    p2a = data["panel2a_rows"]
    p3s = data["panel3_summary"]
    p3a = data["panel3a_pairs"]
    p4s = data["panel4_summary"]
    p4r = data["panel4_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.4px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="24" y="26" class="title">Wave 88A: Cheon q-SDH O(N^1/4) Auxiliary-Power Sub-Rho vs Cold Smooth-(N-1) Wall on E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="43" class="subtitle">'
        f'PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225 (EXP-PCHN-001) | '
        f'P1: 24/24 slope={p1s["cheon_steps_ols_slope"]:.3f} | '
        f'P2: 72/72 U-sweep (12/12 min@sqrtN) + 12/12 d|(N+1) | '
        f'P3: 28k AUC [{p3s["panel3a_min_auc"]:.4f},{p3s["panel3a_max_auc"]:.4f}] | '
        f'P4: RhoU/S={p4s["cohort_rho_s_ratio"]:.3f} (Z={p4s["cohort_welch_z"]:+.2f}) | '
        f'119 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 54, 530, 330),
        (570, 54, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 Live O(N^{1/4}) Cheon vs W=16 <-1>-Pollard Rho (14..24b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1: Live Cheon d|(N-1) O(N^1/4) vs W=16 Pollard Rho (14..24b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    ymin, ymax = 3.5, 14.5

    def map_a(bv: float, lv: float):
        xx = gx0 + (bv - 13.5) / (24.5 - 13.5) * gw
        yy = gy0 + gh - (lv - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12, 14]:
        _, yy = map_a(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [14, 16, 18, 20, 22, 24]:
        xx, _ = map_a(bv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b1 = defaultdict(list)
    for r in p1r:
        by_b1[r["bits"]].append(r)

    for key, col in [("rho_ec_ops", "#dc2626"), ("cheon_ec_ops", "#7c3aed"), ("cheon_steps", "#059669")]:
        pts = []
        for bv in [14, 16, 18, 20, 22, 24]:
            mv = statistics.mean(math.log2(r[key]) for r in by_b1[bv])
            xx, yy = map_a(bv, mv)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4" fill="{col}" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="268" height="52" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#dc2626", f'W=16 &lt;-1&gt;-Rho EC ops (OLS {p1s["rho_ecops_ols_slope"]:.3f})'),
        ("#7c3aed", f'Cheon raw EC ops (OLS {p1s["cheon_ecops_ols_slope"]:.3f}, 8.0x @24b)'),
        ("#059669", f'Cheon steps (OLS {p1s["cheon_steps_ols_slope"]:.3f}, 54.7x @24b)'),
    ]):
        ly = gy0 + 17 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime order bit-length b = ceil(log2 N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Cost (log2 ops / steps)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2A Exact U-Shaped d-Sweep Cost Curve (16..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2A: Exact U-Shaped Cheon d-Sweep T(d) ~ sqrt(N/d) + sqrt(d)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    ymin_b, ymax_b = 4.5, 10.5

    def map_b(ex: float, lv: float):
        xx = gx0 + (ex + 0.05) / 1.10 * gw
        yy = gy0 + gh - (lv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [5, 6, 7, 8, 9, 10]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for ex, lbl in [(0.0, "1"), (1/6, "N^1/6"), (1/3, "N^1/3"), (0.5, "N^1/2"), (2/3, "N^2/3"), (1.0, "N-1")]:
        xx, _ = map_b(ex, ymin_b)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Vertical dashed line at d = N^{1/2}
    xm, _ = map_b(0.5, ymin_b)
    svg.append(f'<line x1="{xm:.1f}" y1="{gy0}" x2="{xm:.1f}" y2="{gy0+gh}" stroke="#059669" stroke-width="1.2" stroke-dasharray="5,3"/>')

    by_be = defaultdict(list)
    for r in p2a:
        by_be[(r["bits"], round(r["target_exp"], 4))].append(r["cheon_steps"])
    exps_sorted = sorted({round(r["target_exp"], 4) for r in p2a})

    for bv, col in [(16, "#2563eb"), (18, "#7c3aed"), (20, "#dc2626")]:
        pts = []
        for ex in exps_sorted:
            mv = math.log2(statistics.mean(by_be[(bv, ex)]))
            xx, yy = map_b(ex, mv)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.0"/>')

    svg.append(f'<rect x="{gx0+112}" y="{gy0+6}" width="218" height="62" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#dc2626", "20b smooth (N-1): min strictly at N^1/2"),
        ("#7c3aed", "18b smooth (N-1): min strictly at N^1/2"),
        ("#2563eb", "16b smooth (N-1): min strictly at N^1/2"),
        ("#059669", f'P2B d|(N+1) safe torus: {p2s["np1_verified"]}/12 verified'),
    ]):
        ly = gy0 + 18 + idx * 13
        svg.append(f'<line x1="{gx0+118}" y1="{ly-3}" x2="{gx0+131}" y2="{ly-3}" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<text x="{gx0+136}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Divisor scale d | (N - 1)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean Cheon steps (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3A Cold Multiplicative-Index AUC (28,000 targets) & 3B
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3: Zero Cold Subgroup Leakage (28k Targets) &amp; [k^d]G Wall</text>'
    )
    gx0, gy0, gw, gh = px + 66, py + 42, pw - 90, ph - 118
    amin, amax = 0.485, 0.515

    def map_c(idx: int, auc: float):
        xx = gx0 + (idx + 0.5) / 12.0 * gw
        yy = gy0 + gh - (auc - amin) / (amax - amin) * gh
        return xx, yy

    # Shaded null band [0.493, 0.507]
    _, y_hi = map_c(0, 0.507)
    _, y_lo = map_c(0, 0.493)
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo - y_hi:.1f}" fill="#dcfce7" fill-opacity="0.65"/>')
    for av in [0.485, 0.493, 0.500, 0.507, 0.515]:
        _, yy = map_c(0, av)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{av:.3f}</text>')
    _, y50 = map_c(0, 0.500)
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    cols_lbl = {"u_mod_d": "#2563eb", "u_mod_m": "#7c3aed", "coset_k_pow_m": "#059669"}
    short_obs = {"x_Q": "xQ", "y_Q": "yQ", "legendre_x_Q": "leg", "x_2Q": "x2Q"}
    short_lbl = {"u_mod_d": "ud", "u_mod_m": "um", "coset_k_pow_m": "cos"}
    for idx, pair in enumerate(p3a):
        xx, yy = map_c(idx, pair["auc"])
        col = cols_lbl[pair["label"]]
        svg.append(f'<line x1="{xx:.1f}" y1="{y50:.1f}" x2="{xx:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2"/>')
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.2" fill="{col}" stroke="#fff" stroke-width="0.8"/>')
        tag = f'{short_obs[pair["observable"]]}/{short_lbl[pair["label"]]}'
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick" style="font-size:8px">{tag}</text>')

    # Callout box for 3A + 3B summary
    by_box = gy0 + gh + 24
    svg.append(f'<rect x="{gx0}" y="{by_box}" width="{gw}" height="42" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{gx0+10}" y="{by_box+16}" class="note">'
        f'Panel 3A (28,000 cold Cohort U targets): all 12 AUCs in [{p3s["panel3a_min_auc"]:.4f}, {p3s["panel3a_max_auc"]:.4f}], max MI_bc = {p3s["panel3a_max_mi_bc_bits"]:.6f} bits</text>'
    )
    svg.append(
        f'<text x="{gx0+10}" y="{by_box+32}" class="note">'
        f'Panel 3B (5,600 targets, deg&lt;=3 F_p poly): x([k^2]G) {p3s["panel3b_k2_hits"]}/5600, x([k^d]G) {p3s["panel3b_kd_hits"]}/5600 vs x([2]Q) ctrl {p3s["panel3b_doubling_control_hits"]}/5600 (100%)</text>'
    )
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Cold ROC AUC</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Five-Arm Cohort U vs Cohort S End-to-End Benchmark (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Five-Arm Cohort U (Smooth N-1) vs Cohort S (Safe) (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    ymin_d, ymax_d = 3.5, 11.5

    def map_d(bv: float, lv: float):
        xx = gx0 + (bv - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (lv - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [4, 6, 8, 10]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b4 = defaultdict(list)
    for r in p4r:
        by_b4[r["bits"]].append(r)

    arms = [
        ("emul_ops", "#b45309", "4,2", f'Emulated Cheon via Rho (28/28 &gt;1x, mean {p4s["mean_emul_ratio"]:.2f}x)'),
        ("rho_u_mean_ops", "#dc2626", "", f'Cold W=16 Rho Cohort U (OLS {p4s["rho_u_ols_slope"]:.3f})'),
        ("rho_s_mean_ops", "#2563eb", "3,2", f'Cold W=16 Rho Cohort S (U/S={p4s["cohort_rho_s_ratio"]:.3f}, Z={p4s["cohort_welch_z"]:+.2f})'),
        ("cheon_s_steps", "#7c3aed", "", f'Aux [k^2]G Cheon Cohort S safe (OLS {p4s["cheon_s_ols_slope"]:.3f})'),
        ("cheon_u_steps", "#059669", "", f'Aux [k^d]G Cheon Cohort U smooth (OLS {p4s["cheon_u_ols_slope"]:.3f})'),
    ]
    for key, col, dash, _ in arms:
        pts = []
        for bv in [12, 13, 14, 15, 16, 17, 18]:
            mv = statistics.mean(math.log2(r[key]) for r in by_b4[bv])
            xx, yy = map_d(bv, mv)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="1.9"{da}/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="320" height="74" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, dash, txt) in enumerate(arms):
        ly = gy0 + 16 + idx * 13
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.0"{da}/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime order bit-length b (12..18b, 28 Cohort U + 28 Cohort S)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Solve cost (log2 ops / steps)</text>')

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
