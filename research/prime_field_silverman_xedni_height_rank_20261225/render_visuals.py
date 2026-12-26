#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-silverman-xedni-height-rank/results.json.
"""
import json
import math
import statistics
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
        (repo_root / "benchmarks" / "20261225-prime-silverman-xedni-height-rank" / "results.json").read_text()
    )

    p1_sum = data["panel1_summary"]
    p2_cal = data["panel2_mestre_calibration"]
    p2_ref = data["panel2_summary"]["lmfdb_b200_reference"]
    p3_sum = data["panel3_summary"]
    p4_sum = data["panel4_summary"]
    cold_rows = data["panel3_and_4_cold_rows"]
    planted_rows = data["panel1_planted_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 89D: Silverman Xedni Calculus JKSSST Height Blowup, Rank-r Independence Wall &amp; Mestre-Nagao Audit</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225 | P1: 280/280 exact lifts, 28/28 planted 37a1 O(1) | '
        f'P2: 3/3 Mestre-Nagao monotonic | P3: 0/336,000 cold rels | P4: 112/112 W=16 rho | P5: 133 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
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
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: JKSSST Coefficient & Discriminant Height Explosion (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. JKSSST Height Explosion: log2|Delta| &amp; log2(max|a_i|) vs log2(p)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 11.4, 18.4
    ymin, ymax = 0.0, 620.0

    def map_a(x: float, y: float):
        xx = gx0 + (x - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (y - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 100, 200, 300, 400, 500, 600]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}b</text>')
    for xv in range(12, 19):
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS lines for r4 delta, r4 coeff, r5 LLL coeff, planted 37a1 delta
    d_ols = p3_sum["r4_delta_log2_ols_vs_log2p"]
    c_ols = p3_sum["r4_coeff_log2_ols_vs_log2p"]
    l_ols = p3_sum["r5_lll_coeff_log2_ols_vs_log2p"]
    poly_path([map_a(11.6, d_ols["intercept"] + d_ols["slope"] * 11.6),
               map_a(18.1, d_ols["intercept"] + d_ols["slope"] * 18.1)], "#dc2626", "1.9")
    poly_path([map_a(11.6, c_ols["intercept"] + c_ols["slope"] * 11.6),
               map_a(18.1, c_ols["intercept"] + c_ols["slope"] * 18.1)], "#2563eb", "1.9")
    poly_path([map_a(11.6, l_ols["intercept"] + l_ols["slope"] * 11.6),
               map_a(18.1, l_ols["intercept"] + l_ols["slope"] * 18.1)], "#d97706", "1.8")
    poly_path([map_a(11.6, 17.21), map_a(18.1, 17.21)], "#059669", "1.8", "5,3")

    for r in cold_rows:
        lp = math.log2(r["p"])
        x1, y1 = map_a(lp, r["r4_mean_delta_log2"])
        x2, y2 = map_a(lp, r["r4_mean_max_coeff_log2"])
        x3, y3 = map_a(lp, r["r5_lll_max_coeff_log2"])
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.0" fill="#dc2626" fill-opacity="0.85"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="2.7" fill="#2563eb" fill-opacity="0.85"/>')
        svg.append(f'<rect x="{x3-2.5:.1f}" y="{y3-2.5:.1f}" width="5" height="5" fill="#d97706" fill-opacity="0.85"/>')

    # Legend A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="66" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_a = [
        ("#dc2626", f'Cold r=4 log2|Delta|: slope {d_ols["slope"]:.2f}x (mean {p3_sum["r4_mean_delta_over_log2p"]:.1f}b/b)'),
        ("#2563eb", f'Cold r=4 log2(max|a_i|): slope {c_ols["slope"]:.2f}x'),
        ("#d97706", f'Cold r=5 LLL log2(max|c_k|): slope {l_ols["slope"]:.2f}x (6.5x LLL cut)'),
        ("#059669", 'Planted 37a1 log2|Delta|: 17.21b constant (O(1))'),
    ]
    for i, (col, txt) in enumerate(leg_a):
        ly = gy0 + 18 + i * 14.5
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3:.1f}" x2="{gx0+28}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly:.1f}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field size log2(p)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Global lift bit-length</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Mestre-Nagao Sum Calibration (LMFDB r=0..3) vs Cold Xedni Lifts
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Mestre-Nagao S(E, B): LMFDB r=0..3 Calibration vs Cold Xedni Bias</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    ymin_b, ymax_b = 0.0, 23.0

    def map_by(v: float):
        return gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh

    for yv in [0, 5, 10, 15, 20]:
        yy = map_by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Grouped bars: LMFDB r=0,1,2,3 at B=200 + Cold r=4 Mean (B=200) + Filtered Min-S Mean (B=200)
    min_s_mean = statistics.mean([r["mestre_filtered_min_s200"] for r in cold_rows])
    bars_b = [
        ("11a1 (r=0)", p2_ref[0]["s_mestre_200"], "#64748b"),
        ("37a1 (r=1)", p2_ref[1]["s_mestre_200"], "#059669"),
        ("389a1 (r=2)", p2_ref[2]["s_mestre_200"], "#2563eb"),
        ("5077a1 (r=3)", p2_ref[3]["s_mestre_200"], "#7c3aed"),
        ("Cold r=4 mean", p3_sum["mestre_cold_b200_mean"], "#dc2626"),
        ("Min-S filter", min_s_mean, "#d97706"),
    ]
    slot_w = gw / len(bars_b)
    bar_w = slot_w * 0.56
    for idx, (lbl, val, col) in enumerate(bars_b):
        bx = gx0 + idx * slot_w + (slot_w - bar_w) / 2.0
        by = map_by(val)
        bh = gy0 + gh - by
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{val:.2f}</text>')
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lbl)}</text>')

    # Range whisker for cold r=4 [min, max]
    cx_cold = gx0 + 4 * slot_w + slot_w / 2.0
    y_lo = map_by(p3_sum["mestre_cold_b200_min"])
    y_hi = map_by(p3_sum["mestre_cold_b200_max"])
    svg.append(f'<line x1="{cx_cold:.1f}" y1="{y_lo:.1f}" x2="{cx_cold:.1f}" y2="{y_hi:.1f}" stroke="#0f172a" stroke-width="1.5"/>')
    svg.append(f'<line x1="{cx_cold-6:.1f}" y1="{y_lo:.1f}" x2="{cx_cold+6:.1f}" y2="{y_lo:.1f}" stroke="#0f172a" stroke-width="1.5"/>')
    svg.append(f'<line x1="{cx_cold-6:.1f}" y1="{y_hi:.1f}" x2="{cx_cold+6:.1f}" y2="{y_hi:.1f}" stroke="#0f172a" stroke-width="1.5"/>')

    # Note box: B=100,250,500 monotonic calibration summary
    b500 = p2_cal[2]["curves"]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="262" height="36" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+20}" class="note">LMFDB B=500: {b500[0]["s_mestre"]:.2f} &lt; {b500[1]["s_mestre"]:.2f} &lt; {b500[2]["s_mestre"]:.2f} &lt; {b500[3]["s_mestre"]:.2f}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+34}" class="note">Cold r=4 lifts: 100% S(200)&gt;0 (rank&gt;=3 bias); filter -&gt; 0/28 rels</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve family (evaluated at prime bound B = 200)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mestre-Nagao sum S(E, 200)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Multi-Prime Local-Obstruction Survivor Cascade (336,000 -> 0)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Multi-Prime Certified Independence: 336,000 Cold Candidates -&gt; 0</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 88
    surv = [p3_sum["total_candidates_b3"]] + p3_sum["survivors_after_good_prime"]
    # Log10(count + 1) scale
    max_l = math.log10(surv[0] + 1.0) + 0.3

    def map_c(stage: int, count: int):
        xx = gx0 + (stage / (len(surv) - 1)) * gw
        yy = gy0 + gh - (math.log10(count + 1.0) / max_l) * gh
        return xx, yy

    for tick_v in [0, 1, 10, 100, 1000, 10000, 100000]:
        _, yy = map_c(0, tick_v)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl_t = "0" if tick_v == 0 else f"10^{int(math.log10(tick_v))}"
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl_t}</text>')

    stage_labels = ["Box", "q1", "q2", "q3", "q4", "q5", "q6", "q7", "q8"]
    for st, sl in enumerate(stage_labels):
        xx, _ = map_c(st, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{sl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Cold curve cascade
    cold_pts = [map_c(st, c) for st, c in enumerate(surv)]
    poly_path(cold_pts, "#dc2626", "2.4")
    for st, c in enumerate(surv):
        xx, yy = map_c(st, c)
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#dc2626" stroke="#fff" stroke-width="0.8"/>')
        if st <= 4:
            svg.append(f'<text x="{xx+5:.1f}" y="{yy-7:.1f}" class="note" style="font-weight:700;fill:#b91c1c">{c:,}</text>')

    # Planted 37a1 reference line (28/28 survive all 8 primes with >= 1 exact Q-relation)
    planted_pts = [map_c(st, 28) for st in range(len(surv))]
    poly_path(planted_pts, "#059669", "2.0", "5,3")
    x_end, y_end = map_c(8, 28)
    svg.append(f'<circle cx="{x_end:.1f}" cy="{y_end:.1f}" r="3.8" fill="#059669" stroke="#fff" stroke-width="0.8"/>')
    svg.append(f'<text x="{x_end-4:.1f}" y="{y_end-8:.1f}" text-anchor="end" class="note" style="font-weight:700;fill:#047857">Planted 37a1: 28/28 survive all 8 primes</text>')

    # Annotation box
    svg.append(f'<rect x="{gx0+145}" y="{gy0+8}" width="265" height="36" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+152}" y="{gy0+22}" class="note">Cold r=4 ([-3,3]^4\\{{0}}): 0/336,000 survive q1..q4</text>')
    svg.append(f'<text x="{gx0+152}" y="{gy0+36}" class="note">Filtered min-S ([-4,4]^4\\{{0}}): 0/91,840 survive q1..q8</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Auxiliary good-prime reduction filter stage (q_j &gt;= 101)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Surviving candidate relations (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: End-to-End Live Benchmarks (Panel 4: Planted O(1) vs Cold Rho vs 0% Cold Xedni)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End ECDLP Benchmarks (28 Curves, 12..18b): Verified Scaling</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 88
    xmin_d, xmax_d = 11.4, 18.4
    ymin_d, ymax_d = 4.0, 12.0

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in range(12, 19):
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Cold Pollard rho steps OLS & scatter
    rho_ols = p4_sum["cold_rho_steps_ols"]
    poly_path([map_d(11.6, rho_ols["intercept"] + rho_ols["slope"] * 11.6),
               map_d(18.1, rho_ols["intercept"] + rho_ols["slope"] * 18.1)], "#2563eb", "2.0")
    for r in cold_rows:
        xx, yy = map_d(math.log2(r["order"]), math.log2(r["rho_mean_steps"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#2563eb" fill-opacity="0.85"/>')

    # Planted 37a1 O(1) work_ops OLS & scatter
    pl_ols = p1_sum["planted_ops_ols"]
    poly_path([map_d(11.6, pl_ols["intercept"] + pl_ols["slope"] * 11.6),
               map_d(18.1, pl_ols["intercept"] + pl_ols["slope"] * 18.1)], "#059669", "2.0", "5,3")
    for r in planted_rows:
        xx, yy = map_d(math.log2(r["order"]), math.log2(r["work_ops"]))
        svg.append(f'<rect x="{xx-2.5:.1f}" y="{yy-2.5:.1f}" width="5" height="5" fill="#059669" fill-opacity="0.85"/>')

    # Legend & outcome summary card D
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.3" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+21}" class="note">cold_pollard_rho_w16_neg: 112/112, slope {rho_ols["slope"]:.3f} (0 restarts, {p4_sum["cold_rho_max_peak_bytes"]} B)</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+29}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+35}" class="note">planted_xedni_dep_control: 28/28, O(1) slope {pl_ols["slope"]:.4f} (ms {p1_sum["planted_ms_ols"]["slope"]:.4f})</text>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+51}" class="note" style="fill:#b91c1c;font-weight:700">cold_xedni_4pt_probe: 0/28 recovered (280 lifts, 59.6 ms)</text>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+66}" class="note" style="fill:#b91c1c;font-weight:700">cold_xedni_mestre_filtered: 0/28 recovered (560 lifts, 56.0 ms)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Steps / algebraic ops (log2)</text>')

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
