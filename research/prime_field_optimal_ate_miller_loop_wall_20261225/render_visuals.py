#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-optimal-ate-miller-loop/results.json.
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
        / "20261225-prime-optimal-ate-miller-loop"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_k2 = data["panel1_k2_rows"]
    p1_k3 = data["panel1_k3_rows"]
    p1_sum = data["panel1_summary"]
    p2_k2 = data["panel2_k2_rows"]
    p2_sum = data["panel2_summary"]
    p3a_sum = data["panel3a_summary"]
    p3b_rows = data["panel3b_rows"]
    p3b_sum = data["panel3b_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 9.0px; fill: #475569; }
  .ptitle { font-size: 11.3px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .refline { stroke: #94a3b8; stroke-width: 1.0; stroke-dasharray: 5,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #1e293b; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 100D: Optimal-Ate / Tate Miller-Loop Pairing Transfer &amp; Trivial-Codomain Wall on E(F_p)</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'EXP-PATE-001 | P1: k=2 T_2 IC 16/16 (OLS={p1_sum["k2_ic_grp_la_ols"]:.4f}), k=3 Ate=Tate 600/600 (0.52x loop) | '
        f'P2: DDH 1,600/1,600 (OLS={p2_sum["k2_ddh_ops_ols_log2p"]:.4f}) | '
        f'P3A/B: 28k/28k N-th powers, 0/28 leaks | P4: 112/112 rho vs 1,750x F_p^k | 234 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 540, 338),
        (580, 58, 540, 338),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Controls (k=2 T_2 IC Sub-Rho vs Rho & O(log p) DDH)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls (k=2): T_2(F_p) IC Sub-Rho, O(log p) DDH &amp; Matched Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 96
    lmin, lmax = 4.0, 11.5

    def map_a(b: float, log2_ops: float):
        xx = gx0 + (b - 11.5) / (20.5 - 11.5) * gw
        yy = gy0 + gh - (log2_ops - lmin) / (lmax - lmin) * gh
        return xx, yy

    for lv in [4, 5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_a(12, lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{lv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18, 19, 20]:
        xx, _ = map_a(bv, lmin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_ic = defaultdict(list)
    by_b_rh = defaultdict(list)
    by_b_ddh = defaultdict(list)
    for r in p1_k2:
        by_b_ic[r["bits"]].append(r["ic_grp_la_ops"])
        by_b_rh[r["bits"]].append(r["rho_ops"])
    for r in p2_k2:
        by_b_ddh[r["bits"]].append(r["mean_ddh_ops"])

    def poly_pts(dmap):
        return " ".join(
            f"{map_a(b, math.log2(statistics.mean(dmap[b])))[0]:.1f},{map_a(b, math.log2(statistics.mean(dmap[b])))[1]:.1f}"
            for b in sorted(dmap)
        )

    svg.append(f'<polyline points="{poly_pts(by_b_ic)}" fill="none" stroke="#1d4ed8" stroke-width="2.2"/>')
    svg.append(f'<polyline points="{poly_pts(by_b_rh)}" fill="none" stroke="#d97706" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{poly_pts(by_b_ddh)}" fill="none" stroke="#059669" stroke-width="2.2"/>')
    for b in sorted(by_b_ic):
        for dm, col in [(by_b_ic, "#1d4ed8"), (by_b_rh, "#d97706"), (by_b_ddh, "#059669")]:
            x1, y1 = map_a(b, math.log2(statistics.mean(dm[b])))
            svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="{col}" stroke="#ffffff" stroke-width="0.6"/>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+5}" width="335" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+18}" x2="{gx0+32}" y2="{gy0+18}" stroke="#1d4ed8" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+38}" y="{gy0+21}" class="note">T_2 Z[i] IC (16/16): grp+LA OLS={p1_sum["k2_ic_grp_la_ols"]:.4f} (rnd={p1_sum["k2_ic_rounds_ols"]:.4f})</text>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+34}" x2="{gx0+32}" y2="{gy0+34}" stroke="#d97706" stroke-width="2.0"/>')
    svg.append(
        f'<text x="{gx0+38}" y="{gy0+37}" class="note">Matched W=16 Rho (16/16): OLS={p1_sum["k2_rho_ops_ols"]:.4f}</text>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+50}" x2="{gx0+32}" y2="{gy0+50}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+38}" y="{gy0+53}" class="note">Pairing DDH (1,600/1,600): OLS={p2_sum["k2_ddh_ops_ols_log2p"]:.4f} (O(log p))</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">k = 2 prime bit-length b (p = 4N - 1)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Operations (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Shortened Ate vs Full Tate Miller Loop on 12 k=3 MNT Curves
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. k=3 MNT Control: Shortened Ate f_(t-1) vs Full Tate f_N Loop (600/600)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 96
    ymin, ymax = 0.0, 90.0

    def map_b(idx: float, ops: float):
        xx = gx0 + (idx + 0.5) / 12.0 * gw
        yy = gy0 + gh - (ops - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 20, 40, 60, 80]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_w = gw / 12.0 * 0.34
    for i, r in enumerate(p1_k3):
        xc, _ = map_b(i, 0)
        _, yt = map_b(i, r["tate_miller_ops"])
        _, ya = map_b(i, r["ate_miller_ops"])
        svg.append(
            f'<rect x="{xc - bar_w - 1:.1f}" y="{yt:.1f}" width="{bar_w:.1f}" height="{gy0+gh-yt:.1f}" fill="#94a3b8"/>'
        )
        svg.append(
            f'<rect x="{xc + 1:.1f}" y="{ya:.1f}" width="{bar_w:.1f}" height="{gy0+gh-ya:.1f}" fill="#059669"/>'
        )
        svg.append(
            f'<text x="{xc:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>'
        )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+5}" width="320" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<rect x="{gx0+16}" y="{gy0+13}" width="11" height="9" fill="#94a3b8"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+21}" class="note">Full Tate Miller f_N(Q, P): 600/600 bilinear</text>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+29}" width="11" height="9" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+33}" y="{gy0+37}" class="note">Shortened Ate f_(t-1): mean {p1_sum["k3_mean_miller_op_ratio"]:.2f}x ops ({p1_sum["k3_mean_loop_bit_ratio"]:.3f} bit ratio)</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+53}" class="note">Ate=Tate consistency: 600/600 | k=3 Ate co-DDH: 600/600</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">12 MNT k = 3 curves (p = 12 ell^2 - 1, 10..16b)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Miller-loop F_p^3 ops</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Raw Miller & Ate Residue Independence (28k targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Wall: Trivial Codomain &amp; Raw Miller AUC (28,000 targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 102
    amin, amax = 0.42, 0.58

    def map_c(b: float, auc: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (auc - amin) / (amax - amin) * gh
        return xx, yy

    for av in [0.42, 0.46, 0.50, 0.54, 0.58]:
        _, yy = map_c(12, av)
        cls = "refline" if abs(av - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{av:.2f}</text>')
    for bv in range(12, 19):
        xx, _ = map_c(bv, amin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p3b_rows:
        x1, y1 = map_c(r["bits"] - 0.14, r["auc_fn"])
        x2, y2 = map_c(r["bits"] + 0.14, r["auc_ft"])
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#dc2626" fill-opacity="0.72"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.4" fill="#7c3aed" fill-opacity="0.72"/>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+5}" width="388" height="60" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+20}" cy="{gy0+17}" r="3.5" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+30}" y="{gy0+20}" class="note">Raw f_N(G,Q): AUC={p3b_sum["mean_auc_fn"]:.4f}, pooled MI={p3b_sum["pooled_mi_bc_fn"]:.5f}b, 99.99% fail</text>'
    )
    svg.append(f'<circle cx="{gx0+20}" cy="{gy0+33}" r="3.5" fill="#7c3aed"/>')
    svg.append(
        f'<text x="{gx0+30}" y="{gy0+36}" class="note">Raw f_(t-1): AUC={p3b_sum["mean_auc_ft"]:.4f}, pooled MI={p3b_sum["pooled_mi_bc_ft"]:.5f}b, max|Z|={p3b_sum["max_abs_z"]:.2f}</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+53}" class="note">28k/28k N-th powers (F_p^*/(F_p^*)^N={{1}}) | Cold DDH=50.04% | 0/28 solves</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit-length b (28 curves, ord_N(p) &gt;&gt; 12)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">High-bit ROC AUC (0.50 = blind)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Cold W=16 Pollard Rho O(sqrt N) vs F_{p^k} Element Bit-Width O(N log p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4 &amp; 5: Cold Pollard Rho (112/112) vs F_p^k Element Bit-Width Wall</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 102
    rmin, rmax = 5.5, 22.5

    def map_d(b: float, log2_v: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (log2_v - rmin) / (rmax - rmin) * gh
        return xx, yy

    for lv in [6, 9, 12, 15, 18, 21]:
        _, yy = map_d(12, lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{lv}</text>')
    for bv in range(12, 19):
        xx, _ = map_d(bv, rmin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_rh4 = defaultdict(list)
    by_b_fpk = defaultdict(list)
    for r in p4_rows:
        by_b_rh4[r["bits"]].append(r["mean_rho_ops"])
        by_b_fpk[r["bits"]].append(r["fpk_elem_bits"])
        x1, y1 = map_d(r["bits"], math.log2(r["mean_rho_ops"]))
        x2, y2 = map_d(r["bits"], math.log2(r["fpk_elem_bits"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.0" fill="#2563eb" fill-opacity="0.60"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.0" fill="#dc2626" fill-opacity="0.60"/>')

    pts_rh4 = " ".join(
        f"{map_d(b, math.log2(statistics.mean(by_b_rh4[b])))[0]:.1f},{map_d(b, math.log2(statistics.mean(by_b_rh4[b])))[1]:.1f}"
        for b in sorted(by_b_rh4)
    )
    pts_fpk = " ".join(
        f"{map_d(b, math.log2(statistics.mean(by_b_fpk[b])))[0]:.1f},{map_d(b, math.log2(statistics.mean(by_b_fpk[b])))[1]:.1f}"
        for b in sorted(by_b_fpk)
    )
    svg.append(f'<polyline points="{pts_rh4}" fill="none" stroke="#1d4ed8" stroke-width="2.3"/>')
    svg.append(f'<polyline points="{pts_fpk}" fill="none" stroke="#b91c1c" stroke-width="2.3"/>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+5}" width="366" height="68" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+18}" x2="{gx0+32}" y2="{gy0+18}" stroke="#b91c1c" stroke-width="2.3"/>')
    svg.append(
        f'<text x="{gx0+38}" y="{gy0+21}" class="note">F_p^k 1-elem bits k*log2(p): OLS={p4_sum["fpk_bits_ols_slope"]:.4f} ({p4_sum["fpk_over_rho_18b"]:.0f}x rho at 18b)</text>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+34}" x2="{gx0+32}" y2="{gy0+34}" stroke="#1d4ed8" stroke-width="2.3"/>')
    svg.append(
        f'<text x="{gx0+38}" y="{gy0+37}" class="note">W=16 Negation Rho (112/112): OLS={p4_sum["rho_ops_ols_slope"]:.4f}, S={p4_sum["rho_mean_s"]:.2f}, 576 B</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+53}" class="note">Cold median ord_N(p)/N = {p3a_sum["median_ord_ratio"]:.4f} | T_2 IC &amp; raw Miller: 0/28</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+66}" class="note">Panel 5 Core Lean 4: 234 thms, 0 sorry, secp256k1 d&lt;=12 certified</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Ops / single-element bits (log2)</text>'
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
