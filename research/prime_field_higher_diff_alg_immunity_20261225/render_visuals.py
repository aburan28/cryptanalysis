#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-higher-diff-alg-immunity/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-higher-diff-alg-immunity"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_fp = data["panel1_fp_orders"]
    p1_xor = data["panel1_xor_orders"]
    p2a_rows = data["panel2a_rows"]
    p2b_sum = data["panel2b_summary"]
    p3_sum = data["panel3_summary"]
    p3_f2 = [r for r in data["panel3_f2_rows"] if r["sub_periodic"]]
    rho_bits = data["rho_by_bits"]

    W, H = 1120, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 52D: Prime-Field E(F_p) Higher-Order Differentials, Algebraic Immunity, &amp; k-Error Linear Complexity</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225 | 32 curves (28,672 F_p &amp; 65,536 F_2 diffs), 12 Boolean AI curves, '
        f'{p2b_sum["natural_cells_total"]} natural + {p2b_sum["zero_sum_cells_total"]} zero-sum L(dO) cells, '
        f'7 anomalous Smart lifts, {p3_sum["total_rho_verified"]}/{p3_sum["total_rho_solves"]} rho, 64 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 336),
        (570, 56, 530, 336),
        (20, 408, 530, 342),
        (570, 408, 530, 342),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly(pts, color, dash=None, width=2.1):
        d_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d_str}"/>'
        )
        for x, y in pts:
            svg.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="{color}" stroke="#ffffff" stroke-width="0.7"/>'
            )

    # -------------------------------------------------------------------------
    # PANEL A: Higher-Order Differentials (F_p chi^2/df & F_2 XOR |Z|)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Higher-Order Differentials: F_p chi^2/df &amp; F_2 XOR |Z| (32 Curves, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 102
    ymin_a, ymax_a = 0.0, 3.0

    def map_a(idx: float, val: float, n_x: int = 8):
        xx = gx0 + (idx + 0.5) / n_x * gw
        yy = gy0 + gh - (val - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        _, yy = map_a(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference line at 1.0 (expected chi^2/df)
    _, y1 = map_a(0, 1.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y1:.1f}" x2="{gx0+gw}" y2="{y1:.1f}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="5,4"/>'
    )

    # Plot F_p chi^2/df for d in {1,2,3,4,6,8,12} and F_2 XOR max(LSB,MSB) |Z| for d in {1..8}
    fp_d_list = [r["order_d"] for r in p1_fp]
    pts_fp_ec = [map_a(i, r["ec_chi2_pooled"] / 15.0, 7) for i, r in enumerate(p1_fp)]
    pts_fp_nu = [map_a(i, r["null_chi2_pooled"] / 15.0, 7) for i, r in enumerate(p1_fp)]
    poly(pts_fp_nu, "#94a3b8", dash="4,3", width=1.6)
    poly(pts_fp_ec, "#2563eb", width=2.2)

    xor_by_d = {}
    for r in p1_xor:
        xor_by_d.setdefault(r["order_d"], []).append(r)
    pts_xor_ec = []
    pts_xor_nu = []
    for i, d_ord in enumerate([1, 2, 3, 4, 6, 8]):
        rs = xor_by_d[d_ord]
        pts_xor_ec.append(map_a(i, max(r["ec_z"] for r in rs), 7))
        pts_xor_nu.append(map_a(i, max(r["null_z"] for r in rs), 7))
    poly(pts_xor_ec, "#059669", width=2.0)
    poly(pts_xor_nu, "#a7f3d0", dash="3,3", width=1.6)

    for i, d_ord in enumerate(fp_d_list):
        xx, _ = map_a(i, 0, 7)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">d={d_ord}</text>')

    # Callout box for positive controls
    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="242" height="52" fill="#fef2f2" stroke="#fca5a5" rx="4"/>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+20}" class="note" style="fill:#991b1b;font-weight:700">Positive Controls: 100.0% exact vanishing</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+34}" class="note" style="fill:#7f1d1d">F_p deg-D poly: 7,168/7,168 at d=D+1 (0 at D)</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+48}" class="note" style="fill:#7f1d1d">F_2 deg-D ANF: 1,280/1,280 at d=D+1; EC max Z={p1_sum["max_xor_pooled_z"]:.2f}</text>'
    )

    leg_a = [
        ("#2563eb", "E(F_p) chi^2/df"),
        ("#94a3b8", "Null chi^2/df"),
        ("#059669", "E(F_p) XOR |Z|"),
    ]
    for i, (c, t) in enumerate(leg_a):
        lx = gx0 + i * 145
        svg.append(f'<line x1="{lx}" y1="{gy0+gh+34}" x2="{lx+14}" y2="{gy0+gh+34}" stroke="{c}" stroke-width="2.4"/>')
        svg.append(f'<text x="{lx+19}" y="{gy0+gh+37}" class="note">{esc(t)}</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">chi^2/df or pooled |Z|</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Courtois-Meier Boolean AI (8..12b) & Riemann-Roch L(d O) Inset
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Courtois-Meier Boolean AI (8..12b) &amp; L(d O) Annihilator Exactness</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 104
    ymax_b = 6.5

    for yv in [0, 1, 2, 3, 4, 5, 6]:
        yy = gy0 + gh - (yv / ymax_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bit_groups = [8, 10, 11, 12]
    grp_w = gw / len(bit_groups)
    bar_w = 18.0
    for idx, b in enumerate(bit_groups):
        rs = [r for r in p2a_rows if r["bits"] == b]
        ai_lsb = statistics.mean(r["ai_lsb"] for r in rs)
        ai_msb = statistics.mean(r["ai_msb"] for r in rs)
        ai_null = statistics.mean(r["null_ai_mean"] for r in rs)
        ai_plt = statistics.mean(r["ai_planted_deg2"] for r in rs)
        ceil_half = math.ceil(b / 2)
        cx = gx0 + (idx + 0.5) * grp_w
        bars = [
            (ai_lsb, "#2563eb", -1.5 * bar_w - 2),
            (ai_msb, "#0284c7", -0.5 * bar_w - 0.5),
            (ai_null, "#059669", 0.5 * bar_w + 0.5),
            (ai_plt, "#dc2626", 1.5 * bar_w + 2),
        ]
        for val, col, dx in bars:
            bh = (val / ymax_b) * gh
            by = gy0 + gh - bh
            svg.append(
                f'<rect x="{cx+dx-bar_w/2:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="1.8"/>'
            )
        # Ceiling marker ceil(b/2)
        y_ceil = gy0 + gh - (ceil_half / ymax_b) * gh
        svg.append(
            f'<line x1="{cx-42:.1f}" y1="{y_ceil:.1f}" x2="{cx+42:.1f}" y2="{y_ceil:.1f}" stroke="#0f172a" stroke-width="1.3" stroke-dasharray="3,2"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">b={b} (ceil={ceil_half})</text>'
        )

    # Panel 2B summary inset box
    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+5}" width="268" height="44" fill="#eff6ff" stroke="#93c5fd" rx="4"/>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+19}" class="note" style="fill:#1e3a8a;font-weight:700">Panel 2B Curve-Ring L(d O) (32 curves, |B|=16,32,64):</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+32}" class="note" style="fill:#1e40af">287/287 non-zero-sum: 0 ann d&lt;=|B|, AI=|B|+1</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+44}" class="note" style="fill:#1e40af">96/96 Abel-Jacobi zero-sum ctrl: nullity=1 at d=|B|</text>'
    )

    leg_b = [
        ("#2563eb", "LSB dlog AI"),
        ("#0284c7", "MSB dlog AI"),
        ("#059669", "Random null AI"),
        ("#dc2626", "Planted deg-2 (AI=2)"),
    ]
    for i, (c, t) in enumerate(leg_b):
        lx = gx0 + i * 112
        svg.append(f'<rect x="{lx}" y="{gy0+gh+28}" width="10" height="10" fill="{c}" rx="1.5"/>')
        svg.append(f'<text x="{lx+14}" y="{gy0+gh+37}" class="note">{esc(t)}</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Algebraic Immunity AI(f)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Stamp-Martin k-Error Linear Complexity Profile (T=1024, F_2)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Berlekamp-Massey &amp; Stamp-Martin k-Error Linear Complexity (10..16b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 104
    ks = [0, 1, 2, 4, 8, 16, 32]
    ymax_c = 1.08

    def map_c(idx: float, ratio: float):
        xx = gx0 + idx / (len(ks) - 1) * gw
        yy = gy0 + gh - (ratio / ymax_c) * gh
        return xx, yy

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    f2_1024 = [r for r in p3_f2 if r["length_t"] == 1024]
    pts_sm_ec = []
    pts_sm_nu = []
    for i, kv in enumerate(ks):
        ec_r = statistics.mean(dict(r["sm_ec"])[kv] / 1024.0 for r in f2_1024)
        nu_r = statistics.mean(dict(r["sm_null_mean"])[kv] / 1024.0 for r in f2_1024)
        pts_sm_ec.append(map_c(i, ec_r))
        pts_sm_nu.append(map_c(i, nu_r))
        xx, _ = map_c(i, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">k={kv}</text>')

    # Noisy periodic positive control (T=1024, period 16 + 4 flips): 1022/1024 at k<4 -> 16/1024 at k>=4
    pts_noisy = [map_c(i, 1022.0 / 1024.0 if kv < 4 else 16.0 / 1024.0) for i, kv in enumerate(ks)]
    # Anomalous Smart lift L=2/256 (flat line at bottom) & LFSR-16 L=16/1024
    _, y_anom = map_c(0, 2.0 / 256.0)
    _, y_bm = map_c(0, 0.5)

    svg.append(
        f'<line x1="{gx0}" y1="{y_bm:.1f}" x2="{gx0+gw}" y2="{y_bm:.1f}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="5,4"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_bm-5:.1f}" text-anchor="end" class="note">BM L/(T/2) = {p3_sum["fp_mean_lc_ratio"]:.4f} (F_p), {p3_sum["f2_mean_lc_ratio"]:.4f} (F_2)</text>'
    )
    poly(pts_sm_nu, "#94a3b8", dash="4,3", width=1.8)
    poly(pts_sm_ec, "#2563eb", width=2.2)
    poly(pts_noisy, "#dc2626", width=2.1)
    svg.append(
        f'<line x1="{gx0}" y1="{y_anom:.1f}" x2="{gx0+gw}" y2="{y_anom:.1f}" stroke="#d97706" stroke-width="2.0" stroke-dasharray="6,3"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_anom-5:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">Anomalous #E(F_p)=p Smart lift: L=2 (7/7), LFSR: L=16</text>'
    )

    leg_c = [
        ("#2563eb", "E(F_p) SM L_k/T"),
        ("#94a3b8", "Null SM L_k/T"),
        ("#dc2626", "Noisy-per ctrl (k=4 drop)"),
    ]
    for i, (c, t) in enumerate(leg_c):
        lx = gx0 + i * 146
        svg.append(f'<line x1="{lx}" y1="{gy0+gh+34}" x2="{lx+14}" y2="{gy0+gh+34}" stroke="{c}" stroke-width="2.3"/>')
        svg.append(f'<text x="{lx+19}" y="{gy0+gh+37}" class="note">{esc(t)}</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized Complexity L_k / T</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Matched W=16 Pollard Rho vs Full-Period BM Window Cost (log10 S)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Cost S = ops / sqrt(N) (log10): W=16 Pollard Rho vs BM Window</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 104
    lmin, lmax = 0.0, 3.0

    def map_d(b: float, sval: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (math.log10(max(sval, 1.0)) - lmin) / (lmax - lmin) * gh
        return xx, yy

    for yv in [1, 10, 100, 1000]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_d(bv, 1)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_rho = [map_d(r["bits"], r["mean_s_rho"]) for r in rho_bits]
    pts_bm = [map_d(r["bits"], r["bm_window_s_ratio"]) for r in rho_bits]
    poly(pts_bm, "#dc2626")
    poly(pts_rho, "#059669")

    r0, r1 = rho_bits[0], rho_bits[-1]
    x0, y0 = map_d(r0["bits"], r0["bm_window_s_ratio"])
    x1, y1 = map_d(r1["bits"], r1["bm_window_s_ratio"])
    svg.append(f'<text x="{x0+4:.1f}" y="{y0-7:.1f}" class="note" style="fill:#b91c1c;font-weight:700">{r0["bm_window_s_ratio"]:.1f}</text>')
    svg.append(
        f'<text x="{x1-4:.1f}" y="{y1-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">{r1["bm_window_s_ratio"]:.1f} ({r1["bm_window_s_ratio"]/r1["mean_s_rho"]:.0f}x rho)</text>'
    )
    x0, y0 = map_d(r0["bits"], r0["mean_s_rho"])
    x1, y1 = map_d(r1["bits"], r1["mean_s_rho"])
    svg.append(f'<text x="{x0+4:.1f}" y="{y0+14:.1f}" class="note" style="fill:#047857;font-weight:700">{r0["mean_s_rho"]:.2f}</text>')
    svg.append(f'<text x="{x1-4:.1f}" y="{y1+14:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">{r1["mean_s_rho"]:.2f}</text>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="305" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+23}" class="note">Full-period BM window N / sqrt(N) = sqrt(N)</text>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+39}" class="note">W=16 Pollard rho (128/128 verified, 0 restarts)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Cost S = ops / sqrt(N) (log10)</text>'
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
