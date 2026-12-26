#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-elliptic-surface-mpqs/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-elliptic-surface-mpqs" / "results.json").read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_curves = data["panel1_curves"]
    p2a_sum = data["panel2a_mpqs_summary"]
    p2a_recs = data["panel2a_mpqs_records"]
    p2b_sum = data["panel2b_elliptic_summary"]
    p2b_curves = data["panel2b_curves"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 53A: High-Rank Mestre Elliptic-Surface Specializations &amp; Elliptic-MPQS Parametric Sieve Audit</text>',
        (
            f'<text x="24" y="44" class="subtitle">'
            f'PRIME-ELLIPTIC-SURFACE-MPQS-20261225 | P1: 32 Mestre curves (12..18b, svp4/null={p1_sum["svp4_geom_ratio"]:.4f}, '
            f'Z={p1_sum["svp4_pooled_z"]:+.2f}) | P2A: 20/20 MPQS factored ({p2a_sum["mean_enrichment_32_40b"]:.1f}x enrich) | '
            f'P2B: 32 E(F_p) curves, 384/384 E2E solves | 59 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 530, 328),
        (570, 58, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: 4D Specialization Kernel SVP vs Random Null & 8D Symbolic Control
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+16}" y="{py+22}" class="ptitle">A. Mestre Surface Kernel Blindness (4D SVP vs Null &amp; 8D Control)</text>')
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82

    def map_a(bits: float, val: float):
        x = gx0 + (bits - 11.7) / 6.6 * gw
        y = gy0 + gh - (val / 18.0) * gh
        return x, y

    for yv in [0, 3, 6, 9, 12, 15, 18]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for b in range(12, 19):
        xx, _ = map_a(b, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference line sqrt(8) = 2.828 for 8D symbolic control
    _, y_s8 = map_a(12, math.sqrt(8))
    svg.append(f'<line x1="{gx0}" y1="{y_s8:.1f}" x2="{gx0+gw}" y2="{y_s8:.1f}" stroke="#059669" stroke-width="1.2" stroke-dasharray="5,3"/>')

    # Per-bit means
    by_b1 = defaultdict(list)
    for r in p1_curves:
        by_b1[r["bits"]].append(r)

    # Scatter individual 4D SVP points
    for r in p1_curves:
        x, y = map_a(r["bits"] + (((r["p"] % 11) - 5) * 0.03), min(17.8, r["svp_norm_4"]))
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#2563eb" fill-opacity="0.45"/>')

    # Polylines for mean 4D SVP, mean random 4pt null, and 8D symbolic control
    pts_svp, pts_null, pts_ctrl = [], [], []
    for b in sorted(by_b1):
        rs = by_b1[b]
        m_svp = sum(r["svp_norm_4"] for r in rs) / len(rs)
        m_null = sum(r["null_svp_mean"] for r in rs) / len(rs)
        m_ctrl = sum(r["lll_norm_8_ctrl"] for r in rs) / len(rs)
        pts_svp.append(map_a(b, m_svp))
        pts_null.append(map_a(b, m_null))
        pts_ctrl.append(map_a(b, m_ctrl))

    svg.append('<polyline fill="none" stroke="#64748b" stroke-width="2.0" stroke-dasharray="4,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_null) + '"/>')
    svg.append('<polyline fill="none" stroke="#1d4ed8" stroke-width="2.2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_svp) + '"/>')
    svg.append('<polyline fill="none" stroke="#059669" stroke-width="2.0" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_ctrl) + '"/>')
    for x, y in pts_svp:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#1d4ed8"/>')
    for x, y in pts_ctrl:
        svg.append(f'<rect x="{x-2.8:.1f}" y="{y-2.8:.1f}" width="5.6" height="5.6" fill="#059669"/>')

    # Legend box A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="265" height="56" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+18}" x2="{gx0+32}" y2="{gy0+18}" stroke="#1d4ed8" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+21}" class="note">4D Mestre SVP (ratio={p1_sum["svp4_geom_ratio"]:.3f}, beta={p1_sum["svp4_ols_fit"]["beta"]:.3f})</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+34}" x2="{gx0+32}" y2="{gy0+34}" stroke="#64748b" stroke-width="2.0" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+37}" class="note">Random 4-pt null (~0.70 * N^(1/4), Z={p1_sum["svp4_pooled_z"]:+.2f})</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+50}" x2="{gx0+32}" y2="{gy0+50}" stroke="#059669" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+53}" class="note">8D Symbolic Control (sum=O, norm &lt;= sqrt(8), 32/32)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (32 Mestre specializations)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Shortest kernel norm ||v||_2</text>')

    # =========================================================================
    # PANEL B: Integer MPQS L(1/2) Positive Control (24..40b Semiprimes)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+16}" y="{py+22}" class="ptitle">B. Integer MPQS L(1/2) Positive Control: Smoothness Enrichment</text>')
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 82, ph - 92

    by_b2a = defaultdict(list)
    for r in p2a_recs:
        by_b2a[r["bits"]].append(r)
    bits_2a = sorted(by_b2a)
    # Log10 y-axis from 1x to 300x
    def map_b(idx: float, val: float):
        x = gx0 + (idx + 0.5) / len(bits_2a) * gw
        ly = math.log10(max(1.0, val)) / math.log10(300.0)
        y = gy0 + gh - ly * gh
        return x, y

    for yv in [1, 3, 10, 30, 100, 300]:
        _, yy = map_b(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_w = gw / len(bits_2a) * 0.52
    for idx, b in enumerate(bits_2a):
        rs = by_b2a[b]
        enr = sum(r["enrichment"] for r in rs) / len(rs)
        mq = sum(r["max_q_over_n"] for r in rs) / len(rs)
        cx, cy = map_b(idx, enr)
        bh = gy0 + gh - cy
        svg.append(f'<rect x="{cx - bar_w/2:.1f}" y="{cy:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="#0d9488" fill-opacity="0.85" rx="3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{cy-5:.1f}" text-anchor="middle" class="note" style="fill:#0f766e;font-weight:700">{enr:.1f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b (4/4)</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick" style="font-size:8.2px">|Q|/N={mq:.4f}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+21}" class="note" style="font-weight:700;fill:#0f766e">20/20 verified factorizations (24..40b)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+36}" class="note">0/{p2a_sum["total_periodicity_checks"]} periodicity mismatches; mean 32..40b = {p2a_sum["mean_enrichment_32_40b"]:.1f}x</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Semiprime bit-length (factored / total)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">B-smoothness enrichment (log scale)</text>')

    # =========================================================================
    # PANEL C: MPQS Periodicity vs E(F_p) Parametric Sieves (DFT & Yield)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+16}" y="{py+22}" class="ptitle">C. l-Periodicity DFT Contrast: Integer MPQS vs E(F_p) Sieves</text>')
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 86

    cats = [
        ("MPQS Q(t)", p2a_sum["min_div_dft_amp"], "#0d9488", "min DFT (pos ctrl)"),
        ("poly_deg1", max(p2b_sum["families"][0]["max_dft_2pt"], p2b_sum["families"][0]["max_dft_3pt"]), "#dc2626", f"r2={p2b_sum['families'][0]['ratio_2pt_vs_null']:.3f}"),
        ("poly_deg2", max(p2b_sum["families"][1]["max_dft_2pt"], p2b_sum["families"][1]["max_dft_3pt"]), "#dc2626", f"r2={p2b_sum['families'][1]['ratio_2pt_vs_null']:.3f}"),
        ("poly_deg3", max(p2b_sum["families"][2]["max_dft_2pt"], p2b_sum["families"][2]["max_dft_3pt"]), "#dc2626", f"r2={p2b_sum['families'][2]['ratio_2pt_vs_null']:.3f}"),
        ("cut_deg2", max(p2b_sum["families"][3]["max_dft_2pt"], p2b_sum["families"][3]["max_dft_3pt"]), "#dc2626", f"r2={p2b_sum['families'][3]['ratio_2pt_vs_null']:.3f}"),
    ]
    y_max_c = 24.0
    for yv in [0, 4, 8, 12, 16, 20, 24]:
        yy = gy0 + gh - (yv / y_max_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # White-noise 1280-test extreme reference (~3.1)
    y_wn = gy0 + gh - (3.1 / y_max_c) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_wn:.1f}" x2="{gx0+gw}" y2="{y_wn:.1f}" stroke="#64748b" stroke-width="1.1" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_wn-18:.1f}" text-anchor="end" class="tick">white-noise 1280-test max (~3.1)</text>')

    bw_c = gw / len(cats) * 0.50
    for idx, (label, val, col, sub) in enumerate(cats):
        cx = gx0 + (idx + 0.5) / len(cats) * gw
        cy = gy0 + gh - (min(val, y_max_c) / y_max_c) * gh
        bh = gy0 + gh - cy
        svg.append(f'<rect x="{cx - bw_c/2:.1f}" y="{cy:.1f}" width="{bw_c:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.85" rx="3"/>')
        val_y = cy - 5 if idx == 0 else cy + 14
        val_col = col if idx == 0 else "#ffffff"
        svg.append(f'<text x="{cx:.1f}" y="{val_y:.1f}" text-anchor="middle" class="note" style="fill:{val_col};font-weight:700">{val:.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(label)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick" style="font-size:8.2px">{esc(sub)}</text>')

    svg.append(f'<rect x="{gx0+145}" y="{gy0+8}" width="295" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+23}" class="note" style="font-weight:700">E(F_p) max pooled |Z_ell| = {p2b_sum["overall_max_pooled_ell_z"]:.2f} (vs MPQS &gt;= 415 sigma)</text>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+38}" class="note">All 4 families: 2pt &amp; 3pt yield within 1.5% of null (|Z| &lt;= 1.40)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-8}" text-anchor="middle" class="lbl">Sieve family (ell in {{3, 5, 7, 11, 13}})</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized DFT amplitude D_ell</text>')

    # =========================================================================
    # PANEL D: Matched E2E ECDLP Cost S = ops / sqrt(N) across 12..18b
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+16}" y="{py+22}" class="ptitle">D. Matched E2E ECDLP Scaling S = ops / sqrt(N) (12..18b)</text>')
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82

    by_b2c = defaultdict(list)
    for r in p2b_curves:
        by_b2c[r["bits"]].append(r)

    def map_d(bits: float, val: float):
        x = gx0 + (bits - 11.7) / 6.6 * gw
        y = gy0 + gh - (val / 8.5) * gh
        return x, y

    for yv in [0, 2, 4, 6, 8]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for b in range(12, 19):
        xx, _ = map_d(b, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_rho, pts_s2, pts_s3 = [], [], []
    for b in sorted(by_b2c):
        rs = by_b2c[b]
        pts_rho.append((b, sum(r["rho_mean_s"] for r in rs) / len(rs)))
        pts_s2.append((b, sum(r["sieve2_mean_s"] for r in rs) / len(rs)))
        pts_s3.append((b, sum(r["sieve3_mean_s"] for r in rs) / len(rs)))

    for pts, col in [(pts_s3, "#dc2626"), (pts_s2, "#d97706"), (pts_rho, "#059669")]:
        coords = [map_d(b, v) for b, v in pts]
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in coords) + '"/>')
        for x, y in coords:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')

    # Endpoint annotations at 18b
    x18, y18_s3 = map_d(18, pts_s3[-1][1])
    x18, y18_s2 = map_d(18, pts_s2[-1][1])
    x18, y18_rho = map_d(18, pts_rho[-1][1])
    svg.append(f'<text x="{x18-4:.1f}" y="{y18_s3-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">{pts_s3[-1][1]:.2f} (3.9x rho)</text>')
    svg.append(f'<text x="{x18-4:.1f}" y="{y18_s2-7:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">{pts_s2[-1][1]:.2f}</text>')
    svg.append(f'<text x="{x18-4:.1f}" y="{y18_rho+13:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">{pts_rho[-1][1]:.2f}</text>')

    # Legend box D
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+19}" x2="{gx0+32}" y2="{gy0+19}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+22}" class="note">3-pt IC sieve (beta={p2b_sum["e2e_sieve3"]["ols_ops"]["beta"]:.3f}, ops30={p2b_sum["e2e_sieve3"]["ols_ops"]["ops30"]:.0f})</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+35}" x2="{gx0+32}" y2="{gy0+35}" stroke="#d97706" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+38}" class="note">2-pt MITM sieve (beta={p2b_sum["e2e_sieve2"]["ols_ops"]["beta"]:.3f}, ops30={p2b_sum["e2e_sieve2"]["ols_ops"]["ops30"]:.0f})</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+51}" x2="{gx0+32}" y2="{gy0+51}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+54}" class="note">W=16 Pollard rho (128/128, beta={p2b_sum["e2e_rho"]["ols_ops"]["beta"]:.3f}, ops30={p2b_sum["e2e_rho"]["ols_ops"]["ops30"]:.0f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (128 matched solves per method)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Cost S = ops / sqrt(N)</text>')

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
