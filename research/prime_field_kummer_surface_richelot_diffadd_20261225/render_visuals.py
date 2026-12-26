#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-kummer-surface-richelot-diffadd/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-kummer-surface-richelot-diffadd" / "results.json"
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    W, H = 1200, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  .bg { fill: #ffffff; }",
        "  .card { fill: #f8fafc; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }",
        "  .title { font-family: 'DejaVu Sans', Arial, sans-serif; font-size: 17px; font-weight: 700; fill: #0f172a; }",
        "  .sub { font-family: 'DejaVu Sans', Arial, sans-serif; font-size: 11.5px; fill: #475569; }",
        "  .ptitle { font-family: 'DejaVu Sans', Arial, sans-serif; font-size: 13.5px; font-weight: 700; fill: #1e293b; }",
        "  .lbl { font-family: 'DejaVu Sans', Arial, sans-serif; font-size: 10.5px; fill: #334155; }",
        "  .tick { font-family: 'DejaVu Sans', Arial, sans-serif; font-size: 9.5px; fill: #475569; }",
        "  .note { font-family: 'DejaVu Sans', Arial, sans-serif; font-size: 9.8px; fill: #1e293b; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 0.9; }",
        "  .axis { stroke: #64748b; stroke-width: 1.2; }",
        "</style>",
        f'<rect x="0" y="0" width="{W}" height="{H}" class="bg"/>',
        f'<text x="24" y="30" class="title">Wave 66D: Prime-Field (2,2)-Richelot Gluing, Kummer Quartic K(C) in P^3, &amp; Diff-Add Audit</text>',
        f'<text x="24" y="48" class="sub">15 Split Curves (14..22b, 3,840/3,840 Exact), 30/30 Forward &amp; 72/72 Reverse Live Solves, 110 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>',
    ]

    # ------------------------------------------------------------------
    # Panel A (top-left): Forward vs Reverse Scaling (log2 ops vs bits)
    # ------------------------------------------------------------------
    px, py, pw, ph = 24, 64, 566, 356
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+24}" class="ptitle">A. Forward Split Speedup vs Reverse Gaudry g=2 Degradation [pcc:unverified]</text>')

    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 102
    x_min, x_max = 11.5, 20.5
    y_min, y_max = 4.5, 21.0

    def tx_a(b: float) -> float:
        return gx0 + (b - x_min) / (x_max - x_min) * gw

    def ty_a(l2: float) -> float:
        return gy0 + gh - (l2 - y_min) / (y_max - y_min) * gh

    for yv in [6, 9, 12, 15, 18, 21]:
        yy = ty_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx = tx_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    fwd = p1["forward_by_bit"]
    ic = p2["live_ic_by_bit"]
    series = [
        ("Generic Jac(C) Rho", "#dc2626", "4,3", [(r["bits"], math.log2(r["mean_generic_ops"])) for r in fwd], f'm={p1["forward_generic_ols_slope"]:.2f}'),
        ("Rev Gaudry Classic-FB", "#9333ea", "", [(r["bits"], math.log2(r["mean_cls_ops"])) for r in ic], f'm={p2["classic_fb_ols_slope"]:.2f}'),
        ("Rev Gaudry Opt-FB", "#ea580c", "", [(r["bits"], math.log2(r["mean_opt_ops"])) for r in ic], f'm={p2["opt_fb_ols_slope"]:.2f}'),
        ("Forward Split-Jac (Phi)", "#0284c7", "", [(r["bits"], math.log2(r["mean_split_ops"])) for r in fwd], f'm={p1["forward_split_ols_slope"]:.2f}'),
        ("Cold E1 W=16 Rho", "#16a34a", "", [(r["bits"], math.log2(r["mean_rho_ops"])) for r in ic], f'm={p2["rho_ols_slope"]:.2f}'),
    ]
    for name, col, dash, pts, sl in series:
        poly = " ".join(f"{tx_a(x):.1f},{ty_a(y):.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline points="{poly}" fill="none" stroke="{col}" stroke-width="2.3"{da}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{tx_a(x):.1f}" cy="{ty_a(y):.1f}" r="3.4" fill="{col}"/>')

    # Legend inside Panel A top-left
    lx, ly = gx0 + 8, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="212" height="86" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (name, col, dash, _, sl) in enumerate(series):
        yy = ly + 15 + idx * 15.5
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy-3:.1f}" x2="{lx+26}" y2="{yy-3:.1f}" stroke="{col}" stroke-width="2.4"{da}/>')
        svg.append(f'<text x="{lx+32}" y="{yy:.1f}" class="tick" style="font-weight:600">{esc(name)} ({sl})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Field Size (bits) | 20b Fwd Gain: {p1["forward_20b_op_speedup"]:.1f}x | 18b Rev Penalty: {p2["penalty_18b_classic_vs_rho"]:.0f}x</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Mean Total Group / Trial Ops (log2)</text>')

    # ------------------------------------------------------------------
    # Panel B (top-right): Mumford Smoothness Census (61,440 samples)
    # ------------------------------------------------------------------
    px, py, pw, ph = 610, 64, 566, 356
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+24}" class="ptitle">B. g=2 Mumford Smoothness Rate (|B|/p=0.125, 61,440 Samples) [pcc:unverified]</text>')

    gx0, gy0, gw, gh = px + 148, py + 52, pw - 178, ph - 104
    bars_b = [
        ("Theory (B/p)^2 / 2", p2["smooth_theory_rate"], "#64748b", "0.781% (quad floor)"),
        ("Uniform Jac(C)", p2["smooth_unif_rate"], "#0284c7", f'{100*p2["smooth_unif_rate"]:.3f}% ({p2["smooth_unif_enrichment"]:.2f}x)'),
        ("Rev Companion (E1xE2)", p2["smooth_comp_rate"], "#16a34a", f'{100*p2["smooth_comp_rate"]:.3f}% ({p2["smooth_comp_enrichment"]:.2f}x)'),
        ("Pure E1 Prefix FB", p2["smooth_pure_prefix_rate"], "#ea580c", f'{100*p2["smooth_pure_prefix_rate"]:.3f}% (no gain)'),
        ("Pure E1 iota-Closed FB", p2["smooth_pure_iota_rate"], "#dc2626", f'{100*p2["smooth_pure_iota_rate"]:.2f}% (100% wt-1 degen)'),
    ]
    max_b = 0.072
    gap = gh / len(bars_b)
    bh = gap * 0.56
    for i, (lbl, val, col, ann) in enumerate(bars_b):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = (val / max_b) * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{max(bw, 2.0):.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="tick" style="font-weight:700">{esc(ann)}</text>')
    # Vertical reference line at theory
    tx_th = gx0 + (p2["smooth_theory_rate"] / max_b) * gw
    svg.append(f'<line x1="{tx_th:.1f}" y1="{gy0}" x2="{tx_th:.1f}" y2="{gy0+gh}" stroke="#334155" stroke-width="1.2" stroke-dasharray="3,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Smooth Hit Fraction | Pure Prime-Order E1 (5 curves): 0 asym, 100% wt-1 sym</text>')

    # ------------------------------------------------------------------
    # Panel C (bottom-left): 8-Feature Kummer P^3 & 16-Trope Audit
    # ------------------------------------------------------------------
    px, py, pw, ph = 24, 438, 566, 356
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+24}" class="ptitle">C. Kummer P^3 &amp; 16-Trope Audit: Subgroup Bias vs Zero k-Leakage [pcc:unverified]</text>')

    gx0, gy0, gw, gh = px + 132, py + 48, pw - 158, ph - 100
    feats = p2["kummer_features"]
    short_names = {
        "cf_k2_norm": "CF K2/(K1 p)",
        "cf_k3_norm": "CF K3/(K1 p)",
        "cf_k4_norm": "CF K4/(K1 p)",
        "trope_winf_leg_mean": "5 Trope (wi,inf)",
        "trope_pair_leg_mean": "10 Trope (wi,wj)",
        "trope_all15_plus1": "All 15 Tropes +1",
        "sq_kummer_y_over_x": "Sq Kummer Y/X",
        "tors2_x_collision": "2-Tors x-Collis",
    }
    # Plot AUC(k) centered at 0.50 on [0.44, 0.56] AND annotate |Z_sub| right on each row!
    x_lo, x_hi = 0.44, 0.56
    def tx_c(v: float) -> float:
        return gx0 + (v - x_lo) / (x_hi - x_lo) * gw

    for xv in [0.45, 0.48, 0.50, 0.52, 0.55]:
        xx = tx_c(xv)
        col = "#334155" if abs(xv - 0.50) < 1e-6 else "#e2e8f0"
        da = ' stroke-dasharray="3,3"' if abs(xv - 0.50) < 1e-6 else ""
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0"{da}/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    # Null band [0.48, 0.52]
    svg.append(f'<rect x="{tx_c(0.48):.1f}" y="{gy0}" width="{tx_c(0.52)-tx_c(0.48):.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.45"/>')

    row_h = gh / len(feats)
    for i, f in enumerate(feats):
        yy = gy0 + i * row_h + row_h * 0.5
        lbl = short_names.get(f["feature"], f["feature"])
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick" style="font-weight:600">{esc(lbl)}</text>')
        a_lsb = f["auc_k_lsb"]
        a_msb = f["auc_k_msb"]
        svg.append(f'<circle cx="{tx_c(a_lsb):.1f}" cy="{yy-3:.1f}" r="3.6" fill="#0284c7"/>')
        svg.append(f'<circle cx="{tx_c(a_msb):.1f}" cy="{yy+3:.1f}" r="3.6" fill="#ea580c"/>')
        zsub = abs(f["z_sub_vs_unif"])
        zcol = "#dc2626" if zsub > 20 else "#475569"
        svg.append(f'<text x="{gx0+gw-2:.1f}" y="{yy+3:.1f}" text-anchor="end" class="tick" style="fill:{zcol};font-weight:700">|Z_sub|={zsub:.1f}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">ROC AUC vs Secret k (Blue=LSB, Orange=MSB; max R^2={p2["kummer_max_scalar_r2"]:.5f}, 15 Tropes=+1.000)</text>')

    # ------------------------------------------------------------------
    # Panel D (bottom-right): Projective Step Cost & 32 -> 2 Symmetry Collapse
    # ------------------------------------------------------------------
    px, py, pw, ph = 610, 438, 566, 356
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+24}" class="ptitle">D. Projective Step Cost (M+S &amp; ns) &amp; 32-&gt;2 Symmetry Collapse [pcc:unverified]</text>')

    gx0, gy0, gw, gh = px + 148, py + 52, pw - 178, ph - 142
    bars_d = [
        ("Montgomery E1 xDBLADD", p3["mont_xdbladd_mulsq_per_step"], p3["mont_xdbladd_ns_per_step"], "#16a34a"),
        ("Native E1 Jac madd", p3["jac_madd_mulsq_per_step"], p3["jac_madd_ns_per_step"], "#0284c7"),
        ("Gaudry Kummer xADD", p3["kummer_xadd_mulsq_per_step"], p3["kummer_xadd_ns_per_step"], "#ea580c"),
        ("Gaudry Kummer xDBLADD", p3["kummer_xdbladd_mulsq_per_step"], p3["kummer_xdbladd_ns_per_step"], "#dc2626"),
    ]
    max_d = 34.0
    gap_d = gh / len(bars_d)
    bh_d = gap_d * 0.56
    for i, (lbl, msq, ns, col) in enumerate(bars_d):
        yy = gy0 + i * gap_d + (gap_d - bh_d) / 2.0
        bw = (msq / max_d) * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+bh_d/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh_d:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh_d/2+3:.1f}" class="tick" style="font-weight:700">{msq:.0f} M+S ({ns:.1f} ns)</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Summary callout box inside Panel D bottom
    bx, by, bw_box, bh_box = px + 18, gy0 + gh + 18, pw - 36, 56
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw_box}" height="{bh_box}" fill="#fff7ed" stroke="#fdba74" rx="5"/>')
    svg.append(f'<text x="{bx+12}" y="{by+19}" class="note" style="font-weight:700;fill:#9a3412">2-Torsion Symmetry Collapse (15/15 Curves, 1,000/1,000 Parity):</text>')
    svg.append(f'<text x="{bx+12}" y="{by+35}" class="tick">hat_Phi(&lt;G1&gt;) cap Jac[2] = {{O}} (0 hits, 0/225 translates preserve &lt;G1&gt;) =&gt; |Aut(K)|=32 collapses to {{+-1}} (order 2).</text>')
    svg.append(f'<text x="{bx+12}" y="{by+49}" class="tick">Kummer xDBLADD costs {p3["kummer_vs_mont_mulsq_ratio"]:.2f}x M+S ({p3["kummer_vs_mont_wall_ratio"]:.2f}x wall) vs Montgomery E1 with ZERO asymptotic gain.</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
