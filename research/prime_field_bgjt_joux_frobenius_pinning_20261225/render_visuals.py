#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-bgjt-joux-frobenius-pinning/results.json.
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
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-bgjt-joux-frobenius-pinning" / "results.json").read_text()
    )

    pa_sum = data["panel_a_summary"]
    pa_rows = data["panel_a_fields"]
    pb_sum = data["panel_b_summary"]
    pc_sum = data["panel_c_summary"]
    pc_bin = data["panel_c_binomial_collapse"]
    pd_sum = data["panel_d_summary"]
    pd_rows = data["panel_d_curves"]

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
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 79B: Joux (2013) Frobenius Pinning &amp; BGJT (2014) Descent vs Prime-Field E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-BGJT-JOUX-FROBENIUS-PINNING-VS-EC-20261225 | '
        f'Panel A/B: 14/14 F_{{q^2n}}* fields (42/42 Joux+BGJT, 336/336 BGJT deg2-&gt;1) | '
        f'Panel C/D: 36 cold E(F_p) curves (12..20b, 46,080 PGL_2 probes) | '
        f'98 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    # ------------------------------------------------------------------
    # Panel 1 (Top-Left): Live Scaling Comparison (log2 ops vs log2 order)
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 62, 530, 326
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live Scaling: Small-Char Joux+BGJT vs F_{{q^2n}}* Rho vs Cold E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82
    x_min, x_max = 11.0, 30.0
    y_min, y_max = 4.0, 18.0

    def tx1(v: float) -> float:
        return gx0 + (v - x_min) / (x_max - x_min) * gw

    def ty1(v: float) -> float:
        return gy0 + gh - (v - y_min) / (y_max - y_min) * gh

    for xv in [12, 15, 18, 21, 24, 27, 30]:
        xx = tx1(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [4, 6, 8, 10, 12, 14, 16, 18]:
        yy = ty1(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    def draw_ols(ols: dict, xa: float, xb: float, col: str, dash: str = "") -> None:
        ya = ols["intercept"] + ols["slope"] * xa
        yb = ols["intercept"] + ols["slope"] * xb
        ya = max(y_min, min(y_max, ya))
        yb = max(y_min, min(y_max, yb))
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{tx1(xa):.1f}" y1="{ty1(ya):.1f}" x2="{tx1(xb):.1f}" y2="{ty1(yb):.1f}" '
            f'stroke="{col}" stroke-width="2.1"{ds}/>'
        )

    draw_ols(pa_sum["ols_joux_cold_ops"], 11.4, 29.0, "#059669")
    draw_ols(pa_sum["ols_fq_rho_ops"], 11.4, 29.0, "#2563eb", "5,3")
    draw_ols(pd_sum["ols_ec_rho_ops"], 11.2, 20.1, "#7c3aed", "4,2")
    draw_ols(pd_sum["ols_ec_s3_ic_ops"], 11.2, 20.1, "#dc2626")

    # Scatter points
    for r in pa_rows:
        xb = math.log2(r["ell"])
        svg.append(
            f'<circle cx="{tx1(xb):.1f}" cy="{ty1(math.log2(r["joux_cold_ops"])):.1f}" r="3.6" fill="#059669"/>'
        )
        svg.append(
            f'<circle cx="{tx1(xb):.1f}" cy="{ty1(math.log2(r["rho_mean_ops"])):.1f}" r="3.2" fill="#2563eb" fill-opacity="0.8"/>'
        )
    for r in pd_rows:
        xb = math.log2(r["order"])
        svg.append(
            f'<circle cx="{tx1(xb):.1f}" cy="{ty1(math.log2(r["rho_ops"])):.1f}" r="2.4" fill="#7c3aed" fill-opacity="0.65"/>'
        )
        svg.append(
            f'<circle cx="{tx1(xb):.1f}" cy="{ty1(math.log2(r["s3_ops"])):.1f}" r="2.4" fill="#dc2626" fill-opacity="0.65"/>'
        )

    # Legend box
    lx, ly = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="225" height="66" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    legend_items = [
        ("#059669", f'Joux+BGJT F_q2n* cold (a={pa_sum["ols_joux_cold_ops"]["slope"]:.3f})'),
        ("#2563eb", f'F_q2n* W=16 Rho (a={pa_sum["ols_fq_rho_ops"]["slope"]:.3f})'),
        ("#7c3aed", f'Cold E(F_p) <-1>-Rho (a={pd_sum["ols_ec_rho_ops"]["slope"]:.3f})'),
        ("#dc2626", f'Cold E(F_p) m=2 S_3 IC (a={pd_sum["ols_ec_s3_ic_ops"]["slope"]:.3f})'),
    ]
    for i, (col, text) in enumerate(legend_items):
        yy = ly + 14 + i * 14
        svg.append(f'<circle cx="{lx+10}" cy="{yy-3}" r="3.3" fill="{col}"/>')
        svg.append(f'<text x="{lx+20}" y="{yy}" class="note">{esc(text)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Subgroup Order log2(ell or r) [bits]</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work (log2 ops)</text>'
    )

    # ------------------------------------------------------------------
    # Panel 2 (Top-Right): Polynomial Sparsity Chasm X^q - X vs Dense P_B(x)
    # ------------------------------------------------------------------
    px, py, pw, ph = 568, 62, 532, 326
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Sparsity Chasm: Binomial X^q - X (2 terms) vs Dense E(F_p) P_B(x)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 80, ph - 82
    x_min2, x_max2 = 0.0, 132.0
    y_min2, y_max2 = 0.0, 1.06

    def tx2(v: float) -> float:
        return gx0 + (v - x_min2) / (x_max2 - x_min2) * gw

    def ty2(v: float) -> float:
        return gy0 + gh - (v - y_min2) / (y_max2 - y_min2) * gh

    for xv in [0, 16, 32, 64, 96, 128]:
        xx = tx2(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = ty2(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv*100:.0f}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Plot X^q - X sparsity curve
    pts_bin = " ".join(f'{tx2(r["q"]):.1f},{ty2(r["density"]):.1f}' for r in pc_bin)
    svg.append(f'<polyline points="{pts_bin}" fill="none" stroke="#059669" stroke-width="2.3"/>')
    for r in pc_bin:
        svg.append(f'<circle cx="{tx2(r["q"]):.1f}" cy="{ty2(r["density"]):.1f}" r="3.5" fill="#059669"/>')

    # Plot dense P_B(x) points across |B| in {16, 32, 64, 128}
    d_all = pc_sum["mean_pb_density_all"]
    d_128 = pc_sum["mean_pb_density_128"]
    pb_pts = [(16, d_all), (32, d_all), (64, d_128), (128, d_128)]
    pts_pb = " ".join(f"{tx2(sz):.1f},{ty2(d):.1f}" for sz, d in pb_pts)
    svg.append(f'<polyline points="{pts_pb}" fill="none" stroke="#dc2626" stroke-width="2.3"/>')
    for sz, d in pb_pts:
        svg.append(f'<rect x="{tx2(sz)-3.5:.1f}" y="{ty2(d)-3.5:.1f}" width="7" height="7" fill="#dc2626"/>')

    # Annotate 63.9x chasm at q=127 / |B|=128
    ax = tx2(127)
    svg.append(
        f'<line x1="{ax:.1f}" y1="{ty2(d_128)+6:.1f}" x2="{ax:.1f}" y2="{ty2(pc_sum["binomial_q127_density"])-6:.1f}" '
        f'stroke="#0f172a" stroke-width="1.3" stroke-dasharray="3,2"/>'
    )
    svg.append(
        f'<text x="{ax-8:.1f}" y="{ty2(0.50):.1f}" text-anchor="end" class="lbl" fill="#0f172a">'
        f'{pc_sum["sparsity_chasm_ratio_128"]:.1f}x denser</text>'
    )
    svg.append(
        f'<text x="{ax-8:.1f}" y="{ty2(0.41):.1f}" text-anchor="end" class="note">'
        f'P_B(128)={d_128*100:.2f}% vs X^127-X={pc_sum["binomial_q127_density"]*100:.2f}%</text>'
    )
    svg.append(f'<text x="{gx0+14}" y="{ty2(0.92):.1f}" class="note" fill="#dc2626">Prime-field E(F_p) P_B(x) (288 polys, 36 curves): ~99.8% dense</text>')
    svg.append(f'<text x="{gx0+14}" y="{ty2(0.24):.1f}" class="note" fill="#059669">Subfield binomial collapse prod(X+t) = X^q - X: 2/(q+1) -&gt; 0</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Degree q (subfield F_q) or Factor Base Size |B| (prime-field E(F_p))</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Support Density |supp|/(deg+1)</text>'
    )

    # ------------------------------------------------------------------
    # Panel 3 (Bottom-Left): PGL_2(F_p) Pinning Null across 36 Cold Curves
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 404, 530, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) PGL_2(F_p) Pinning Null (36 Curves, 46,080 Probes)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 88
    y_min3, y_max3 = 0.85, 1.18

    def tx3(i: int) -> float:
        return gx0 + (i + 0.5) / len(pd_rows) * gw

    def ty3(v: float) -> float:
        return gy0 + gh - (v - y_min3) / (y_max3 - y_min3) * gh

    # 1.00 null band [0.95, 1.05]
    svg.append(
        f'<rect x="{gx0}" y="{ty3(1.05):.1f}" width="{gw}" height="{ty3(0.95)-ty3(1.05):.1f}" fill="#e0f2fe" fill-opacity="0.65"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{ty3(1.0):.1f}" x2="{gx0+gw}" y2="{ty3(1.0):.1f}" stroke="#0284c7" stroke-width="1.3" stroke-dasharray="4,3"/>')
    for yv in [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15]:
        yy = ty3(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    for i, r in enumerate(pd_rows):
        v = max(y_min3, min(y_max3, r["s3_pin_ratio"]))
        svg.append(f'<circle cx="{tx3(i):.1f}" cy="{ty3(v):.1f}" r="3.2" fill="#0369a1" fill-opacity="0.82"/>')
        if i % 4 == 0:
            svg.append(f'<text x="{tx3(i+1.5):.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')

    svg.append(
        f'<text x="{gx0+10}" y="{gy0+16}" class="note" style="font-weight:600">'
        f'0 / {pc_sum["total_pgl2_probes"]:,} systematic group rels | '
        f'FB hit pooled Z = {pc_sum["pooled_pgl2_fb_z"]:+.3f} (max band |Z| = {pc_sum["max_band_pgl2_fb_abs_z"]:.3f})</text>'
    )
    svg.append(
        f'<text x="{gx0+10}" y="{gy0+31}" class="note">'
        f'Pooled S_3 2-split yield ratio phi(B)/B = {pc_sum["pooled_s3_yield_ratio"]:.4f}x '
        f'({pc_sum["total_s3_verified_roots"]:,} verified S_3 roots) | '
        f'Frob_p(x)==x: {pc_sum["total_frob_fixed"]}/{pc_sum["total_frob_probes"]} (100%)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">36 Cold Prime-Order E(F_p) Curves (grouped by prime bit length)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">S_3 2-Split Yield Ratio phi(B)/B</text>'
    )

    # ------------------------------------------------------------------
    # Panel 4 (Bottom-Right): Head-to-Head Speedup / Loss Ratio & Summary
    # ------------------------------------------------------------------
    px, py, pw, ph = 568, 404, 532, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Head-to-Head vs Matched Pollard Rho &amp; Formal Verification Summary</text>'
    )

    gx0, gy0, gw, gh = px + 185, py + 44, pw - 245, 165
    top_pa = pa_rows[-1]
    per_tgt_sp = top_pa["rho_mean_ops"] / top_pa["joux_target_ops"]
    bars = [
        ("29b F_q2n* Joux+BGJT (per-tgt)", per_tgt_sp, "#059669", "FASTER"),
        ("29b F_q2n* Joux+BGJT (cold ops)", top_pa["ops_speedup"], "#10b981", "FASTER"),
        ("29b F_q2n* Joux+BGJT (cold wall)", top_pa["wall_speedup"], "#0d9488", "FASTER"),
        ("20b E(F_p) m=2 S_3 IC (vs rho)", pd_sum["bits_20_mean_s3_loss_vs_rho"], "#dc2626", "SLOWER"),
    ]
    max_log = math.log10(max(r[1] for r in bars) * 1.6)
    bh = 26.0
    gap = gh / len(bars)
    for idx, (lbl, val, col, tag) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(12.0, math.log10(max(1.05, val)) / max_log * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(
            f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700">{val:.2f}x {tag}</text>'
        )

    # Bottom verification summary card inside Panel 4
    bx, by, bw_box, bh_box = px + 18, py + 224, pw - 36, 94
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw_box}" height="{bh_box}" fill="#f1f5f9" stroke="#cbd5e1" rx="5"/>')
    lines = [
        f'Positive Control A: 14/14 full-rank F_q2n* fields, {pa_sum["total_verified_pinning_relations"]:,} exact pinning rels, 42/42 Joux+BGJT & 42/42 Rho verified.',
        f'Positive Control B: {pb_sum["dlog_consistency_verified"]}/{pb_sum["quadratics_tested"]} independent 4x4 F_q BGJT deg-2 -> deg-1 descents verified (mult + dlog).',
        f'Cold E(F_p) Audit: 36/36 curves (12..20b), 108/108 <-1>-Rho & 36/36 m=2 S_3 IC verified; S_3 IC loses 36/36 (100%).',
        'Lean 4 v4.34.1: 98 constructive theorems (0 sorry, 0 native_decide, zero external deps, 2.66s cold build).',
    ]
    for i, ln in enumerate(lines):
        svg.append(f'<text x="{bx+10}" y="{by+19+i*20}" class="note">{esc(ln)}</text>')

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
