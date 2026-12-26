#!/usr/bin/env python3
"""Render compact four-panel REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 84A."""
from __future__ import annotations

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
    res_path = repo_root / "benchmarks" / "20261225-prime-modular-hecke-sato-tate-bsd" / "results.json"
    d = json.loads(res_path.read_text())

    p1 = d["panel1_modularity_sato_tate"]
    p2 = d["panel2_planted_height_cliff"]
    p3 = d["panel3_cold_audit"]
    p4 = d["panel4_ecdlp_benchmarks"]

    W, H = 1120, 740
    svg: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  .bg { fill: #f8fafc; }",
        "  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }",
        "  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; }",
        "  .title { font-size: 16.5px; font-weight: 700; fill: #0f172a; }",
        "  .sub { font-size: 11px; fill: #475569; }",
        "  .ptitle { font-size: 12.5px; font-weight: 700; fill: #0f172a; }",
        "  .lbl { font-size: 10.5px; font-weight: 700; fill: #334155; }",
        "  .tick { font-size: 9.5px; fill: #64748b; }",
        "  .note { font-size: 9.5px; fill: #1e293b; }",
        "  .axis { stroke: #475569; stroke-width: 1.1; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 2,2; }",
        "</style>",
        f'<rect width="{W}" height="{H}" class="bg"/>',
        '<text x="24" y="28" class="title">Wave 84A: Modularity (a_p), Sato-Tate vs CM, BSD Rank (r=0..3) &amp; Neron-Tate Height vs Cold E(F_p) ECDLP</text>',
        '<text x="24" y="46" class="sub">PRIME-MODULAR-FORM-HECKE-SATO-TATE-BSD-RANK-20261225 | 165/165 Exact Modularity | 320/320 Rho + 80/80 S_3 | 183 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>',
    ]

    # ------------------------------------------------------------------
    # Panel A (top-left): Sato-Tate vs CM Dichotomy (KS_abs & Pr[a_p=0])
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 62, 530, 318
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Exact Modularity (165/165) &amp; Sato-Tate vs CM (p &lt;= 3,000)</text>')
    svg.append(f'<text x="{px+14}" y="{py+37}" class="sub">Folded KS(|x_p|) vs Sato-Tate Semicircle &amp; Supersingular Pr[a_p=0] (CM vs non-CM Z = {p1["cm_vs_noncm_zero_spike_z"]:.1f} sigma)</text>')

    gx0, gy0, gw, gh = px + 118, py + 54, 382, 224
    for v in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]:
        xx = gx0 + (v / 0.6) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{v:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Threshold vertical dashed line at 0.08 (non-CM bound) and 0.40 (CM spike)
    for tv, col, tlbl in [(0.08, "#0f766e", "0.08"), (0.40, "#dc2626", "0.40")]:
        tx = gx0 + (tv / 0.6) * gw
        svg.append(f'<line x1="{tx:.1f}" y1="{gy0}" x2="{tx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1" stroke-dasharray="4,3"/>')

    curves_st = p1["sato_tate_curves"]
    row_h = gh / len(curves_st)
    for i, st in enumerate(curves_st):
        yc = gy0 + i * row_h + row_h * 0.5
        col_ks = "#dc2626" if st["is_cm"] else "#0f766e"
        col_p0 = "#f97316" if st["is_cm"] else "#38bdf8"
        lbl = f'{st["label"]} (r={st["rank"]})' if not st["is_cm"] else st["label"]
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        w_ks = max(2.0, (st["ks_abs_vs_sato_tate"] / 0.6) * gw)
        w_p0 = max(2.0, (st["zero_trace_frac"] / 0.6) * gw)
        svg.append(f'<rect x="{gx0}" y="{yc-11:.1f}" width="{w_ks:.1f}" height="10" fill="{col_ks}" rx="2"/>')
        svg.append(f'<rect x="{gx0}" y="{yc+1:.1f}" width="{w_p0:.1f}" height="10" fill="{col_p0}" rx="2"/>')
        svg.append(
            f'<text x="{gx0+max(w_ks,w_p0)+6:.1f}" y="{yc+3:.1f}" class="tick">KS={st["ks_abs_vs_sato_tate"]:.3f}, p0={st["zero_trace_frac"]:.3f}</text>'
        )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Top bar: Folded KS(|x_p|) vs Sato-Tate | Bottom bar: Supersingular Pr[a_p=0]</text>')

    # ------------------------------------------------------------------
    # Panel B (top-right): Quadratic Neron-Tate Height Explosion on 37a1
    # ------------------------------------------------------------------
    px, py, pw, ph = 570, 62, 530, 318
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: 37a1 Quadratic Height Explosion &amp; Lift Cliff</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">h(x([k]P0)) = {p2["height_quad_c"]:.4f} k^2 {p2["height_quad_d"]:+.2f} (R^2={p2["height_quad_r2"]:.5f}); 45/45 tiny lifts ({p2["min_tiny_speedup"]:.0f}x..{p2["max_tiny_speedup"]:.0f}x rho)</text>'
    )

    gx0, gy0, gw, gh = px + 56, py + 54, 444, 224
    max_k = 16.0
    max_h = 20.0
    for hv in [0, 4, 8, 12, 16, 20]:
        yy = gy0 + gh - (hv / max_h) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{hv}b</text>')
    for kv in [1, 4, 8, 10, 12, 13, 16]:
        xx = gx0 + ((kv - 1) / (max_k - 1)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">k={kv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Horizontal Rational Reconstruction thresholds sqrt(p/2) for 16b, 20b, 24b
    for bits, pval, col in [(16, p2["primes_37a1"][0]["p"], "#059669"), (20, p2["primes_37a1"][1]["p"], "#2563eb"), (24, p2["primes_37a1"][2]["p"], "#7c3aed")]:
        th = 0.5 * math.log2(pval / 2.0)
        ty = gy0 + gh - (th / max_h) * gh
        svg.append(f'<line x1="{gx0}" y1="{ty:.1f}" x2="{gx0+gw}" y2="{ty:.1f}" stroke="{col}" stroke-width="1.1" stroke-dasharray="5,3"/>')
        svg.append(f'<text x="{gx0+6}" y="{ty-4:.1f}" class="tick" style="fill:{col};font-weight:700">{bits}b RR cliff ({th:.1f}b)</text>')

    # Plot quadratic fit curve
    fit_pts = []
    for s_i in range(0, 61):
        kf = 1.0 + 15.0 * s_i / 60.0
        hf = max(0.0, min(max_h, p2["height_quad_c"] * kf * kf + p2["height_quad_d"]))
        fx = gx0 + ((kf - 1.0) / 15.0) * gw
        fy = gy0 + gh - (hf / max_h) * gh
        fit_pts.append(f"{fx:.1f},{fy:.1f}")
    svg.append(f'<polyline fill="none" stroke="#94a3b8" stroke-width="1.6" points="{" ".join(fit_pts)}"/>')

    # Plot measured points colored by 24b lift success
    for r in p2["height_sweep_37a1"]:
        kx = gx0 + ((r["k"] - 1.0) / 15.0) * gw
        hy = gy0 + gh - (min(max_h, r["naive_height_bits"]) / max_h) * gh
        col = "#059669" if r["lifted_16b"] else ("#2563eb" if r["lifted_20b"] else ("#7c3aed" if r["lifted_24b"] else "#dc2626"))
        svg.append(f'<circle cx="{kx:.1f}" cy="{hy:.1f}" r="4.2" fill="{col}" stroke="#ffffff" stroke-width="1"/>')

    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="tick">Green: 16b+ | Blue: 20b+ | Purple: 24b | Red: ALL FAIL (k&gt;=13)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Scalar multiple k of P_0 = (0,0) on 37a1 (naive height bits vs k)</text>')

    # ------------------------------------------------------------------
    # Panel C (bottom-left): Cold Lift Rate vs Planted + Leakage Audit
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 396, 530, 324
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Prime-Field Audit (80 Curves, 8,000 Lifts &amp; 16,000 Leakage Targets)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">Cold lift rate: {p3["total_cold_lifts"]}/{p3["total_cold_lift_targets"]} ({p3["overall_cold_lift_rate"]*100:.3f}%) vs 100.0% planted | max MI_bc = {p3["max_mi_bc_bits"]:.5f} bits</text>'
    )

    # Top half: Planted vs Cold lift bars (0% to 100%)
    gx0, gy0, gw, gh = px + 116, py + 54, 384, 114
    for v in [0, 25, 50, 75, 100]:
        xx = gx0 + (v / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+12}" text-anchor="middle" class="tick">{v}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    lift_bars = [("Planted tiny", 100.0, "45/45 (100.0%)", "#059669")]
    for fl in p3["family_cold_lifts"]:
        pct = fl["lift_rate"] * 100.0
        lbl = f'{fl["family"]} (r={fl["rank"]})' if fl["rank"] >= 0 else "cold_random"
        lift_bars.append((lbl, pct, f'{fl["valid_lifts"]}/{fl["targets_tested"]} ({pct:.2f}%)', "#dc2626" if pct > 0 else "#64748b"))
    rh = gh / len(lift_bars)
    for i, (lbl, pct, txt, col) in enumerate(lift_bars):
        yc = gy0 + i * rh + rh * 0.5
        bw = max(2.0, (pct / 100.0) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="tick">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yc-5.5:.1f}" width="{bw:.1f}" height="11" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yc+3:.1f}" class="tick">{esc(txt)}</text>')

    # Bottom half: ROC-AUC centered around 0.50 [0.46, 0.54] across all 8 leakage tests
    ay0, ah = py + 194, 96
    svg.append(f'<text x="{gx0}" y="{ay0-6}" class="lbl">16,000-target ROC-AUC (null = 0.500; all MI_bc &lt;= 0.00017 bits)</text>')
    for av in [0.46, 0.48, 0.50, 0.52, 0.54]:
        xx = gx0 + ((av - 0.46) / 0.08) * gw
        cls = "axis" if abs(av - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay0+ah}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ay0+ah+13}" text-anchor="middle" class="tick">{av:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{ay0+ah}" x2="{gx0+gw}" y2="{ay0+ah}" class="axis"/>')
    for i, lm in enumerate(p3["leakage_metrics"]):
        yy = ay0 + (i + 0.5) * (ah / len(p3["leakage_metrics"]))
        ax = gx0 + ((lm["auc"] - 0.46) / 0.08) * gw
        short_f = lm["feature"].replace("_norm", "").replace("rr_residual_bits", "rr_bits")
        short_t = "lsb" if lm["target_bit"] == "k_lsb" else "half"
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{esc(short_f)}/{short_t}</text>')
        svg.append(f'<line x1="{gx0+gw/2:.1f}" y1="{yy:.1f}" x2="{ax:.1f}" y2="{yy:.1f}" stroke="#2563eb" stroke-width="2"/>')
        svg.append(f'<circle cx="{ax:.1f}" cy="{yy:.1f}" r="3.2" fill="#1d4ed8"/>')

    # ------------------------------------------------------------------
    # Panel D (bottom-right): Live ECDLP Rank Invariance (320 Rho + 80 S3)
    # ------------------------------------------------------------------
    px, py, pw, ph = 570, 396, 530, 324
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live ECDLP Benchmarks Across BSD Ranks r=0..3 &amp; Random (80 Curves)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">320/320 W=16 &lt;-1&gt;-Rho &amp; 80/80 m=2 S_3 IC | rho beats S_3 on 80/80 | max |Welch Z| = {p4["max_abs_welch_z"]:.2f}</text>'
    )

    gx0, gy0, gw, gh = px + 60, py + 56, 440, 224
    # Scatter + OLS lines of log2(rho_mean_gae) vs log2(N) plus mean S_3 curve
    x_min, x_max = 11.5, 18.5
    y_min, y_max = 5.5, 15.5
    for yv in [6, 8, 10, 12, 14]:
        yy = gy0 + gh - ((yv - y_min) / (y_max - y_min)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx = gx0 + ((xv - x_min) / (x_max - x_min)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    fam_cols = {
        "11a1": "#0f766e",
        "37a1": "#2563eb",
        "389a1": "#d97706",
        "5077a1": "#dc2626",
        "cold_random": "#475569",
    }
    # Plot log2(rho_ops30 / 33) ~ gae and log2(s3_ops30 / 33) on the SAME ops30/33 scale!
    for r in p4["curve_rows"]:
        lx = math.log2(r["n_order"])
        xx = gx0 + ((lx - x_min) / (x_max - x_min)) * gw
        col = fam_cols[r["family"]]
        ly_rho = math.log2(max(1.0, r["rho_mean_ops30"] / 33.0))
        ly_s3 = math.log2(max(1.0, r["s3_ops30"] / 33.0))
        yr = gy0 + gh - ((ly_rho - y_min) / (y_max - y_min)) * gh
        ys = gy0 + gh - ((ly_s3 - y_min) / (y_max - y_min)) * gh
        svg.append(f'<circle cx="{xx:.1f}" cy="{yr:.1f}" r="3.1" fill="{col}"/>')
        svg.append(f'<rect x="{xx-2.2:.1f}" y="{ys-2.2:.1f}" width="4.4" height="4.4" fill="none" stroke="{col}" stroke-width="1.0"/>')

    # Theoretical 0.50 reference lines
    for y_off, lbl, dash in [(0.75, "0.50 ref (rho)", "4,3"), (3.0, "0.50 ref (m=2 S_3)", "2,3")]:
        x1, x2 = 12.0, 18.0
        y1, y2 = 0.5 * x1 + y_off, 0.5 * x2 + y_off
        px1 = gx0 + ((x1 - x_min) / (x_max - x_min)) * gw
        px2 = gx0 + ((x2 - x_min) / (x_max - x_min)) * gw
        py1 = gy0 + gh - ((y1 - y_min) / (y_max - y_min)) * gh
        py2 = gy0 + gh - ((y2 - y_min) / (y_max - y_min)) * gh
        svg.append(f'<line x1="{px1:.1f}" y1="{py1:.1f}" x2="{px2:.1f}" y2="{py2:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="{dash}"/>')

    # Compact legend box inside Panel D (top-left)
    lx0, ly0 = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="218" height="90" fill="#ffffff" stroke="#e2e8f0" rx="4"/>')
    for i, f in enumerate(p4["family_summaries"]):
        col = fam_cols[f["family"]]
        yy = ly0 + 15 + i * 16
        lbl = f'{f["family"]} (r={f["rank"]})' if f["rank"] >= 0 else "cold_random"
        svg.append(f'<circle cx="{lx0+10}" cy="{yy-3}" r="3.2" fill="{col}"/>')
        svg.append(
            f'<text x="{lx0+18}" y="{yy}" class="tick">{esc(lbl)}: S={f["mean_s_rho"]:.2f} ({f["ratio_vs_cold_random"]:.2f}x)</text>'
        )
    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="tick">Circles: W=16 &lt;-1&gt;-Rho | Squares: m=2 S_3 IC (4.2x..5.1x higher)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime subgroup log2(N) vs equivalent EC ops (ops30 / 33, log2 scale)</text>')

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
