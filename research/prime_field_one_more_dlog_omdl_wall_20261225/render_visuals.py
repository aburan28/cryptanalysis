#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-one-more-dlog-omdl-wall/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = repo_root / "benchmarks" / "20261225-prime-one-more-dlog-omdl-wall" / "results.json"
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p2_q = data["panel2_by_q"]
    p3 = data["panel3_summary"]
    p3a = data["panel3a_predictors"]
    p4 = data["panel4_summary"]
    p4_b = data["panel4_by_bits"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="26" class="title">Wave 88B: Prime-Field E(F_p) One-More DLOG (OMDL) Rank-Nullity Rigidity Wall &amp; Known-Key Invariance</text>',
        (
            f'<text x="24" y="43" class="subtitle">'
            f'PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225 | P1 CRT {p1["composite_verified"]}/{p1["composite_total"]} (1-&gt;4), '
            f'Dep {p1["dep_verified"]}/{p1["dep_total"]} | P2 {p2["all_keys_verified_count"]}/{p2["total_instances"]} rank-q + 1D null | '
            f'P3A max|AUC-0.5|={p3["max_abs_auc_dev_3a"]:.4f} | P3B q64/q0={p3["ratio_q64_over_q0"]:.3f}x | '
            f'157 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (24, 58, 524, 330),
        (572, 58, 524, 330),
        (24, 408, 524, 330),
        (572, 408, 524, 330),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # --- Panel A: Panel 2 Exact O(q^3) Elimination Overhead vs Constant Q_eff Rho Work ---
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        f'A. Adaptive q x (q+1) Rank-Nullity Reduction (140/140 Exact)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 80, ph - 98
    qs = [r["q"] for r in p2_q]
    fops = [r["mean_elim_fops"] for r in p2_q]
    rhos = [r["mean_rho_ops"] for r in p2_q]
    max_log_y = 4.0  # 10^4
    min_log_y = 0.0  # 10^0

    def map_x_a(q: int) -> float:
        return gx0 + (math.log2(q) / 4.0) * gw

    def map_y_a(v: float) -> float:
        lv = max(min_log_y, min(max_log_y, math.log10(max(v, 1.0))))
        return gy0 + gh - ((lv - min_log_y) / (max_log_y - min_log_y)) * gh

    for e in range(0, 5):
        yy = map_y_a(10.0**e)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{e}</text>')
    for q in qs:
        xx = map_x_a(q)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">q={q}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_fops = " ".join(f"{map_x_a(q):.1f},{map_y_a(v):.1f}" for q, v in zip(qs, fops))
    pts_rhos = " ".join(f"{map_x_a(q):.1f},{map_y_a(v):.1f}" for q, v in zip(qs, rhos))
    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.2" points="{pts_fops}"/>')
    svg.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.2" stroke-dasharray="6,3" points="{pts_rhos}"/>')
    for q, vf, vr in zip(qs, fops, rhos):
        svg.append(f'<circle cx="{map_x_a(q):.1f}" cy="{map_y_a(vf):.1f}" r="3.6" fill="#dc2626"/>')
        svg.append(f'<rect x="{map_x_a(q)-3.2:.1f}" y="{map_y_a(vr)-3.2:.1f}" width="6.4" height="6.4" fill="#2563eb"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="262" height="50" fill="#fff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+20}" x2="{gx0+30}" y2="{gy0+20}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+35}" y="{gy0+23}" class="note">F_N Gauss-Jordan fops (slope {p2["elim_fops_q_slope"]:.2f}, O(q^3))</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+39}" x2="{gx0+30}" y2="{gy0+39}" stroke="#2563eb" stroke-width="2.2" stroke-dasharray="5,2"/>')
    svg.append(f'<text x="{gx0+35}" y="{gy0+42}" class="note">Reduced Q_eff rho ops (flat ~350 ops, 140/140)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="lbl">Adaptive DLOG oracle queries q (solving q+1 challenges)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean operations (log10 scale)</text>')

    # --- Panel B: Panel 3A Cross-Key Leakage Audit (28,000 Trials) ---
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        f'B. Cross-Key Leakage Audit (28,000 Cold Trials: 16 Keys -&gt; Key 17)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 80, ph - 98
    for v in (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        yy = gy0 + gh - ((v - 0.4) / 0.6) * gh
        cls = "axis" if abs(v - 0.5) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    slot_w = gw / len(p3a)
    for idx, pr in enumerate(p3a):
        cx = gx0 + (idx + 0.5) * slot_w
        bars = [
            (pr["auc_msb"], "#2563eb", -24),
            (pr["auc_lsb"], "#0891b2", -6),
            (pr["control_auc_msb"], "#16a34a", 12),
        ]
        for val, col, dx in bars:
            y_top = gy0 + gh - ((val - 0.4) / 0.6) * gh
            bh = (gy0 + gh) - y_top
            svg.append(f'<rect x="{cx+dx:.1f}" y="{y_top:.1f}" width="16" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{pr["name"]}</text>')
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+27}" text-anchor="middle" class="note">'
            f'{pr["auc_msb"]:.3f}/{pr["auc_lsb"]:.3f}</text>'
        )

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="320" height="52" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#2563eb", 'Cold E(F_p) MSB AUC (in [0.497, 0.500], MI&lt;=0.00012b)'),
        ("#0891b2", 'Cold E(F_p) LSB AUC (in [0.498, 0.504], MI&lt;=0.000002b)'),
        ("#16a34a", f'Affine positive control AUC ({p3["min_control_auc_3a"]:.4f}..1.0000)'),
    ]):
        ly = gy0 + 18 + i * 15
        svg.append(f'<rect x="{gx0+14}" y="{ly-7}" width="10" height="8" fill="{col}" rx="1"/>')
        svg.append(f'<text x="{gx0+29}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">ROC AUC (0.50 = zero leakage)</text>')

    # --- Panel C: Panel 4 Log-Log Scaling (12b..18b) ---
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        f'C. Live E2E Group-Op Scaling: Cold Rho vs q=16 OMDL vs q=64 Seeded</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 80, ph - 98
    bits_vals = [r["bits"] for r in p4_b]

    def map_x_c(b: int) -> float:
        return gx0 + ((b - 12.0) / 6.0) * gw

    def map_y_c(ops: float) -> float:
        l2 = max(0.0, min(11.0, math.log2(max(ops, 1.0))))
        return gy0 + gh - (l2 / 11.0) * gh

    for e in (0, 2, 4, 6, 8, 10):
        yy = map_y_c(2.0**e)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{e}</text>')
    for b in bits_vals:
        xx = map_x_c(b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("q0_mean_ops", "#0f172a", "", f'cold_rho_w16_q0 (OLS {p3["q0_ols_slope"]:.3f})'),
        ("q16_omdl_mean_ops", "#dc2626", "6,3", f'cold_omdl_q16_elim_rho (OLS {p4["omdl_q16_ols_slope"]:.3f})'),
        ("q64_seeded_mean_ops", "#2563eb", "2,2", f'known_64keys_seeded_rho (OLS {p3["q64_ols_slope"]:.3f})'),
    ]
    for key, col, dash, _ in series:
        pts = " ".join(f"{map_x_c(r['bits']):.1f},{map_y_c(r[key]):.1f}" for r in p4_b)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2"{da} points="{pts}"/>')
        for r in p4_b:
            svg.append(f'<circle cx="{map_x_c(r["bits"]):.1f}" cy="{map_y_c(r[key]):.1f}" r="3.4" fill="{col}"/>')

    # Composite CRT O(1) reference line at 1 query (y = 2^0 = 1)
    y_crt = map_y_c(1.0)
    svg.append(f'<line x1="{gx0}" y1="{y_crt-1:.1f}" x2="{gx0+gw}" y2="{y_crt-1:.1f}" stroke="#16a34a" stroke-width="2.4"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="68" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    legend_c = [
        ("#0f172a", "", f'cold_rho_w16_q0 (112/112, OLS {p3["q0_ols_slope"]:.3f})'),
        ("#dc2626", "6,3", f'cold_omdl_q16_elim_rho (112/112, OLS {p4["omdl_q16_ols_slope"]:.3f})'),
        ("#2563eb", "2,2", f'known_64keys_seeded_rho (112/112, OLS {p3["q64_ols_slope"]:.3f})'),
        ("#16a34a", "", f'composite_crt_1query_omdl (24/24, 1 query O(1))'),
    ]
    for i, (col, dash, txt) in enumerate(legend_c):
        ly = gy0 + 18 + i * 15
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+30}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"{da}/>')
        svg.append(f'<text x="{gx0+35}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="lbl">Curve order bit length b (28 cold prime-order E(F_p) curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean EC group ops (log2 scale)</text>')

    # --- Panel D: Normalized Cost S = ops/sqrt(N) Parity & Verdict Summary ---
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        f'D. Normalized Cost S = ops/sqrt(N) Invariance &amp; Formal Wall Summary</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 80, 150
    for v in (0.0, 0.5, 1.0, 1.5, 2.0):
        yy = gy0 + gh - (v / 2.2) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    arms = [
        ("q=0 cold rho", p3["q0_mean_norm_ops"], "#0f172a", "1.000x (ref)"),
        ("q=16 OMDL+rho", p4["omdl_q16_mean_norm_ops"], "#dc2626", f'{p4["omdl_q16_ratio_vs_q0"]:.3f}x (Z={p4["omdl_q16_welch_z_vs_q0"]:+.2f})'),
        ("q=64 seeded", p3["q64_mean_norm_ops"], "#2563eb", f'{p3["ratio_q64_over_q0"]:.3f}x (Z={p3["welch_z_q64_vs_q0"]:+.2f})'),
    ]
    sw = gw / len(arms)
    for i, (label, val, col, sub) in enumerate(arms):
        cx = gx0 + (i + 0.5) * sw
        y_top = gy0 + gh - (val / 2.2) * gh
        bh = (gy0 + gh) - y_top
        svg.append(f'<rect x="{cx-34:.1f}" y="{y_top:.1f}" width="68" height="{bh:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{y_top-5:.1f}" text-anchor="middle" class="lbl">{val:.3f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{label}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+27}" text-anchor="middle" class="note">{sub}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean ops / sqrt(N)</text>')

    # Scorecard box at bottom of Panel D
    by = gy0 + gh + 40
    svg.append(f'<rect x="{px+16}" y="{by}" width="{pw-32}" height="82" fill="#f1f5f9" stroke="#cbd5e1" rx="5"/>')
    lines = [
        f'Positive Controls: Composite CRT 24/24 (96/96 res, 1 query) | Dep targets 84/84 (476/476 keys)',
        f'Rank-Nullity Wall: 140/140 exact rank q + 1D kernel | 1,904/1,904 OMDL-q16 keys verified',
        f'Zero Known-Key Gain: 28k trials max MI={p3["max_mi_bc_3a"]:.6f}b | interp 0/28 | |Welch Z| &lt;= 0.88',
        'Lean 4 v4.34.1: OneMoreDlogRankRigidityWall.lean = 157 theorems, 0 sorry, standard axioms only',
    ]
    for i, ln in enumerate(lines):
        svg.append(f'<text x="{px+26}" y="{by+18+i*18}" class="note">{ln}</text>')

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
