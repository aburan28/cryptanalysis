#!/usr/bin/env python3
"""Render publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB each)
for Wave 57C (PRIME-TWOCORE-COLG-WIEDEMANN-20261225) from benchrec results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-twocore-colg-wiedemann" / "results.json"
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    m2_cells = [c for c in p1["cells"] if c["arity"] == 2]
    m3_cells = [c for c in p1["cells"] if c["arity"] == 3]
    p2_bits = p2["by_bits"]
    p3_bits = p3["by_bits"]

    W, H = 1200, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        "<style>",
        "  text { font-family: DejaVu Sans, Liberation Sans, Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 17px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #475569; }",
        "  .ptitle { font-size: 13px; font-weight: 700; fill: #1e293b; }",
        "  .lbl { font-size: 10.5px; font-weight: 600; fill: #334155; }",
        "  .tick { font-size: 9.5px; fill: #475569; }",
        "  .note { font-size: 9.5px; fill: #1e293b; }",
        "  .axis { stroke: #334155; stroke-width: 1.2; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="24" y="28" class="title">Wave 57C: Streaming 2-Core / col_G-Pivot Stopping + Sparse Wiedemann (PRIME-TWOCORE-COLG-WIEDEMANN-20261225)</text>',
        f'<text x="24" y="45" class="sub">Resolving LEAD-ICE-two-core-colg-pivot-extraction | 692/692 verified solves (P1: 224/224, P2: 360/360, P3: 108/108) | 81 Lean 4 theorems (0 sorry) | wall {d["wall_s"]:.2f}s [pcc:unverified]</text>',
    ]

    panels = [
        (20, 62, 570, 362),
        (610, 62, 570, 362),
        (20, 440, 570, 362),
        (610, 440, 570, 362),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )

    def poly(pts, color, dash="", width=2.1, r=3.2):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        d_attr = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{d_attr} points="{pstr}"/>')
        if r > 0:
            for x, y in pts:
                svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}"/>')

    # -------------------------------------------------------------------------
    # PANEL A: R / |B| Percolation vs Coupon-Collector Saturation (|B| = 256..16384)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1: Stopping Threshold R / |B| (Percolation vs Coupon Collector)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 98
    xmin_a, xmax_a = 7.7, 14.3
    ymin_a, ymax_a = 0.0, 5.6

    def map_a(b: float, v: float):
        xx = gx0 + (math.log2(b) - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (v - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4, 5]:
        _, yy = map_a(256, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}.0</text>')
    for b in [256, 512, 1024, 2048, 4096, 8192, 16384]:
        xx, _ = map_a(b, 0)
        lbl = f"{b//1024}k" if b >= 1024 else str(b)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical 3-LIN threshold 0.91794 and Erdős-Rényi 0.50 lines
    _, y_3lin = map_a(256, 0.91794)
    svg.append(f'<line x1="{gx0}" y1="{y_3lin:.1f}" x2="{gx0+gw}" y2="{y_3lin:.1f}" stroke="#0d9488" stroke-width="1" stroke-dasharray="4,3"/>')
    _, y_er = map_a(256, 0.50)
    svg.append(f'<line x1="{gx0}" y1="{y_er:.1f}" x2="{gx0+gw}" y2="{y_er:.1f}" stroke="#2563eb" stroke-width="1" stroke-dasharray="4,3"/>')

    poly([map_a(c["b_size"], c["coupon_pred_over_b"]) for c in m2_cells], "#93c5fd", dash="5,3", width=1.4, r=0)
    poly([map_a(c["b_size"], c["coupon_pred_over_b"]) for c in m3_cells], "#fca5a5", dash="5,3", width=1.4, r=0)
    poly([map_a(c["b_size"], c["r_full_over_b"]) for c in m2_cells], "#1d4ed8")
    poly([map_a(c["b_size"], c["r_full_over_b"]) for c in m3_cells], "#dc2626")
    poly([map_a(c["b_size"], c["r_2core_over_b"]) for c in m3_cells], "#0f766e")
    poly([map_a(c["b_size"], c["r_2core_over_b"]) for c in m2_cells], "#7c3aed")

    # Endpoint annotations
    x_e, y_e = map_a(16384, m2_cells[-1]["r_full_over_b"])
    svg.append(f'<text x="{x_e-4:.1f}" y="{y_e-8:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">m=2 full: {m2_cells[-1]["r_full_over_b"]:.2f}|B|</text>')
    x_e, y_e = map_a(16384, m3_cells[-1]["r_full_over_b"])
    svg.append(f'<text x="{x_e-4:.1f}" y="{y_e-8:.1f}" text-anchor="end" class="note" style="fill:#dc2626;font-weight:700">m=3 full: {m3_cells[-1]["r_full_over_b"]:.2f}|B|</text>')
    x_e, y_e = map_a(16384, m3_cells[-1]["r_2core_over_b"])
    svg.append(f'<text x="{x_e-4:.1f}" y="{y_e-8:.1f}" text-anchor="end" class="note" style="fill:#0f766e;font-weight:700">m=3 2-core: {m3_cells[-1]["r_2core_over_b"]:.3f}|B| (0.918 th.)</text>')
    x_e, y_e = map_a(16384, m2_cells[-1]["r_2core_over_b"])
    svg.append(f'<text x="{x_e-4:.1f}" y="{y_e+12:.1f}" text-anchor="end" class="note" style="fill:#7c3aed;font-weight:700">m=2 2-core: {m2_cells[-1]["r_2core_over_b"]:.3f}|B|</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor-base size |B| (log2 scale, 8 replicates/cell)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Stopping relations R / |B|</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Paired Relation Reduction R_full / R_2core vs |B| + LA Wall Speedup
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 1: Relation Reduction R_full / R_2core (Theta(ln |B|)) &amp; Pruned Core</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 98
    ymin_b, ymax_b = 0.0, 14.5

    def map_b(b: float, v: float):
        xx = gx0 + (math.log2(b) - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0, 3, 6, 9, 12]:
        _, yy = map_b(256, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    for b in [256, 512, 1024, 2048, 4096, 8192, 16384]:
        xx, _ = map_b(b, 0)
        lbl = f"{b//1024}k" if b >= 1024 else str(b)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    poly([map_b(c["b_size"], c["mean_rel_reduction"]) for c in m2_cells], "#7c3aed")
    poly([map_b(c["b_size"], c["mean_rel_reduction"]) for c in m3_cells], "#0f766e")

    # Highlight endpoints & LA wall speedups in clean callout box
    x2, y2 = map_b(16384, m2_cells[-1]["mean_rel_reduction"])
    svg.append(f'<text x="{x2-4:.1f}" y="{y2-8:.1f}" text-anchor="end" class="note" style="fill:#7c3aed;font-weight:700">m=2: {m2_cells[-1]["mean_rel_reduction"]:.2f}x rels</text>')
    x3, y3 = map_b(16384, m3_cells[-1]["mean_rel_reduction"])
    svg.append(f'<text x="{x3-4:.1f}" y="{y3-8:.1f}" text-anchor="end" class="note" style="fill:#0f766e;font-weight:700">m=3: {m3_cells[-1]["mean_rel_reduction"]:.2f}x (R^2={p1["m3_reduction_vs_ln_b"]["r2"]:.3f})</text>')

    m2_wall_sp = m2_cells[-1]["mean_full_wall_ms"] / max(m2_cells[-1]["mean_tw_wall_ms"], 0.01)
    m3_wall_sp = m3_cells[-1]["mean_full_wall_ms"] / max(m3_cells[-1]["mean_tw_wall_ms"], 0.01)
    svg.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="312" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+21}" class="note" style="font-weight:700">At |B|=16,384 (224/224 verified, 112/112 col_G-pivot):</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+36}" class="note" style="fill:#7c3aed">m=2: |V_2c|/|B|={m2_cells[-1]["mean_v2core_over_b"]:.4f}, LA wall 9089ms -&gt; 4.9ms ({m2_wall_sp:.0f}x)</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+51}" class="note" style="fill:#0f766e">m=3: |V_2c|/|B|={m3_cells[-1]["mean_v2core_over_b"]:.3f}, LA wall 11245ms -&gt; 2751ms ({m3_wall_sp:.2f}x)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor-base size |B| (log2 scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Relation reduction R_full / R_2core</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Live Prime-Field E(F_p) 14..22b Scaling (log2 ops vs bits)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 2: Live Prime-Field E(F_p) Pure-IC (14..22b) vs Matched Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 98
    xmin_c, xmax_c = 13.7, 22.3
    ymin_c, ymax_c = 8.0, 17.2

    def map_c(b: float, v: float):
        xx = gx0 + (b - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [8, 10, 12, 14, 16]:
        _, yy = map_c(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in range(14, 23):
        xx, _ = map_c(bv, 8)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    poly([map_c(r["bits"], math.log2(r["m3_full_ops"])) for r in p2_bits], "#dc2626", dash="4,2")
    poly([map_c(r["bits"], math.log2(r["m3_tw_ops"])) for r in p2_bits], "#ea580c")
    poly([map_c(r["bits"], math.log2(r["m2_full_ops"])) for r in p2_bits], "#2563eb", dash="4,2")
    poly([map_c(r["bits"], math.log2(r["m2_tw_ops"])) for r in p2_bits], "#7c3aed")
    poly([map_c(r["bits"], math.log2(r["rho_ops"])) for r in p2_bits], "#059669", width=2.4)

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="74" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#dc2626", f'm=3 full IC: alpha={p2["ols_m3_full_total"]["slope"]:.3f} (R^2={p2["ols_m3_full_total"]["r2"]:.3f})'),
        ("#ea580c", f'm=3 2-core IC: alpha={p2["ols_m3_twocore_total"]["slope"]:.3f} ({p2["m3_geomean_rel_reduction"]:.2f}x rels)'),
        ("#2563eb", f'm=2 full IC: alpha={p2["ols_m2_full_total"]["slope"]:.3f}'),
        ("#7c3aed", f'm=2 2-core IC: alpha={p2["ols_m2_twocore_total"]["slope"]:.3f} ({p2["m2_geomean_rel_reduction"]:.2f}x rels)'),
        ("#059669", f'Matched Pollard rho: alpha={p2["ols_pollard_rho"]["slope"]:.3f} (360/360 verified)'),
    ]
    for i, (col, txt) in enumerate(leg_c):
        yy = gy0 + 18 + i * 13
        svg.append(f'<line x1="{gx0+14}" y1="{yy}" x2="{gx0+28}" y2="{yy}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+34}" y="{yy+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve bit-length log2(N) (18 curves, 72 targets)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total EC group ops (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Matched F_p^* Multiplicative IC Positive Control (24..34b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3: F_p* Positive Control (24..34b) — Sub-Rho Smoothness + 2-Core</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 98
    xmin_d, xmax_d = 23.5, 34.5
    ymin_d, ymax_d = 9.0, 22.5

    def map_d(b: float, v: float):
        xx = gx0 + (b - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (v - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18, 20, 22]:
        _, yy = map_d(24, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [24, 26, 28, 30, 32, 34]:
        xx, _ = map_d(bv, 10)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    poly([map_d(r["bits"], math.log2(r["mean_full_ops"])) for r in p3_bits], "#dc2626", dash="4,2")
    poly([map_d(r["bits"], math.log2(r["mean_tw_ops"])) for r in p3_bits], "#2563eb")
    poly([map_d(r["bits"], math.log2(r["mean_rho_ops"])) for r in p3_bits], "#059669", width=2.4)
    poly([map_d(r["bits"], math.log2(r["mean_tw_trials"])) for r in p3_bits], "#7c3aed")

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="320" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_d = [
        ("#dc2626", f'F_p* full IC ops: alpha={p3["ols_full_total_ops"]["slope"]:.3f}'),
        ("#2563eb", f'F_p* 2-core IC ops: alpha={p3["ols_twocore_total_ops"]["slope"]:.3f} ({p3["geomean_rel_reduction"]:.2f}x rels)'),
        ("#059669", f'F_p* Pollard rho muls: alpha={p3["ols_pollard_rho"]["slope"]:.3f} (beats IC at 24b, loses 34b!)'),
        ("#7c3aed", f'F_p* 2-core smooth trials: alpha={p3["ols_twocore_trials"]["slope"]:.3f} (sub-rho L(1/2))'),
    ]
    for i, (col, txt) in enumerate(leg_d):
        yy = gy0 + 18 + i * 13
        svg.append(f'<line x1="{gx0+14}" y1="{yy}" x2="{gx0+28}" y2="{yy}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+34}" y="{yy+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Safe-prime bit-length log2(p) (12 safe primes, 36 targets, 108/108 verified)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Operations / trials (log2 scale)</text>')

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
