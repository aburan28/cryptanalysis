#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-isogeny-union-factorbase/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-isogeny-union-factorbase"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2a = data["panel2a_overlap"]
    p2b = data["panel2b_pushforward"]
    p2c = data["panel2c_ic_vs_rho"]
    p3 = data["panel3_msolve"]

    W, H = 1140, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
  .pass { fill: #047857; font-weight: 700; font-size: 9.3px; }
  .fail { fill: #b91c1c; font-weight: 700; font-size: 9.3px; }
</style>""",
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="28" y="30" class="title">Wave 58D: Multi-Curve Vélu Isogeny-Union Factor Bases &amp; Cross-Curve S₃ Coupling on Prime-Order E(F_p)</text>',
        '<text x="28" y="48" class="subtitle">PRIME-ISOGENY-UNION-FACTORBASE-20261225 | 24 prime-order curves (12..18b), 240 verified ECDLP solves, 24 live msolve 0.11.0 F4 runs, 80 Lean 4 theorems [pcc:unverified]</text>',
    ]

    # -------------------------------------------------------------------------
    # Panel A (Top-Left): Exact K-Cancellation & Charged Work Inflation
    # -------------------------------------------------------------------------
    ax_x, ax_y, ax_w, ax_h = 24, 64, 536, 330
    svg.append(f'<rect x="{ax_x}" y="{ax_y}" width="{ax_w}" height="{ax_h}" class="card"/>')
    svg.append(f'<text x="{ax_x+16}" y="{ax_y+24}" class="ptitle">A. Exact K-Cancellation: Flat Yield vs Monotonic Work Inflation (M = K·L fixed)</text>')

    px0, py0, pw, ph = ax_x + 62, ax_y + 48, ax_w - 86, 215
    ymax = 13.0
    for tick in [0, 2, 4, 6, 8, 10, 12]:
        yy = py0 + ph - (tick / ymax) * ph
        svg.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{px0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tick}x</text>')
    # Reference 1.0x line
    y1 = py0 + ph - (1.0 / ymax) * ph
    svg.append(f'<line x1="{px0}" y1="{y1:.1f}" x2="{px0+pw}" y2="{y1:.1f}" stroke="#0f766e" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
    svg.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')
    svg.append(f'<text x="{px0-42}" y="{py0+ph/2:.1f}" transform="rotate(-90 {px0-42} {py0+ph/2:.1f})" text-anchor="middle" class="lbl">Ratio vs Single-Curve K=1</text>')

    ks = p2c["k_summaries"]
    group_w = pw / len(ks)
    bar_w = 24
    for idx, row in enumerate(ks):
        cx = px0 + (idx + 0.5) * group_w
        vals = [
            (row["yield_ratio_vs_k1"], "#0d9488", "yield"),
            (row["ops30_bat_ratio_vs_k1"], "#d97706", "bat"),
            (row["ops30_unb_ratio_vs_k1"], "#dc2626", "unb"),
        ]
        for bi, (val, col, _) in enumerate(vals):
            bx = cx + (bi - 1) * (bar_w + 4) - bar_w / 2
            bh = min(val, ymax) / ymax * ph
            by = py0 + ph - bh
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{val:.2f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{py0+ph+16}" text-anchor="middle" class="lbl">K = {row["k"]}</text>')

    # Legend for Panel A
    ly = py0 + ph + 38
    for lx, col, txt in [
        (px0, "#0d9488", "Relation yield ratio (~1.00x)"),
        (px0 + 162, "#d97706", "Batched ops30 (up to 5.86x)"),
        (px0 + 318, "#dc2626", "Unbatched ops30 (up to 11.90x)"),
    ]:
        svg.append(f'<rect x="{lx}" y="{ly-8}" width="10" height="10" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{lx+14}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{px0}" y="{ly+16}" class="note">Raw fmul inflation at K=8: 27.05x unbatched / 34.54x batched (48 targets x 4 IC arms = 192 solves) [pcc:unverified].</text>')

    # -------------------------------------------------------------------------
    # Panel B (Top-Right): Scaling of Charged ops30 vs Prime Group Order N (12..18b)
    # -------------------------------------------------------------------------
    bx_x, bx_y, bx_w, bx_h = 580, 64, 536, 330
    svg.append(f'<rect x="{bx_x}" y="{bx_y}" width="{bx_w}" height="{bx_h}" class="card"/>')
    svg.append(f'<text x="{bx_x+16}" y="{bx_y+24}" class="ptitle">B. Charged ops30 Scaling vs Group Order N (12..18b, 240/240 Verified)</text>')

    q0x, q0y, qw, qh = bx_x + 66, bx_y + 48, bx_w - 92, 215
    by_bits = defaultdict(lambda: {"rho": [], "k1": [], "k2": [], "k4": [], "k8": [], "k8b": []})
    for r in p2c["records"]:
        b = r["bits"]
        by_bits[b]["rho"].append(r["rho_ops30"])
        arms = {a["k"]: a for a in r["arms"]}
        by_bits[b]["k1"].append(arms[1]["ops30_unb"])
        by_bits[b]["k2"].append(arms[2]["ops30_unb"])
        by_bits[b]["k4"].append(arms[4]["ops30_unb"])
        by_bits[b]["k8"].append(arms[8]["ops30_unb"])
        by_bits[b]["k8b"].append(arms[8]["ops30_bat"])

    bits_list = sorted(by_bits.keys())
    xmin, xmax = 11.7, 18.3
    ymin_l, ymax_l = 10.5, 29.0  # log2(ops30)

    for btick in range(12, 19):
        xx = q0x + (btick - xmin) / (xmax - xmin) * qw
        svg.append(f'<line x1="{xx:.1f}" y1="{q0y}" x2="{xx:.1f}" y2="{q0y+qh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{q0y+qh+15}" text-anchor="middle" class="tick">{btick}b</text>')
    for ytick in [12, 15, 18, 21, 24, 27]:
        yy = q0y + qh - (ytick - ymin_l) / (ymax_l - ymin_l) * qh
        svg.append(f'<line x1="{q0x}" y1="{yy:.1f}" x2="{q0x+qw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{q0x-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{ytick}</text>')
    svg.append(f'<line x1="{q0x}" y1="{q0y}" x2="{q0x}" y2="{q0y+qh}" class="axis"/>')
    svg.append(f'<line x1="{q0x}" y1="{q0y+qh}" x2="{q0x+qw}" y2="{q0y+qh}" class="axis"/>')
    svg.append(f'<text x="{q0x-46}" y="{q0y+qh/2:.1f}" transform="rotate(-90 {q0x-46} {q0y+qh/2:.1f})" text-anchor="middle" class="lbl">Mean Charged ops30 (log₂)</text>')

    series = [
        ("rho", "#047857", f"W=16 Rho (α={p2c['rho_ops30_slope']:.2f})", ""),
        ("k1", "#2563eb", f"K=1 IC (α={ks[0]['slope_unb']:.2f})", ""),
        ("k4", "#d97706", f"K=4 IC unb (α={ks[2]['slope_unb']:.2f})", ""),
        ("k8b", "#7c3aed", f"K=8 IC bat (α={ks[3]['slope_bat']:.2f})", "4,2"),
        ("k8", "#dc2626", f"K=8 IC unb (α={ks[3]['slope_unb']:.2f})", ""),
    ]
    for key, col, _, dash in series:
        pts_str = []
        for b in bits_list:
            mean_v = sum(by_bits[b][key]) / len(by_bits[b][key])
            lx = q0x + (b - xmin) / (xmax - xmin) * qw
            ly_p = q0y + qh - (math.log2(mean_v) - ymin_l) / (ymax_l - ymin_l) * qh
            pts_str.append(f"{lx:.1f},{ly_p:.1f}")
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0"{dash_attr} points="{" ".join(pts_str)}"/>')
        for pt_s in pts_str:
            cx_p, cy_p = pt_s.split(",")
            svg.append(f'<circle cx="{cx_p}" cy="{cy_p}" r="2.8" fill="{col}"/>')

    # Legend inside/below Panel B
    by_leg = q0y + qh + 36
    leg_pos = [(q0x, by_leg), (q0x + 145, by_leg), (q0x + 290, by_leg), (q0x, by_leg + 15), (q0x + 185, by_leg + 15)]
    for (key, col, label, dash), (lx, ly_p) in zip(series, leg_pos):
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx}" y1="{ly_p-3}" x2="{lx+16}" y2="{ly_p-3}" stroke="{col}" stroke-width="2.2"{dash_attr}/>')
        svg.append(f'<text x="{lx+20}" y="{ly_p}" class="note">{label}</text>')

    # -------------------------------------------------------------------------
    # Panel C (Bottom-Left): Live msolve 0.11.0 F4 Cross-Curve S3 Macaulay Blowup
    # -------------------------------------------------------------------------
    cx_x, cx_y, cx_w, cx_h = 24, 412, 536, 334
    svg.append(f'<rect x="{cx_x}" y="{cx_y}" width="{cx_w}" height="{cx_h}" class="card"/>')
    svg.append(f'<text x="{cx_x+16}" y="{cx_y+24}" class="ptitle">C. Live msolve 0.11.0 F4 Cross-Curve S₃ Macaulay Blowup (12/12 Exact Parity)</text>')

    c0x, c0y, cw, ch = cx_x + 68, cx_y + 48, cx_w - 92, 200
    # Aggregate mean peak cells per (p, ell)
    grp = defaultdict(list)
    for r in p3["records"]:
        grp[(r["p"], r["ell"])].append((r["direct_cells"], r["coupled_cells"], r["cell_blowup_ratio"]))
    keys_p3 = sorted(grp.keys())
    c_ymax = 21000.0
    for tick in [0, 5000, 10000, 15000, 20000]:
        yy = c0y + ch - (tick / c_ymax) * ch
        svg.append(f'<line x1="{c0x}" y1="{yy:.1f}" x2="{c0x+cw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{c0x-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tick//1000}k</text>')
    svg.append(f'<line x1="{c0x}" y1="{c0y}" x2="{c0x}" y2="{c0y+ch}" class="axis"/>')
    svg.append(f'<line x1="{c0x}" y1="{c0y+ch}" x2="{c0x+cw}" y2="{c0y+ch}" class="axis"/>')
    svg.append(f'<text x="{c0x-48}" y="{c0y+ch/2:.1f}" transform="rotate(-90 {c0x-48} {c0y+ch/2:.1f})" text-anchor="middle" class="lbl">Peak F4 Matrix Cells</text>')

    gw3 = cw / len(keys_p3)
    bw3 = 20
    for idx, (pv, ellv) in enumerate(keys_p3):
        rows = grp[(pv, ellv)]
        d_mean = sum(x[0] for x in rows) / len(rows)
        c_mean = sum(x[1] for x in rows) / len(rows)
        r_mean = sum(x[2] for x in rows) / len(rows)
        cx_p = c0x + (idx + 0.5) * gw3
        # Direct bar
        dh = d_mean / c_ymax * ch
        svg.append(f'<rect x="{cx_p-bw3-2:.1f}" y="{c0y+ch-dh:.1f}" width="{bw3}" height="{dh:.1f}" fill="#2563eb" rx="2"/>')
        # Coupled bar
        ch_b = c_mean / c_ymax * ch
        col_c = "#d97706" if ellv == 3 else "#dc2626"
        svg.append(f'<rect x="{cx_p+2:.1f}" y="{c0y+ch-ch_b:.1f}" width="{bw3}" height="{ch_b:.1f}" fill="{col_c}" rx="2"/>')
        svg.append(f'<text x="{cx_p+2+bw3/2:.1f}" y="{c0y+ch-ch_b-5:.1f}" text-anchor="middle" class="tick">{r_mean:.1f}x</text>')
        svg.append(f'<text x="{cx_p:.1f}" y="{c0y+ch+14}" text-anchor="middle" class="tick">p={pv}</text>')
        svg.append(f'<text x="{cx_p:.1f}" y="{c0y+ch+26}" text-anchor="middle" class="tick">ℓ={ellv}</text>')

    cly = c0y + ch + 48
    for lx, col, txt in [
        (c0x, "#2563eb", "Direct E₀ S₃ (975 cells)"),
        (c0x + 148, "#d97706", "Coupled ℓ=3 (9.82x)"),
        (c0x + 286, "#dc2626", "Coupled ℓ=5 (18.24x)"),
    ]:
        svg.append(f'<rect x="{lx}" y="{cly-8}" width="10" height="10" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{lx+14}" y="{cly}" class="note">{txt}</text>')
    svg.append(f'<text x="{c0x}" y="{cly+17}" class="note">Solution-set parity: 12/12 (100.0%, 0 new constraints); 7/7 exact (x₁,x₂)-GB match when |roots|=2 [pcc:unverified].</text>')

    # -------------------------------------------------------------------------
    # Panel D (Bottom-Right): Positive Controls, Audits & Lean 4 Verification Scorecard
    # -------------------------------------------------------------------------
    dx_x, dx_y, dx_w, dx_h = 580, 412, 536, 334
    svg.append(f'<rect x="{dx_x}" y="{dx_y}" width="{dx_w}" height="{dx_h}" class="card"/>')
    svg.append(f'<text x="{dx_x+16}" y="{dx_y+24}" class="ptitle">D. Positive Controls, Structural Nulls &amp; Core Lean 4 Scorecard</text>')

    rows_d = [
        ("Control 1A (Vélu ℓ∈{3,5,7})", f"{p1['homomorphism_pass']:,}/{p1['pairs_tested']:,} exact hom &amp; dual (72 maps)", "PASS", True),
        ("Control 1B (Weak Transport)", f"{p1['control1b_weak_recovered']}/{p1['control1b_planted_total']} (100%) vs {p1['control1b_direct_e0_hits']}/384 on E₀ (13.7x lift)", "CALIBRATED", True),
        ("Panel 2A (Overlap Null)", f"672 pairs: L=M/8 Z={p2a['pooled_z']:+.2f}; full-M 249 vs 246.1 (Z={p2a['full_m_pooled_z']:+.2f})", "NULL", True),
        ("Panel 2B (Pushforward)", f"{p2b['curve_point_checks']:,} checks ({p2b['trials']:,} trials): 0 new relations", "TAUTOLOGY", True),
        ("Panel 2C (240 ECDLP Solves)", f"K=8 yield {ks[3]['yield_ratio_vs_k1']:.3f}x; ops30 11.9x unb / 5.86x bat; 4,658x &gt; rho", "OBSTRUCTED", False),
        ("Panel 3 (msolve 0.11.0 S₃)", f"12/12 parity (0 constraints); 9.82x (ℓ=3) &amp; 18.24x (ℓ=5) cells", "REDUNDANT", False),
        ("Panel 4 (Lean 4 v4.34.1)", "80 constructive theorems, 0 sorry, propext/Quot.sound only", "PROVED", True),
    ]
    ry = dx_y + 52
    for name, detail, badge, is_green in rows_d:
        svg.append(f'<rect x="{dx_x+16}" y="{ry-13}" width="{dx_w-32}" height="28" fill="#f1f5f9" rx="4"/>')
        svg.append(f'<text x="{dx_x+24}" y="{ry+4}" class="lbl">{name}</text>')
        svg.append(f'<text x="{dx_x+188}" y="{ry+4}" class="note">{detail}</text>')
        cls = "pass" if is_green else "fail"
        svg.append(f'<text x="{dx_x+dx_w-24}" y="{ry+4}" text-anchor="end" class="{cls}">{badge}</text>')
        ry += 34

    vy = dx_y + 292
    svg.append(f'<rect x="{dx_x+16}" y="{vy}" width="{dx_w-32}" height="32" fill="#fef2f2" stroke="#fecaca" rx="4"/>')
    svg.append(f'<text x="{dx_x+26}" y="{vy+14}" class="fail">VERDICT: CLOSED OBSTRUCTION — Multi-curve Vélu transport gives 0 relation/S₃ speedup</text>')
    svg.append(f'<text x="{dx_x+26}" y="{vy+26}" class="note">Benchrec wall={data["wall_s"]:.2f}s (commit_dirty=false); toy scope 12..18b; all empirical metrics [pcc:unverified].</text>')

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
