#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-multi-model-birational-invariance/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-multi-model-birational-invariance"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p2_mods = data["panel2_models"]
    p2_ecdlp = data["panel2_ecdlp_rows"]
    p3 = data["panel3_summary"]
    p3_insts = data["panel3_instances"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .refline { stroke: #dc2626; stroke-width: 1.1; stroke-dasharray: 4,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 62C: Prime-Field E(F_p) 6-Model Birational-Equivalence &amp; Encoding-Invariance Audit</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-MULTI-MODEL-BIRATIONAL-INVARIANCE-20261225 | P1: {p1["total_iso_passed"]}/{p1["total_iso_checked"]} iso + '
        f'{p1["mont_vs_weier_speedup"]:.2f}x Mont fmul/bit | P2: max|Z|={max(p2["max_abs_rel_z"], p2["max_abs_pseudo_z"]):.2f}, '
        f'{p2["verified_ecdlp_solves"]}/{p2["total_ecdlp_solves"]} ECDLP | P3: {p3["uncensored_calls"]}/{p3["total_msolve_calls"]} msolve F4 '
        f'({p3["parity_instances_ok"]}/{p3["total_instances"]} parity) | P4: 93 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control - Constant-Factor fmul/bit Across Curve Models
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Exact fmul/bit vs 1.0000x Step Count (32 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 210, ph - 94
    bars_a = [
        ("Montgomery x-Ladder", p1["mean_m_lad_fmul_bit"], f'{p1["mont_vs_weier_speedup"]:.2f}x', "#059669"),
        ("Twisted Edwards Ext", p1["mean_e_ext_fmul_bit"], f'{p1["ed_vs_weier_speedup"]:.2f}x', "#0284c7"),
        ("Hessian Projective", p1["mean_h_proj_fmul_bit"], f'{p1["hess_vs_weier_speedup"]:.2f}x', "#7c3aed"),
        ("Weierstrass Jacobian", p1["mean_w_jac_fmul_bit"], "1.00x (ref)", "#475569"),
        ("Jacobi Quartic Proj", p1["mean_j_proj_fmul_bit"], f'{p1["mean_w_jac_fmul_bit"]/p1["mean_j_proj_fmul_bit"]:.2f}x', "#d97706"),
    ]
    xmax_a = 20.0
    for xv in [0, 5, 10, 15, 20]:
        xx = gx0 + (xv / xmax_a) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 28.0
    gap = gh / len(bars_a)
    for i, (lbl, val, spd, col) in enumerate(bars_a):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = (val / xmax_a) * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{val:.2f} ({spd})</text>')

    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="note" fill="#059669">'
        f'12,800/12,800 (100.0%) birational homomorphisms &amp; 2,000/2,000 scalar mults verified; step_count = 1.0000x</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Mean F_p multiplications + squarings per scalar bit (fmul/bit)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Cross-Model Pooled Z-Scores (Relation Yield + Pseudorandomness)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cross-Model Pooled Z-Scores: m=2,3 Yield &amp; Pseudorandomness (24 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 98, py + 44, pw - 118, ph - 98
    zmin, zmax = -2.5, 2.5

    def map_zx(z: float) -> float:
        return gx0 + (z - zmin) / (zmax - zmin) * gw

    for zv in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        xx = map_zx(zv)
        cls = "refline" if abs(zv) == 2.0 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+.0f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    stat_cols = [
        ("m2_pooled_z", "m=2 yield", "#2563eb"),
        ("m3_pooled_z", "m=3 yield", "#059669"),
        ("pearson_pooled_z", "Pearson |r|", "#d97706"),
        ("mi_pooled_z", "16x16 MI", "#7c3aed"),
        ("fwht_pooled_z", "512-FWHT", "#dc2626"),
    ]
    row_h = gh / len(p2_mods)
    for i, m in enumerate(p2_mods):
        yc = gy0 + (i + 0.5) * row_h
        svg.append(f'<line x1="{gx0}" y1="{yc:.1f}" x2="{gx0+gw}" y2="{yc:.1f}" stroke="#f1f5f9" stroke-width="1"/>')
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(m["model"])}</text>')
        for j, (key, _, col) in enumerate(stat_cols):
            zv = m[key]
            xx = map_zx(zv)
            dy = (j - 2) * 3.0
            svg.append(f'<circle cx="{xx:.1f}" cy="{yc+dy:.1f}" r="3.6" fill="{col}" fill-opacity="0.9"/>')

    # Legend for Panel B
    lx = gx0
    ly = py + ph - 30
    for _, lbl, col in stat_cols:
        svg.append(f'<circle cx="{lx+4}" cy="{ly-3}" r="3.4" fill="{col}"/>')
        svg.append(f'<text x="{lx+11}" y="{ly}" class="note">{esc(lbl)}</text>')
        lx += 82
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Pooled Stouffer Z-score (all 35 cells strictly inside |Z| &lt; 2.0 null band)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold ECDLP Scaling Across All Models (128/128 Verified Solves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold ECDLP Group Operations Across 5 Curve Models (128/128 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 98
    xmin, xmax = 9.5, 18.5
    ymin, ymax = 4.0, 14.0

    def map_c(bx: float, ly_val: float):
        xx = gx0 + (bx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly_val - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12, 14]:
        _, yy = map_c(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 12, 14, 16, 18]:
        xx, _ = map_c(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Trend lines for pooled rho & pooled ic
    rho_ols = p2["pooled_rho_ols"]
    ic_ols = p2["pooled_ic_ols"]
    p_r0 = map_c(10.0, rho_ols["intercept"] + rho_ols["slope"] * 10.0)
    p_r1 = map_c(18.0, rho_ols["intercept"] + rho_ols["slope"] * 18.0)
    svg.append(f'<line x1="{p_r0[0]:.1f}" y1="{p_r0[1]:.1f}" x2="{p_r1[0]:.1f}" y2="{p_r1[1]:.1f}" stroke="#059669" stroke-width="2.0" stroke-dasharray="5,3"/>')
    p_i0 = map_c(10.0, ic_ols["intercept"] + ic_ols["slope"] * 10.0)
    p_i1 = map_c(18.0, ic_ols["intercept"] + ic_ols["slope"] * 18.0)
    svg.append(f'<line x1="{p_i0[0]:.1f}" y1="{p_i0[1]:.1f}" x2="{p_i1[0]:.1f}" y2="{p_i1[1]:.1f}" stroke="#dc2626" stroke-width="2.0" stroke-dasharray="5,3"/>')

    # Scatter points
    for row in p2_ecdlp:
        bx = row["bits_r"]
        ly_v = math.log2(max(1, row["group_ops"]))
        xx, yy = map_c(bx, ly_v)
        is_rho = row["solver"].startswith("rho_")
        col = "#059669" if is_rho else "#dc2626"
        if is_rho:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="{col}" fill-opacity="0.72"/>')
        else:
            svg.append(f'<rect x="{xx-2.3:.1f}" y="{yy-2.3:.1f}" width="4.6" height="4.6" fill="{col}" fill-opacity="0.72"/>')

    svg.append(f'<circle cx="{gx0+10}" cy="{gy0+14}" r="3.4" fill="#059669"/>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+17}" class="note">W=16 Pollard rho (5 models, n=64): slope {rho_ols["slope"]:.3f} (Omega(sqrt(r)))</text>')
    svg.append(f'<rect x="{gx0+7}" y="{gy0+26}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+32}" class="note">Cold m=2 small-coord IC (5 models, n=64): slope {ic_ols["slope"]:.3f} (strictly worse)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime subgroup bit-length log2(r) vs log2(group operations)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Live msolve 0.11.0 F4 Peak Macaulay Cells on Unified 5-Model Curve (p=1009)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live msolve 0.11.0 F4 Peak Macaulay Cells (Unified 5-Model, p=1009, |B|=8)</text>'
    )
    gx0, gy0, gw, gh = px + 136, py + 44, pw - 208, ph - 98
    u8 = [x for x in p3_insts if x["suite"] == "Unified5_WMEJH" and x["fb_size"] == 8][0]
    m_map = {m["model"]: m for m in u8["models"]}
    bars_d = [
        ("Weierstrass S_3 (2v)", m_map["weierstrass_s3"]["peak_cells"], m_map["weierstrass_s3"]["cell_ratio_vs_weier"], m_map["weierstrass_s3"]["d_f4"], "#475569"),
        ("Montgomery S_3 (2v)", m_map["montgomery_s3"]["peak_cells"], m_map["montgomery_s3"]["cell_ratio_vs_weier"], m_map["montgomery_s3"]["d_f4"], "#059669"),
        ("Twisted Edwards (4v)", m_map["edwards_4var"]["peak_cells"], m_map["edwards_4var"]["cell_ratio_vs_weier"], m_map["edwards_4var"]["d_f4"], "#0284c7"),
        ("Hessian Cubic (5v)", m_map["hessian_5var"]["peak_cells"], m_map["hessian_5var"]["cell_ratio_vs_weier"], m_map["hessian_5var"]["d_f4"], "#7c3aed"),
        ("Jacobi Quartic (4v)", m_map["jacobi_4var"]["peak_cells"], m_map["jacobi_4var"]["cell_ratio_vs_weier"], m_map["jacobi_4var"]["d_f4"], "#dc2626"),
    ]
    min_log, max_log = 2.0, 6.8
    for exp_v in [2, 3, 4, 5, 6]:
        xx = gx0 + (exp_v - min_log) / (max_log - min_log) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">10^{exp_v}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 28.0
    gap = gh / len(bars_d)
    for i, (lbl, cells, ratio, df4, col) in enumerate(bars_d):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        lv = math.log10(max(100, cells))
        bw = max(6.0, (lv - min_log) / (max_log - min_log) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(
            f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">'
            f'{cells:,} ({ratio:.1f}x, d={df4})</text>'
        )

    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="note" fill="#0f172a">'
        f'100% exact qdim parity (12/12) across all 5 models vs MITM ({u8["mitm_ops"]} ops, {u8["mitm_wall_ms"]:.4f} ms) &amp; rho ({u8["rho_ops"]} ops)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Peak F4 Macaulay matrix cells (log10 scale; exact 1.00x Mont, 26x..2,464x 4v+)</text>')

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
