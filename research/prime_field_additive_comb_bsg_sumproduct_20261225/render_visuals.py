#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-additive-comb-bsg-sumproduct/results.json.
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
            / "20261225-prime-additive-comb-bsg-sumproduct"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p2_d1_agg = data["panel2_dir1_agg"]
    p2_d2_bits = data["panel2_dir2_by_bits"]
    p2_d2_agg = data["panel2_dir2_agg"]
    p3_bits = data["panel3_by_bits"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 10px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.5px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="28" class="title">Wave 76B: Additive Combinatorics, BSG Energy &amp; Bidirectional Elliptic Sum-Product Decoupling on E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">Study PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225 | 42 curves (12..18b), 420/420 parity, 126/126 live solves, 127 Lean 4 theorems | Wall {data["wall_s"]:.2f}s [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 540, 344),
        (580, 58, 540, 344),
        (20, 418, 540, 344),
        (580, 418, 540, 344),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    def poly(pts, color, dash="", width=2.1):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.1" fill="{color}"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Exact Additive Energy Ratio E(B)/E_rand (Log2 Scale, Controls vs 4 Coordinate FBs)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Exact Energy E(B)/E_rand: Positive Controls vs Coordinate FBs (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_a, ymax_a = -0.5, 6.5  # log2(E/E_rand) from ~0.7x to ~90x

    def map_a(b: float, log2v: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (log2v - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4, 5, 6]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{1<<yv}x</text>')
    _, y_one = map_a(12, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y_one:.1f}" x2="{gx0+gw}" y2="{y_one:.1f}" stroke="#64748b" stroke-width="1" stroke-dasharray="4,2"/>')
    for bv in range(12, 19):
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Average P1 controls by bits
    pts_sub, pts_ap, pts_bsg = [], [], []
    for bv in range(12, 19):
        sub_r = [r for r in p1_rows if r["bits"] == bv]
        m_sub = sum(r["fp_sub_energy_over_rand"] for r in sub_r) / len(sub_r)
        m_ap = sum(r["ap_energy_over_rand"] for r in sub_r) / len(sub_r)
        m_bsg = sum(r["bsg_noisy_energy_over_rand"] for r in sub_r) / len(sub_r)
        pts_sub.append(map_a(bv, math.log2(m_sub)))
        pts_ap.append(map_a(bv, math.log2(m_ap)))
        pts_bsg.append(map_a(bv, math.log2(m_bsg)))

    poly(pts_sub, "#0284c7", width=2.3)
    poly(pts_ap, "#059669", width=2.3)
    poly(pts_bsg, "#0d9488", dash="5,3", width=2.0)

    # All 4 coordinate families (regime n_pow_1_3)
    p2_bits_rows = data["panel2_dir1_by_bits"]
    fam_styles = [
        ("fb_interval", "#dc2626", ""),
        ("fb_ap", "#ea580c", "4,2"),
        ("fb_mult_subgroup", "#7c3aed", "2,2"),
        ("fb_quad", "#475569", "6,2"),
    ]
    for fam, col, dsh in fam_styles:
        pts = [
            map_a(r["bits"], math.log2(r["mean_e_over_erand"]))
            for r in p2_bits_rows
            if r["regime"] == "n_pow_1_3" and r["family"] == fam
        ]
        poly(pts, col, dash=dsh, width=1.6)

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="248" height="90" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_a = [
        ("#0284c7", "", "Ctrl: F_p* Subgroup H (14.5x..64.0x)"),
        ("#059669", "", "Ctrl: E(F_p) AP B_AP (5.0x..21.0x)"),
        ("#0d9488", "5,3", "Ctrl: Noisy BSG AP (3.7x..14.0x, 100% core)"),
        ("#dc2626", "", "4 Coord FBs in E(F_p): 0.998..1.000x (null)"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_a):
        ly = gy0 + 21 + idx * 18
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">E(B) / E_rand (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Direction 1 Pooled Ratios & Z-Scores (42 Curves x 4 FBs x 2 Regimes)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Direction 1: Coordinate FB Pooled E(B)/E_rand &amp; Sumset Z-Scores (42 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 104
    zmin, zmax = -3.0, 3.0

    def map_b(idx_slot: float, zv: float):
        xx = gx0 + (idx_slot + 0.5) / 8.0 * gw
        yy = gy0 + gh - (zv - zmin) / (zmax - zmin) * gh
        return xx, yy

    # Shaded |Z| <= 2.0 band
    _, y_p2 = map_b(0, 2.0)
    _, y_m2 = map_b(0, -2.0)
    svg.append(f'<rect x="{gx0}" y="{y_p2:.1f}" width="{gw}" height="{y_m2-y_p2:.1f}" fill="#ecfdf5"/>')
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        _, yy = map_b(0, zv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+d}</text>')
    _, y0 = map_b(0, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y0:.1f}" x2="{gx0+gw}" y2="{y0:.1f}" stroke="#64748b" stroke-width="1"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    short_names = {
        "fb_interval": "Int",
        "fb_ap": "AP",
        "fb_mult_subgroup": "Sub",
        "fb_quad": "Quad",
    }
    for i, r in enumerate(p2_d1_agg):
        cx, _ = map_b(i, 0)
        bw = 16
        # Bar 1: Z(E/E_rand)
        _, y_ze = map_b(i, r["z_e_over_erand"])
        top1, h1 = (y_ze, y0 - y_ze) if y_ze <= y0 else (y0, y_ze - y0)
        svg.append(f'<rect x="{cx-bw-2:.1f}" y="{top1:.1f}" width="{bw}" height="{max(h1,1.0):.1f}" fill="#2563eb" rx="2"/>')
        # Bar 2: Z(|B+B|/|B_rand+B_rand|)
        _, y_zs = map_b(i, r["z_sumset_ratio"])
        top2, h2 = (y_zs, y0 - y_zs) if y_zs <= y0 else (y0, y_zs - y0)
        svg.append(f'<rect x="{cx+2:.1f}" y="{top2:.1f}" width="{bw}" height="{max(h2,1.0):.1f}" fill="#f97316" rx="2"/>')
        reg_lbl = "1/3" if r["regime"] == "n_pow_1_3" else ".38"
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{short_names[r["family"]]}/{reg_lbl}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="note" style="font-size:8px">{r["mean_e_over_erand"]:.3f}x</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+14}" width="12" height="9" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+31}" y="{gy0+22}" class="note">Z-score E(B)/E_rand (max |Z| = {data["panel2_summary"]["dir1_max_abs_z_energy"]:.2f})</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+31}" width="12" height="9" fill="#f97316"/>')
    svg.append(f'<text x="{gx0+31}" y="{gy0+39}" class="note">Z-score |B+B|/|B_rand+B_rand| (max |Z| = {data["panel2_summary"]["dir1_max_abs_z_sumset"]:.2f})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Coordinate FB Family / Size Regime (N^1/3 vs N^0.38)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Pooled 42-Curve Z-Score (null = 0)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Direction 2 Bidirectional Sum-Product Explosion of x(B_AP) in F_p
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Direction 2: Doubling of B_AP in E(F_p) vs x(B_AP) in (F_p, +) &amp; (F_p*, *)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_c, ymax_c = 0.0, 66.0

    def map_c(b: float, v: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (v - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 10, 20, 30, 40, 50, 60]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_c(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    hi_rows = [r for r in p2_d2_bits if r["regime"] == "n_pow_0_38"]
    pts_ec_ap = [map_c(r["bits"], r["ec_ap_doubling"]) for r in hi_rows]
    pts_fp_add = [map_c(r["bits"], r["fp_add_doubling"]) for r in hi_rows]
    pts_fp_mul = [map_c(r["bits"], r["fp_mul_doubling"]) for r in hi_rows]
    pts_half_k = [map_c(r["bits"], r["mean_k"] / 2.0) for r in hi_rows]

    poly(pts_half_k, "#94a3b8", dash="3,3", width=1.6)
    poly(pts_fp_add, "#dc2626", width=2.3)
    poly(pts_fp_mul, "#7c3aed", dash="5,3", width=2.1)
    poly(pts_ec_ap, "#059669", width=2.5)

    d2_hi = [r for r in p2_d2_agg if r["regime"] == "n_pow_0_38"][0]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="86" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#dc2626", "", f'x(B_AP) in (F_p, +): E_+/E_rand = {d2_hi["fp_add_e_over_erand"]:.4f} (Z={d2_hi["fp_add_z"]:+.2f})'),
        ("#7c3aed", "5,3", f'x(B_AP) in (F_p*, *): E_*/E_rand = {d2_hi["fp_mul_e_over_erand"]:.4f} (Z={d2_hi["fp_mul_z"]:+.2f})'),
        ("#94a3b8", "3,3", "Random Sidon ceiling |X|/2"),
        ("#059669", "", f'B_AP in E(F_p): exact doubling = {d2_hi["ec_ap_mean_doubling"]:.3f} (< 2.0)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_c):
        ly = gy0 + 20 + idx * 17
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (regime N^0.38, 42 curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Doubling Constant |S op S| / |S|</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Live Cold E2E ECDLP Benchmarks (<-1>-Rho W=16 vs 5 m=2 S_3 IC FBs)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live Cold ECDLP: &lt;-1&gt;-Rho (W=16) vs m=2 S_3 IC (126/126 Checked)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_d, ymax_d = 6.5, 13.5  # log2(group_ops)

    def map_d(b: float, log2ops: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (log2ops - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [7, 8, 9, 10, 11, 12, 13]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_d(bv, 7)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    solver_styles = [
        ("fb_interval", "#dc2626", "", 2.0),
        ("fb_ap", "#ea580c", "4,2", 1.8),
        ("fb_mult_subgroup", "#7c3aed", "2,2", 1.8),
        ("fb_quad", "#0284c7", "6,2", 1.8),
        ("fb_rand", "#475569", "2,4", 1.9),
        ("neg_rho_w16", "#059669", "", 2.6),
    ]
    for sname, col, dsh, wid in solver_styles:
        pts = [
            map_d(r["bits"], math.log2(r["mean_group_ops"]))
            for r in p3_bits
            if r["solver"] == sname
        ]
        poly(pts, col, dash=dsh, width=wid)

    slopes = p3_sum["ols_ops_slopes"]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="104" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_d = [
        ("#dc2626", "", f'm=2 IC fb_interval (slope {slopes["fb_interval"]:.3f})'),
        ("#ea580c", "4,2", f'm=2 IC fb_ap (slope {slopes["fb_ap"]:.3f})'),
        ("#7c3aed", "2,2", f'm=2 IC fb_mult_subgroup (slope {slopes["fb_mult_subgroup"]:.3f})'),
        ("#0284c7", "6,2", f'm=2 IC fb_quad (slope {slopes["fb_quad"]:.3f})'),
        ("#475569", "2,4", f'm=2 IC fb_rand null (slope {slopes["fb_rand"]:.3f})'),
        ("#059669", "", f'<-1>-Rho W=16 (wins 21/21, fmul slope {p3_sum["ols_fmul_slopes"]["neg_rho_w16"]:.3f})'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_d):
        ly = gy0 + 19 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (21 curves, 3 per b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean group_ops (log2 scale)</text>')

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
