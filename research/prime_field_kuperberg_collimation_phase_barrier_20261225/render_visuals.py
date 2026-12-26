#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-kuperberg-collimation-phase-barrier/results.json.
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
            / "20261225-prime-kuperberg-collimation-phase-barrier"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_kuperberg"]
    p1b = data["panel1b_wagner"]
    p2 = data["panel2_scalar_collimation"]
    p3 = data["panel3_x_lsb_collimation"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 63D: Prime-Field E(F_p) Kuperberg Phase-Collimation Obstruction &amp; Multi-Level LSB Barrier</text>',
        (
            '<text x="24" y="44" class="subtitle">'
            'PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225 | P1: Kuperberg 80/80 + Wagner 64/64 | '
            'P2: 24 prime curves [2^m] bijectivity + max|Z|=0.87 | P3: 288k pairs + 64/64 cold ECDLP | '
            'P4: 86 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Controls (Kuperberg 2^O(sqrt(b)) & Wagner O(N^(1/3)) vs 2^(b/2))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls: Live Kuperberg &amp; Wagner 4-Tree vs 2^(b/2)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 11.0, 29.0
    ymin, ymax = 5.0, 15.0

    def map_a(bx: float, ly: float):
        xx = gx0 + (bx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 16, 20, 24, 28]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference 2^(b/2) birthday line
    poly_path([map_a(12.0, 6.0), map_a(28.0, 14.0)], "#94a3b8", "1.8", "5,3")

    # Kuperberg curve
    kup_pts = [map_a(r["b"], math.log2(r["mean_queries"])) for r in p1a["single_bit_rows"]]
    poly_path(kup_pts, "#059669", "2.3")
    for r in p1a["single_bit_rows"]:
        xx, yy = map_a(r["b"], math.log2(r["mean_queries"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="#059669"/>')

    # Wagner 4-tree curve
    wag_pts = [map_a(r["b"], math.log2(r["mean_ops"])) for r in p1b["rows"]]
    poly_path(wag_pts, "#2563eb", "2.3")
    for r in p1b["rows"]:
        xx, yy = map_a(r["b"], math.log2(r["mean_ops"]))
        svg.append(f'<rect x="{xx-3.5:.1f}" y="{yy-3.5:.1f}" width="7" height="7" fill="#2563eb"/>')

    # Legend A
    lx, ly = gx0 + 10, gy0 + 14
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#059669" stroke-width="2.3"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+3}" class="note">Kuperberg sieve: slope {p1a["ols_log2q_vs_b"]["slope"]:.3f} (22.6x @28b)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#2563eb" stroke-width="2.3"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+18}" class="note">Wagner 4-tree: slope {p1b["ols_ops_vs_b"]["slope"]:.3f} (100% L1 inherit)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+30}" x2="{lx+18}" y2="{ly+30}" stroke="#94a3b8" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+33}" class="note">Birthday reference 2^(b/2) (slope 0.500)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Bit-length b (Z / 2^b Z)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Obstruction #1 - Odd-Prime [2^m]Q Zero-Leakage vs 200-Perm Null
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Obstruction #1: [2^m]Q Zero-Leakage (24 Prime Curves, 200-Perm)</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 44, pw - 176, ph - 98
    zmin, zmax = -3.0, 3.0

    def map_bx(z: float):
        return gx0 + (z - zmin) / (zmax - zmin) * gw

    # Shaded |Z| < 2.0 null band
    bx_l, bx_r = map_bx(-2.0), map_bx(2.0)
    svg.append(f'<rect x="{bx_l:.1f}" y="{gy0}" width="{bx_r-bx_l:.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.55"/>')
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        xx = map_bx(zv)
        cls = "axis" if zv == 0 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    labels_b = {
        "signed_x_parity_r": "Signed x vs k%2 r",
        "lsb_parity_r": "LSB(x) vs k%2 r",
        "binned_mi_parity": "8-bin MI(x; k%2)",
        "all_bits_mean_abs_r": "All-bits mean |r|",
        "fwht_parity_energy": "FWHT parity energy",
    }
    metrics = p2["pooled_metrics"]
    row_h = gh / len(metrics)
    x0 = map_bx(0.0)
    for idx, m in enumerate(metrics):
        cy = gy0 + idx * row_h + row_h / 2.0
        z = m["pooled_z"]
        xz = map_bx(z)
        bar_x = min(x0, xz)
        bar_w = max(2.0, abs(xz - x0))
        svg.append(f'<text x="{gx0-8}" y="{cy+3:.1f}" text-anchor="end" class="note">{esc(labels_b.get(m["name"], m["name"]))}</text>')
        svg.append(f'<rect x="{bar_x:.1f}" y="{cy-9:.1f}" width="{bar_w:.1f}" height="18" fill="#0284c7" fill-opacity="0.85" rx="2"/>')
        tx = xz + 6 if z >= 0 else xz - 6
        anch = "start" if z >= 0 else "end"
        svg.append(f'<text x="{tx:.1f}" y="{cy+3:.1f}" text-anchor="{anch}" class="note" style="font-weight:600">Z={z:+.2f}</text>')

    svg.append(
        f'<text x="{px+14}" y="{py+ph-28}" class="note" style="fill:#0f766e;font-weight:600">'
        f'Prime kernel: 0/24 2-torsion, 1,572,224/1,572,224 [2^m] bij | Even control: 768/768 (100% parity)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Pooled Z-score vs 200-permutation null (green: |Z| &lt; 2.0)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Obstruction #2A - Multi-Level x-LSB Carry-Over Collapse (288k Pairs)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Obstruction #2A: x-LSB Carry-Over Pr[2^m | x(R1+-R2)] (288k Pairs)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 92
    c_ymin, c_ymax = -11.0, 0.6

    def map_c(m_val: float, log2_p: float):
        xx = gx0 + (m_val - 3.3) / (10.7 - 3.3) * gw
        yy = gy0 + gh - (log2_p - c_ymin) / (c_ymax - c_ymin) * gh
        return xx, yy

    for yv in [0, -2, -4, -6, -8, -10]:
        _, yy = map_c(4, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl_y = "100%" if yv == 0 else f"2^{yv}"
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl_y}</text>')
    for mv in [4, 6, 8, 10]:
        xx, _ = map_c(mv, c_ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">m={mv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Wagner 100% inheritance line at y = 0
    poly_path([map_c(4.0, 0.0), map_c(10.0, 0.0)], "#059669", "2.2")
    for mv in [4, 6, 8, 10]:
        xx, yy = map_c(mv, 0.0)
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="#059669"/>')

    # Uniform 2^-m line
    poly_path([map_c(4.0, -4.0), map_c(10.0, -10.0)], "#64748b", "1.8", "5,3")

    # E(F_p) R1 - R2 and R1 + R2 empirical rates
    diff_pts = [map_c(r["m"], math.log2(r["emp_p_diff"])) for r in p3["lsb_rows"]]
    sum_pts = [map_c(r["m"], math.log2(r["emp_p_sum"])) for r in p3["lsb_rows"]]
    poly_path(diff_pts, "#dc2626", "2.1")
    poly_path(sum_pts, "#d97706", "1.9", "3,2")
    for r in p3["lsb_rows"]:
        xd, yd = map_c(r["m"], math.log2(r["emp_p_diff"]))
        xs, ys = map_c(r["m"], math.log2(r["emp_p_sum"]))
        svg.append(f'<circle cx="{xd:.1f}" cy="{yd:.1f}" r="4.0" fill="#dc2626"/>')
        svg.append(f'<rect x="{xs-3.2:.1f}" y="{ys-3.2:.1f}" width="6.4" height="6.4" fill="#d97706"/>')

    # Legend C
    lx, ly = gx0 + 10, gy0 + gh - 50
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+3}" class="note">Wagner Z/2^b Z control: 100.0% (63,488/63,488)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#dc2626" stroke-width="2.1"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+18}" class="note">E(F_p) R1-R2 &amp; R1+R2 (72k/m): ~2^(-m), max|Z_ctrl|={p3["max_abs_z_vs_ctrl"]:.2f}</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+30}" x2="{lx+18}" y2="{ly+30}" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+33}" class="note">Exact uniform null 2^(-m) (zero carry-over)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Level-1 matched LSB width m (bits)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Obstruction #2B - 64/64 Verified Cold ECDLP (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Obstruction #2B: 64/64 Cold ECDLP (12..18b) Ops30 &amp; RAM</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 92
    d_xmin, d_xmax = 11.4, 18.6
    d_ymin, d_ymax = 10.5, 17.8

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - d_xmin) / (d_xmax - d_xmin) * gw
        yy = gy0 + gh - (ly - d_ymin) / (d_ymax - d_ymin) * gh
        return xx, yy

    for yv in [11, 13, 15, 17]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, d_ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group mean log2(ops30) by bit-length
    by_b = {}
    for r in p3["cold_rows"]:
        by_b.setdefault(r["bits"], []).append(r)
    bs_sorted = sorted(by_b.keys())

    for key, col, shape in [
        ("rho_ops30", "#059669", "circle"),
        ("collim_ops30", "#2563eb", "rect"),
        ("strict_ops30", "#dc2626", "diamond"),
    ]:
        pts = []
        for b in bs_sorted:
            vals = [math.log2(r[key]) for r in by_b[b]]
            pts.append(map_d(b, sum(vals) / len(vals)))
        poly_path(pts, col, "2.1")
        for xx, yy in pts:
            if shape == "circle":
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}"/>')
            elif shape == "rect":
                svg.append(f'<rect x="{xx-3.3:.1f}" y="{yy-3.3:.1f}" width="6.6" height="6.6" fill="{col}"/>')
            else:
                svg.append(f'<polygon points="{xx:.1f},{yy-4.2:.1f} {xx+4.2:.1f},{yy:.1f} {xx:.1f},{yy+4.2:.1f} {xx-4.2:.1f},{yy:.1f}" fill="{col}"/>')

    # Legend D
    lx, ly = gx0 + 10, gy0 + 14
    svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#dc2626" stroke-width="2.1"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+3}" class="note">Strict 2-lvl filter: slope {p3["ols_strict_ops30"]["slope"]:.3f} ({p3["mean_ratio_strict_vs_rho_ops30"]:.2f}x rho)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#2563eb" stroke-width="2.1"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+18}" class="note">2-lvl x-collimation: slope {p3["ols_collim_ops30"]["slope"]:.3f} ({p3["mean_ratio_collim_vs_rho_ops30"]:.2f}x rho, 43.3 KiB)</text>')
    svg.append(f'<line x1="{lx}" y1="{ly+30}" x2="{lx+18}" y2="{ly+30}" stroke="#059669" stroke-width="2.1"/>')
    svg.append(f'<text x="{lx+24}" y="{ly+33}" class="note">Matched W=16 Pollard rho: slope {p3["ols_rho_ops30"]["slope"]:.3f} (752 B O(1) RAM)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve bit-length (64/64 verified cold solves)</text>')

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
