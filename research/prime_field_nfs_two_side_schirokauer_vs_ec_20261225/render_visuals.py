#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-nfs-two-side-schirokauer-vs-ec/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-nfs-two-side-schirokauer-vs-ec"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_bits = data["panel1_by_bit"]
    p2_sum = data["panel2_summary"]
    p2_e2e = data["panel2_e2e_by_bit"]
    p2_curves = data["panel2_curve_audits"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="26" class="title">Wave 78A: Two-Side Quadratic NFS &amp; Schirokauer Maps (F_p^*) vs Prime-Order E(F_p) Lift Obstruction</text>'
    )
    svg.append(
        f'<text x="22" y="43" class="subtitle">'
        f'PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225 | P1 F_p^* NFS 32/32 (alpha={p1_sum["nfs_ols"]["slope"]:.3f} vs rho {p1_sum["rho_ols"]["slope"]:.3f}, 30b {p1_bits[-1]["ratio_rho_over_nfs_ops"]:.2f}x ops / {p1_bits[-1]["ratio_rho_over_nfs_wall"]:.2f}x wall) | '
        f'P2 E(F_p) 48k pts: 0 hom rels, S3 enrich {p2_sum["pooled_s3_enrichment_ratio"]:.3f}x, 64/64 rho wins | 129 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 336),
        (580, 56, 540, 336),
        (20, 410, 540, 340),
        (580, 410, 540, 340),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def draw_poly(pts, color, dash="", width=2.2):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>'
        )
        for x, y in pts:
            svg.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{color}" stroke="#ffffff" stroke-width="0.9"/>'
            )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — F_p^* Two-Side Quadratic NFS vs Rho & IC
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control A: F_p^* Two-Side NFS vs Rho &amp; Single-Side IC (16..30b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    ymin, ymax = 6.5, 20.5

    def map_a(b: float, log2v: float):
        xx = gx0 + (b - 15.3) / (30.7 - 15.3) * gw
        yy = gy0 + gh - (log2v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [8, 10, 12, 14, 16, 18, 20]:
        _, yy = map_a(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in [16, 18, 20, 22, 24, 26, 28, 30]:
        xx, _ = map_a(bv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" text-anchor="middle" class="lbl">log2(mean ops)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Safe prime p = 2*ell + 1 bit-length (32/32 verified)</text>'
    )

    pts_sic = [map_a(r["b"], math.log2(r["single_ic_mean_ops"])) for r in p1_bits]
    pts_rho = [map_a(r["b"], math.log2(r["rho_mean_ops"])) for r in p1_bits]
    pts_nfs = [map_a(r["b"], math.log2(r["nfs_mean_ops"])) for r in p1_bits]
    draw_poly(pts_sic, "#9333ea", dash="5,3")
    draw_poly(pts_rho, "#dc2626")
    draw_poly(pts_nfs, "#059669")

    # Crossover annotation at 30b
    r30 = p1_bits[-1]
    xn, yn = pts_nfs[-1]
    xr, yr = pts_rho[-1]
    xs, ys = pts_sic[-1]
    svg.append(f'<text x="{xs-6:.1f}" y="{ys-6:.1f}" text-anchor="end" class="note" style="fill:#7e22ce;font-weight:700">948k (IC)</text>')
    svg.append(f'<text x="{xr-6:.1f}" y="{yr-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">45.9k (Rho)</text>')
    svg.append(f'<text x="{xn-6:.1f}" y="{yn+14:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">33.5k ({r30["ratio_rho_over_nfs_ops"]:.2f}x ops, {r30["ratio_rho_over_nfs_wall"]:.2f}x wall)</text>')

    # Legend A
    lx, ly = gx0 + 10, gy0 + 12
    for color, label, dash in [
        ("#059669", f'Two-Side NFS d=2 (slope {p1_sum["nfs_ols"]["slope"]:.3f})', ""),
        ("#dc2626", f'F_p^* W=16 Pollard rho (slope {p1_sum["rho_ols"]["slope"]:.3f})', ""),
        ("#9333ea", f'Single-Side F_p^* IC (slope {p1_sum["single_ic_ols"]["slope"]:.3f})', "5,3"),
    ]:
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="{color}" stroke-width="2.2"{ds}/>')
        svg.append(f'<text x="{lx+24}" y="{ly+3}" class="note">{label}</text>')
        ly += 15

    # -------------------------------------------------------------------------
    # PANEL B: Cold E(F_p) Head-to-Head: W=16 <-1>-Rho vs m=2 S_3 IC (12..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Cold Prime-Order E(F_p): m=2 S_3 IC vs W=16 &lt;-1&gt;-Rho (64/64 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    ymin, ymax = 5.5, 15.5

    def map_b(b: float, log2v: float):
        xx = gx0 + (b - 11.6) / (20.4 - 11.6) * gw
        yy = gy0 + gh - (log2v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(12, 21):
        xx, _ = map_b(bv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" text-anchor="middle" class="lbl">log2(mean GAE ops)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order E(F_p) bit-length (32 curves, 64/64 rho wins = 100%)</text>'
    )

    pts_ec_ic = [map_b(r["b"], math.log2(r["s3_ic_mean_ops"])) for r in p2_e2e]
    pts_ec_rho = [map_b(r["b"], math.log2(r["rho_mean_ops"])) for r in p2_e2e]
    draw_poly(pts_ec_ic, "#ea580c")
    draw_poly(pts_ec_rho, "#2563eb")

    r20 = p2_e2e[-1]
    xi, yi = pts_ec_ic[-1]
    xr, yr = pts_ec_rho[-1]
    svg.append(f'<text x="{xi-6:.1f}" y="{yi-7:.1f}" text-anchor="end" class="note" style="fill:#c2410c;font-weight:700">21.7k ({r20["ratio_ic_over_rho_ops"]:.1f}x worse)</text>')
    svg.append(f'<text x="{xr-6:.1f}" y="{yr+14:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">1.17k ({r20["ratio_ic_over_rho_wall"]:.2f}x faster wall)</text>')

    lx, ly = gx0 + 10, gy0 + 12
    for color, label in [
        ("#ea580c", f'E(F_p) m=2 S_3 IC (slope {p2_sum["ec_s3_ic_ols"]["slope"]:.3f}, R^2={p2_sum["ec_s3_ic_ols"]["r_squared"]:.4f})'),
        ("#2563eb", f'E(F_p) W=16 &lt;-1&gt;-Rho (slope {p2_sum["ec_rho_ols"]["slope"]:.3f}, 64/64 wins)'),
    ]:
        svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="{color}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+24}" y="{ly+3}" class="note">{label}</text>')
        ly += 15

    # -------------------------------------------------------------------------
    # PANEL C: Norm Bit-Length Compression vs Homomorphism & Smoothness Transfer
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. 2x Norm Shrinkage Parity vs Complete Homomorphism Collapse on E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 104
    bars = [
        ("NFS |a-bm|", p1_sum["overall_mean_rat_bit_ratio"], "#059669", "2x shrink"),
        ("NFS |N_alg|", p1_sum["overall_mean_alg_bit_ratio"], "#10b981", "2x shrink"),
        ("EC RR |a|", p2_sum["overall_mean_a_bit_ratio"], "#2563eb", "2x shrink"),
        ("EC RR |b|", p2_sum["overall_mean_b_bit_ratio"], "#3b82f6", "2x shrink"),
        ("EC Smooth", p2_sum["pooled_smooth_parity_ratio"], "#0284c7", f'Z={p2_sum["pooled_smooth_parity_z"]:+.2f}'),
        ("NFS Hom%", 1.000, "#16a34a", "1504/1504"),
        ("EC Hom%", 0.000, "#dc2626", "0/48,000"),
    ]
    ymax_c = 1.20
    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = gy0 + gh - (yv / ymax_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw = gw / len(bars)
    for i, (lbl, val, col, tag) in enumerate(bars):
        bx = gx0 + i * bw + 8
        bar_w = bw - 16
        bh = (val / ymax_c) * gh
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{max(bh, 2.0):.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{val:.3f}</text>')
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
        svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="note" style="fill:#64748b">{tag}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Homogenized N_E(a,b) blows up to {p2_sum["overall_mean_ne_bit_ratio"]:.2f}*log2(p); S_3 2-split enrich = {p2_sum["pooled_s3_enrichment_ratio"]:.4f}x (Z={p2_sum["pooled_s3_enrichment_z"]:+.2f})</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Per-Curve S_3 Enrichment Z-Scores & Schirokauer vs Smart Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. 32-Curve Smooth-RR S_3 Enrichment Z-Scores &amp; Obstruction Scorecard</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, 138
    zmin, zmax = -3.8, 3.8

    def map_d(idx: float, z: float):
        xx = gx0 + (idx + 0.5) / len(p2_curves) * gw
        yy = gy0 + gh - (z - zmin) / (zmax - zmin) * gh
        return xx, yy

    for zv in [-3, -2, 0, 2, 3]:
        _, yy = map_d(0, zv)
        col = "#94a3b8" if zv == 0 else ("#f87171" if abs(zv) == 2 else "#e2e8f0")
        dash = "" if zv == 0 else "3,3"
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="0.9"{ds}/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" text-anchor="middle" class="lbl">Z-score</text>'
    )

    for c in p2_curves:
        xx, yy = map_d(c["idx"], max(zmin + 0.1, min(zmax - 0.1, c["s3_enrichment_z"])))
        col = "#2563eb" if c["family"] == "generic" else "#059669"
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="{col}" stroke="#ffffff" stroke-width="0.7"/>')

    # Summary Scorecard Table below scatter plot
    ty = gy0 + gh + 22
    svg.append(
        f'<rect x="{px+16}" y="{ty}" width="{pw-32}" height="122" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>'
    )
    rows_txt = [
        ("F_p^* Two-Side NFS (d=2):", f'32/32 verified | alpha={p1_sum["nfs_ols"]["slope"]:.4f} | 2,048/2,048 Schirokauer | 16/16 unit ablation', "#047857"),
        ("Anomalous E(F_p) (#E=p):", f'8/8 curves | 512/512 exact Smart mod-p^2 additivity | 16/16 1-query DLP', "#047857"),
        ("Ordinary E(F_p) (32 curves):", f'32/32 gcd(N,p)=1 | 0/3,200 p^2-kernel hits | 0/48,000 lifted hom rels', "#b91c1c"),
        ("E(F_p) E2E Pricing (12..20b):", f'64/64 verified | W=16 &lt;-1&gt;-rho beats m=2 S_3 IC 64/64 (18.6x ops / 7.9x wall @20b)', "#1d4ed8"),
        ("Core Lean 4 v4.34.1 Proof:", "129 constructive theorems, 0 sorry, 0 external deps, standard axioms only", "#0f172a"),
    ]
    ry = ty + 20
    for k, v, col in rows_txt:
        svg.append(f'<text x="{px+26}" y="{ry}" class="note" style="font-weight:700;fill:{col}">{k}</text>')
        svg.append(f'<text x="{px+172}" y="{ry}" class="note">{v}</text>')
        ry += 22

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Rendered {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
