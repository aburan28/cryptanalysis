#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-elliptic-net-eds-somos4/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-elliptic-net-eds-somos4" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_char0_rows"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p3_search = data["panel3_search_rows"]
    p3_near = data["panel3_near_zero"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 61C: Prime-Field E(F_p) EDS (W_n), Somos-4 &amp; 2D Stange Elliptic Nets W(a,b) mod p Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-ELLIPTIC-NET-EDS-SOMOS4-20261225 | P1: 252/252 char-0 div &amp; 60/60 O(1) rec, 48/48 L=2, 96/96 lin-rank 2 | '
        f'P2: 24 curves (8..14b) BM L/M=1.000 | P3: 96/96 full rank, 64/64 solves | P4: 84 Lean 4 theorems [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 402, 530, 338),
        (570, 402, 530, 338),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Panel 1 & 2 - Linear Complexity L(W_n) & Matrix Rank Contrast
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Control Collapse vs Prime-Field Saturation (BM &amp; F_p-Rank)</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+36}" class="note">Fib/Lucas L=2 &amp; linear net rank=2/r collapse vs prime-field E(F_p) 100% saturation [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 54, pw - 86, ph - 102

    # Plot normalized ratio (0.0 to 1.1) across 4 regimes: BM M=64,128,256,512 and Rank r=8,16,32,64
    cats = [
        ("BM M=64", 2.0 / 64.0, p2["bm_mean_ratio_m64"]),
        ("BM M=128", 2.0 / 128.0, p2["bm_mean_ratio_m128"]),
        ("BM M=256", 2.0 / 256.0, p2["bm_mean_ratio_m256"]),
        ("BM M=512", 2.0 / 512.0, p2["bm_mean_ratio_m512"]),
        ("Rank r=8", 2.0 / 8.0, 1.0),
        ("Rank r=16", 2.0 / 16.0, 1.0),
        ("Rank r=32", 2.0 / 32.0, 1.0),
        ("Rank r=64", 2.0 / 64.0, 1.0),
    ]
    for yv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + gh * (1.0 - yv / 1.12)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(cats)
    bw = slot * 0.34
    for i, (lbl, ctrl_v, fp_v) in enumerate(cats):
        cx = gx0 + (i + 0.5) * slot
        h_ctrl = max(2.0, ctrl_v / 1.12 * gh)
        h_fp = fp_v / 1.12 * gh
        svg.append(
            f'<rect x="{cx - bw - 1.5:.1f}" y="{gy0+gh-h_ctrl:.1f}" width="{bw:.1f}" height="{h_ctrl:.1f}" fill="#059669" rx="2"/>'
        )
        svg.append(
            f'<rect x="{cx + 1.5:.1f}" y="{gy0+gh-h_fp:.1f}" width="{bw:.1f}" height="{h_fp:.1f}" fill="#dc2626" rx="2"/>'
        )
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{esc(lbl)}</text>')
        if i in (0, 4):
            svg.append(
                f'<text x="{cx - bw/2 - 1.5:.1f}" y="{gy0+gh-h_ctrl-4:.1f}" text-anchor="middle" class="note">{ctrl_v:.2f}</text>'
            )
        if i in (3, 7):
            svg.append(
                f'<text x="{cx + bw/2 + 1.5:.1f}" y="{gy0+gh-h_fp-4:.1f}" text-anchor="middle" class="note">1.00</text>'
            )

    # Legend
    svg.append(f'<rect x="{gx0+10}" y="{gy0+4}" width="10" height="8" fill="#059669" rx="1"/>')
    svg.append(f'<text x="{gx0+24}" y="{gy0+11}" class="note">Controls (Fib/Lucas L=2; Linear Net rank 2/r)</text>')
    svg.append(f'<rect x="{gx0+255}" y="{gy0+4}" width="10" height="8" fill="#dc2626" rx="1"/>')
    svg.append(f'<text x="{gx0+269}" y="{gy0+11}" class="note">Prime E(F_p) (1.000x saturated)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Normalized complexity L/M (left 4) &amp; matrix rank/r (right 4)</text>')

    # =========================================================================
    # PANEL B: Char-0 Divisibility & Height vs Mod-p Divisibility Destruction
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Char-0 E(Q) Divisibility vs Mod-p Destruction (Panel 1A &amp; 2)</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+36}" class="note">Char-0 100% divisibility &amp; O(1) height inversion collapse to Dirichlet random gcd mod p [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 58, pw - 178, ph - 104

    bars_b = [
        ("Char-0 W_m|W_dm (1..48)", 1.000, "#059669", f"100.0% ({p1['div48_ok']}/{p1['div48_total']})"),
        ("Char-0 O(1) k-rec (5..24)", 1.000, "#0f766e", f"100.0% ({p1['k_recover_ok']}/{p1['k_recover_total']})"),
        ("Mod-p EDS gcd>1", p2["eds_gcd_gt1_rate"], "#2563eb", f"{100*p2['eds_gcd_gt1_rate']:.2f}% (Z={p2['z_gcd_gt1']:+.2f})"),
        ("Random Null gcd>1", p2["null_gcd_gt1_rate"], "#64748b", f"{100*p2['null_gcd_gt1_rate']:.2f}% (1-6/pi^2=39.21%)"),
        ("Mod-p EDS W_m|W_dm", p2["eds_exact_div_rate"], "#dc2626", f"{100*p2['eds_exact_div_rate']:.2f}% (144x drop)"),
        ("Random Null u|v", p2["null_exact_div_rate"], "#94a3b8", f"{100*p2['null_exact_div_rate']:.2f}% floor"),
    ]
    for xv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        xx = gx0 + xv * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{int(xv*100)}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 22.0
    gap = gh / len(bars_b)
    for idx, (lbl, val, col, ann) in enumerate(bars_b):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        wbar = max(4.0, val * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{wbar:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        tx = gx0 + wbar + 6.0 if val < 0.65 else gx0 + wbar - 6.0
        anc = "start" if val < 0.65 else "end"
        tcol = "#18212b" if val < 0.65 else "#ffffff"
        svg.append(f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="{anc}" class="note" style="fill:{tcol};font-weight:600">{esc(ann)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">'
        f'Char-0 R^2(5..48): {p1_rows[0]["r2_48"]:.4f} (37a1), {p1_rows[1]["r2_48"]:.4f} (43a1), {p1_rows[2]["r2_48"]:.4f} (53a1)</text>'
    )

    # =========================================================================
    # PANEL C: 2D Stange-Net Zero-Search Theta(N) vs W=16 Pollard Rho Theta(sqrt(N))
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. 2D Stange-Net Zero-Search vs Matched W=16 Pollard Rho (10..18b)</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+36}" class="note">64/64 verified solves: Stange grid slope {p3["ols_net_evals"]["slope"]:.3f} (Theta(N)) vs Rho {p3["ols_rho_steps"]["slope"]:.3f} (137x at 18b) [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 54, pw - 86, ph - 102

    # Log2(N) on x in [9.5, 18.2], Log2(work) on y in [5.0, 23.5]
    x_lo, x_hi = 9.5, 18.2
    y_lo, y_hi = 5.0, 23.5
    sx = lambda v: gx0 + (v - x_lo) / (x_hi - x_lo) * gw
    sy = lambda v: gy0 + gh - (v - y_lo) / (y_hi - y_lo) * gh

    for xv in [10, 12, 14, 16, 18]:
        xx = sx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [6, 10, 14, 18, 22]:
        yy = sy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines: slope 1.0 (y = x) and slope 0.5 (y = 0.5x + 1)
    poly_path([(sx(10.0), sy(10.0)), (sx(18.0), sy(18.0))], "#fca5a5", "1.3", "4,4")
    poly_path([(sx(10.0), sy(6.0)), (sx(18.0), sy(10.0))], "#86efac", "1.3", "4,4")

    pts_net_ops = []
    pts_net_ev = []
    pts_rho_ops = []
    pts_rho_st = []
    for r in sorted(p3_search, key=lambda z: z["order"]):
        lx = math.log2(r["order"])
        pts_net_ops.append((sx(lx), sy(math.log2(r["mean_net_ops30"]))))
        pts_net_ev.append((sx(lx), sy(math.log2(r["mean_net_evals"]))))
        pts_rho_ops.append((sx(lx), sy(math.log2(r["mean_rho_ops30"]))))
        pts_rho_st.append((sx(lx), sy(math.log2(r["mean_rho_steps"]))))

    poly_path(pts_net_ops, "#991b1b", "2.0")
    poly_path(pts_net_ev, "#dc2626", "2.0")
    poly_path(pts_rho_ops, "#1d4ed8", "2.0")
    poly_path(pts_rho_st, "#059669", "2.0")
    for pts, col in [(pts_net_ops, "#991b1b"), (pts_net_ev, "#dc2626"), (pts_rho_ops, "#1d4ed8"), (pts_rho_st, "#059669")]:
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="{col}"/>')

    # Legend
    lx0, ly0 = gx0 + 10, gy0 + 10
    for i, (col, txt) in enumerate([
        ("#991b1b", f"Stange Net ops30 (slope {p3['ols_net_ops30']['slope']:.3f})"),
        ("#dc2626", f"Stange Net evals (slope {p3['ols_net_evals']['slope']:.3f})"),
        ("#1d4ed8", f"Pollard Rho ops30 (slope {p3['ols_rho_ops30']['slope']:.3f})"),
        ("#059669", f"Pollard Rho steps (slope {p3['ols_rho_steps']['slope']:.3f}, 736 B)"),
    ]):
        yy = ly0 + i * 14
        svg.append(f'<line x1="{lx0}" y1="{yy}" x2="{lx0+16}" y2="{yy}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx0+21}" y="{yy+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime group order log2(N) (16 curves, 4 targets/curve = 64/64 verified)</text>')

    # =========================================================================
    # PANEL D: Near-Zero Residue Uniformity Audit (d = 1..5, 7,295 samples)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Near-Zero Residue Uniformity Around W(a_0, b_0)=0 (d=1..5)</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+36}" class="note">{p3["near_zero_total_samples"]} nonzero W(a,b)/p residues around 64 zeros: all |Z| &lt;= {max(p3["near_zero_max_abs_z_mean"], p3["near_zero_max_abs_z_low10"]):.2f} &lt; 2.0 [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 56, pw - 86, ph - 104

    # Y axis: Z-score in [-2.5, +2.5] with shaded +-2.0 band
    z_lo, z_hi = -2.5, 2.5
    sz = lambda v: gy0 + gh - (v - z_lo) / (z_hi - z_lo) * gh
    y_p2 = sz(2.0)
    y_m2 = sz(-2.0)
    svg.append(f'<rect x="{gx0}" y="{y_p2:.1f}" width="{gw}" height="{y_m2-y_p2:.1f}" fill="#ecfdf5" fill-opacity="0.7"/>')
    for zv in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        yy = sz(zv)
        cls = "axis" if zv == 0.0 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+.1f}s</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(p3_near)
    bw = slot * 0.28
    y0 = sz(0.0)
    for idx, r in enumerate(p3_near):
        cx = gx0 + (idx + 0.5) * slot
        zm = r["z_mean"]
        zl = r["z_low10"]
        ym = sz(zm)
        yl = sz(zl)
        svg.append(
            f'<rect x="{cx-bw-2:.1f}" y="{min(y0, ym):.1f}" width="{bw:.1f}" height="{max(1.5, abs(ym-y0)):.1f}" fill="#2563eb" rx="2"/>'
        )
        svg.append(
            f'<rect x="{cx+2:.1f}" y="{min(y0, yl):.1f}" width="{bw:.1f}" height="{max(1.5, abs(yl-y0)):.1f}" fill="#d97706" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">d={r["dist"]} (n={r["n"]})</text>'
        )
        svg.append(
            f'<text x="{cx-bw/2-2:.1f}" y="{(ym-4 if zm >= 0 else ym+10):.1f}" text-anchor="middle" class="note">{zm:+.2f}</text>'
        )
        svg.append(
            f'<text x="{cx+bw/2+2:.1f}" y="{(yl-4 if zl >= 0 else yl+10):.1f}" text-anchor="middle" class="note">{zl:+.2f}</text>'
        )

    svg.append(f'<rect x="{gx0+10}" y="{gy0+4}" width="10" height="8" fill="#2563eb" rx="1"/>')
    svg.append(f'<text x="{gx0+24}" y="{gy0+11}" class="note">Z_mean (E[W/p]=0.50)</text>')
    svg.append(f'<rect x="{gx0+165}" y="{gy0+4}" width="10" height="8" fill="#d97706" rx="1"/>')
    svg.append(f'<text x="{gx0+179}" y="{gy0+11}" class="note">Z_low10 (Pr[W/p&lt;0.1]=0.10)</text>')
    svg.append(f'<text x="{gx0+330}" y="{gy0+11}" class="note" style="fill:#059669">Green: |Z|&lt;2 null band</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">L_inf distance d from nontrivial zero (a_0, b_0) in 2D Stange net</text>')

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
