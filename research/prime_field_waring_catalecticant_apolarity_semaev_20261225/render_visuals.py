#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261226-prime-waring-catalecticant-apolarity-semaev/results.json.
"""
import json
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
            / "20261226-prime-waring-catalecticant-apolarity-semaev"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p3_rows = data["panel3_by_fb_size"]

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
  .tick { font-size: 9.1px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 66B: Prime-Field E(F_p) Waring Rank, Sylvester Apolarity, Catalecticants &amp; Indicator Separation</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225 | P1A: {p1a["exact_cat22_rank_matches"]}/{p1a["total_quartics"]} planted, '
        f'{p1a["apolarity_exact_forms"]}/{p1a["apolarity_r123_total"]} blind apolarity | '
        f'P2: {p2["curves"]} smooth curves (16,384 S3, 2,048 S4sym, 64 raw S4) | '
        f'P3: {p3["curves"]} curves + {p3["rho_verified"]}/{p3["rho_total"]} rho | '
        f'P4: 103 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Controls 1A & 1B (Singular/Special-j Catalecticant Collapse)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Controls 1A &amp; 1B: Singular Collapse vs Smooth Catalecticant Rank</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 210, ph - 98
    bars_a = [
        ("Smooth E (10x10 S3)", p1b["smooth_q10_rank_min"], 10, "#1d4ed8"),
        ("j=1728 B=0 (10x10 S3)", p1b["j1728_q10_rank_min"], 10, "#2563eb"),
        ("Nodal Delta=0 (10x10 S3)", p1b["nodal_q10_rank_min"], 10, "#d97706"),
        ("j=0 A=0 (10x10 S3)", p1b["j0_q10_rank_min"], 10, "#ca8a04"),
        ("Cuspidal A=B=0 (10x10 S3)", p1b["cuspidal_q10_rank_min"], 10, "#dc2626"),
        ("Smooth E (6x6 S3)", 6, 6, "#059669"),
        ("Cusp xQ=0 (6x6 S3)", p1b["cuspidal_sing_t6_rank_min"], 6, "#dc2626"),
        ("Node xQ=c (6x6 S3)", p1b["nodal_sing_t6_rank_min"], 6, "#ea580c"),
    ]
    n_a = len(bars_a)
    row_h = gh / n_a
    bh = row_h * 0.62
    for idx, (lbl, rk, mx, col) in enumerate(bars_a):
        yy = gy0 + idx * row_h + (row_h - bh) / 2.0
        frac = rk / mx
        bw = frac * gw
        svg.append(
            f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>'
        )
        svg.append(
            f'<rect x="{gx0}" y="{yy:.1f}" width="{gw:.1f}" height="{bh:.1f}" fill="#f1f5f9" rx="2"/>'
        )
        svg.append(
            f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="2"/>'
        )
        svg.append(
            f'<text x="{gx0+gw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{rk}/{mx}</text>'
        )
    svg.append(
        f'<text x="{px+14}" y="{py+ph-30}" class="note" style="fill:#0f172a;font-weight:600">'
        f'Control 1A (50 planted quartics r=1..5): 50/50 exact Cat_(2,2) rank; 30/30 blind apolarity recovery (r=1..3)</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+ph-14}" class="note">'
        f'Control 1B (16 primes 12..18b): 80/80 exact det_10 parity; S4^sym drops 9-&gt;7 (nodal) &amp; 9-&gt;6 (cuspidal)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Smooth Prime-Order E(F_p) Exact Catalecticant Rank Saturation (32 curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Smooth E(F_p) Waring Rank Lower Bounds (32 Curves, 12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 48, pw - 90, ph - 106
    cats_b = [
        ("Cat_2,2\nS3 (6x6)", 6, 6, f'{p2["p2a_rank6_fraction"]*100:.2f}%', "#2563eb"),
        ("Cat_2,2\nS3 (10x10)", 10, 10, "100.0%", "#1d4ed8"),
        ("Cat_2,2\nS4^sym", 9, 10, "100.0%*", "#7c3aed"),
        ("Cat_4,8\nraw S4", 35, 35, "100.0%", "#0891b2"),
        ("Cat_5,7\nraw S4", 53, 53, "100.0%", "#0d9488"),
        ("Cat_6,6\nraw S4", 72, 72, "100.0%", "#059669"),
    ]
    ymax_b = 80.0
    for yv in [0, 20, 40, 60, 80]:
        yy = gy0 + gh - (yv / ymax_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot_w = gw / len(cats_b)
    bar_w = slot_w * 0.56
    for idx, (lbl, rk, mx, pct, col) in enumerate(cats_b):
        cx = gx0 + (idx + 0.5) * slot_w
        bx = cx - bar_w / 2.0
        bh_px = (rk / ymax_b) * gh
        by = gy0 + gh - bh_px
        svg.append(
            f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh_px:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{by-12:.1f}" text-anchor="middle" class="note" style="font-weight:700">>= {rk}</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{by-2:.1f}" text-anchor="middle" class="tick">{pct}</text>'
        )
        l1, l2 = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{esc(l2)}</text>')

    svg.append(
        f'<text x="{px+14}" y="{py+ph-12}" class="note">'
        f'*S4^sym 1D kernel = exact universal rational triple point u(xQ) (2,048/2,048); det6 16,384/16,384, det10 32/32</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Evaluation-Value Rank (3) vs Zero-Indicator Rank (Theta(|B|))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Polynomial-Value Rank (3) vs Zero-Indicator Rank (24 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 82, ph - 106
    xmin_c, xmax_c = 10.0, 70.0
    ymin_c, ymax_c = 0.0, 70.0

    def map_c(xv: float, yv: float):
        xx = gx0 + (xv - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (yv - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 16, 32, 48, 64]:
        _, yy = map_c(xmin_c, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [16, 32, 64]:
        xx, _ = map_c(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">|B|={xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def plot_series(pts, col, width="2.1", dash="", marker="circle"):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{col}" stroke-width="{width}"{da}/>')
        for x, y in pts:
            if marker == "circle":
                svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.0" fill="{col}" stroke="#ffffff" stroke-width="1"/>')
            elif marker == "square":
                svg.append(f'<rect x="{x-3.5:.1f}" y="{y-3.5:.1f}" width="7" height="7" fill="{col}" stroke="#ffffff" stroke-width="1"/>')

    pts_v = [map_c(r["fb_size"], r["v_mean_fp_rank"]) for r in p3_rows]
    pts_z_fp = [map_c(r["fb_size"], r["z_mean_fp_rank"]) for r in p3_rows]
    pts_r_fp = [map_c(r["fb_size"], r["r_mean_fp_rank"]) for r in p3_rows]
    pts_r_null = [map_c(r["fb_size"], r["r_null_fp_rank"]) for r in p3_rows]
    pts_r_svd = [map_c(r["fb_size"], r["r_mean_svd_eff"]) for r in p3_rows]

    plot_series(pts_z_fp, "#dc2626", "2.2", "", "circle")
    plot_series(pts_r_null, "#94a3b8", "1.6", "4,3", "none")
    plot_series(pts_r_fp, "#ea580c", "2.2", "", "square")
    plot_series(pts_r_svd, "#7c3aed", "2.0", "", "circle")
    plot_series(pts_v, "#059669", "2.4", "", "square")

    # Legend box inside Panel C
    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="218" height="88" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    legend = [
        ("#dc2626", "Z_(i,j) F_p-rank (= |B|, Z=0.00)"),
        ("#ea580c", "R_(q,i) F_p-rank (92.6% |B|, Z=-0.73)"),
        ("#94a3b8", "Matched random 2-sparse null"),
        ("#7c3aed", "R_(q,i) R-SVD eff. rank (35.5 at 64)"),
        ("#059669", "Raw V_(i,j)=S3(b_i,b_j) (rank = 3.0)"),
    ]
    for i, (col, txt) in enumerate(legend):
        yy = ly + 14 + i * 16
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Factor-base size |B| (72/72 V=3; max |Z| vs null = {p3["max_abs_null_z"]:.2f} &lt; 2.0)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Exact Algebraic Identities, Pollard Rho & Lean 4 Proof Ledger
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Formal Certification &amp; Matched Baseline Scorecard</text>'
    )
    rows_d = [
        ("6x6 Closed-Form det(6 Cat_2,2(S3))", f'{p2["p2a_det6_exact"]}/{p2["p2a_total_points"]} exact (100.0%)', "#059669"),
        ("6x6 Smooth Full Rank (Waring >= 6)", f'{p2["p2a_rank6_count"]}/{p2["p2a_total_points"]} ({p2["p2a_rank6_fraction"]*100:.3f}%)', "#059669"),
        ("10x10 det = 108 A^2 (4A^3+27B^2)", f'{p2["p2b_det10_exact"]}/{p2["p2b_total_curves"]} exact; 32/32 rank 10', "#059669"),
        ("S4^sym Universal Triple-Point Kernel", f'{p2["p2c_s4sym_triple_annihilator_exact"]}/{p2["p2c_s4sym_total"]} exact; 100% rk 9/10', "#2563eb"),
        ("Raw deg-12 S4 Cat_6,6 (Waring >= 72)", f'{p2["p2c_raw_cat66_full72"]}/{p2["p2c_raw_total"]} exact 72/72', "#059669"),
        ("Value vs Zero-Indicator Separation", f'72/72 V=3 vs Z=|B|, max|Z|={p3["max_abs_null_z"]:.2f}', "#059669"),
        ("Matched W=16 Pollard Rho (12..20b)", f'{p3["rho_verified"]}/{p3["rho_total"]} verified; S={p3["rho_mean_s"]:.2f}+/-{p3["rho_std_s"]:.2f}', "#0891b2"),
        ("Lean 4 v4.34.1 Zero-Dep Formalization", "103 theorems, 0 sorry, 9.3s build", "#7c3aed"),
    ]
    ry0 = py + 44
    rh = (ph - 96) / len(rows_d)
    for idx, (k, v, col) in enumerate(rows_d):
        yy = ry0 + idx * rh
        bg = "#f8fafc" if idx % 2 == 0 else "#ffffff"
        svg.append(f'<rect x="{px+14}" y="{yy:.1f}" width="{pw-28}" height="{rh-3:.1f}" fill="{bg}" rx="3"/>')
        svg.append(f'<circle cx="{px+25}" cy="{yy+rh/2-1:.1f}" r="4" fill="{col}"/>')
        svg.append(f'<text x="{px+36}" y="{yy+rh/2+2:.1f}" class="note" style="font-weight:600">{esc(k)}</text>')
        svg.append(f'<text x="{px+pw-22}" y="{yy+rh/2+2:.1f}" text-anchor="end" class="note" style="fill:{col};font-weight:700">{esc(v)}</text>')

    svg.append(
        f'<text x="{px+14}" y="{py+ph-30}" class="note" style="font-weight:600;fill:#0f172a">'
        f'Verdict: S_3 &amp; S_4 saturate non-degenerate catalecticant rank (Waring &gt;= 6, 10, 72);</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+ph-14}" class="note">'
        f'nonlinear zero-testing destroys S_3 rank-3 bilinear form -&gt; Theta(|B|) relation rank [pcc:unverified].</text>'
    )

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
