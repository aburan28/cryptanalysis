#!/usr/bin/env python3
"""Generate publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB) for Wave 76A."""
import json
import math
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
STUDY = Path(__file__).resolve().parent
RES_PATH = ROOT / "benchmarks" / "20261225-prime-toric-newton-polytope-bkk-semaev" / "results.json"
SVG_PATH = STUDY / "REPORT.svg"
PDF_PATH = STUDY / "REPORT.pdf"


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def build_svg(d: dict) -> str:
    W, H = 1200, 820
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  .bg { fill: #f8fafc; }",
        "  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }",
        "  .title { font: 700 17px 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .sub { font: 400 11.5px 'DejaVu Sans', Arial, sans-serif; fill: #475569; }",
        "  .ptitle { font: 700 13px 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .lbl { font: 400 10.5px 'DejaVu Sans', Arial, sans-serif; fill: #334155; }",
        "  .num { font: 700 10px 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .axis { stroke: #64748b; stroke-width: 1.1; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }",
        "</style>",
        f'<rect class="bg" x="0" y="0" width="{W}" height="{H}"/>',
        '<text class="title" x="28" y="34">Wave 76A: BKK Mixed Volume, Exact Newt(S3)/Newt(S4), &amp; Sparse Toric Resultants on Prime-Field E(Fp)</text>',
        '<text class="sub" x="28" y="53">PRIME-TORIC-NEWTON-POLYTOPE-BKK-SEMAEV-20261225 | 72/72 Verified ECDLP Solves | 9,600 Cold BKK Checks | 110 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>',
    ]

    # Panel A (top-left): Positive Control A BKK Compression & F_p-Mul Speedup
    px, py, pw, ph = 24, 72, 564, 345
    lines.append(f'<rect class="card" x="{px}" y="{py}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">A. Positive Control A: BKK Compression &amp; Sparse Resultant Speedup</text>')
    lines.append(f'<text class="sub" x="{px+16}" y="{py+40}">Exact MV/Bezout ratio &amp; Macaulay Fp-mul speedup (56/56 = 100% roots, 0 MV violations)</text>')

    fams = d["panel1_positive_control_a"]
    y0 = py + 66
    bar_h = 14
    row_gap = 38
    max_val = 20.0
    x_left = px + 165
    bar_max_w = 340
    # Legend
    lines.append(f'<rect x="{px+350}" y="{py+48}" width="10" height="10" fill="#2563eb"/>')
    lines.append(f'<text class="lbl" x="{px+364}" y="{py+57}">Bezout/MV</text>')
    lines.append(f'<rect x="{px+445}" y="{py+48}" width="10" height="10" fill="#0d9488"/>')
    lines.append(f'<text class="lbl" x="{px+459}" y="{py+57}">Fp-mul speedup</text>')

    for idx, fam in enumerate(fams):
        yy = y0 + idx * row_gap
        label = fam["name"].replace("3d_sparse_corner_", "3D corner ").replace("3d_", "3D ").replace("2d_", "2D ")
        lines.append(f'<text class="lbl" x="{x_left-8}" y="{yy+14}" text-anchor="end">{esc(label)}</text>')
        w1 = max(2.0, min(bar_max_w, (fam["bkk_compression"] / max_val) * bar_max_w))
        w2 = max(2.0, min(bar_max_w, (fam["fmul_speedup"] / max_val) * bar_max_w))
        lines.append(f'<rect x="{x_left}" y="{yy}" width="{w1:.1f}" height="{bar_h-2}" fill="#2563eb" rx="2"/>')
        lines.append(f'<text class="num" x="{x_left+w1+5:.1f}" y="{yy+10}">{fam["bkk_compression"]:.2f}x (MV={fam["mixed_volume"]})</text>')
        lines.append(f'<rect x="{x_left}" y="{yy+14}" width="{w2:.1f}" height="{bar_h-2}" fill="#0d9488" rx="2"/>')
        lines.append(f'<text class="num" x="{x_left+w2+5:.1f}" y="{yy+24}">{fam["fmul_speedup"]:.2f}x ({fam["toric_rows"]}x{fam["toric_cols"]} vs {fam["dense_rows"]}x{fam["dense_cols"]})</text>')

    # Panel B (top-right): Polytope Volume & Prime-Field Factor-Base MV Scaling
    px, py, pw, ph = 612, 72, 564, 345
    lines.append(f'<rect class="card" x="{px}" y="{py}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">B. Prime-Field Factor-Base MV Scaling (|B| = 4..64) vs O(1) Fp3 Weil</text>')
    lines.append(f'<text class="sub" x="{px+16}" y="{py+40}">Exact log2(MV): prime-field S3/S4 grow as 2|B|, 2|B|^2, 4|B|^2 vs O(1) Fp3 MV=24,28</text>')

    gx, gy, gw, gh = px + 62, py + 62, 476, 226
    lines.append(f'<line class="axis" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<line class="axis" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')

    def map_x_fb(fb: float) -> float:
        return gx + ((math.log2(fb) - 2.0) / 4.0) * gw  # log2(4)=2 .. log2(64)=6

    def map_y_mv(v: float) -> float:
        return gy + gh - ((math.log2(v) - 2.0) / 14.0) * gh  # log2=2 .. 16

    for yv in [4, 8, 12, 16]:
        yy = gy + gh - ((yv - 2.0) / 14.0) * gh
        lines.append(f'<line class="grid" x1="{gx}" y1="{yy:.1f}" x2="{gx+gw}" y2="{yy:.1f}"/>')
        lines.append(f'<text class="lbl" x="{gx-8}" y="{yy+4:.1f}" text-anchor="end">2^{yv}</text>')
    for fb in [4, 8, 16, 32, 64]:
        xx = map_x_fb(fb)
        lines.append(f'<line class="grid" x1="{xx:.1f}" y1="{gy}" x2="{xx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="lbl" x="{xx:.1f}" y="{gy+gh+16}" text-anchor="middle">|B|={fb}</text>')

    gen_fb = [r for r in d["panel3a_fb_mv_scaling"] if r["curve_family"] == "generic_ab_nonzero"]
    series = [
        ("S4 MV3 = 4|B|^2 (3x < Bez)", "#dc2626", [(r["fb_size"], r["mv3_s4_slice"]) for r in gen_fb]),
        ("S3 MV3 = 2|B|^2 (2x < Bez)", "#ea580c", [(r["fb_size"], r["mv3_s3"]) for r in gen_fb]),
        ("S3|xQ MV2 = 2|B| (2x < Bez)", "#2563eb", [(r["fb_size"], r["mv2_s3_slice"]) for r in gen_fb]),
        ("Fp3 Weil O(1) MV3 = 24..28", "#059669", [(r["fb_size"], 24) for r in gen_fb]),
    ]
    for idx, (lbl, col, pts) in enumerate(series):
        poly_pts = " ".join(f"{map_x_fb(x):.1f},{map_y_mv(y):.1f}" for x, y in pts)
        dash = ' stroke-dasharray="6,3"' if "O(1)" in lbl else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.4"{dash} points="{poly_pts}"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{map_x_fb(x):.1f}" cy="{map_y_mv(y):.1f}" r="3.2" fill="{col}"/>')
        lx = gx + 12
        ly = gy + 16 + idx * 16
        lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+18}" y2="{ly-3}" stroke="{col}" stroke-width="2.4"{dash}/>')
        lines.append(f'<text class="lbl" x="{lx+24}" y="{ly}">{esc(lbl)}</text>')

    lines.append(f'<text class="lbl" x="{px+16}" y="{py+332}">Newt(S3) V3: generic=28, j=0=27, j=1728=16 (&lt; cube 48 &lt; dense 64); Newt(S4|xQ)=384 (&lt; 1728)</text>')

    # Panel C (bottom-left): End-to-End ECDLP Scaling (Fp3 Weil vs <-1>-Rho vs Toric/Dense S3 IC)
    px, py, pw, ph = 24, 436, 564, 360
    lines.append(f'<rect class="card" x="{px}" y="{py}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">C. End-to-End Live ECDLP Scaling (72/72 Verified [k_rec]G == Q)</text>')
    lines.append(f'<text class="sub" x="{px+16}" y="{py+40}">log2(exact Fp-muls) vs log2(group order): Fp3 Weil sub-rho (0.36) vs Fp S3 IC (1.16..1.51)</text>')

    gx, gy, gw, gh = px + 62, py + 62, 476, 238
    lines.append(f'<line class="axis" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<line class="axis" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')

    def map_x_b(b: float) -> float:
        return gx + ((b - 10.0) / 8.5) * gw

    def map_y_f(lg: float) -> float:
        return gy + gh - ((lg - 7.0) / 24.0) * gh

    for yv in [10, 15, 20, 25, 30]:
        yy = map_y_f(yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{yy:.1f}" x2="{gx+gw}" y2="{yy:.1f}"/>')
        lines.append(f'<text class="lbl" x="{gx-8}" y="{yy+4:.1f}" text-anchor="end">2^{yv}</text>')
    for bv in [10, 12, 14, 16, 18]:
        xx = map_x_b(bv)
        lines.append(f'<line class="grid" x1="{xx:.1f}" y1="{gy}" x2="{xx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="lbl" x="{xx:.1f}" y="{gy+gh+16}" text-anchor="middle">{bv}b</text>')

    by_bit = [r for r in d["panel3c_e2e_by_bit"] if r["rho_fmuls"] > 0]
    e2e = d["panel3c_e2e_summary"]
    rho_pts = [(r["bits"], math.log2(r["rho_fmuls"])) for r in by_bit]
    toric_pts = [(r["bits"], math.log2(r["toric_ic_fmuls"])) for r in by_bit]
    dense_pts = [(r["bits"], math.log2(r["dense_ic_fmuls"])) for r in by_bit]
    # Group Fp3 Weil solves by prime
    weil_by_p = {}
    for w in d["panel2_fp3_weil_ecdlp"]:
        weil_by_p.setdefault(w["p"], []).append((w["bits"], w["fmuls"]))
    weil_pts = sorted(
        (sum(x[0] for x in v) / len(v), math.log2(sum(x[1] for x in v) / len(v)))
        for v in weil_by_p.values()
    )

    e2e_series = [
        (f'dense_bezout_s3_fp_ic (slope {e2e["dense_bezout_s3_fp_ic"]["slope_fmuls"]:.2f})', "#dc2626", dense_pts),
        (f'toric_bkk_s3_fp_ic (slope {e2e["toric_bkk_s3_fp_ic"]["slope_fmuls"]:.2f})', "#ea580c", toric_pts),
        (f'toric_bkk_fp3_weil (slope {e2e["toric_bkk_fp3_weil_control"]["slope_fmuls"]:.2f} < 0.5)', "#059669", weil_pts),
        (f'cold_neg1_rho_w16 (slope {e2e["cold_neg1_rho_w16"]["slope_fmuls"]:.2f})', "#1d4ed8", rho_pts),
    ]
    for idx, (lbl, col, pts) in enumerate(e2e_series):
        poly_pts = " ".join(f"{map_x_b(x):.1f},{map_y_f(y):.1f}" for x, y in pts)
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.4" points="{poly_pts}"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{map_x_b(x):.1f}" cy="{map_y_f(y):.1f}" r="3.2" fill="{col}"/>')
        lx = gx + 10
        ly = gy + 14 + idx * 15
        lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+16}" y2="{ly-3}" stroke="{col}" stroke-width="2.4"/>')
        lines.append(f'<text class="lbl" x="{lx+22}" y="{ly}">{esc(lbl)}</text>')

    lines.append(f'<text class="lbl" x="{px+16}" y="{py+344}">At 18b: toric S3 IC cuts dense by 38.1x yet loses to &lt;-1&gt;-rho by 7,864.8x in Fp-muls [pcc:unverified]</text>')

    # Panel D (bottom-right): BKK Sharpness Audit (9,600 cold instances) & Lean 4 Barrier Summary
    px, py, pw, ph = 612, 436, 564, 360
    lines.append(f'<rect class="card" x="{px}" y="{py}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">D. Cold E(Fp) BKK Sharpness (9,600 Checks) &amp; Formal Obstruction</text>')
    lines.append(f'<text class="sub" x="{px+16}" y="{py+40}">20 cold curves (12..20b), |B|=12, MV=24 vs matched random sparse Newt(S3) null</text>')

    sh = d["panel3b_bkk_sharpness"]
    rows_d = [
        ("Cold E(Fp) Alg-Closure BKK Sharpness", f'{sh["cold_exact_bkk_sharp_count"]}/9,600 ({sh["cold_exact_bkk_sharp_rate"]*100:.2f}%)', "#0f172a"),
        ("Random Sparse Newt(S3) Null Sharpness", f'{sh["null_exact_bkk_sharp_count"]}/9,600 ({sh["null_exact_bkk_sharp_rate"]*100:.2f}%)', "#475569"),
        ("Cold Face Drops (Inf / Zero) &amp; >MV", f'{sh["cold_face_inf_drops"]} inf, {sh["cold_face_zero_drops"]} zero, {sh["max_roots_exceeding_mv"]} >MV', "#0d9488"),
        ("Interval Fp* Root Density (Cold vs Null)", f'{sh["cold_mean_fp_torus_ratio"]:.4f} vs {sh["null_mean_fp_torus_ratio"]:.4f} (Z={sh["welch_z_fp_torus_ratio"]:+.2f})', "#2563eb"),
        ("Fp3 Weil S3 3-Line / Fixed-Target MV3", "28 / 24 vs 64 Bezout (O(1) across p=11..1009)", "#059669"),
        ("Prime-Field S3/S4 MV Scaling Law", "2|B| (2D), 2|B|^2 (S3), 4|B|^2 (S4) [all 3 j]", "#ea580c"),
        ("Prime-Field IC Barrier (Lean 4 Certified)", "m=2: (cT)^3>=p^2 (p^{2/3}), m=3: (cT)^4>=p^3 (p^{3/4})", "#dc2626"),
        ("Core Lean 4 v4.34.1 Formalization", "110 constructive theorems, 0 sorry, [propext, Quot.sound]", "#7c3aed"),
    ]
    ry = py + 72
    for idx, (k, v, col) in enumerate(rows_d):
        bg = "#f8fafc" if idx % 2 == 0 else "#ffffff"
        lines.append(f'<rect x="{px+16}" y="{ry-14}" width="{pw-32}" height="30" fill="{bg}" rx="4"/>')
        lines.append(f'<text class="lbl" x="{px+24}" y="{ry+4}">{k}</text>')
        lines.append(f'<text class="num" x="{px+pw-24}" y="{ry+4}" text-anchor="end" fill="{col}">{v}</text>')
        ry += 34

    lines.append(f'<text class="lbl" x="{px+16}" y="{py+344}">Verdict: Scoped negative on prime-field E(Fp) — O(1) toric savings preserve super-rho IC barriers [pcc:unverified]</text>')
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def main() -> None:
    d = json.loads(RES_PATH.read_text())
    svg_text = build_svg(d)
    SVG_PATH.write_text(svg_text)
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(PDF_PATH), str(SVG_PATH)],
        check=True,
    )
    print(f"Wrote {SVG_PATH} ({SVG_PATH.stat().st_size} bytes) and {PDF_PATH} ({PDF_PATH.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
