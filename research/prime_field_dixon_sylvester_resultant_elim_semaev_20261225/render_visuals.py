#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-dixon-sylvester-resultant-semaev/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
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
            / "20261225-prime-dixon-sylvester-resultant-semaev"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p2a = data["panel2a_summary"]
    p3a_rows = data["panel3a_rows"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_rows"]
    sm_tbl = data["semaev_blowup_table"]

    w, h = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        "<style>",
        "  text { font-family: 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 16px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #475569; }",
        "  .ptitle { font-size: 12.5px; font-weight: 700; fill: #1e293b; }",
        "  .lbl { font-size: 10.5px; font-weight: 600; fill: #334155; }",
        "  .tick { font-size: 9.5px; fill: #475569; }",
        "  .note { font-size: 9.5px; fill: #1e293b; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #334155; stroke-width: 1.2; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 99A: Prime-Field E(F_p) Sylvester, Bezout &amp; Dixon Resultant Elimination on Semaev Polynomials</text>',
        '<text x="24" y="46" class="sub">EXP-PDIX-001 | Controls: 48/48 Biv, 48/48 S3, 24/24 Dixon, 1600/1600 S4 | Cold: 28 E(F_p) (12..18b), 112/112 Rho vs S3/S4 | 204 Lean 4 Theorems (0 sorry)</text>',
    ]

    # Helper for panel boxes
    panels = [
        (24, 62, 524, 326),
        (572, 62, 524, 326),
        (24, 410, 524, 326),
        (572, 410, 524, 326),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )

    # =========================================================================
    # PANEL A (Top-Left): Positive Controls vs Cold Resultant Work OLS Slopes
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Scaling Exponents alpha (OLS log2 Work vs log2 p or log2 N)</text>')
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 98
    bars = [
        ("Dixon 2-var\nCtrl (24/24)", max(0.0, p2a["ols_slope_all"]), "#059669"),
        ("Syl/Bez Biv\nCtrl (48/48)", p1a["ols_slope_deg3"], "#10b981"),
        ("W=16 Neg\nRho (112/112)", p4["alpha_rho_adds"], "#2563eb"),
        ("S3 1-Rel\nDeg Work", p3b["alpha_s3_single_deg"], "#d97706"),
        ("S4 1-Rel\nDeg Work", p3b["alpha_s4_single_deg"], "#ea580c"),
        ("S4 Full-B\nDeg Work", p4["alpha_s4_full_deg"], "#dc2626"),
        ("S3 Full-B\nE2E Deg", p4["alpha_s3_full_deg"], "#b91c1c"),
        ("S3 Full\nSyl Ops", p4["alpha_s3_syl_ops"], "#7f1d1d"),
    ]
    y_max = 2.0
    for yv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        yy = gy0 + gh - (yv / y_max) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    # Birthday reference line alpha = 0.50
    y_rho = gy0 + gh - (0.5 / y_max) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_rho:.1f}" x2="{gx0+gw}" y2="{y_rho:.1f}" stroke="#2563eb" stroke-width="1.3" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_rho-5:.1f}" text-anchor="end" class="tick" fill="#1d4ed8">Pollard rho wall (alpha = 0.50)</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw = gw / len(bars) * 0.64
    gap = gw / len(bars)
    for idx, (label, val, col) in enumerate(bars):
        bx = gx0 + idx * gap + (gap - bw) / 2
        bh = max(2.0, (min(val, y_max) / y_max) * gh)
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{val:.2f}</text>')
        l1, l2 = label.split("\n")
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{esc(l2)}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Fitted OLS Exponent alpha</text>')

    # =========================================================================
    # PANEL B (Top-Right): Panel 3A Exact Resultant Degree Blowup (p in 101..509)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 3A: Exact S3 (2B) &amp; S4 (4B^2) Resultant Degrees (16 Curves, 0 Drops)</text>')
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 82
    x_min, x_max = 90.0, 520.0
    y_min_b, y_max_b = 0.0, 280.0
    for yv in [0, 70, 140, 210, 280]:
        yy = gy0 + gh - (yv / y_max_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [100, 200, 300, 400, 500]:
        xx = gx0 + ((xv - x_min) / (x_max - x_min)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def pt_b(xv: float, yv: float) -> tuple[float, float]:
        return (
            gx0 + ((xv - x_min) / (x_max - x_min)) * gw,
            gy0 + gh - (yv / y_max_b) * gh,
        )

    # Curve 4 * p^(2/3)
    pts_4p23 = [pt_b(float(r["p"]), r["four_p_two_thirds"]) for r in p3a_rows]
    svg.append(
        '<polyline fill="none" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="4,3" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_4p23)
        + '"/>'
    )
    # Curve sqrt(p)
    pts_sqrt = [pt_b(float(r["p"]), math.sqrt(r["p"])) for r in p3a_rows]
    svg.append(
        '<polyline fill="none" stroke="#2563eb" stroke-width="1.5" stroke-dasharray="4,3" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_sqrt)
        + '"/>'
    )
    # S4 two-step exact degree = 4*B_cbrt^2
    pts_s4 = [pt_b(float(r["p"]), float(r["s4_two_step_deg_cbrt"])) for r in p3a_rows]
    svg.append(
        '<polyline fill="none" stroke="#dc2626" stroke-width="2" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_s4)
        + '"/>'
    )
    for x, y in pts_s4:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')
    # S3 sqrt exact degree = 2*B_sqrt
    pts_s3s = [pt_b(float(r["p"]), float(r["s3_deg_sqrt"])) for r in p3a_rows]
    svg.append(
        '<polyline fill="none" stroke="#d97706" stroke-width="2" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_s3s)
        + '"/>'
    )
    for x, y in pts_s3s:
        svg.append(f'<rect x="{x-2.6:.1f}" y="{y-2.6:.1f}" width="5.2" height="5.2" fill="#d97706"/>')
    # S3 cbrt exact degree = 2*B_cbrt
    pts_s3c = [pt_b(float(r["p"]), float(r["s3_deg_cbrt"])) for r in p3a_rows]
    svg.append(
        '<polyline fill="none" stroke="#059669" stroke-width="1.8" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_s3c)
        + '"/>'
    )
    # Legend B
    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="222" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_b = [
        ("#dc2626", "S4 two-step deg = 4*B_cbrt^2 (16/16)"),
        ("#94a3b8", "Lower bound 4*p^(2/3) (dashed)"),
        ("#d97706", "S3 eliminant deg = 2*B_sqrt (16/16)"),
        ("#059669", "S3 eliminant deg = 2*B_cbrt; blue=sqrt(p)"),
    ]
    for i, (col, txt) in enumerate(leg_b):
        ly = gy0 + 22 + i * 15
        svg.append(f'<line x1="{gx0+18}" y1="{ly-3}" x2="{gx0+34}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+40}" y="{ly}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+31}" text-anchor="middle" class="lbl">Prime Modulus p in [101, 509]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact Univariate Resultant Degree</text>')

    # =========================================================================
    # PANEL C (Bottom-Left): Panel 4 E2E Head-to-Head Scaling (12..18b, 28 Curves)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 4: Head-to-Head E2E Work (28 Cold E(F_p) Curves, 12..18b)</text>')
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 82
    by_b = defaultdict(list)
    for r in p4_rows:
        by_b[r["bits"]].append(r)
    bits_sorted = sorted(by_b.keys())
    x_min_c, x_max_c = 11.6, 18.4
    y_min_c, y_max_c = 5.0, 36.0
    for yv in [5, 10, 15, 20, 25, 30, 35]:
        yy = gy0 + gh - ((yv - y_min_c) / (y_max_c - y_min_c)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for b in bits_sorted:
        xx = gx0 + ((b - x_min_c) / (x_max_c - x_min_c)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def pt_c(b: float, log2v: float) -> tuple[float, float]:
        return (
            gx0 + ((b - x_min_c) / (x_max_c - x_min_c)) * gw,
            gy0 + gh - ((log2v - y_min_c) / (y_max_c - y_min_c)) * gh,
        )

    series_c = [
        ("s3_live_syl_ops", "#7f1d1d", f"S3 Live Sylvester Ops (alpha={p4['alpha_s3_syl_ops']:.2f})"),
        ("s4_full_deg_work_exp", "#dc2626", f"S4 Ideal Deg Work (alpha={p4['alpha_s4_full_deg']:.2f})"),
        ("s3_live_ideal_deg_work", "#d97706", f"S3 Live E2E Ideal Deg (alpha={p4['alpha_s3_full_deg']:.2f})"),
        ("rho_mean_adds", "#2563eb", f"W=16 Neg Rho EC Adds (alpha={p4['alpha_rho_adds']:.2f}, 720B)"),
    ]
    for key, col, _ in series_c:
        pts = []
        for b in bits_sorted:
            avg_v = sum(r[key] for r in by_b[b]) / len(by_b[b])
            pts.append(pt_c(float(b), math.log2(avg_v)))
        svg.append(
            f'<polyline fill="none" stroke="{col}" stroke-width="2.1" points="'
            + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
            + '"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="68" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for i, (_, col, lbl) in enumerate(series_c):
        ly = gy0 + 20 + i * 15
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+32}" y2="{ly-3}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<text x="{gx0+38}" y="{ly}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+31}" text-anchor="middle" class="lbl">Curve Prime Bit-Length b (h = 1)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(Measured Work / Field Ops)</text>')

    # =========================================================================
    # PANEL D (Bottom-Right): Universal m=2..6 secp256k1 Resultant Wall (Lean 4)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Certified secp256k1 Universal Resultant Degree Wall (m = 2..6)</text>')
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 82
    y_max_d = 256.0
    for yv in [0, 64, 128, 192, 256]:
        yy = gy0 + gh - (yv / y_max_d) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}b</text>')
    # Pollard rho 128b line
    y_128 = gy0 + gh - (128.0 / y_max_d) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_128:.1f}" x2="{gx0+gw}" y2="{y_128:.1f}" stroke="#2563eb" stroke-width="1.5" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_128-5:.1f}" text-anchor="end" class="tick" fill="#1d4ed8">secp256k1 Pollard rho = 2^128</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw_d = gw / len(sm_tbl) * 0.56
    gap_d = gw / len(sm_tbl)
    colors_d = ["#64748b", "#d97706", "#dc2626", "#b91c1c", "#7f1d1d"]
    for idx, row in enumerate(sm_tbl):
        m = row["m"]
        bits_deg = row["secp256k1_log2_res_deg"]
        gap_bits = row["secp256k1_bits_above_rho"]
        bx = gx0 + idx * gap_d + (gap_d - bw_d) / 2
        bh = (bits_deg / y_max_d) * gh
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw_d:.1f}" height="{bh:.1f}" fill="{colors_d[idx]}" rx="2"/>')
        svg.append(f'<text x="{bx+bw_d/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="tick">{bits_deg:.1f}b (+{gap_bits:.1f}b)</text>')
        svg.append(f'<text x="{bx+bw_d/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">m={m} (S_{m})</text>')
        svg.append(f'<text x="{bx+bw_d/2:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">deg_i={row["deg_i_sm"]}, exp={m-1}/{m}</text>')

    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(Univariate Resultant Degree)</text>')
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
