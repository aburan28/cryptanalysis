#!/usr/bin/env python3
"""Render publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 88D."""
from __future__ import annotations

import json
import math
import statistics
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
    res_path = repo_root / "benchmarks" / "20261225-prime-coppersmith-howgrave-graham-s3" / "results.json"
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p4 = d["panel4_summary"]

    W, H = 1200, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "text { font-family: 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        ".title { font-size: 16px; font-weight: 700; }",
        ".subtitle { font-size: 11px; fill: #475569; }",
        ".ptitle { font-size: 12.5px; font-weight: 700; fill: #0f172a; }",
        ".lbl { font-size: 10.5px; fill: #334155; }",
        ".tick { font-size: 9.5px; fill: #475569; }",
        ".note { font-size: 9.5px; fill: #1e293b; }",
        ".grid { stroke: #e2e8f0; stroke-width: 1; }",
        ".axis { stroke: #475569; stroke-width: 1.2; }",
        "</style>",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 88D: Coppersmith / Howgrave-Graham LLL Positive Controls vs Bivariate S_3 Empty-Intersection Pinch Wall</text>',
        '<text x="24" y="45" class="subtitle">Zero-dep Rust BigInt LLL + Sylvester Resultant + 154-Theorem Core Lean 4 (v4.34.1, 0 sorry) | All empirical counts/ratios [pcc:unverified]</text>',
    ]

    panels = [
        (20, 60, 570, 360),
        (610, 60, 570, 360),
        (20, 440, 570, 360),
        (610, 440, 570, 360),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Controls (A1 e=3 RSA, A2 partial-p, B planted S_3) vs Naive sqrt(M)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls: Polynomial LLL (OLS 0.008..0.042) vs Naive sqrt(M)</text>')
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 92
    x_min, x_max = 23.0, 49.0
    y_min, y_max = 7.0, 24.0

    def map_a(x: float, y: float) -> tuple[float, float]:
        return (
            gx0 + (x - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (y - y_min) / (y_max - y_min) * gh,
        )

    for xv in [24, 28, 32, 36, 40, 44, 48]:
        xx, _ = map_a(xv, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [8, 12, 16, 20, 24]:
        _, yy = map_a(x_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by bits for clean lines
    def series_mean(rows, x_key, y_fn):
        g = {}
        for r in rows:
            g.setdefault(r[x_key], []).append(math.log2(max(1.0, y_fn(r))))
        return [(b, statistics.mean(vs)) for b, vs in sorted(g.items())]

    s_sqrt = series_mean(d["panel1_a1_rows"], "bits", lambda r: r["naive_sqrt"])
    s_a1 = series_mean(d["panel1_a1_rows"], "bits", lambda r: r["vec_ops"])
    s_a2 = series_mean(d["panel1_a2_rows"], "bits", lambda r: r["vec_ops"])
    s_p2 = series_mean(d["panel2_rows"], "bits", lambda r: r["vec_ops"])

    for pts, col, dash, rad in [
        (s_sqrt, "#dc2626", "5,3", 3.0),
        (s_p2, "#7c3aed", "", 3.2),
        (s_a1, "#0f766e", "", 3.2),
        (s_a2, "#2563eb", "", 3.2),
    ]:
        pstr = " ".join(f"{map_a(x, y)[0]:.1f},{map_a(x, y)[1]:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2"{da} points="{pstr}"/>')
        for x, y in pts:
            cx, cy = map_a(x, y)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad}" fill="{col}"/>')

    # Legend A
    lx, ly = gx0 + 10, gy0 + 12
    for idx, (lbl, col) in enumerate([
        ("Naive sqrt(M)/2 (slope 0.50)", "#dc2626"),
        (f"P1 A1 e=3 RSA LLL 24/24 (OLS {p1['a1_ols_vec_ops']['slope']:.3f})", "#0f766e"),
        (f"P1 A2 Partial-p LLL 24/24 (OLS {p1['a2_ols_vec_ops']['slope']:.3f})", "#2563eb"),
        (f"P2 Planted S_3 LLL 28/28 (OLS {p2['ols_vec_ops']['slope']:.3f})", "#7c3aed"),
    ]):
        yy = ly + idx * 14
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Modulus bit-length (M for RSA; p for planted S_3)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Work (LLL vec_ops / trials)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Howgrave-Graham Norm Ratio R_HG(beta) Breakdown on 28 Cold Curves
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold S_3^sym Howgrave-Graham Cliff: R_HG(beta) vs Cert Threshold 1.0</text>')
    gx0, gy0, gw, gh = px + 68, py + 44, pw - 92, ph - 92
    bx_min, bx_max = 0.06, 0.52
    by_min, by_max = -1.3, 6.4  # log10(R_HG)

    def map_b(x: float, logy: float) -> tuple[float, float]:
        return (
            gx0 + (x - bx_min) / (bx_max - bx_min) * gw,
            gy0 + gh - (logy - by_min) / (by_max - by_min) * gh,
        )

    # Shaded regions: HG valid (beta < 7/60) vs Empty Pinch Chasm (1/6..1/2)
    x_hg_end, _ = map_b(7.0 / 60.0, by_min)
    x_q_end, _ = map_b(0.25, by_min)
    x_half, _ = map_b(0.50, by_min)
    svg.append(f'<rect x="{gx0:.1f}" y="{gy0}" width="{x_hg_end-gx0:.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.55"/>')
    svg.append(f'<rect x="{x_q_end:.1f}" y="{gy0}" width="{x_half-x_q_end:.1f}" height="{gh}" fill="#fee2e2" fill-opacity="0.45"/>')

    for xv in [0.08, 0.12, 0.167, 0.25, 0.35, 0.50]:
        xx, _ = map_b(xv, by_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        lbl = "1/6" if abs(xv - 0.167) < 0.005 else f"{xv:.2f}"
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
    for yv in [-1, 0, 1, 2, 3, 4, 5, 6]:
        _, yy = map_b(bx_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl = "1" if yv == 0 else (f"10^{yv}" if yv > 0 else "0.1")
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Threshold R_HG = 1.0
    _, y_one = map_b(bx_min, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y_one:.1f}" x2="{gx0+gw}" y2="{y_one:.1f}" stroke="#0f766e" stroke-width="1.6" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_one-4:.1f}" text-anchor="end" class="tick" style="fill:#0f766e;font-weight:700">HG cert threshold R_HG = 1.0</text>')

    sw_l = d["panel3_sweep_large_28_40b"]
    pts_r1 = [(r["beta"], math.log10(max(1e-3, r["mean_r_hg_1"]))) for r in sw_l]
    pts_r2 = [(r["beta"], math.log10(max(1e-3, r["mean_r_hg_2"]))) for r in sw_l]
    for pts, col, dash in [(pts_r2, "#dc2626", ""), (pts_r1, "#2563eb", "5,2")]:
        pstr = " ".join(f"{map_b(x, y)[0]:.1f},{map_b(x, y)[1]:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2"{da} points="{pstr}"/>')
        for x, y in pts:
            cx, cy = map_b(x, y)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}"/>')

    # Annotations B
    svg.append(f'<text x="{gx0+4}" y="{gy0+15}" class="tick" style="fill:#15803d;font-weight:700">28/28 HG certs</text>')
    svg.append(f'<text x="{(x_q_end+x_half)/2:.1f}" y="{gy0+15}" text-anchor="middle" class="tick" style="fill:#b91c1c;font-weight:700">EMPTY PINCH (0/28 certs, 0/28 cold rec)</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+36}" text-anchor="end" class="note" style="fill:#dc2626">Red: R_HG(h_2) -> 1.01e6 at beta=0.50</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+50}" text-anchor="end" class="note" style="fill:#2563eb">Blue: R_HG(h_1) plateaus at sqrt(15)=3.87</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Box exponent beta (X = ceil(p^beta), 28 cold 28..40b curves)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Norm ratio R_HG (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold Tiny-Box Density Collapse (28,000 Cold Targets, 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Tiny-Box Density Collapse (28,000 Targets, 12..18b)</text>')
    gx0, gy0, gw, gh = px + 66, py + 44, pw - 90, ph - 92
    cx_min, cx_max = 11.6, 18.4
    cy_min, cy_max = -4.2, 0.0  # log10(hit_rate)

    def map_c(x: float, logy: float) -> tuple[float, float]:
        return (
            gx0 + (x - cx_min) / (cx_max - cx_min) * gw,
            gy0 + gh - (logy - cy_min) / (cy_max - cy_min) * gh,
        )

    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, cy_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv, ylbl in [(0, "100%"), (-1, "10%"), (-2, "1%"), (-3, "0.1%"), (-4, "0.01%")]:
        _, yy = map_c(cx_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{ylbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Aggregate 4000 targets per bit-length
    by_b = {}
    for r in d["panel3_density_rows"]:
        b = r["bits"]
        if b not in by_b:
            by_b[b] = [[0] * 4, 0]
        for i in range(4):
            by_b[b][0][i] += r["hits"][i]
        by_b[b][1] += r["targets"]

    beta_meta = [
        (3, "beta=0.50 (cold existence, OLS -0.009, 40.0% @18b)", "#0f766e"),
        (2, "beta=0.25 (X^4=p edge, OLS -0.511, 0.10% @18b)", "#d97706"),
        (1, "beta=0.20 (tiny-box, 0/4000 hits @18b)", "#2563eb"),
        (0, "beta=1/6 (S_3 HG ceil, 0/4000 hits @15..18b)", "#dc2626"),
    ]
    for idx, lbl, col in beta_meta:
        pts = []
        zeros = []
        for b in sorted(by_b.keys()):
            hits = by_b[b][0][idx]
            tot = by_b[b][1]
            if hits > 0:
                pts.append((b, math.log10(hits / tot)))
            else:
                zeros.append(b)
        if len(pts) >= 2:
            pstr = " ".join(f"{map_c(x, y)[0]:.1f},{map_c(x, y)[1]:.1f}" for x, y in pts)
            svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{pstr}"/>')
        for x, y in pts:
            cx, cy = map_c(x, y)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}"/>')
        for zb in zeros:
            cx, cy = map_c(zb, cy_min + 0.12)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.0" fill="none" stroke="{col}" stroke-width="1.4"/>')

    lx, ly = gx0 + 8, gy0 + 78
    for i, (_, lbl, col) in enumerate(beta_meta):
        yy = ly + i * 14
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+gh-12}" text-anchor="end" class="tick">Open circles = exact 0/4,000 hits</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curve bit-length (4 curves x 1,000 targets/bit)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Cold hit rate P_hit (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Head-to-Head 6-Arm OLS Exponents & 95% CIs (All Controls vs Cold EC)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Head-to-Head OLS Scaling Exponents (95% CI) &amp; Cold EC Verdict</text>')
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 196, ph - 92
    dx_min, dx_max = -0.05, 1.00

    def map_dx(v: float) -> float:
        return gx0 + (v - dx_min) / (dx_max - dx_min) * gw

    for xv in [0.0, 0.15, 0.25, 0.50, 0.75, 0.80, 1.00]:
        xx = map_dx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        if xv in (0.0, 0.25, 0.50, 0.75, 1.00):
            svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')

    # Vertical reference lines: 0.50 (Pollard rho) and 0.75 / 0.80 (tiny-box harvest barrier)
    x_rho = map_dx(0.50)
    x_bar = map_dx(0.75)
    svg.append(f'<line x1="{x_rho:.1f}" y1="{gy0}" x2="{x_rho:.1f}" y2="{gy0+gh}" stroke="#0f766e" stroke-width="1.5" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{x_bar:.1f}" y1="{gy0}" x2="{x_bar:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{x_rho+3:.1f}" y="{gy0+12}" class="tick" style="fill:#0f766e;font-weight:700">rho 0.50</text>')
    svg.append(f'<text x="{x_bar+3:.1f}" y="{gy0+12}" class="tick" style="fill:#dc2626;font-weight:700">p^(3/4) 0.75</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    arms = [
        ("A1 e=3 RSA (24/24)", p1["a1_ols_vec_ops"], "#0f766e", "OK"),
        ("A2 Partial-p (24/24)", p1["a2_ols_vec_ops"], "#2563eb", "OK"),
        ("B Planted S_3 (28/28)", p2["ols_vec_ops"], "#7c3aed", "OK"),
        ("Cold <-1>-Rho (112/112)", p4["rho_ols_ops30"], "#059669", "WINS 28/28"),
        ("Cold Tiny-Box IC (28/28)", p4["ic_ols_ops30"], "#dc2626", f"{p4['bits_18_ic_over_rho_ratio']:.1f}x @18b"),
    ]
    row_h = gh / (len(arms) + 1)
    for idx, (lbl, o, col, tag) in enumerate(arms):
        yy = gy0 + (idx + 0.85) * row_h
        x_lo = map_dx(max(dx_min, o["ci95_low"]))
        x_hi = map_dx(min(dx_max, o["ci95_high"]))
        x_pt = map_dx(o["slope"])
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy-4:.1f}" x2="{x_lo:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.6"/>')
        svg.append(f'<line x1="{x_hi:.1f}" y1="{yy-4:.1f}" x2="{x_hi:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.6"/>')
        svg.append(f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="4.2" fill="{col}" stroke="#ffffff" stroke-width="0.9"/>')
        svg.append(f'<text x="{x_hi+6:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:700">{o["slope"]:.3f} ({esc(tag)})</text>')

    # 6th arm note: Cold beta=0.50 Coppersmith 0/28
    yy6 = gy0 + (len(arms) + 0.65) * row_h
    svg.append(f'<text x="{gx0-8}" y="{yy6+3:.1f}" text-anchor="end" class="note">Cold S_3 beta=0.50</text>')
    svg.append(f'<text x="{gx0+8}" y="{yy6+3:.1f}" class="note" style="fill:#b91c1c;font-weight:700">0/28 recoveries (HG breakdown: R_HG(h_2) = 761x..1.01e6x)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Empirical log2-log2 scaling exponent alpha (cost ~ N^alpha)</text>')
    svg.append("</svg>\n")

    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
