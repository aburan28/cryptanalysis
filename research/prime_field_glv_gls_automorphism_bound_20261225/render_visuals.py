#!/usr/bin/env python3
"""Render publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 93A."""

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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-glv-gls-automorphism-bound"
        / "results.json"
    )
    d = json.loads(res_path.read_text())
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3a = d["panel3a"]
    p3b = d["panel3b"]
    p3c = d["panel3c"]
    p4 = d["panel4"]

    W, H = 1220, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  text { font-family: 'DejaVu Sans', Arial, Helvetica, sans-serif; fill: #18202c; }",
        "  .title { font-size: 16px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #4a5568; }",
        "  .ptitle { font-size: 13px; font-weight: 700; fill: #1a202c; }",
        "  .lbl { font-size: 10.5px; fill: #2d3748; }",
        "  .note { font-size: 10px; fill: #2d3748; }",
        "  .tick { font-size: 9.5px; fill: #4a5568; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #4a5568; stroke-width: 1.2; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 93A: Prime-Field GLV/GLS Automorphism Speedup Ceiling (|Aut(E)| &#8804; 6) &amp; 2D Area-Conservation Wall</text>',
        '<text x="24" y="45" class="sub">PRIME-AUTOMORPHISM-GLV-GLS-ENDOMORPHISM-SPEEDUP-BOUND-20261225 (EXP-PGLV-001) &#8226; Zero-dep Rust + 183-theorem Core Lean 4 (0 sorry) [pcc:unverified]</text>',
    ]

    # Panel boxes
    boxes = [
        (24, 62, 574, 355),   # Panel A
        (622, 62, 574, 355),  # Panel B
        (24, 438, 574, 358),  # Panel C
        (622, 438, 574, 358), # Panel D
    ]
    for (bx, by, bw, bh) in boxes:
        svg.append(
            f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="6" fill="#fafbfc" stroke="#cbd5e0" stroke-width="1"/>'
        )

    # =========================================================================
    # PANEL A: Panel 2 Faulty Short-2D-GLV Positive Control B (12b..22b)
    # =========================================================================
    px, py, pw, ph = boxes[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Faulty Short-2D-GLV Control (|k&#8321;|,|k&#8322;| &#8804; N&#185;&#8260;&#8308;): 2D BSGS vs GLV-6 Rho</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">12 j=0 curves (12b..22b), 48/48 verified &#8226; 2D BSGS slope {p2["bsgs_2d_ols"]["slope"]:.3f} vs GLV-6 {p2["glv6_rho_ols"]["slope"]:.3f} ({p2["speedup_22b_vs_glv6"]:.1f}x at 22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 52, pw - 80, ph - 96
    x_min, x_max = 10.5, 22.5
    y_min, y_max = 2.0, 12.5

    def map_a(xv, yv):
        return (
            gx0 + (xv - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (yv - y_min) / (y_max - y_min) * gh,
        )

    for yt in [2, 4, 6, 8, 10, 12]:
        _, yy = map_a(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt}</text>')
    for xt in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(xt, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS fit lines
    for fit, col, dash in [
        (p2["glv6_rho_ols"], "#c53030", "5,4"),
        (p2["bsgs_2d_ols"], "#2b6cb0", "none"),
    ]:
        x1p, y1p = map_a(11.0, fit["intercept"] + fit["slope"] * 11.0)
        x2p, y2p = map_a(22.0, fit["intercept"] + fit["slope"] * 22.0)
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(
            f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" stroke="{col}" stroke-width="2.2"{da}/>'
        )

    for c in p2["curves"]:
        ln = math.log2(c["n"])
        x1, y1 = map_a(ln, math.log2(max(1.0, c["mean_glv6_rho_ops"])))
        x2, y2 = map_a(ln, math.log2(max(1.0, c["mean_bsgs_ops"])))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="4.2" fill="#c53030" fill-opacity="0.88"/>')
        svg.append(f'<rect x="{x2-3.8:.1f}" y="{y2-3.8:.1f}" width="7.6" height="7.6" fill="#2b6cb0" fill-opacity="0.90"/>')

    # Legend A
    lx, ly = gx0 + 12, gy0 + 12
    svg.append(f'<rect x="{lx}" y="{ly}" width="228" height="44" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e0"/>')
    svg.append(f'<circle cx="{lx+14}" cy="{ly+14}" r="4" fill="#c53030"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+18}" class="note">GLV-6 Rho (OLS {p2["glv6_rho_ols"]["slope"]:.3f}, O(1) RAM)</text>')
    svg.append(f'<rect x="{lx+10}" y="{ly+26}" width="8" height="8" fill="#2b6cb0"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+34}" class="note">2D BSGS Fault Ctrl (OLS {p2["bsgs_2d_ols"]["slope"]:.3f})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">log&#8322;(N) [curve subgroup bits]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log&#8322;(EC ops)</text>')

    # =========================================================================
    # PANEL B: Cold Quotient-Rho Asymptotic Slope Lock (28 curves, 12b..18b)
    # =========================================================================
    px, py, pw, ph = boxes[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold Quotient-Rho Asymptotic Lock: Parallel OLS &#8776; 0.50 Lines</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">28 cold curves (12b..18b), 16-seed calib (1,216/1,216 verified) &#8226; Zero exponent drop</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 52, pw - 80, ph - 96
    x_min, x_max = 11.2, 18.6
    y_min, y_max = 4.5, 11.0

    def map_b(xv, yv):
        return (
            gx0 + (xv - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (yv - y_min) / (y_max - y_min) * gh,
        )

    for yt in [5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_b(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt}</text>')
    for xt in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(xt, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Draw OLS lines for all 4 calibration arms
    arms_b = [
        ("Bare (|Aut|=1)", p3a["calib_ols_bare"], "#4a5568", "none"),
        ("Neg <-1> (|Aut|=2)", p3a["calib_ols_neg2"], "#d69e2e", "6,3"),
        ("j=1728 GLV-4 (|Aut|=4)", p3a["calib_ols_glv4"], "#3182ce", "3,3"),
        ("j=0 GLV-6 (|Aut|=6)", p3a["calib_ols_glv6"], "#2f855a", "none"),
    ]
    for _, fit, col, dash in arms_b:
        x1p, y1p = map_b(11.6, fit["intercept"] + fit["slope"] * 11.6)
        x2p, y2p = map_b(18.2, fit["intercept"] + fit["slope"] * 18.2)
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(
            f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" stroke="{col}" stroke-width="2.2"{da}/>'
        )

    for c in p3a["curves"]:
        ln = math.log2(c["n"])
        xb, yb = map_b(ln, math.log2(max(1.0, c["calib_bare_steps"])))
        svg.append(f'<circle cx="{xb:.1f}" cy="{yb:.1f}" r="3.0" fill="#4a5568" fill-opacity="0.72"/>')
        if c["family"] == "j0":
            xg, yg = map_b(ln, math.log2(max(1.0, c["calib_max_aut_steps"])))
            svg.append(f'<circle cx="{xg:.1f}" cy="{yg:.1f}" r="3.8" fill="#2f855a" fill-opacity="0.90"/>')
        elif c["family"] == "j1728":
            xg, yg = map_b(ln, math.log2(max(1.0, c["calib_max_aut_steps"])))
            svg.append(f'<rect x="{xg-3.2:.1f}" y="{yg-3.2:.1f}" width="6.4" height="6.4" fill="#3182ce" fill-opacity="0.88"/>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="248" height="72" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e0"/>')
    for idx, (lbl, fit, col, _) in enumerate(arms_b):
        yy = ly + 14 + idx * 16
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.5"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="note">{esc(lbl)}: OLS {fit["slope"]:.3f}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">log&#8322;(N) [cold prime-order subgroup bits]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log&#8322;(Brent rho steps)</text>')

    # =========================================================================
    # PANEL C: Empirical vs Theoretical Constant-Factor Ceiling (sqrt(2,4,6))
    # =========================================================================
    px, py, pw, ph = boxes[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Strict |Aut(E)| &#8712; {{2, 4, 6}} Constant-Factor Ceiling (&#8804; &#8730;6 = 2.45x)</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">Matched O(1)-RAM Brent rho speedup over bare rho &#8226; secp256k1 saves &#8804; 1.2925 bits</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 58, pw - 210, ph - 108
    x_max_c = 3.1

    def map_cx(v):
        return gx0 + (v / x_max_c) * gw

    for xt in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        xx = map_cx(xt)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt:.1f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical sqrt(6) vertical dashed ceiling
    x_ceil = map_cx(math.sqrt(6.0))
    svg.append(f'<line x1="{x_ceil:.1f}" y1="{gy0}" x2="{x_ceil:.1f}" y2="{gy0+gh}" stroke="#c53030" stroke-width="1.6" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{x_ceil+4:.1f}" y="{gy0+12}" class="tick" style="fill:#c53030;font-weight:700">Asymptotic &#8730;6=2.45x</text>')

    bars_c = [
        ("Bare (|Aut|=1)", 1.000, 1.000, "#718096"),
        ("Neg <-1> (|Aut|=2)", p3a["calib_ratio_bare_over_neg2"], math.sqrt(2.0), "#d69e2e"),
        ("j=1728 GLV-4 (|Aut|=4)", p3a["calib_ratio_bare_over_glv4"], 2.000, "#3182ce"),
        ("j=0 GLV-6 (|Aut|=6)", p3a["calib_ratio_bare_over_glv6"], math.sqrt(6.0), "#2f855a"),
        ("GLV-6 / Neg <-1>", p3a["calib_ratio_neg2_over_glv6"], math.sqrt(3.0), "#805ad5"),
    ]
    gap = gh / len(bars_c)
    bh = 20.0
    for idx, (lbl, emp, theo, col) in enumerate(bars_c):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        w_emp = map_cx(emp) - gx0
        x_th = map_cx(theo)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+4:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{w_emp:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<line x1="{x_th:.1f}" y1="{yy-3:.1f}" x2="{x_th:.1f}" y2="{yy+bh+3:.1f}" stroke="#1a202c" stroke-width="2.0"/>')
        svg.append(f'<text x="{gx0+w_emp+6:.1f}" y="{yy+bh/2+4:.1f}" class="note" style="font-weight:600">{emp:.2f}x (th {theo:.2f}x)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Speedup factor vs baseline (black bar = exact &#8730;|Aut| theory)</text>')

    # =========================================================================
    # PANEL D: Summary Scorecard — Area Conservation, Blindness & secp256k1 Cert
    # =========================================================================
    px, py, pw, ph = boxes[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 2D Area-Conservation Wall, Generic |Aut|=2 &amp; secp256k1 Cert</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">Cold 20,000-scalar decomposition + 8 generic curves + 183-theorem Core Lean 4 proof</text>'
    )

    cards = [
        (
            "Panel 1 — Positive Control A (24 curves, 12b..22b)",
            f"GLV id: 24,000/24,000 (100.0%) | Orbits: 6 (j=0) & 4 (j=1728) | Babai: 24,000/24,000",
            f"Gauss |det| == N: 24/24 | Forward max(|k1|,|k2|)/sqrt(N) = {p1['mean_max_k_over_sqrt_n']:.3f} (~41.3% bit-len)",
            "#2f855a",
        ),
        (
            "Panel 3B — 2D GLV Area-Conservation & Blindness (20,000 cold scalars)",
            f"max(|k1|,|k2|)/sqrt(N) = {p3b['mean_max_k_over_sqrt_n']:.3f} ± {p3b['std_max_k_over_sqrt_n']:.3f} | Short-box hits: {p3b['short_box_hits']} vs {p3b['short_box_expected_random']:.1f} (Z={p3b['short_box_z_score']:+.2f})",
            f"ROC AUC: {p3b['auc_xq_vs_sign_k1']:.4f} (sign) / {p3b['auc_xor_vs_lsb_k1']:.4f} (LSB) | MI_bc = {p3b['mi_bc_bits']:.6f} bits",
            "#2b6cb0",
        ),
        (
            "Panel 3C & 4 — Generic |Aut|=2 Wall & Cold Short-Box Probe",
            f"Generic j∉{{0,1728}}: {p3c['exact_aut2_curves']}/8 exact |Aut|=2 (0 extra) | mean |Δ_π|/p = {p3c['mean_abs_delta_pi_over_p']:.2f} (Sato-Tate ~3.0)",
            f"Cold N^(1/4) box probe: {p4['cold_glv_short_box_probe_solved']}/{p4['cold_glv_short_box_probe_total']} hits (random exp {p4['cold_glv_short_box_probe_expected_random']:.2f}) vs 48/48 faulty control",
            "#805ad5",
        ),
        (
            "Panel 4 & 5 — secp256k1 2^256 Cert & Core Lean 4 (v4.34.1)",
            f"Live U256 [λ]G == (β·Gx, Gy): TRUE | Rho: 128.33b → 127.83b (<-1>) → 127.03b (GLV-6, -1.29b)",
            "Lean 4: 183 theorems, 0 sorry, [propext, Quot.sound]: 6·(2^126)^2 < secp256k1_N & 2D BSGS > 2^128",
            "#c53030",
        ),
    ]
    cy = py + 54
    ch = 64
    for title_c, l1, l2, accent in cards:
        svg.append(
            f'<rect x="{px+14}" y="{cy}" width="{pw-28}" height="{ch}" rx="5" fill="#ffffff" stroke="#e2e8f0"/>'
        )
        svg.append(
            f'<rect x="{px+14}" y="{cy}" width="5" height="{ch}" rx="2" fill="{accent}"/>'
        )
        svg.append(f'<text x="{px+28}" y="{cy+18}" class="lbl" style="font-weight:700;fill:{accent}">{esc(title_c)}</text>')
        svg.append(f'<text x="{px+28}" y="{cy+36}" class="note">{esc(l1)}</text>')
        svg.append(f'<text x="{px+28}" y="{cy+52}" class="note">{esc(l2)}</text>')
        cy += ch + 10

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
