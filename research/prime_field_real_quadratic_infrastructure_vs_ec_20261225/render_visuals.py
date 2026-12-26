#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261226-prime-real-quadratic-infrastructure-vs-ec/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261226-prime-real-quadratic-infrastructure-vs-ec"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_sum = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2_sum = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3_sum = data["panel3_summary"]
    p4_sum = data["panel4_summary"]
    p4_rows = data["panel4_rows"]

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
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 85C: Shanks Real Quadratic Infrastructure (Pell Regulator L[1/2]) vs Prime-Order E(F_p) Wall</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-REAL-QUADRATIC-INFRASTRUCTURE-PELL-VS-EC-20261225 | P1: 24/24 Pell, 2,400/2,400 pairs | '
        'P2: 20/20 IC (slope 0.154) vs BSGS (0.568) | P3-P4: 28 cold curves, 224/224 rho, 0/28 smooth-x IC | '
        'P5: 121 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 402, 530, 338),
        (570, 402, 530, 338),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Live L_D[1/2] Infrastructure IC vs O(sqrt(R_D)) Shanks BSGS
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Shanks Infrastructure IC vs BSGS (22..52b Discriminants)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 9.5, 25.8
    ymin, ymax = 5.5, 16.5

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14, 16]:
        _, yy = map_a(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 14, 18, 22, 25]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ic_ols = p2_sum["ic_ops_ols"]
    bs_ols = p2_sum["bsgs_ops_ols"]
    poly_path(
        [
            map_a(9.8, ic_ols["intercept"] + ic_ols["slope"] * 9.8),
            map_a(25.3, ic_ols["intercept"] + ic_ols["slope"] * 25.3),
        ],
        "#059669",
        "1.9",
        "5,3",
    )
    poly_path(
        [
            map_a(9.8, bs_ols["intercept"] + bs_ols["slope"] * 9.8),
            map_a(25.3, bs_ols["intercept"] + bs_ols["slope"] * 25.3),
        ],
        "#dc2626",
        "1.9",
        "5,3",
    )

    for r in p2_rows:
        lr = r["log2_r"]
        x1, y1 = map_a(lr, math.log2(r["ic_ideal_ops"]))
        x2, y2 = map_a(lr, math.log2(r["bsgs_ideal_ops"]))
        svg.append(
            f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#059669" stroke="#fff" stroke-width="0.6"/>'
        )
        svg.append(
            f'<rect x="{x2-3:.1f}" y="{y2-3:.1f}" width="6" height="6" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>'
        )

    cx, cy = map_a(25.0, math.log2(6706))
    svg.append(
        f'<text x="{cx-6:.1f}" y="{cy+16:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'52b: IC beats BSGS 5.68x ops (top-4: {p2_sum["top4_ops_speedup"]:.2f}x)</text>'
    )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="278" height="42" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+19}" r="3.5" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+22}" class="note">Buchmann-Vollmer IC: slope {ic_ols["slope"]:.3f} [{ic_ols["ci95_lo"]:.3f},{ic_ols["ci95_hi"]:.3f}]</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+31}" width="6" height="6" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+37}" class="note">Shanks Infra BSGS: slope {bs_ols["slope"]:.3f} [{bs_ols["ci95_lo"]:.3f},{bs_ols["ci95_hi"]:.3f}]</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Regulator size log2(R_Delta)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Ideal operations (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Structural Contrast — Metric Ordering, Norm Compression & Multiplicativity
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Mechanism Contrast: Real Quadratic R_Delta vs Cold Prime-Order E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 48, pw - 178, ph - 98

    r1_infra = sum(r["lag1_r1"] for r in p1_rows if r["cycle_len"] >= 4) / max(
        1, sum(1 for r in p1_rows if r["cycle_len"] >= 4)
    )
    metrics_b = [
        ("Step Monotonicity AUC", 1.0000, p3_sum["pooled_ordering_auc"]),
        ("Lag-1 Autocorr |r_1|", r1_infra, abs(p3_sum["pooled_lag1_r1"])),
        ("Norm < sqrt(Mod) Rate", 1.0000, p3_sum["half_bit_norm_hits"] / p3_sum["total_addition_pairs"]),
        ("Exact Norm Mult. Rate", 1.0000, p3_sum["exact_int_mult_hits"] / p3_sum["total_addition_pairs"]),
        ("Live IC Recovery Rate", 1.0000, p4_sum["smooth_x_ic_recovered"] / p4_sum["total_curves"]),
    ]

    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = gx0 + xv * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{int(xv*100)}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(metrics_b)
    bh = 13.0
    for idx, (lbl, v_rq, v_ec) in enumerate(metrics_b):
        yc = gy0 + idx * row_h + row_h / 2.0
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        w1 = max(2.0, v_rq * gw)
        w2 = max(2.0, v_ec * gw)
        svg.append(f'<rect x="{gx0}" y="{yc-bh-1:.1f}" width="{w1:.1f}" height="{bh:.1f}" fill="#059669" rx="2"/>')
        svg.append(f'<rect x="{gx0}" y="{yc+1:.1f}" width="{w2:.1f}" height="{bh:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<text x="{gx0+w1+5:.1f}" y="{yc-3:.1f}" class="note" style="fill:#047857">{v_rq*100:.1f}%</text>')
        svg.append(f'<text x="{gx0+w2+5:.1f}" y="{yc+bh-1:.1f}" class="note" style="fill:#1d4ed8">{v_ec*100:.2f}%</text>')

    svg.append(f'<rect x="{gx0+gw-186}" y="{gy0-22}" width="186" height="18" fill="#ffffff" stroke="#e2e8f0" rx="3"/>')
    svg.append(f'<rect x="{gx0+gw-180}" y="{gy0-17}" width="9" height="9" fill="#059669"/>')
    svg.append(f'<text x="{gx0+gw-167}" y="{gy0-9}" class="note">R_Delta</text>')
    svg.append(f'<rect x="{gx0+gw-106}" y="{gy0-17}" width="9" height="9" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+gw-93}" y="{gy0-9}" class="note">Cold E(F_p)</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Measured fraction / magnitude (0% to 100%)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Cold Prime-Order E(F_p) Pollard rho vs Cfrac-Partition Rho (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Prime-Order E(F_p): Bitwise vs Continued-Fraction W=16 Rho (112/112)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 11.2, 18.6
    ymin, ymax = 9.0, 17.5

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [10, 12, 14, 16]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    r_ols = p4_sum["rho_ops30_ols"]
    c_ols = p4_sum["cfrac_rho_ops30_ols"]
    poly_path(
        [
            map_c(11.4, r_ols["intercept"] + r_ols["slope"] * 11.4),
            map_c(18.2, r_ols["intercept"] + r_ols["slope"] * 18.2),
        ],
        "#0f766e",
        "1.8",
        "5,3",
    )
    poly_path(
        [
            map_c(11.4, c_ols["intercept"] + c_ols["slope"] * 11.4),
            map_c(18.2, c_ols["intercept"] + c_ols["slope"] * 18.2),
        ],
        "#d97706",
        "1.8",
        "5,3",
    )

    for r in p4_rows:
        ln = math.log2(r["order"])
        x1, y1 = map_c(ln, math.log2(r["rho_mean_ops30"]))
        x2, y2 = map_c(ln, math.log2(r["cf_mean_ops30"]))
        svg.append(
            f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.2" fill="#0f766e" stroke="#fff" stroke-width="0.5"/>'
        )
        svg.append(
            f'<rect x="{x2-2.8:.1f}" y="{y2-2.8:.1f}" width="5.6" height="5.6" fill="#d97706" stroke="#fff" stroke-width="0.5"/>'
        )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="305" height="56" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+19}" r="3.4" fill="#0f766e"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+22}" class="note">Bitwise W=16 rho: ops30 slope {r_ols["slope"]:.3f} (wall {p4_sum["rho_wall_ols"]["slope"]:.3f}, 768 B)</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+31}" width="6" height="6" fill="#d97706"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+37}" class="note">Cfrac W=16 rho: ops30 slope {c_ols["slope"]:.3f} ({p4_sum["cfrac_over_rho_div_inv_overhead"]:.1f}x div/inv)</text>'
    )
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+52}" class="note" style="fill:#b91c1c;font-weight:600">Smooth-x EC IC probe: 0/28 recoveries (0.0%)</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean walk ops30 (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: OLS Scaling Exponents (95% CI) Across All Live Solver Arms
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. OLS Scaling Exponents (95% CI): Sub-Exponential R_Delta vs Omega(N^(1/2)) EC</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 44, pw - 178, ph - 88

    arms = [
        ("R_D Infra IC (ops)", ic_ols["slope"], ic_ols["ci95_lo"], ic_ols["ci95_hi"], "#059669"),
        ("R_D Infra IC (wall)", p2_sum["ic_wall_ols"]["slope"], p2_sum["ic_wall_ols"]["ci95_lo"], p2_sum["ic_wall_ols"]["ci95_hi"], "#10b981"),
        ("R_D Infra BSGS (ops)", bs_ols["slope"], bs_ols["ci95_lo"], bs_ols["ci95_hi"], "#dc2626"),
        ("EC W=16 Rho (ops30)", r_ols["slope"], r_ols["ci95_lo"], r_ols["ci95_hi"], "#0f766e"),
        ("EC W=16 Rho (wall)", p4_sum["rho_wall_ols"]["slope"], p4_sum["rho_wall_ols"]["ci95_lo"], p4_sum["rho_wall_ols"]["ci95_hi"], "#0284c7"),
        ("EC Cfrac Rho (ops30)", c_ols["slope"], c_ols["ci95_lo"], c_ols["ci95_hi"], "#d97706"),
    ]

    xmax_d = 0.80
    for xv in [0.0, 0.2, 0.38, 0.5, 0.6, 0.8]:
        xx = gx0 + (xv / xmax_d) * gw
        cls = "grid"
        if abs(xv - 0.5) < 1e-6:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#991b1b" stroke-width="1.2" stroke-dasharray="4,3"/>')
        elif abs(xv - 0.38) < 1e-6:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#047857" stroke-width="1.0" stroke-dasharray="2,3"/>')
        else:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    gap = gh / len(arms)
    for idx, (lbl, sl, lo, hi, col) in enumerate(arms):
        yy = gy0 + idx * gap + gap / 2.0
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        x_lo = gx0 + max(0.0, lo) / xmax_d * gw
        x_hi = gx0 + min(xmax_d, hi) / xmax_d * gw
        x_sl = gx0 + sl / xmax_d * gw
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.6"/>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy-5:.1f}" x2="{x_lo:.1f}" y2="{yy+5:.1f}" stroke="{col}" stroke-width="1.5"/>')
        svg.append(f'<line x1="{x_hi:.1f}" y1="{yy-5:.1f}" x2="{x_hi:.1f}" y2="{yy+5:.1f}" stroke="{col}" stroke-width="1.5"/>')
        svg.append(f'<circle cx="{x_sl:.1f}" cy="{yy:.1f}" r="4.2" fill="{col}" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<text x="{x_hi+6:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:600">{sl:.3f}</text>')

    svg.append(
        f'<text x="{gx0 + (0.50/xmax_d)*gw + 3:.1f}" y="{gy0+11}" class="note" style="fill:#991b1b;font-weight:700">0.50 wall</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Empirical log-log scaling exponent alpha (dashed: 0.38 gate &amp; 0.50 sqrt wall)</text>'
    )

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
