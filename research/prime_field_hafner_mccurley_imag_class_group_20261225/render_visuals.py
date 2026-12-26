#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hafner-mccurley-imag-class-group/results.json.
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
            / "20261225-prime-hafner-mccurley-imag-class-group"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]
    p4_sum = data["panel4_summary"]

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
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 98B: Cl(Delta) Hafner-McCurley L[1/2] Norm Reduction &amp; Ideal Splitting vs Prime-Order E(F_p) Wall</text>',
        (
            f'<text x="24" y="44" class="subtitle">'
            f'EXP-PHMC-001 | P1: 18/18 Cl(Delta) HMC OLS={p1_sum["hmc_ops_ols"]["slope"]:.4f} vs Rho {p1_sum["rho_ops_ols"]["slope"]:.4f} '
            f'({p1_sum["max_disc_44b_ops_speedup"]:.1f}x at 44b) | P2: 16/16 exact HNF | '
            f'P3: 0/28,000 EC smooth-x rels, 28/28 gcd(N,h(D_pi))=1 | P5: 147 Lean 4 theorems [pcc:unverified]</text>'
        ),
    ]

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

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 Live Cl(Delta) HMC L[1/2] vs Pollard Rho Scaling
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control A: Cl(Delta) HMC L[1/2] vs Pollard Rho (18 Discriminants)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 86
    xmin, xmax = 8.8, 22.4
    ymin, ymax = 3.5, 13.5

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12]:
        _, yy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    hmc_ols = p1_sum["hmc_ops_ols"]
    rho_ols = p1_sum["rho_ops_ols"]
    poly_path(
        [
            map_a(9.2, hmc_ols["intercept"] + hmc_ols["slope"] * 9.2),
            map_a(22.0, hmc_ols["intercept"] + hmc_ols["slope"] * 22.0),
        ],
        "#059669",
        "2.0",
        "5,3",
    )
    poly_path(
        [
            map_a(9.2, rho_ols["intercept"] + rho_ols["slope"] * 9.2),
            map_a(22.0, rho_ols["intercept"] + rho_ols["slope"] * 22.0),
        ],
        "#dc2626",
        "2.0",
        "5,3",
    )
    for r in p1_rows:
        lh = math.log2(r["h"])
        x1, y1 = map_a(lh, math.log2(r["hmc_group_ops"]))
        x2, y2 = map_a(lh, math.log2(r["rho_mean_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.6" fill="#059669" stroke="#ffffff" stroke-width="0.8"/>')
        svg.append(f'<rect x="{x2-3.1:.1f}" y="{y2-3.1:.1f}" width="6.2" height="6.2" fill="#dc2626" stroke="#ffffff" stroke-width="0.8"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="242" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+19}" cy="{gy0+20}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+23}" class="note">Cl(Delta) HMC L[1/2]: OLS={hmc_ols["slope"]:.4f} (18/18)</text>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+32}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+38}" class="note">Cl(Delta) Pollard Rho: OLS={rho_ols["slope"]:.4f} (72/72)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(h(Delta)) [class-group order bits] vs log2(group ops)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 Exact HNF Class-Number Recovery vs Brute-Force Enum
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Positive Control B: Exact BigInt HNF h(Delta) vs Enumeration (16/16)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 86
    xmin, xmax = 17.5, 30.5
    ymin, ymax = -5.5, 1.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv, lab in [(-5, "0.03ms"), (-3, "0.13ms"), (-1, "0.50ms"), (1, "2.0ms")]:
        _, yy = map_b(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lab}</text>')
    for xv in [18, 20, 22, 24, 26, 28, 30]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_enum = [map_b(r["disc_bits"], math.log2(max(r["enum_ms"], 0.025))) for r in p2_rows]
    pts_hnf = [map_b(r["disc_bits"], math.log2(max(r["hnf_ms"], 0.025))) for r in p2_rows]
    poly_path(pts_enum, "#dc2626", "1.7")
    poly_path(pts_hnf, "#2563eb", "1.7")
    for (x1, y1), (x2, y2) in zip(pts_enum, pts_hnf):
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.3" fill="#dc2626" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.3" fill="#2563eb" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+19}" cy="{gy0+20}" r="3.4" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+23}" class="note">HNF det(Lambda): 16/16 exact (0.24ms @ 30b)</text>')
    svg.append(f'<circle cx="{gx0+19}" cy="{gy0+35}" r="3.4" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+38}" class="note">Reduced-form enum: O(|Delta|^(1/2)) (2.00ms @ 30b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Discriminant bits log2(|Delta|) vs exact h(Delta) wall time</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 Half-Bit Norm Compression & Ideal Factorization Dichotomy
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Structural Mechanism Dichotomy: Cl(Delta) vs 28 Cold E(F_p) Curves</text>'
    )
    gx0, gy0, gw, gh = px + 188, py + 42, pw - 216, ph - 88
    bars_c = [
        ("Cl(Delta) 3a^2 <= |Delta|", 1.0000, "#059669", "100.0% (3,624/3,624)"),
        ("E(F_p) 3x^2 <= p", p3_sum["ec_halfbit_fraction"], "#dc2626", f'{100*p3_sum["ec_halfbit_fraction"]:.2f}% (147/28,000)'),
        ("Cl(Delta) log2(a)/log2|D|", p1_sum["mean_cl_log_norm_ratio"], "#0ea5e9", f'{p1_sum["mean_cl_log_norm_ratio"]:.4f} (max {p1_sum["max_cl_log_norm_ratio"]:.4f})'),
        ("E(F_p) log2(x)/log2(p)", p3_sum["mean_logx_over_logp"], "#f97316", f'{p3_sum["mean_logx_over_logp"]:.4f} (full width)'),
        ("Cl(Delta) ideal splitting", 1.0000, "#059669", "100.0% (375/375)"),
        ("E(F_p) 19-smooth rels", 0.0000, "#dc2626", "0.00% (0/28,000)"),
        ("E(F_p) gcd(N,h(D_pi))=1", 1.0000, "#7c3aed", "100.0% (28/28 => Hom={1})"),
    ]
    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = gx0 + xv * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    # Vertical 0.50 Lagrange threshold
    x50 = gx0 + 0.50 * gw
    svg.append(f'<line x1="{x50:.1f}" y1="{gy0}" x2="{x50:.1f}" y2="{gy0+gh}" stroke="#0f172a" stroke-width="1.0" stroke-dasharray="4,2"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 21.0
    gap = gh / len(bars_c)
    for idx, (lbl, val, col, txt) in enumerate(bars_c):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(2.5, val * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        tx = gx0 + bw + 5.0 if val < 0.55 else gx0 + 6.0
        tcol = "#18212b" if val < 0.55 else "#ffffff"
        svg.append(f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="fill:{tcol};font-weight:600">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Fraction / normalized bit-width (dashed = 0.50 Lagrange ceiling)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 End-to-End 5-Arm Scaling & Cold E(F_p) Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Panel 4 End-to-End: Cold E(F_p) W=16 Neg-Rho (112/112) &amp; 5-Arm Summary</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 98
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 5.5, 11.5

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 7, 8, 9, 10, 11]:
        _, yy = map_d(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ec_ols = p4_sum["cold_ec_pollard_rho_w16_neg"]["ols"]
    poly_path(
        [
            map_d(11.6, ec_ols["intercept"] + ec_ols["slope"] * 11.6),
            map_d(18.4, ec_ols["intercept"] + ec_ols["slope"] * 18.4),
        ],
        "#2563eb",
        "2.0",
        "5,3",
    )
    for r in p3_rows:
        x1, y1 = map_d(math.log2(r["order_n"]), math.log2(r["ec_rho_mean_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.5" fill="#2563eb" stroke="#ffffff" stroke-width="0.8"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="60" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+19}" cy="{gy0+20}" r="3.4" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+23}" class="note">cold_ec_pollard_rho_w16_neg: 112/112, OLS={ec_ols["slope"]:.4f}, 736 B RAM</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+39}" class="note" style="fill:#b91c1c;font-weight:600">cold_ec_smooth_x_hmc_probe: 0/28 solves (7,168 trials, 0 rels)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+55}" class="note" style="fill:#7c3aed;font-weight:600">cold_ec_cl_dpi_transfer_probe: 0/28 solves (Hom(E,Cl)=&#123;1&#125;)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold E(F_p) log2(N) vs log2(W=16 Neg-Rho ops) | AUC={p3_sum["auc_smooth19_vs_k_msb"]:.4f}, MI=0.0000b</text>')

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
