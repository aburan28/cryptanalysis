#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-isogeny-graph-csidh-dg-vs-ecdlp/results.json.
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
        / "20261225-prime-isogeny-graph-csidh-dg-vs-ecdlp"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.0px; fill: #475569; }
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

    svg.append(
        '<text x="24" y="27" class="title">Wave 71B: Supersingular G_2(F_p2), CSIDH, &amp; Delfs-Galbraith O(p^(1/4)) vs Ordinary E(F_p) ECDLP</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-ISOGENY-GRAPH-CSIDH-DELFS-GALBRAITH-VS-ECDLP-20261225 | '
        'P1: 18/18 Eichler-Deuring &amp; Ramanujan (10..15b) | '
        'P2: 448/448 CSIDH comm, 224/224 cycle collapse (12..18b) | '
        'P3: 384/384 solves (10..20b) | 86 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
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
    # PANEL A: Panel 3 Head-to-Head Solver Cost over Matched Primes (10..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Unified 3-Problem Head-to-Head Over Matched F_p (10..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 86
    xmin_a, xmax_a = 9.2, 20.3
    ymin_a, ymax_a = 2.0, 12.2

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (ly - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [2, 4, 6, 8, 10, 12]:
        _, yy = map_a(10, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [10, 12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    series_a = [
        ("rho_mean_steps", p3_sum["ols_rho_steps"], "Ordinary E(F_p) Rho (W=16)", "#dc2626"),
        ("g2_mean_nodes", p3_sum["ols_g2_nodes"], "Full G_2(F_p2) Phi_2 MITM", "#2563eb"),
        ("csidh_mean_steps", p3_sum["ols_csidh_steps"], "F_p-SS CSIDH/DG MITM", "#059669"),
    ]
    for key, ols, _, col in series_a:
        poly_path(
            [
                map_a(9.5, ols["intercept"] + ols["slope"] * 9.5),
                map_a(19.9, ols["intercept"] + ols["slope"] * 19.9),
            ],
            col,
            "1.8",
            "5,3",
        )
        for r in p3_rows:
            lx = math.log2(r["p"])
            ly = math.log2(r[key])
            xx, yy = map_a(lx, ly)
            svg.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="{col}" stroke="#fff" stroke-width="0.6"/>'
            )

    # 20b callout
    svg.append(
        f'<text x="{gx0+gw-4:.1f}" y="{gy0+gh-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'20b gap: Rho/CSIDH={p3_sum["bits_20_rho_over_csidh"]:.1f}x, G_2/CSIDH={p3_sum["bits_20_g2_over_csidh"]:.1f}x</text>'
    )
    svg.append(
        f'<rect x="{gx0+6}" y="{gy0+5}" width="248" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    for i, (_, ols, lbl, col) in enumerate(series_a):
        ly = gy0 + 18 + i * 16
        svg.append(
            f'<circle cx="{gx0+16}" cy="{ly-3}" r="3.4" fill="{col}"/>'
        )
        svg.append(
            f'<text x="{gx0+25}" y="{ly}" class="note">{esc(lbl)}: {ols["slope"]:.3f}</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime field size log2(p)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean solver steps / nodes (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: State-Space Cardinality Separation (Theta(p) vs Theta(sqrt(p)))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Root Cause: State-Space Cardinality |X| Over Same F_p</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 86
    xmin_b, xmax_b = 9.2, 20.3
    ymin_b, ymax_b = 2.5, 20.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [4, 8, 12, 16, 20]:
        _, yy = map_b(10, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [10, 12, 14, 16, 18, 20]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    # Reference lines p, p/12, sqrt(p)
    poly_path([map_b(9.5, 9.5), map_b(19.9, 19.9)], "#fca5a5", "1.2", "3,3")
    poly_path(
        [map_b(9.5, 9.5 - math.log2(12)), map_b(19.9, 19.9 - math.log2(12))],
        "#93c5fd",
        "1.2",
        "3,3",
    )
    poly_path([map_b(9.5, 4.75), map_b(19.9, 9.95)], "#6ee7b7", "1.2", "3,3")

    for r in p3_rows:
        lx = math.log2(r["p"])
        for val, col in [
            (r["ordinary_n"], "#dc2626"),
            (r["v_g2"], "#2563eb"),
            (r["h_neg4p"], "#059669"),
        ]:
            xx, yy = map_b(lx, math.log2(val))
            svg.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="{col}" stroke="#fff" stroke-width="0.5"/>'
            )

    svg.append(
        f'<rect x="{gx0+6}" y="{gy0+5}" width="254" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_b = [
        ("|E(F_p)| = p+1-t (slope 0.997, Theta(p))", "#dc2626"),
        ("|V(G_2)| = floor(p/12)+eps (slope 0.996)", "#2563eb"),
        ("h(-4p) CSIDH/F_p-spine (slope 0.456, sqrt(p))", "#059669"),
    ]
    for i, (lbl, col) in enumerate(leg_b):
        ly = gy0 + 18 + i * 16
        svg.append(f'<circle cx="{gx0+16}" cy="{ly-3}" r="3.4" fill="{col}"/>')
        svg.append(f'<text x="{gx0+25}" y="{ly}" class="note">{esc(lbl)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime field size log2(p)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">State-space cardinality log2(|X|)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: OLS Scaling Exponents & Cardinality-Normalized Collapse (95% CIs)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. OLS Exponents (95% CI): p^(1/4) vs p^(1/2) &amp; sqrt(|X|) Collapse</text>'
    )
    gx0, gy0, gw, gh = px + 168, py + 40, pw - 196, ph - 82
    xmin_c, xmax_c = -0.10, 0.70

    def map_cx(v: float):
        return gx0 + (v - xmin_c) / (xmax_c - xmin_c) * gw

    for xv in [0.00, 0.25, 0.50]:
        xx = map_cx(xv)
        col = "#dc2626" if xv == 0.50 else ("#059669" if xv == 0.25 else "#64748b")
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.1" stroke-dasharray="4,3"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    forest = [
        ("P1: DG F_p-spine MITM", p1_sum["ols_dg_nodes"], "#059669"),
        ("P2: CSIDH MITM (12..18b)", p2_sum["ols_csidh_steps"], "#10b981"),
        ("P3: CSIDH/DG MITM (10..20b)", p3_sum["ols_csidh_steps"], "#047857"),
        ("P3: Ratio Rho / CSIDH", p3_sum["ols_rho_over_csidh"], "#d97706"),
        ("P1: Full G_2(F_p2) MITM", p1_sum["ols_g2_nodes"], "#2563eb"),
        ("P3: Full G_2(F_p2) MITM", p3_sum["ols_g2_nodes"], "#1d4ed8"),
        ("P3: Ordinary Rho (W=16)", p3_sum["ols_rho_steps"], "#dc2626"),
        ("P3: Norm CSIDH / sqrt(h)", p3_sum["ols_norm_csidh"], "#64748b"),
        ("P3: Norm G_2 / sqrt(|V|)", p3_sum["ols_norm_g2"], "#475569"),
        ("P3: Norm Rho / sqrt(N)", p3_sum["ols_norm_rho"], "#334155"),
    ]
    step_y = gh / (len(forest) + 0.5)
    for idx, (lbl, o, col) in enumerate(forest):
        yy = gy0 + (idx + 0.75) * step_y
        x_lo = map_cx(max(xmin_c, o["ci95_lo"]))
        x_hi = map_cx(min(xmax_c, o["ci95_hi"]))
        x_pt = map_cx(o["slope"])
        svg.append(
            f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>'
        )
        svg.append(
            f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.1"/>'
        )
        svg.append(
            f'<line x1="{x_lo:.1f}" y1="{yy-3.5:.1f}" x2="{x_lo:.1f}" y2="{yy+3.5:.1f}" stroke="{col}" stroke-width="1.4"/>'
        )
        svg.append(
            f'<line x1="{x_hi:.1f}" y1="{yy-3.5:.1f}" x2="{x_hi:.1f}" y2="{yy+3.5:.1f}" stroke="{col}" stroke-width="1.4"/>'
        )
        svg.append(
            f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" stroke="#fff" stroke-width="0.7"/>'
        )
        svg.append(
            f'<text x="{x_hi+5:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:600">{o["slope"]:.3f}</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Empirical log-log scaling exponent alpha (cost ~ p^alpha)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 1 Ramanujan Spectral Gap |lambda_2| <= 2 sqrt(2) (10..15b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 1: Exact Lanczos Ramanujan Spectral Gap (18/18 Primes)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 76, ph - 88
    xmin_d, xmax_d = 9.0, 15.2
    ymin_d, ymax_d = 2.68, 3.04

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [2.70, 2.75, 2.80, 2.85, 2.90, 2.95, 3.00]:
        _, yy = map_d(10, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>'
        )
    for xv in [9, 10, 11, 12, 13, 14, 15]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    # Trivial eigenvalue lambda_1 = 3.0 and Deligne/Ramanujan bound 2*sqrt(2) = 2.8284
    _, y_top = map_d(10, 3.0)
    _, y_ram = map_d(10, 2.0 * math.sqrt(2.0))
    svg.append(
        f'<line x1="{gx0}" y1="{y_top:.1f}" x2="{gx0+gw}" y2="{y_top:.1f}" stroke="#64748b" stroke-width="1.4" stroke-dasharray="4,3"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_top-4:.1f}" text-anchor="end" class="note" style="fill:#475569">lambda_1 = 3.0000 (d = 3 regular)</text>'
    )
    svg.append(
        f'<line x1="{gx0}" y1="{y_ram:.1f}" x2="{gx0+gw}" y2="{y_ram:.1f}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,3"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_ram-5:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Ramanujan bound 2*sqrt(2) = 2.8284 (18/18 below)</text>'
    )

    for r in p1_rows:
        lx = math.log2(r["p"])
        ly = r["lambda_2_abs"]
        col = "#2563eb" if r["p_mod12"] == 7 else "#059669"
        xx, yy = map_d(lx, ly)
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.7" fill="{col}" stroke="#fff" stroke-width="0.7"/>'
        )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+gh-44}" width="268" height="38" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+gh-30}" r="3.4" fill="#2563eb"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+gh-27}" class="note">p == 7 mod 12 (eps=1, 6/6 exact Eichler-Deuring)</text>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+gh-15}" r="3.4" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+gh-12}" class="note">p == 11 mod 12 (eps=2, 12/12 exact; max |lam2|={p1_sum["max_lambda2_abs"]:.4f})</text>'
    )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime field size log2(p)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Largest non-trivial eigenvalue |lambda_2|</text>'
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
