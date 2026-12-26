#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-bin-prime-composite-c2pnb-weil-descent/results.json.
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
            / "20261225-bin-prime-composite-c2pnb-weil-descent"
            / "results.json"
        ).read_text()
    )

    p1s = data["panel1_summary"]
    n3_rows = data["panel1_n3_rows"]
    n4_rows = data["panel1_n4_rows"]
    p2_sums = data["panel2_c2pnb_summaries"]
    p3s = data["panel3_summary"]
    fp_rows = data["panel3_fp_rows"]
    f2q_rows = data["panel3_f2q_rows"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 8.8px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 73C: Composite-Degree Binary c2pnb Gaudry-Diem &amp; GHS Weil Descent vs Prime-Field E(F_p) Immunity</text>',
        (
            '<text x="24" y="45" class="subtitle">'
            'BIN-PRIME-COMPOSITE-C2PNB-WEIL-DESCENT-VS-FP-20261225 | '
            'P1: 15/15 n=3,4 Weil-descent + 60/60 rho | '
            'P2: 5/5 ANSI c2pnb176..368 sub-rho | '
            'P3: 64/64 F_p/F_{2^q} rho, 0 subfields | '
            '101 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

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
    # PANEL A: Live n=3 & n=4 Composite Binary Weil-Descent Scaling (12..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1: Live Composite Binary n=3,4 Weil-Descent Scaling (12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 9.5, 20.0
    ymin, ymax = 1.0, 21.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [2, 6, 10, 14, 18]:
        _, yy = map_a(xmin, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [10, 12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin)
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

    # Plot n=3 IC ops, n=3 S4 trials, n=3 rho steps, n=4 FB size
    def fit_line(fit, xlo, xhi, map_fn, color, dash=""):
        p0 = map_fn(xlo, fit["slope"] * xlo + fit["intercept"])
        p1 = map_fn(xhi, fit["slope"] * xhi + fit["intercept"])
        poly_path([p0, p1], color, "1.8", dash)

    fit_line(p1s["ols_n3_ic_ops"], 10.0, 17.5, map_a, "#0f766e")
    fit_line(p1s["ols_n3_s4_trials"], 10.0, 17.5, map_a, "#0284c7", "4,2")
    fit_line(p1s["ols_n3_rho_steps"], 10.0, 17.5, map_a, "#dc2626", "5,3")
    fit_line(p1s["ols_n4_fb_size"], 10.0, 19.2, map_a, "#7c3aed")

    for r in n3_rows:
        lr = math.log2(r["subgroup_r"])
        x1, y1 = map_a(lr, math.log2(r["ic_total_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#0f766e"/>')
        x2, y2 = map_a(lr, math.log2(r["s4_trials"]))
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.0" fill="#0284c7"/>')
        x3, y3 = map_a(lr, math.log2(r["rho_mean_steps"]))
        svg.append(
            f'<rect x="{x3-2.6:.1f}" y="{y3-2.6:.1f}" width="5.2" height="5.2" fill="#dc2626"/>'
        )
    for r in n4_rows:
        lr = math.log2(r["subgroup_r"])
        x4, y4 = map_a(lr, math.log2(r["fb_size"]))
        svg.append(
            f'<polygon points="{x4:.1f},{y4-3.6:.1f} {x4+3.6:.1f},{y4+3.0:.1f} {x4-3.6:.1f},{y4+3.0:.1f}" fill="#7c3aed"/>'
        )

    # Legend A (open band between 2^10 and 2^16)
    lx, ly = gx0 + 10, gy0 + 66
    leg_a = [
        ("#0f766e", f'n=3 S_4 IC f2k_ops: slope {p1s["ols_n3_ic_ops"]["slope"]:.3f} (<0.50)'),
        ("#dc2626", f'n=3 Matched W=16 rho steps: slope {p1s["ols_n3_rho_steps"]["slope"]:.3f}'),
        ("#0284c7", f'n=3 S_4 algebraic trials: slope {p1s["ols_n3_s4_trials"]["slope"]:.3f}'),
        ("#7c3aed", f'n=4 Subfield |B_x|: slope {p1s["ols_n4_fb_size"]["slope"]:.3f} (0.25b)'),
    ]
    svg.append(
        f'<rect x="{lx-4}" y="{ly-4}" width="252" height="62" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>'
    )
    for i, (col, txt) in enumerate(leg_a):
        yy = ly + 9 + i * 14
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime subgroup order log2(r) (bits)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: ANSI X9.62 c2pnb176..368 Security Audit (Rho vs Gaudry vs GHS)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2: ANSI X9.62 c2pnb176..368 Security Audit (bits)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 164.0, 380.0
    ymin, ymax = 50.0, 195.0

    def map_b(bx: float, by: float):
        xx = gx0 + (bx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (by - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [60, 90, 120, 150, 180]:
        _, yy = map_b(xmin, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}b</text>'
        )
    for s in p2_sums:
        xx, _ = map_b(s["field_bits"], ymin)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{s["field_bits"]}</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    series_b = [
        ("rho_generic_bits", "#dc2626", "2.2", "", "Generic Pollard rho (b/2)"),
        ("n4_ghs_g8_bits", "#d97706", "1.8", "4,2", "GHS g=8 cover (1.75k = 0.438b)"),
        ("n4_gaudry_calibrated_bits", "#2563eb", "2.2", "", "Gaudry n=4 calibrated 2-LP (D=512)"),
        ("n4_gaudry_asymp_bits", "#059669", "2.2", "5,2", "Gaudry n=4 / GHS g=4 asymp (0.375b)"),
    ]
    for key, col, wid, dash, _ in series_b:
        pts = [map_b(s["field_bits"], s[key]) for s in p2_sums]
        poly_path(pts, col, wid, dash)
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}"/>')

    # Annotate c2pnb176 and c2pnb368 gaps
    x176, y176_rho = map_b(176, 88)
    _, y176_g = map_b(176, 66)
    svg.append(
        f'<line x1="{x176+6:.1f}" y1="{y176_rho:.1f}" x2="{x176+6:.1f}" y2="{y176_g:.1f}" stroke="#059669" stroke-width="1.2"/>'
    )
    svg.append(
        f'<text x="{x176+10:.1f}" y="{(y176_rho+y176_g)/2+3:.1f}" class="note" style="fill:#059669;font-weight:700">-22b</text>'
    )
    x368, y368_rho = map_b(368, 184)
    _, y368_g = map_b(368, 138)
    svg.append(
        f'<line x1="{x368-6:.1f}" y1="{y368_rho:.1f}" x2="{x368-6:.1f}" y2="{y368_g:.1f}" stroke="#059669" stroke-width="1.2"/>'
    )
    svg.append(
        f'<text x="{x368-36:.1f}" y="{(y368_rho+y368_g)/2+3:.1f}" class="note" style="fill:#059669;font-weight:700">-46b</text>'
    )

    lx, ly = gx0 + 8, gy0 + 8
    svg.append(
        f'<rect x="{lx-4}" y="{ly-4}" width="222" height="62" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>'
    )
    for i, (_, col, _, dash, lbl) in enumerate(series_b):
        yy = ly + 9 + i * 14
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"{da}/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(lbl)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">ANSI X9.62 composite field degree b = 16*ell (bits)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 Prime-Field E(F_p) m=2 Degeneration vs W=16 Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3: Prime-Field E(F_p) m=2 Degeneration vs W=16 Rho (64/64)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 10.8, 20.4
    ymin, ymax = 5.5, 24.0

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 10, 14, 18, 22]:
        _, yy = map_c(xmin, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_c(xv, ymin)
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

    fit_line(p3s["ols_fp_m2_actual_ops"], 11.2, 17.8, map_c, "#991b1b")
    fit_line(p3s["ols_fp_m2_oracle_lb"], 11.2, 17.8, map_c, "#d97706", "4,2")
    fit_line(p3s["ols_fp_rho_steps"], 11.2, 19.9, map_c, "#059669")
    fit_line(p3s["ols_f2q_rho_steps"], 11.0, 18.2, map_c, "#2563eb", "3,3")

    for r in fp_rows:
        lr = math.log2(r["order_r"])
        xr, yr = map_c(lr, math.log2(r["rho_mean_steps"]))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.4" fill="#059669"/>')
        if r["m2_ran"]:
            xo, yo = map_c(lr, math.log2(r["m2_ideal_oracle_lb"]))
            svg.append(
                f'<rect x="{xo-2.7:.1f}" y="{yo-2.7:.1f}" width="5.4" height="5.4" fill="#d97706"/>'
            )
            xa, ya = map_c(lr, math.log2(r["m2_actual_ops"]))
            svg.append(
                f'<polygon points="{xa:.1f},{ya-3.5:.1f} {xa+3.5:.1f},{ya+3.0:.1f} {xa-3.5:.1f},{ya+3.0:.1f}" fill="#991b1b"/>'
            )
    for r in f2q_rows:
        lr = math.log2(r["subgroup_r"])
        xq, yq = map_c(lr, math.log2(r["rho_mean_steps"]))
        svg.append(
            f'<circle cx="{xq:.1f}" cy="{yq:.1f}" r="3.0" fill="none" stroke="#2563eb" stroke-width="1.6"/>'
        )

    lx, ly = gx0 + 10, gy0 + 86
    leg_c = [
        ("#991b1b", f'F_p m=2 actual ops: slope {p3s["ols_fp_m2_actual_ops"]["slope"]:.3f} (Omega(p))'),
        ("#d97706", f'F_p m=2 O(1)-oracle LB: slope {p3s["ols_fp_m2_oracle_lb"]["slope"]:.3f} (p^(2/3))'),
        ("#059669", f'F_p W=16 rho steps: slope {p3s["ols_fp_rho_steps"]["slope"]:.3f} (p^(1/2))'),
        ("#2563eb", f'F_{{2^q}} prime-deg rho: slope {p3s["ols_f2q_rho_steps"]["slope"]:.3f} (0 subf)'),
    ]
    svg.append(
        f'<rect x="{lx-4}" y="{ly-4}" width="246" height="62" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>'
    )
    for i, (col, txt) in enumerate(leg_c):
        yy = ly + 9 + i * 14
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime subgroup order log2(r) (bits)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Composite-Extension n >= 3 vs Prime n = 1 Exponent Dichotomy
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Asymptotic Exponent Dichotomy (Normalized to Field Size b)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 230, ph - 88
    bars = [
        ("n=4 Gaudry/GHS (0.375b)", 0.375, "#059669", "SUB-RHO (c2pnb)"),
        ("n=3 Live S_4 IC (0.453b)", p1s["ols_n3_ic_ops"]["slope"], "#0f766e", "SUB-RHO (live)"),
        ("n=3 Gaudry 2-LP (0.444b)", 4.0 / 9.0, "#10b981", "SUB-RHO (4/9)"),
        ("n=2 Quadratic Tie (0.500b)", 0.500, "#64748b", "TIES RHO"),
        ("Pollard rho (0.500b)", 0.500, "#2563eb", "GENERIC BASE"),
        ("F_p n=1 m=2 Oracle (0.650b)", p3s["ols_fp_m2_oracle_lb"]["slope"], "#d97706", "IMMUNE (>rho)"),
        ("F_p n=1 GHS g>=2 (>=1.00b)", 1.000, "#dc2626", "IMMUNE (>>rho)"),
    ]
    max_x = 1.10
    for xv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx = gx0 + xv / max_x * gw
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}b</text>'
        )
    # Rho vertical threshold line at 0.50
    x_rho = gx0 + 0.50 / max_x * gw
    svg.append(
        f'<line x1="{x_rho:.1f}" y1="{gy0}" x2="{x_rho:.1f}" y2="{gy0+gh}" stroke="#2563eb" stroke-width="1.4" stroke-dasharray="4,2"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    bh = 20.0
    gap = gh / len(bars)
    for idx, (lbl, val, col, tag) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, val / max_x * gw)
        svg.append(
            f'<text x="{gx0-7}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>'
        )
        svg.append(
            f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>'
        )
        svg.append(
            f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{esc(tag)}</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Complexity exponent alpha in O(2^(alpha * b)); dashed = 0.50b rho</text>'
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
