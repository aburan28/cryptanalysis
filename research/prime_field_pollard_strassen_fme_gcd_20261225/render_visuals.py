#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-pollard-strassen-fme-gcd/results.json.
"""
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
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-pollard-strassen-fme-gcd" / "results.json").read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #475569; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 54C: Pollard-Strassen O(N^(1/4)) Subproduct-Tree FME &amp; Half-GCD vs Prime-Order E(F_p) ECDLP</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-POLLARD-STRASSEN-FME-GCD-20261225 | P1: 20/20 balanced semiprimes (24..40b) | '
        f'P2: 20 NTT-friendly E(F_p) curves (14..22b), 120/120 matched + 80/80 rho verified | '
        f'P3: 78 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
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
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control - Pollard-Strassen FME vs Trial Division (24..40b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Integer Factoring Ops (24..40b Semiprimes)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 23.2, 40.8
    ymin, ymax = 9.5, 20.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18, 20]:
        _, yy = map_a(24, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [24, 28, 32, 36, 40]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    ps_ols = p1_sum["ps_ops_ols"]
    td_ols = p1_sum["td_ops_ols"]
    poly_path(
        [map_a(23.5, ps_ols["intercept"] + ps_ols["slope"] * 23.5),
         map_a(40.3, ps_ols["intercept"] + ps_ols["slope"] * 40.3)],
        "#059669", "1.8", "5,3"
    )
    poly_path(
        [map_a(23.5, td_ols["intercept"] + td_ols["slope"] * 23.5),
         map_a(40.3, td_ols["intercept"] + td_ols["slope"] * 40.3)],
        "#dc2626", "1.8", "5,3"
    )

    for r in p1_rows:
        lx = math.log2(r["n"])
        x1, y1 = map_a(lx, math.log2(r["ps_ops"]))
        x2, y2 = map_a(lx, math.log2(r["td_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#059669" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<rect x="{x2-3:.1f}" y="{y2-3:.1f}" width="6" height="6" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>')

    # Crossover annotation at 40b
    cx, cy = map_a(39.8, math.log2(335665))
    svg.append(
        f'<text x="{cx-6:.1f}" y="{cy+16:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'40b: PS beats TD ({p1_sum["bits_40_mean_ops_speedup"]:.2f}x ops)</text>'
    )

    # Legend box A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="42" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+19}" r="3.5" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+22}" class="note">Pollard-Strassen FME: slope {ps_ols["slope"]:.3f} [{ps_ols["ci95_lo"]:.3f},{ps_ols["ci95_hi"]:.3f}]</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+31}" width="6" height="6" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+37}" class="note">Trial Division (odd): slope {td_ols["slope"]:.3f} [{td_ols["ci95_lo"]:.3f},{td_ols["ci95_hi"]:.3f}]</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Semiprime size log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Arithmetic operations (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Prime-Order E(F_p) Solvers ops30 Scaling (14..22b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Prime-Order E(F_p) ECDLP: All 6 Solvers ops30 (14..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_b, xmax_b = 13.4, 22.4
    ymin_b, ymax_b = 11.5, 26.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [12, 15, 18, 21, 24]:
        _, yy = map_b(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [14, 16, 18, 20, 22]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    solvers = [
        ("sub_sqrt_fme", "sub_sqrt_fme", "B=N^(1/4) FME", "#7c3aed"),
        ("fme_gcd", "fme_gcd_poly", "Half-GCD BSGS", "#dc2626"),
        ("s3_fme_m2", "s3_fme_m2", "S_3 m=2 FME", "#d97706"),
        ("fme_bsgs", "fme_bsgs_poly", "FME BSGS", "#2563eb"),
        ("pollard_rho_w16", "pollard_rho_w16", "Pollard rho W=16", "#059669"),
        ("hash_bsgs", "hash_bsgs", "Hash BSGS", "#0f766e"),
    ]
    ols_ops30 = p2_sum["ols_ops30"]

    for row_key, ols_key, label, col in solvers:
        o = ols_ops30[ols_key]
        poly_path(
            [map_b(13.6, o["intercept"] + o["slope"] * 13.6),
             map_b(22.1, o["intercept"] + o["slope"] * 22.1)],
            col, "1.6", ""
        )
        for r in p2_rows:
            lx = math.log2(r["order"])
            val = r[row_key]["mean_ops30"] if row_key == "pollard_rho_w16" else r[row_key]["ops30"]
            xx, yy = map_b(lx, math.log2(val))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="{col}" fill-opacity="0.82"/>')

    # Legend box B (top left)
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="206" height="96" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, ols_key, label, col) in enumerate(solvers):
        ly = gy0 + 16 + idx * 14.5
        o = ols_ops30[ols_key]
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3:.1f}" x2="{gx0+25}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+30}" y="{ly:.1f}" class="note">{esc(label)}: {o["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted ops30 = fmul + 30*finv (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: OLS Scaling Exponent Forest Plot with 95% CIs (Factoring vs ECDLP)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. OLS Scaling Exponents with 95% CIs: N^(1/4) Gap vs N^(1/2) Wall</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 40, pw - 174, ph - 82
    xmin_c, xmax_c = 0.20, 1.05

    def map_cx(v: float):
        return gx0 + (v - xmin_c) / (xmax_c - xmin_c) * gw

    for xv in [0.25, 0.50, 0.75, 1.00]:
        xx = map_cx(xv)
        col = "#dc2626" if xv == 0.50 else ("#059669" if xv == 0.25 else "#cbd5e1")
        dash = "4,3" if xv in (0.25, 0.50) else "2,3"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.1" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    forest = [
        ("P1: Pollard-Strassen FME", ps_ols, "#059669"),
        ("P1: Trial Division (odd)", td_ols, "#64748b"),
        ("P2: Hash BSGS (sqrt N)", ols_ops30["hash_bsgs"], "#0f766e"),
        ("P2: Pollard rho (W=16)", ols_ops30["pollard_rho_w16"], "#10b981"),
        ("P2: S_3 m=2 FME", ols_ops30["s3_fme_m2"], "#d97706"),
        ("P2: FME BSGS (poly)", ols_ops30["fme_bsgs_poly"], "#2563eb"),
        ("P2: Half-GCD BSGS", ols_ops30["fme_gcd_poly"], "#dc2626"),
        ("P2: B=N^(1/4) sub-sqrt", ols_ops30["sub_sqrt_fme"], "#7c3aed"),
    ]
    step_y = gh / (len(forest) + 0.6)
    for idx, (lbl, o, col) in enumerate(forest):
        yy = gy0 + (idx + 0.8) * step_y
        x_lo = map_cx(o["ci95_lo"])
        x_hi = map_cx(o["ci95_hi"])
        x_pt = map_cx(o["slope"])
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy-4:.1f}" x2="{x_lo:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.5"/>')
        svg.append(f'<line x1="{x_hi:.1f}" y1="{yy-4:.1f}" x2="{x_hi:.1f}" y2="{yy+4:.1f}" stroke="{col}" stroke-width="1.5"/>')
        svg.append(f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="4.0" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')
        svg.append(f'<text x="{x_hi+5:.1f}" y="{yy+3:.1f}" class="note" style="font-weight:600">{o["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Empirical log-log scaling exponent alpha (cost ~ N^alpha)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: 22b Relative Penalty (ops30 vs hash_bsgs) & Peak Memory (KiB)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 22-Bit Overhead vs Hash BSGS (ops30 Ratio) &amp; Memory Footprint</text>'
    )
    gx0, gy0, gw, gh = px + 116, py + 44, pw - 160, ph - 88
    r22 = [r for r in p2_rows if r["bits"] == 22]
    hash_22_ops = statistics.mean([r["hash_bsgs"]["ops30"] for r in r22])

    bars = [
        ("Hash BSGS", 1.0, statistics.mean([r["hash_bsgs"]["peak_bytes"] for r in r22]), "#0f766e"),
        ("Pollard rho W=16", statistics.mean([r["pollard_rho_w16"]["mean_ops30"] for r in r22]) / hash_22_ops, 608.0, "#059669"),
        ("FME BSGS", p2_sum["bits_22_fme_bsgs_over_hash_ops30"], statistics.mean([r["fme_bsgs"]["peak_bytes"] for r in r22]), "#2563eb"),
        ("S_3 m=2 FME", p2_sum["bits_22_s3_over_hash_ops30"], statistics.mean([r["s3_fme_m2"]["peak_bytes"] for r in r22]), "#d97706"),
        ("Half-GCD BSGS", p2_sum["bits_22_fme_gcd_over_hash_ops30"], statistics.mean([r["fme_gcd"]["peak_bytes"] for r in r22]), "#dc2626"),
        ("B=N^(1/4) FME", p2_sum["bits_22_sub_sqrt_over_hash_ops30"], statistics.mean([r["sub_sqrt_fme"]["peak_bytes"] for r in r22]), "#7c3aed"),
    ]
    # Log10 scale from 1x to 400x
    max_log = math.log10(400.0)
    for xv in [1, 3, 10, 30, 100, 300]:
        xx = gx0 + math.log10(xv) / max_log * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 24.0
    gap = gh / len(bars)
    for idx, (lbl, ratio, mem_b, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(6.0, math.log10(max(1.0, ratio)) / max_log * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        mem_str = f"{mem_b:.0f} B" if mem_b < 1024 else f"{mem_b/1024:.1f} KiB"
        svg.append(
            f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{ratio:.1f}x ({mem_str})</text>'
        )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">22-bit ops30 ratio relative to Hash BSGS (log scale) + peak RAM</text>')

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
