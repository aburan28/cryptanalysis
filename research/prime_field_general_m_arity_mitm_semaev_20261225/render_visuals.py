#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-general-m-arity-mitm-semaev/results.json.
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
            / "20261225-prime-general-m-arity-mitm-semaev"
            / "results.json"
        ).read_text()
    )

    curves = data["curves"]
    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3 = data["panel3"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 80A: Universal m-Arity Prime-Field Index-Calculus Exponent Dichotomy (Free-Oracle vs MITM &amp; Semaev)</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        "PRIME-GENERAL-M-ARITY-MITM-SEMAEV-EXPONENT-WALL-20261225 | P1: 108/108 free-oracle (12..20b) | "
        "P2: 105/105 MITM + 108/108 W=16 &lt;-1&gt;-rho (0 MITM wins) | P3: S_3/S_4/S_5 + 256b | P4: 90 Lean 4 thms (0 sorry) [pcc:unverified]</text>"
    )

    panels = [
        (20, 56, 540, 344),
        (580, 56, 540, 344),
        (20, 416, 540, 346),
        (580, 416, 540, 346),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — Free-Oracle m=2,3,4,5 vs W=16 <-1>-rho (12..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Free-Oracle m=2..5 vs W=16 &lt;-1&gt;-Rho (12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 86
    xmin, xmax = 11.4, 20.6
    ymin, ymax = 5.5, 16.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14, 16]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by bits (mean log2 ops)
    bits_p1 = sorted({c["bits"] for c in curves})
    rho_pts = []
    for b in bits_p1:
        vals = [math.log2(c["rho_w16_mean_steps"]) for c in curves if c["bits"] == b]
        rho_pts.append(map_a(b, sum(vals) / len(vals)))
    poly_path(rho_pts, "#0f172a", width="2.4", dash="5,3")
    for x, y in rho_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#0f172a"/>')

    m_styles = [
        (2, "#dc2626", "m=2 (th 0.667)"),
        (3, "#d97706", "m=3 (th 0.500)"),
        (4, "#2563eb", "m=4 (th 0.400 SUB)"),
        (5, "#059669", "m=5 (th 0.333 SUB)"),
    ]
    for m, col, _ in m_styles:
        pts = []
        for b in bits_p1:
            vals = [math.log2(r["total_free_oracle_ops"]) for r in p1_rows if r["bits"] == b and r["m"] == m]
            pts.append(map_a(b, sum(vals) / len(vals)))
        poly_path(pts, col, width="2.0")
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="{col}"/>')

    # Legend A
    ly = gy0 + 12
    lx = gx0 + 10
    rho_s = p1_sum["ols_rho_12_20b"]["slope"]
    svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+16}" y2="{ly-3}" stroke="#0f172a" stroke-width="2.2" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{lx+20}" y="{ly}" class="note">W=16 &lt;-1&gt;-rho (slope {rho_s:.3f}, O(1) RAM)</text>')
    for idx, (m, col, lbl) in enumerate(m_styles):
        sl = p1_sum["ols_by_m"][f"m{m}"]["ols_total"]["slope"]
        yy = ly + (idx + 1) * 14
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+16}" y2="{yy-3}" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<text x="{lx+20}" y="{yy}" class="note">{esc(lbl)}: OLS {sl:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve prime order bit length log2(N) [27 cold curves]</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90,{px+16},{gy0+gh/2:.1f})">Total Ops (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Core Cold Audit — Honest Coordinate-Only MITM (m,a) vs Rho (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold Audit: Honest MITM (m,a) Wall vs W=16 &lt;-1&gt;-Rho (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 86
    xmin, xmax = 11.5, 18.5
    ymin, ymax = 5.5, 19.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 9, 12, 15, 18]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bits_p2 = sorted({r["bits"] for r in p2_rows})
    rho_pts_b = []
    for b in bits_p2:
        vals = [math.log2(c["rho_w16_mean_steps"]) for c in curves if c["bits"] == b]
        rho_pts_b.append(map_b(b, sum(vals) / len(vals)))
    poly_path(rho_pts_b, "#0f172a", width="2.5", dash="5,3")
    for x, y in rho_pts_b:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#0f172a"/>')

    pair_styles = [
        ((2, 1), "#dc2626", "(2,1) a=1"),
        ((3, 2), "#ea580c", "(3,2) a=2"),
        ((4, 2), "#d97706", "(4,2) a=2"),
        ((4, 3), "#7c3aed", "(4,3) a=3"),
        ((5, 3), "#2563eb", "(5,3) a=3"),
    ]
    for (m, a), col, _ in pair_styles:
        pts = []
        for b in bits_p2:
            vals = [math.log2(r["total_mitm_ops"]) for r in p2_rows if r["bits"] == b and r["m"] == m and r["a"] == a]
            pts.append(map_b(b, sum(vals) / len(vals)))
        poly_path(pts, col, width="1.9")
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="{col}"/>')

    lx, ly = gx0 + 8, gy0 + 12
    svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+15}" y2="{ly-3}" stroke="#0f172a" stroke-width="2.3" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{lx+19}" y="{ly}" class="note">W=16 &lt;-1&gt;-rho (wins 21/21 curves, O(1) RAM)</text>')
    for idx, ((m, a), col, lbl) in enumerate(pair_styles):
        info = p2_sum["ols_by_pair"][f"m{m}_a{a}"]
        sl = info["ols_total"]["slope"]
        r18 = info["bits18_mean_ratio_to_rho"]
        yy = ly + (idx + 1) * 13.5
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+15}" y2="{yy-3}" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<text x="{lx+19}" y="{yy}" class="note">{esc(lbl)}: tot {sl:.3f}, 18b {r18:.1f}x rho</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve prime order bit length log2(N) [21 cold curves, 0 MITM wins]</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90,{px+16},{gy0+gh/2:.1f})">Total MITM Ops (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Universal Exponent Dichotomy — Measured OLS +/- 95% CI vs alpha = 0.50 Wall
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Universal Exponent Dichotomy: Free-Oracle 2/(m+1) vs MITM a/(2a-1)</text>'
    )
    gx0, gy0, gw, gh = px + 116, py + 40, pw - 144, ph - 88
    xmin, xmax = 0.25, 1.15

    def map_cx(v: float) -> float:
        return gx0 + (v - xmin) / (xmax - xmin) * gw

    for xv in [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1]:
        xx = map_cx(xv)
        if abs(xv - 0.5) < 1e-6:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,3"/>')
        else:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shaded sub-rho region (x < 0.50)
    x_half = map_cx(0.5)
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{x_half-gx0:.1f}" height="{gh}" fill="#10b981" fill-opacity="0.08"/>')
    svg.append(f'<text x="{(gx0+x_half)/2:.1f}" y="{gy0+12}" text-anchor="middle" class="note" style="fill:#047857;font-weight:700">SUB-RHO (&lt;0.50)</text>')
    svg.append(f'<text x="{x_half+6:.1f}" y="{gy0+12}" class="note" style="fill:#b91c1c;font-weight:700">Rho Barrier 0.500</text>')

    rows_c = [
        ("Oracle m=5", p1_sum["ols_by_m"]["m5"]["ols_total"], 1.0 / 3.0, "#059669"),
        ("Oracle m=4", p1_sum["ols_by_m"]["m4"]["ols_total"], 0.4, "#2563eb"),
        ("Oracle m=3", p1_sum["ols_by_m"]["m3"]["ols_total"], 0.5, "#d97706"),
        ("Oracle m=2", p1_sum["ols_by_m"]["m2"]["ols_total"], 2.0 / 3.0, "#dc2626"),
        ("W=16 <-1>-rho", p1_sum["ols_rho_12_20b"], 0.5, "#0f172a"),
        ("MITM (3,2) a=2", p2_sum["ols_by_pair"]["m3_a2"]["ols_total"], 2.0 / 3.0, "#ea580c"),
        ("MITM (4,2) a=2", p2_sum["ols_by_pair"]["m4_a2"]["ols_total"], 2.0 / 3.0, "#d97706"),
        ("MITM (4,3) a=3", p2_sum["ols_by_pair"]["m4_a3"]["ols_total"], 0.6, "#7c3aed"),
        ("MITM (5,3) a=3", p2_sum["ols_by_pair"]["m5_a3"]["ols_total"], 0.6, "#2563eb"),
        ("MITM (2,1) a=1", p2_sum["ols_by_pair"]["m2_a1"]["ols_total"], 1.0, "#dc2626"),
    ]
    step_y = (gh - 22) / len(rows_c)
    for idx, (lbl, fit, th, col) in enumerate(rows_c):
        yy = gy0 + 22 + idx * step_y + step_y * 0.45
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        x_lo = map_cx(max(xmin, fit["ci95_low"]))
        x_hi = map_cx(min(xmax, fit["ci95_high"]))
        x_pt = map_cx(fit["slope"])
        x_th = map_cx(th)
        svg.append(f'<line x1="{x_lo:.1f}" y1="{yy:.1f}" x2="{x_hi:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<circle cx="{x_pt:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}"/>')
        # Theory diamond
        svg.append(f'<polygon points="{x_th:.1f},{yy-4:.1f} {x_th+4:.1f},{yy:.1f} {x_th:.1f},{yy+4:.1f} {x_th-4:.1f},{yy:.1f}" fill="none" stroke="#475569" stroke-width="1.2"/>')
        svg.append(f'<text x="{min(gx0+gw-2, x_hi+5):.1f}" y="{yy+3:.1f}" class="tick">{fit["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Measured OLS Scaling Exponent (dots = 95% CI, diamonds = exact theory)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: 256-Bit secp256k1 Crossover Audit (Rho vs Free-Oracle vs MITM vs Semaev Macaulay)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 256-Bit secp256k1 Security Wall: Free-Oracle vs MITM vs Semaev F5</text>'
    )
    gx0, gy0, gw, gh = px + 114, py + 38, pw - 140, ph - 84
    max_bits = 480.0

    def map_dx(b: float) -> float:
        return gx0 + (b / max_bits) * gw

    rho_b = p3["rho_256_bits"]
    for bv in [0, 64, 128, 192, 256, 320, 384, 448]:
        xx = map_dx(bv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    xr = map_dx(rho_b)
    svg.append(f'<line x1="{xr:.1f}" y1="{gy0}" x2="{xr:.1f}" y2="{gy0+gh}" stroke="#0f172a" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    sem_by_m = {r["m"]: r for r in p3["semaev_macaulay_256"]}
    mitm_by_a = {r["a"]: r for r in p3["mitm_256"]}

    bars = [
        ("W=16 <-1>-rho", rho_b, "O(1) RAM", "#0f172a"),
        ("Oracle m=5", sem_by_m[5]["log2_free_oracle_256"], "SUB -39.4b", "#059669"),
        ("Oracle m=4", sem_by_m[4]["log2_free_oracle_256"], "SUB -23.0b", "#2563eb"),
        ("Oracle m=3", sem_by_m[3]["log2_free_oracle_256"], "+1.8b", "#d97706"),
        ("MITM a=10", mitm_by_a[10]["log2_total_ops"], "RAM 2^135", "#9333ea"),
        ("MITM a=4", mitm_by_a[4]["log2_total_ops"], "RAM 2^146", "#7c3aed"),
        ("MITM a=3", mitm_by_a[3]["log2_total_ops"], "RAM 2^153", "#ea580c"),
        ("MITM a=2", mitm_by_a[2]["log2_total_ops"], "RAM 2^169", "#dc2626"),
        ("S_5 Macaulay", sem_by_m[4]["log2_macaulay_solve_1tgt_w2_256"], "deg 32", "#991b1b"),
        ("S_9 Macaulay", sem_by_m[8]["log2_macaulay_solve_1tgt_w2_256"], "deg 1024", "#7f1d1d"),
    ]
    gap = gh / len(bars)
    bh = gap * 0.66
    for idx, (lbl, val, tag, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, (val / max_bits) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="2.5"/>')
        txt_x = min(gx0 + gw - 74, gx0 + bw + 5)
        if gx0 + bw + 78 > gx0 + gw:
            svg.append(f'<text x="{gx0+bw-5:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="tick" style="fill:#ffffff;font-weight:700">{val:.1f}b ({esc(tag)})</text>')
        else:
            svg.append(f'<text x="{txt_x:.1f}" y="{yy+bh/2+3:.1f}" class="tick" style="font-weight:600">{val:.1f}b ({esc(tag)})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">256-bit secp256k1 log2(ops) [dashed line = 127.8b generic &lt;-1&gt;-rho]</text>')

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
