#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-bilinear-tensor-strassen-rank/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-bilinear-tensor-strassen-rank"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1"]
    p2 = data["panel2"]
    p3 = data["panel3"]
    p4 = data["panel4"]

    W, H = 1120, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 700; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="28" class="title">Wave 82C: Bilinear Tensor Rank, Strassen/Chudnovsky Compression, &amp; Semaev S_3 vs Prime-Field ECDLP</text>',
        (
            '<text x="22" y="45" class="subtitle">'
            'PRIME-ELLIPTIC-BILINEAR-TENSOR-STRASSEN-RANK-20261225 | P1: Exact CP Compression | '
            'P2: 12/12 Tate &amp; F_p* Sub-Rho (12..22b) | P3/P4: 28 Cold Curves (12..18b), 308/308 Verified | '
            'P5: 166 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 530, 330),
        (570, 58, 530, 330),
        (20, 408, 530, 342),
        (570, 408, 530, 342),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A - Bilinear Tensor Compression Ratios (Panel 1)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Exact Bilinear Tensor Rank Compression</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 42, pw - 195, ph - 84
    bars_a = [
        ("Strassen 2x2 (7/8)", 7 / 8, "#2563eb"),
        ("Karatsuba F_p^2 (3/4)", 3 / 4, "#0284c7"),
        ("Chudnovsky d=2 (3/4)", 3 / 4, "#0d9488"),
        ("Toom-3 F_p^3 (5/9)", 5 / 9, "#059669"),
        ("Chudnovsky d=3 (5/9)", 5 / 9, "#16a34a"),
        ("Chudnovsky d=4 (7/16)", 7 / 16, "#15803d"),
        ("Strassen 16x16 (7^4/16^3)", p1["strassen_recursive"][0]["ratio"], "#4f46e5"),
        ("Strassen 64x64 (7^6/64^3)", p1["strassen_recursive"][2]["ratio"], "#6d28d9"),
        ("Strassen 128x128 (7^7/128^3)", p1["strassen_recursive"][3]["ratio"], "#7c3aed"),
    ]
    for xv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx = gx0 + xv * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    gap_a = gh / len(bars_a)
    bh_a = gap_a * 0.66
    for idx, (lbl, ratio, col) in enumerate(bars_a):
        yy = gy0 + idx * gap_a + (gap_a - bh_a) / 2.0
        bw = ratio * gw
        svg.append(f'<text x="{gx0-7}" y="{yy+bh_a/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh_a:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{yy+bh_a/2+3:.1f}" class="note">{ratio:.3f}x</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Exact compressed fmul / schoolbook ratio (100% parity across 7,200+ random pairs)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control B - Bilinear DLP Collapse (Panel 2, 12..22b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: Bilinear-Structure Sub-Rho DLP (12..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 90
    xmin_b, xmax_b = 8.5, 20.5
    ymin_b, ymax_b = 6.5, 16.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [8, 10, 12, 14, 16]:
        _, yy = map_b(xmin_b, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 12, 14, 16, 18, 20]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for key, col in [
        ("ols_ss_rho", "#dc2626"),
        ("ols_tate_ic", "#059669"),
        ("ols_fp_mul_ic", "#2563eb"),
    ]:
        o = p2[key]
        poly_path(
            [map_b(9.0, o["intercept"] + o["slope"] * 9.0),
             map_b(20.0, o["intercept"] + o["slope"] * 20.0)],
            col, "1.8", "5,3"
        )

    for r in p2["rows"]:
        lx_ss = math.log2(r["n_ss"])
        lx_mul = math.log2(r["n_mul"])
        x1, y1 = map_b(lx_ss, math.log2(r["ss_rho_mean_fmul_eq"]))
        x2, y2 = map_b(lx_ss, math.log2(r["tate_ic_fmul_eq"]))
        x3, y3 = map_b(lx_mul, math.log2(r["fp_mul_ic_fmul_eq"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.6" fill="#dc2626"/>')
        svg.append(f'<rect x="{x2-3.2:.1f}" y="{y2-3.2:.1f}" width="6.4" height="6.4" fill="#059669"/>')
        svg.append(f'<polygon points="{x3:.1f},{y3-4:.1f} {x3+3.8:.1f},{y3+3.2:.1f} {x3-3.8:.1f},{y3+3.2:.1f}" fill="#2563eb"/>')

    # Legend B
    leg_b = [
        ("#dc2626", f"Matched W=16 rho (slope {p2['ols_ss_rho']['slope']:.3f})"),
        ("#059669", f"k=2 Tate + Z[i] IC (slope {p2['ols_tate_ic']['slope']:.3f})"),
        ("#2563eb", f"F_p* Smooth IC (slope {p2['ols_fp_mul_ic']['slope']:.3f})"),
        ("#64748b", "F_p^+ Rank-0: 0 search muls (O(1), 12/12)"),
    ]
    for idx, (col, txt) in enumerate(leg_b):
        ly = gy0 + 12 + idx * 14
        svg.append(f'<rect x="{gx0+8}" y="{ly-7}" width="9" height="7" fill="{col}" rx="1"/>')
        svg.append(f'<text x="{gx0+22}" y="{ly}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subgroup order log2(N) vs exact fmul_eq (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Live ECDLP Scaling (Panel 4, 28 Curves 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Prime-Order E(F_p) Live ECDLP Scaling (28 Curves, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 92
    xmin_c, xmax_c = 11.2, 18.4
    ymin_c, ymax_c = 8.0, 21.5

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [8, 10, 12, 14, 16, 18, 20]:
        _, yy = map_c(xmin_c, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_c = [
        ("strassen_s3_fmul_eq", "ols_strassen_s3_fmul", "#dc2626", "Strassen S_3 IC"),
        ("direct_s3_fmul_eq", "ols_direct_s3_fmul", "#ea580c", "Direct S_3 IC"),
        ("oracle_s3_fmul_eq", "ols_oracle_s3_fmul", "#7c3aed", "Idealized Rank-1 Oracle S_3"),
        ("aff_fmul_eq", "ols_aff_rho_fmul", "#2563eb", "Affine W=16 rho"),
        ("mont_fmul_eq", "ols_mont_rho_fmul", "#059669", "Mont-Batch W=16 rho"),
    ]
    for field_k, ols_k, col, _ in series_c:
        o = p4[ols_k]
        poly_path(
            [map_c(11.4, o["intercept"] + o["slope"] * 11.4),
             map_c(18.1, o["intercept"] + o["slope"] * 18.1)],
            col, "1.7", "4,3"
        )
        for r in p4["rows"]:
            xx, yy = map_c(math.log2(r["n"]), math.log2(r[field_k]))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="{col}"/>')

    for idx, (_, ols_k, col, lbl) in enumerate(series_c):
        ly = gy0 + 12 + idx * 13.5
        o = p4[ols_k]
        svg.append(f'<rect x="{gx0+8}" y="{ly-7}" width="9" height="7" fill="{col}" rx="1"/>')
        svg.append(
            f'<text x="{gx0+22}" y="{ly}" class="note">{esc(lbl)}: {o["slope"]:.3f} [{o["ci_low"]:.2f}, {o["ci_high"]:.2f}]</text>'
        )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime order log2(N) vs verified solve fmul_eq (308/308 exact)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: 18-bit fmul_eq Ratios vs Mont-Batch Rho + Tensor/Lean Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 18-Bit Cold E(F_p) Cost Multiples &amp; Omega(p^(2/3)) Floor</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 210, ph - 142
    b18 = p4["bits18_mean_fmul_eq"]
    bars_d = [
        ("Mont-Batch W=16 rho", 1.0, b18["mont_rho"], "#059669"),
        ("Affine W=16 rho", b18["aff_over_mont"], b18["aff_rho"], "#2563eb"),
        ("Idealized Rank-1 S_3", b18["oracle_over_mont"], b18["oracle_s3_ic"], "#7c3aed"),
        ("Direct S_3 IC", b18["direct_over_mont"], b18["direct_s3_ic"], "#ea580c"),
        ("Strassen S_3 IC", b18["strassen_over_mont"], b18["strassen_s3_ic"], "#dc2626"),
    ]
    max_log = math.log10(500.0)
    for xv in [1, 3, 10, 30, 100, 300]:
        xx = gx0 + math.log10(xv) / max_log * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    gap_d = gh / len(bars_d)
    bh_d = gap_d * 0.64
    for idx, (lbl, ratio, fmul_v, col) in enumerate(bars_d):
        yy = gy0 + idx * gap_d + (gap_d - bh_d) / 2.0
        bw = max(6.0, math.log10(max(1.0, ratio)) / max_log * gw)
        svg.append(f'<text x="{gx0-7}" y="{yy+bh_d/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh_d:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh_d/2+3:.1f}" class="note">{ratio:.1f}x ({fmul_v:,.0f})</text>')

    # Compact invariant box at bottom of Panel D
    by0 = py + ph - 72
    svg.append(f'<rect x="{px+14}" y="{by0}" width="{pw-28}" height="58" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{px+22}" y="{by0+16}" class="note" style="font-weight:700">'
        f'Panel 3 S_3 Tensor &amp; Panel 5 Lean 4 Certified Invariants (28/28 Curves):</text>'
    )
    svg.append(
        f'<text x="{px+22}" y="{by0+32}" class="note">'
        f'- Mode ranks = (3,3,3) on 28/28; slice ranks = (3,3,3), span rank = 3 (5 &lt;= R(T_S3) &lt;= 6); Strassen parity 28/28</text>'
    )
    svg.append(
        f'<text x="{px+22}" y="{by0+47}" class="note">'
        f'- Floor min (B^2+p/B)^3/(27p^2/4) = {p3["min_floor_ratio"]:.6f} &gt;= 1.0 | Lean 4 v4.34.1: 166 theorems, 0 sorry</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{by0-10}" text-anchor="middle" class="lbl">18b mean fmul_eq multiple vs Mont-Batch W=16 rho (log scale)</text>')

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
