#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-groebner-f4-f5-macaulay-dreg-semaev-ec/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-groebner-f4-f5-macaulay-dreg-semaev-ec"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_sum = data["panel1_summary"]
    p2_rec = data["panel2_records"]
    p3a_sum = data["panel3a_summary"]
    p3a_rec = data["panel3a_records"]
    p3b4_sum = data["panel3b4_summary"]
    p3b4_rec = data["panel3b4_records"]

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
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="27" class="title">Wave 102D (EXP-PGRB-001): Prime-Field E(F_p) Groebner F4/F5 Macaulay Degree-of-Regularity Wall</text>',
        (
            f'<text x="22" y="44" class="subtitle">'
            f'P1: {p1_sum["verified_systems"]}/{p1_sum["total_systems"]} low-deg F_p (slope {p1_sum["ols_sparse_fmuls_vs_p"]["slope"]:.4f}) | '
            f'P2: 32/32 F_2 x^2=x (D&lt;=3, ml&lt;=2^n) | '
            f'P3A: 16/16 live S_3+Phi_B (D_sol=2B+1, sf slope {p3a_sum["ols_sparse_fmuls_vs_b"]["slope"]:.2f}) | '
            f'P3B/4: 28,000/28,000 irred S_3, 112/112 W=16 rho (1,664 B) | '
            f'P5: 225 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    # 2x2 grid cards
    cards = [
        (20, 56, 530, 336),
        (570, 56, 530, 336),
        (20, 408, 530, 336),
        (570, 408, 530, 336),
    ]
    for cx, cy, cw, ch in cards:
        svg.append(f'<rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" class="card"/>')

    # ========================================================================
    # Panel A (Top-Left): Positive Controls — F_2 Multilinear Cap & P1 Constant Cost
    # ========================================================================
    px, py, pw, ph = cards[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls: F_2 Field-Eq Multilinear Cap (D&lt;=3) &amp; F_p O(1) Scaling</text>')
    svg.append(f'<text x="{px+14}" y="{py+37}" class="note">P1 (12..20b, 48/48): OLS fmuls slope = 0.0000 | P2 (n=3..6, 32/32): x_i^2-x_i=0 caps cols &lt;= 2^n [pcc:unverified]</text>')

    gx0, gy0, gw, gh = px + 56, py + 54, pw - 78, ph - 104
    for yv in [0, 20, 40, 60, 80, 100]:
        yy = gy0 + gh - (yv / 100.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    n_vals = [3, 4, 5, 6]
    group_w = gw / len(n_vals)
    bar_w = 22.0
    for idx, n in enumerate(n_vals):
        rs = [r for r in p2_rec if r["nvars"] == n]
        c_exp = max(r["cols_explicit"] for r in rs)
        c_ml = max(r["cols_multilinear"] for r in rs)
        cap = 1 << n
        cx_g = gx0 + (idx + 0.5) * group_w
        bars = [
            (c_exp, "#94a3b8", -bar_w - 2),
            (cap, "#f59e0b", 0.0),
            (c_ml, "#0284c7", bar_w + 2),
        ]
        for val, col, dx in bars:
            bh = (val / 100.0) * gh
            bx = cx_g + dx - bar_w / 2.0
            by = gy0 + gh - bh
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="2"/>')
            svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-3:.1f}" text-anchor="middle" class="tick">{val}</text>')
        svg.append(f'<text x="{cx_g:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">n={n} (8/8)</text>')

    # Legend for Panel A
    leg_a = [
        ("#94a3b8", "Explicit M_3 cols C(n+3,3)"),
        ("#f59e0b", "Boolean cap 2^n"),
        ("#0284c7", "Multilinear M_3^ml cols (<=2^n)"),
    ]
    for i, (col, lbl) in enumerate(leg_a):
        lx = gx0 + i * 150
        ly = gy0 + gh + 32
        svg.append(f'<rect x="{lx}" y="{ly-7}" width="10" height="8" fill="{col}" rx="1"/>')
        svg.append(f'<text x="{lx+14}" y="{ly}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Macaulay Columns</text>')

    # ========================================================================
    # Panel B (Top-Right): Live Panel 3A S_3 + Phi_B Explosion (B = 3..7)
    # ========================================================================
    px, py, pw, ph = cards[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Live Prime-Field S_3 + Phi_B Wall (16/16 curves, D_sol = 2B + 1)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="note">'
        f'0 drops for D&lt;B | OLS vs log2(B): Cols {p3a_sum["ols_cols_vs_b"]["slope"]:.2f}, '
        f'Sparse F4 {p3a_sum["ols_sparse_fmuls_vs_b"]["slope"]:.2f}, '
        f'Dense {p3a_sum["ols_full_dense_vs_b"]["slope"]:.2f} (vs D_sol: {p3a_sum["ols_full_dense_vs_dsol"]["slope"]:.2f}) [pcc:unverified]</text>'
    )

    gx0, gy0, gw, gh = px + 60, py + 54, pw - 82, ph - 104
    xmin, xmax = math.log2(2.8), math.log2(7.5)
    ymin, ymax = 4.5, 21.0

    def map_b(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for b in [3, 4, 5, 6, 7]:
        xx, _ = map_b(math.log2(b), ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">B={b} (D={2*b+1})</text>')
    for yv in [6, 9, 12, 15, 18, 21]:
        _, yy = map_b(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_b = [
        ("full_dense_ops_at_d_sol", "#dc2626", "Full dense Gauss (slope 4.86)"),
        ("dense_fmuls_at_d_sol", "#ea580c", "Live dense fmuls (slope 4.86)"),
        ("sparse_fmuls_at_d_sol", "#7c3aed", "Live sparse F4 fmuls (slope 4.29)"),
        ("cols_at_d_sol", "#0284c7", "Macaulay cols (2B+3)(B+1) (slope 1.57)"),
    ]
    for key, col, _lbl in series_b:
        pts = []
        for b in [3, 4, 5, 6, 7]:
            rs = [r for r in p3a_rec if r["fb_size"] == b]
            mean_v = statistics.mean(r[key] for r in rs)
            xx, yy = map_b(math.log2(b), math.log2(mean_v))
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}"/>')
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')

    for i, (_key, col, lbl) in enumerate(series_b):
        lx = gx0 + (i % 2) * 225
        ly = gy0 + gh + 27 + (i // 2) * 13
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+18}" y="{ly}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Log2 Operations / Columns</text>')

    # ========================================================================
    # Panel C (Bottom-Left): Cold Prime-Order E(F_p) Scaling Wall (12..18b)
    # ========================================================================
    px, py, pw, ph = cards[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Prime-Order E(F_p) Wall (28 curves, 12..18b): F4 vs W=16 Rho</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="note">'
        f'28,000/28,000 irred S_3 | 112/112 rho (1,664 B RAM) | 0/28 curves beat rho (18b m=3: {p3b4_sum["bits18_mean_m3_sparse_over_rho"]:.0f}x) [pcc:unverified]</text>'
    )

    gx0, gy0, gw, gh = px + 60, py + 54, pw - 82, ph - 104
    xmin_c, xmax_c = 11.2, 18.2
    ymin_c, ymax_c = 7.5, 41.0

    def map_c(xv: float, yv: float):
        return (
            gx0 + (xv - xmin_c) / (xmax_c - xmin_c) * gw,
            gy0 + gh - (yv - ymin_c) / (ymax_c - ymin_c) * gh,
        )

    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [10, 15, 20, 25, 30, 35, 40]:
        _, yy = map_c(xmin_c, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_c = [
        ("m3_dense", "#b91c1c", f'm=3 Dense F4 (slope {p3b4_sum["ols_m3_dense_la"]["slope"]:.2f})', lambda r: r["m_bounds"][0]["dense_la_log2"]),
        ("m4_sparse", "#ea580c", f'm=4 Sparse F4 (slope {p3b4_sum["ols_m4_sparse_la"]["slope"]:.2f})', lambda r: r["m_bounds"][1]["sparse_la_log2"]),
        ("m3_sparse", "#7c3aed", f'm=3 Sparse F4 (slope {p3b4_sum["ols_m3_sparse_la"]["slope"]:.2f})', lambda r: r["m_bounds"][0]["sparse_la_log2"]),
        ("m3_cols", "#0284c7", f'm=3 Cols alone (slope {p3b4_sum["ols_m3_cols"]["slope"]:.2f})', lambda r: math.log2(r["m_bounds"][0]["cols"])),
        ("rho", "#059669", f'W=16 Pollard rho (slope {p3b4_sum["ols_rho_ops30"]["slope"]:.2f})', lambda r: math.log2(r["rho_mean_ops30"])),
    ]
    for _key, col, _lbl, fn in series_c:
        pts = []
        for b in [12, 13, 14, 15, 16, 17, 18]:
            rs = [r for r in p3b4_rec if r["bits"] == b]
            mx = statistics.mean(math.log2(r["order"]) for r in rs)
            my = statistics.mean(fn(r) for r in rs)
            xx, yy = map_c(mx, my)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="{col}"/>')
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')

    for i, (_key, col, lbl, _fn) in enumerate(series_c):
        lx = gx0 + (i % 2) * 222
        ly = gy0 + gh + 24 + (i // 2) * 11.5
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+12}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+16}" y="{ly}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})" class="lbl">Log2 ops30 / Matrix Bound</text>')

    # ========================================================================
    # Panel D (Bottom-Right): Lean-Certified secp256k1 Bit-Cost Wall
    # ========================================================================
    px, py, pw, ph = cards[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Lean 4 Certified secp256k1 (2^256) Bit-Cost Wall (225 Theorems, 0 Sorry)</text>')
    svg.append(f'<text x="{px+14}" y="{py+37}" class="note">Axioms: [propext, Quot.sound] only | m=3..5 columns alone &gt;= 2^173..2^211; sparse F4 &gt;= 2^346..2^422 [pcc:unverified]</text>')

    gx0, gy0, gw, gh = px + 142, py + 52, pw - 166, ph - 92
    max_bits = 560.0
    for xv in [0, 128, 256, 384, 512]:
        xx = gx0 + (xv / max_bits) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    # Vertical reference line at 128b Pollard rho
    x128 = gx0 + (128.0 / max_bits) * gw
    svg.append(f'<line x1="{x128:.1f}" y1="{gy0}" x2="{x128:.1f}" y2="{gy0+gh}" stroke="#059669" stroke-width="1.3" stroke-dasharray="4,2"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    secp_bars = [
        ("Pollard Rho (O(1) RAM)", 128, "baseline", "#059669"),
        ("m=3 Macaulay Cols", 173, "+45b", "#0284c7"),
        ("m=4 Macaulay Cols", 194, "+66b", "#0369a1"),
        ("m=5 Macaulay Cols", 211, "+83b", "#1d4ed8"),
        ("m=3 Sparse F4 (Cols^2)", 346, "+218b", "#7c3aed"),
        ("m=4 Sparse F4 (Cols^2)", 388, "+260b", "#ea580c"),
        ("m=5 Sparse F4 (Cols^2)", 422, "+294b", "#c2410c"),
        ("m=3 Dense F4 (Cols^3)", 519, "+391b", "#dc2626"),
    ]
    gap = gh / len(secp_bars)
    bh = 19.0
    for idx, (lbl, bits, delta, col) in enumerate(secp_bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = (bits / max_bits) * gw
        svg.append(f'<text x="{gx0-6}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(
            f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">2^{bits} ({delta})</text>'
        )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Certified Lower-Bound Log2 Complexity on secp256k1 (256-bit prime field)</text>')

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
