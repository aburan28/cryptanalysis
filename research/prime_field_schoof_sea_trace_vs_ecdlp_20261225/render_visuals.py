#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-schoof-sea-trace-vs-ecdlp/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-schoof-sea-trace-vs-ecdlp" / "results.json").read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p3_cells = data["panel3_leakage_cells"]
    p4_rows = data["panel4b_rows"]
    p4_sum = data["panel4b_summary"]

    W, H = 1220, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "text { font-family: 'DejaVu Sans', Arial, sans-serif; fill: #182230; }",
        ".title { font-size: 17px; font-weight: 700; }",
        ".sub { font-size: 11px; fill: #4a5568; }",
        ".ptitle { font-size: 13px; font-weight: 700; fill: #102a43; }",
        ".lbl { font-size: 10.5px; fill: #334e68; }",
        ".tick { font-size: 9.5px; fill: #486581; }",
        ".note { font-size: 9.5px; fill: #1f2933; }",
        ".axis { stroke: #334e68; stroke-width: 1.2; }",
        ".grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }",
        ".box { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.1; rx: 6; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        f'<text x="24" y="30" class="title">Wave 83C: Schoof / SEA Frobenius Trace (t mod ell) vs Prime-Order E(F_p) k mod ell Wall</text>',
        f'<text x="24" y="48" class="sub">PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225 (EXP-PSEA-001) | Zero-dep Rust + 192-theorem Core Lean 4 (0 sorry) | [pcc:unverified]</text>',
    ]

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Point-Counting Scaling (12..30b)
    # ------------------------------------------------------------------
    px, py, pw, ph = 24, 64, 576, 355
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Point Counting (12..30b): Schoof O~(log^4 p) vs O(p^(1/2)) Scan &amp; BSGS</text>'
    )

    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    b_min, b_max = 11.5, 30.5
    y_min, y_max = 11.0, 23.5

    def ax_x(b: float) -> float:
        return gx0 + (b - b_min) / (b_max - b_min) * gw

    def ax_y(v: float) -> float:
        return gy0 + gh - (v - y_min) / (y_max - y_min) * gh

    for yt in [12, 14, 16, 18, 20, 22]:
        yy = ax_y(yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yt}</text>')
    for bt in [12, 16, 20, 24, 28, 30]:
        xx = ax_x(bt)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bt}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group Panel 1 rows by bits
    p1_by_b = {}
    for r in p1_rows:
        p1_by_b.setdefault(r["bits"], []).append(r)
    bits_sorted = sorted(p1_by_b)

    series_a = [
        ("schoof_ops30", "#0b6e4f", f"Schoof psi_ell CRT (slope {p1_sum['ols_schoof_ops30_12_30']['slope']:.3f})"),
        ("hasse_scan_ops30", "#c53030", f"Hasse Scan O(p^1/2) (slope {p1_sum['ols_hasse_scan_ops30_12_30']['slope']:.3f})"),
        ("full_bsgs_ops30", "#dd6b20", f"Full BSGS O(p^1/2) (slope {p1_sum['ols_full_bsgs_ops30_12_30']['slope']:.3f})"),
        ("hasse_bsgs_ops30", "#3182ce", f"Hasse BSGS O(p^1/4) (slope {p1_sum['ols_hasse_bsgs_ops30_12_30']['slope']:.3f})"),
    ]
    for key, col, _ in series_a:
        pts = []
        for b in bits_sorted:
            mv = statistics.mean(r[key] for r in p1_by_b[b])
            xx, yy = ax_x(b), ax_y(math.log2(max(1.0, mv)))
            pts.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1" points="{" ".join(pts)}"/>')
        for b in bits_sorted:
            mv = statistics.mean(r[key] for r in p1_by_b[b])
            xx, yy = ax_x(b), ax_y(math.log2(max(1.0, mv)))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="{col}"/>')

    # Legend inside Panel A (bottom-right)
    lx, ly = gx0 + gw - 228, gy0 + gh - 74
    svg.append(f'<rect x="{lx}" y="{ly}" width="222" height="68" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, lbl) in enumerate(series_a):
        yy = ly + 14 + idx * 15
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="tick">{esc(lbl)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Prime bit-length | 36/36 exact; SEA Elkies kernel speedup {p1_sum["mean_sea_elkies_ops30_speedup"]:.1f}x; xover ~{p1_sum["extrapolated_xover_bits_vs_hasse_scan"]:.0f}b</text>'
    )

    # ------------------------------------------------------------------
    # Panel B (Top-Right): ECDLP Arms (Composite PH vs Cold Prime-Order)
    # ------------------------------------------------------------------
    px, py, pw, ph = 618, 64, 578, 355
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Live ECDLP: Composite PH (ell|#E) vs Cold Prime-Order Rho Arms</text>'
    )

    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    b2_min, b2_max = 11.5, 20.5
    y2_min, y2_max = 10.0, 17.5

    def bx_x(b: float) -> float:
        return gx0 + (b - b2_min) / (b2_max - b2_min) * gw

    def bx_y(v: float) -> float:
        return gy0 + gh - (v - y2_min) / (y2_max - y2_min) * gh

    for yt in [11, 12, 13, 14, 15, 16, 17]:
        yy = bx_y(yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yt}</text>')
    for bt in [12, 14, 16, 18, 20]:
        xx = bx_x(bt)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bt}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p2_by_b = {}
    for r in p2_rows:
        p2_by_b.setdefault(r["bits"], []).append(r)
    p4_by_b = {}
    for r in p4_rows:
        p4_by_b.setdefault(r["bits"], []).append(r)

    def draw_series(grouped, key, col, dash=""):
        bs = sorted(grouped)
        pts = []
        for b in bs:
            mv = statistics.mean(r[key] for r in grouped[b])
            pts.append(f"{bx_x(b):.1f},{bx_y(math.log2(max(1.0, mv))):.1f}")
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1"{da} points="{" ".join(pts)}"/>')
        for b in bs:
            mv = statistics.mean(r[key] for r in grouped[b])
            svg.append(f'<circle cx="{bx_x(b):.1f}" cy="{bx_y(math.log2(max(1.0, mv))):.1f}" r="3.0" fill="{col}"/>')

    draw_series(p2_by_b, "ph_ops30", "#0b6e4f")
    draw_series(p2_by_b, "rho_ops30", "#718096", "4,3")
    draw_series(p4_by_b, "rho_ops30", "#2b6cb0")
    draw_series(p4_by_b, "elkies_rho_ops30", "#805ad5")
    draw_series(p4_by_b, "divpoly_rho_ops30", "#c53030")

    leg_b = [
        ("#0b6e4f", f"Composite PH (slope {p2_sum['ols_ph_ops30']['slope']:.3f}, {p2_sum['speedup_20b_mean']:.1f}x at 20b)"),
        ("#2b6cb0", f"Cold W=16 <-1>-rho (slope {p4_sum['ols_rho_ops30']['slope']:.3f})"),
        ("#805ad5", f"Elkies pushforward rho ({p4_sum['mean_elkies_ops30_ratio']:.2f}x total, walk {p4_sum['ols_elkies_walk_ops30']['slope']:.3f})"),
        ("#c53030", f"Divpoly-guided rho ({p4_sum['mean_divpoly_fmul_ratio']:.2f}x fmul, slope {p4_sum['ols_divpoly_rho_ops30']['slope']:.3f})"),
        ("#718096", f"Composite matched rho (slope {p2_sum['ols_rho_ops30']['slope']:.3f})"),
    ]
    lx, ly = gx0 + 8, gy0 + 4
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="82" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (col, lbl) in enumerate(leg_b):
        yy = ly + 14 + idx * 15
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+22}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+28}" y="{yy}" class="tick">{esc(lbl)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Group order bit-length | 336/336 cold + 48/48 composite solves verified [k_rec]G==Q</text>'
    )

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Zero-Leakage ROC AUC vs Composite Control
    # ------------------------------------------------------------------
    px, py, pw, ph = 24, 437, 576, 360
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Prime-Order Leakage Audit (28,000 Targets): ROC AUC vs Composite Control</text>'
    )

    gx0, gy0, gw, gh = px + 115, py + 44, pw - 145, ph - 96
    # Show all 12 cold cells + 1 composite control bar on x in [0.45, 1.02]
    ax_lo, ax_hi = 0.45, 1.03

    def cx(v: float) -> float:
        return gx0 + (v - ax_lo) / (ax_hi - ax_lo) * gw

    # Null band [0.493, 0.507]
    svg.append(
        f'<rect x="{cx(0.493):.1f}" y="{gy0}" width="{cx(0.507)-cx(0.493):.1f}" height="{gh}" fill="#fed7d7" fill-opacity="0.65"/>'
    )
    svg.append(f'<line x1="{cx(0.5):.1f}" y1="{gy0}" x2="{cx(0.5):.1f}" y2="{gy0+gh}" stroke="#c53030" stroke-width="1.2" stroke-dasharray="3,2"/>')
    for xt in [0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        xx = cx(xt)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    items_c = [("Composite cofactor", 1.0, "#0b6e4f", "MI_norm=1.000")]
    for c in p3_cells:
        lbl = f"ell={c['ell']} {c['observable']}"
        items_c.append((lbl, c["auc"], "#2b6cb0", f"AUC={c['auc']:.4f}, MI_bc={c['mi_bc_bits']:.5f}"))

    row_h = gh / len(items_c)
    for idx, (lbl, auc, col, txt) in enumerate(items_c):
        yy = gy0 + idx * row_h + row_h * 0.5
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{esc(lbl)}</text>')
        if idx == 0:
            x0, x1 = cx(0.50), cx(auc)
            svg.append(f'<rect x="{x0:.1f}" y="{yy-6:.1f}" width="{x1-x0:.1f}" height="12" fill="{col}" rx="2"/>')
            svg.append(f'<text x="{x1-4:.1f}" y="{yy+3:.1f}" text-anchor="end" style="font-size:9px;fill:#fff;font-weight:700">1.0000 (MI_norm=1.000)</text>')
        else:
            xp = cx(auc)
            svg.append(f'<circle cx="{xp:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}"/>')
            svg.append(f'<text x="{cx(0.54):.1f}" y="{yy+3:.1f}" class="tick">{esc(txt)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Cold AUC in [{p3_sum["leakage_min_auc"]:.4f}, {p3_sum["leakage_max_auc"]:.4f}] (band [0.493,0.507]); max MI_bc={p3_sum["leakage_max_mi_bc_bits"]:.6f} bits</text>'
    )

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Algebraic Wall & Formal Verification Summary
    # ------------------------------------------------------------------
    px, py, pw, ph = 618, 437, 578, 360
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Structural Separation: Why Schoof Works While Prime-Order k mod ell Fails</text>'
    )

    cards = [
        (
            "Positive Control A — Schoof / SEA Point Counting",
            "#e6fffa",
            "#0b6e4f",
            [
                f"• 28/28 (12..22b) &amp; 36/36 (12..30b) exact #E_schoof == #E_exact (0 errors)",
                f"• OLS ops30 slope 0.2870 [0.246, 0.328] &lt;&lt; 0.50 vs Hasse Scan 0.5174",
                f"• 20/20 Elkies + 49/49 Atkin 100% CZ verified; SEA h_ell speedup 82.2x",
                f"• Trace t lives in bounded [-2 sqrt(p), 2 sqrt(p)]: CRT prod ell &gt; 4 sqrt(p) unique",
            ],
        ),
        (
            "Positive Control B — Composite ell | #E Pohlig-Hellman",
            "#ebf8ff",
            "#2b6cb0",
            [
                f"• 24/24 composite 13-smooth curves (12..20b): 69,000/69,000 exact k mod ell",
                f"• Cofactor projection [#E/ell]Q gives MI_norm = 1.0000, AUC = 1.0000",
                f"• Live PH OLS slope 0.1299 &lt;&lt; 0.5505 rho (10.5x mean at 20b, up to 17.7x)",
            ],
        ),
        (
            "Cold Prime-Order Wall &amp; 192-Theorem Lean 4 Proof",
            "#fff5f5",
            "#c53030",
            [
                f"• 168/168 pairs E(F_p)[ell]={{O}} (0 roots on E; 75 F_p-roots on twist E^d)",
                f"• 63 Elkies pairs (119 Velu isogenies): 2,380/2,380 exact #E'==#E &amp; phi([k]G)==[k]phi(G)",
                f"• 0/28 ell=3 Elkies (Lean theorem: ell=3 Elkies =&gt; 3 | #E, impossible for prime N&gt;3)",
                f"• Lean 4 v4.34.1: 192 theorems, 0 sorry, [propext, Quot.sound] only (3.03s build)",
            ],
        ),
    ]

    cy = py + 38
    for title, bg, border, lines in cards:
        ch = 24 + len(lines) * 18 + 8
        svg.append(f'<rect x="{px+16}" y="{cy}" width="{pw-32}" height="{ch}" fill="{bg}" stroke="{border}" stroke-width="1.2" rx="5"/>')
        svg.append(f'<text x="{px+26}" y="{cy+18}" style="font-size:11px;font-weight:700;fill:{border}">{title}</text>')
        for i, ln in enumerate(lines):
            svg.append(f'<text x="{px+28}" y="{cy+36+i*18}" class="note">{ln}</text>')
        cy += ch + 10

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
