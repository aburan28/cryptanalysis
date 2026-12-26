#!/usr/bin/env python3
"""Render crisp publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 80C (EXP-PSLA-001)."""
import json
import math
import pathlib

STUDY = pathlib.Path(__file__).resolve().parent
ROOT = STUDY.parent.parent
DATA = json.loads((ROOT / "benchmarks" / "20261225-prime-sparse-la-sge-wiedemann-lanczos" / "results.json").read_text())


def build_svg() -> str:
    p1 = DATA["panel1_summary"]
    p2 = DATA["panel2_summary"]
    p3 = DATA["panel3_summary"]
    rungs = p3["rungs"]

    # Group Panel 1 mean mul_mod_n by dim
    by_dim = {}
    for rec in DATA["panel1_records"]:
        by_dim.setdefault(rec["dim"], []).append(rec)
    dims = sorted(by_dim)
    p1_means = {s: [] for s in ["dense_gauss", "sge_peel", "scalar_wiedemann", "block_wiedemann_4", "lanczos_mod_n"]}
    for d in dims:
        for s in p1_means:
            vals = [sv["mul_mod_n"] for rec in by_dim[d] for sv in rec["solvers"] if sv["solver"] == s]
            p1_means[s].append(sum(vals) / len(vals))

    W, H = 1040, 460
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<defs><style>',
        'text { font-family: DejaVu Sans, Arial, sans-serif; fill: #111827; }',
        '.title { font-size: 14.5px; font-weight: bold; }',
        '.sub { font-size: 10.5px; fill: #4b5563; }',
        '.axis { font-size: 9.5px; fill: #374151; }',
        '.lbl { font-size: 10.5px; font-weight: bold; }',
        '.grid { stroke: #e5e7eb; stroke-width: 1; }',
        '</style></defs>',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="18" y="24" class="title">Wave 80C (EXP-PSLA-001): Sparse LA over Z/NZ, F_p* vs E(F_p) Matrix Contrast, &amp; Zero-LA Harvest Floor [pcc:unverified]</text>',
        '<text x="18" y="40" class="sub">Left: Panel 1 Exact 5-Solver Scaling (d=64..512, 60/60 parity) | Middle: Panel 2 Structure Contrast | Right: Panel 3 Cold E(F_p) Zero-LA Harvest Floor (24 curves, 288/288 verified)</text>',
    ]

    # --- Panel A (Left): Panel 1 log2-log2 mul_mod_n vs d ---
    ax0, ay0, aw, ah = 54, 72, 290, 295
    lines.append(f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{ax0+aw/2:.1f}" y="{ay0-9}" text-anchor="middle" class="lbl">Panel 1: 5-Solver mul_mod_N vs d</text>')
    xmin, xmax = 5.7, 9.3
    ymin, ymax = 14.5, 26.5
    def sx1(v: float) -> float: return ax0 + (v - xmin) / (xmax - xmin) * aw
    def sy1(v: float) -> float: return ay0 + ah - (v - ymin) / (ymax - ymin) * ah
    for yv in [15, 18, 21, 24]:
        yy = sy1(yv)
        lines.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax0+aw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{ax0-5}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for d in dims:
        xx = sx1(math.log2(d))
        lines.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay0+ah}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ay0+ah+14}" text-anchor="middle" class="axis">{d}</text>')
    lines.append(f'<text x="{ax0+aw/2:.1f}" y="{ay0+ah+28}" text-anchor="middle" class="axis">Matrix dimension d (w=4)</text>')

    p1_series = [
        ("dense_gauss", "#dc2626", f"Dense Gauss (a={p1['ols_mul_mod_n']['dense_gauss']['slope']:.2f})"),
        ("block_wiedemann_4", "#9333ea", f"Block Wied b=4 (a={p1['ols_mul_mod_n']['block_wiedemann_4']['slope']:.2f}, 3.8x dep)"),
        ("scalar_wiedemann", "#d97706", f"Scalar Wied (a={p1['ols_mul_mod_n']['scalar_wiedemann']['slope']:.2f})"),
        ("lanczos_mod_n", "#059669", f"Lanczos (a={p1['ols_mul_mod_n']['lanczos_mod_n']['slope']:.2f}, 11.4x)"),
        ("sge_peel", "#0284c7", f"SGE+Sparse (a={p1['ols_mul_mod_n']['sge_peel']['slope']:.2f}, 18.4x)"),
    ]
    for key, col, _ in p1_series:
        pts = [(sx1(math.log2(d)), sy1(math.log2(v))) for d, v in zip(dims, p1_means[key])]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.1" fill="{col}"/>')
    for i, (_, col, lbl) in enumerate(p1_series):
        lx, ly = ax0 + 6, ay0 + 15 + i * 14
        lines.append(f'<rect x="{lx}" y="{ly-7}" width="8" height="8" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx+12}" y="{ly}" style="font-size:8.5px">{lbl}</text>')

    # --- Panel B (Middle): Structural Contrast Bars (CV, Top-Col %, 2-Core %) ---
    bx0, by0, bw, bh = 392, 72, 268, 295
    lines.append(f'<rect x="{bx0}" y="{by0}" width="{bw}" height="{bh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{bx0+bw/2:.1f}" y="{by0-9}" text-anchor="middle" class="lbl">Panel 2: Matrix Structure Contrast</text>')
    for pct in [0, 25, 50, 75, 100]:
        y = by0 + bh - bh * pct / 100.0
        lines.append(f'<line x1="{bx0}" y1="{y:.1f}" x2="{bx0+bw}" y2="{y:.1f}" class="grid"/>')
        lines.append(f'<text x="{bx0-5}" y="{y+3:.1f}" text-anchor="end" class="axis">{pct}%</text>')
    groups = [
        ("F_p* L[1/2]", [p2["fp_star_mean_top_col_frac"] * 100, min(100.0, p2["fp_star_mean_col_deg_cv"] * 50), p2["fp_star_mean_two_core_frac"] * 100], "SGE 7.6x"),
        ("E(F_p) m=2", [p2["ec_m2_mean_top_col_frac"] * 100, min(100.0, p2["ec_m2_mean_col_deg_cv"] * 50), p2["ec_m2_mean_two_core_frac"] * 100], "core 0 rows"),
        ("E(F_p) m=3", [p2["ec_m3_mean_top_col_frac"] * 100, min(100.0, p2["ec_m3_mean_col_deg_cv"] * 50), p2["ec_m3_mean_two_core_frac"] * 100], "2-core 74%"),
    ]
    bcols = [("#2563eb", "Top col %"), ("#f59e0b", "CV x 50%"), ("#dc2626", "2-Core %")]
    gw = bw / 3.0
    bar_w = 21.0
    for gi, (gname, vals, note) in enumerate(groups):
        cx = bx0 + gi * gw + gw * 0.5
        sx = cx - 1.5 * bar_w - 3.0
        for bi, (val, (col, _)) in enumerate(zip(vals, bcols)):
            x = sx + bi * (bar_w + 3.0)
            h_bar = bh * val / 100.0
            y = by0 + bh - h_bar
            lines.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_w:.1f}" height="{h_bar:.1f}" fill="{col}" rx="2"/>')
            lines.append(f'<text x="{x+bar_w/2:.1f}" y="{y-3:.1f}" text-anchor="middle" style="font-size:8px">{val:.0f}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{by0+bh+14}" text-anchor="middle" class="axis">{gname}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{by0+bh+27}" text-anchor="middle" style="font-size:8.5px;fill:#4b5563">{note}</text>')
    for i, (col, lbl) in enumerate(bcols):
        lx = bx0 + 8 + i * 86
        ly = by0 + bh + 44
        lines.append(f'<rect x="{lx}" y="{ly-7}" width="8" height="8" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx+12}" y="{ly}" style="font-size:8.5px">{lbl}</text>')

    # --- Panel C (Right): Panel 3 Cold E(F_p) Zero-LA Harvest Floor (12b..18b) ---
    cx0, cy0, cw, ch = 716, 72, 304, 295
    lines.append(f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{cx0+cw/2:.1f}" y="{cy0-9}" text-anchor="middle" class="lbl">Panel 3: E(F_p) Zero-LA Harvest Floor</text>')
    xmin3, xmax3 = 11.5, 18.5
    ymin3, ymax3 = 5.5, 18.0
    def sx3(v: float) -> float: return cx0 + (v - xmin3) / (xmax3 - xmin3) * cw
    def sy3(v: float) -> float: return cy0 + ch - (v - ymin3) / (ymax3 - ymin3) * ch
    for yv in [6, 9, 12, 15, 18]:
        yy = sy3(yv)
        lines.append(f'<line x1="{cx0}" y1="{yy:.1f}" x2="{cx0+cw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{cx0-5}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for r in rungs:
        xx = sx3(r["bits"])
        lines.append(f'<line x1="{xx:.1f}" y1="{cy0}" x2="{xx:.1f}" y2="{cy0+ch}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{cy0+ch+14}" text-anchor="middle" class="axis">{r["bits"]}b</text>')
    lines.append(f'<text x="{cx0+cw/2:.1f}" y="{cy0+ch+28}" text-anchor="middle" class="axis">Prime field size log2(p) (24 curves)</text>')

    ols3 = p3["ols_ops"]
    p3_series = [
        ("median_m2_harvest_ops", "#dc2626", f"m=2 Harvest (LA=0, a={ols3['ec_ic_m2_harvest_zero_la']['slope']:.2f}, 121x)", ""),
        ("median_m3_harvest_ops", "#d97706", f"m=3 Harvest (LA=0, a={ols3['ec_ic_m3_harvest_zero_la']['slope']:.2f}, 14.1x)", ""),
        ("median_m2_oracle_floor_ops", "#7c3aed", f"m=2 Free-S3 Oracle (LA=0, a={ols3['ec_ic_m2_oracle_zero_la']['slope']:.2f})", ' stroke-dasharray="5,3"'),
        ("median_rho_ops", "#059669", f"Pollard Rho W=16 (a={ols3['pollard_rho_w16']['slope']:.2f}, 608B)", ""),
        ("median_rho_aa_ops", "#6b7280", f"Rho A/A (a={ols3['pollard_rho_w16_aa']['slope']:.2f})", ' stroke-dasharray="3,3"'),
    ]
    for key, col, _, dash in p3_series:
        pts = [(sx3(r["bits"]), sy3(math.log2(r[key]))) for r in rungs]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"{dash}/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.1" fill="{col}"/>')
    for i, (_, col, lbl, _) in enumerate(p3_series):
        lx, ly = cx0 + 6, cy0 + 15 + i * 14
        lines.append(f'<rect x="{lx}" y="{ly-7}" width="8" height="8" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx+12}" y="{ly}" style="font-size:8.2px">{lbl}</text>')

    # Footer
    lines.append(
        '<text x="18" y="446" class="sub">Zero-dep Rust (#![forbid(unsafe_code)], 13.83s commit_dirty=false) + 127 zero-sorry Lean 4 v4.34.1 theorems | Verdict: CLOSED_OBSTRUCTED_HARVEST_FLOOR [pcc:unverified]</text>'
    )
    lines.append('</svg>')
    return "\n".join(lines) + "\n"


def pdf_escape(s: str) -> str:
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def build_minimal_pdf() -> bytes:
    """Emit a crisp, compact single-page PDF (< 12 KiB) summarizing all verified Wave 80C results."""
    p1 = DATA["panel1_summary"]
    p2 = DATA["panel2_summary"]
    p3 = DATA["panel3_summary"]
    r18 = p3["rungs"][-1]

    rows = [
        ("Wave 80C (EXP-PSLA-001): Index-Calculus Sparse LA & Zero-LA Harvest Floor [pcc:unverified]", True),
        ("Study: PRIME-SPARSE-LA-SGE-WIEDEMANN-LANCZOS-FLOOR-20261225 | Verdict: CLOSED_OBSTRUCTED_HARVEST_FLOOR", False),
        ("Benchrec: 20261226T0832Z-prime-sparse-la-sge-wiedemann-lanczos | wall=13.832s | commit_dirty=false | 127 Lean4 thms (0 sorry)", False),
        ("", False),
        ("1. Panel 1 - Exact 5-Solver Z/NZ Linear Algebra Suite (d in {64,128,256,512}, w=4, 60/60 verified, 12/12 5-way parity) [pcc:unverified]", True),
        (f"   Dense Gauss O(d^3): OLS slope={p1['ols_mul_mod_n']['dense_gauss']['slope']:.4f} (R^2=1.0000); d=512: 44.75M muls, 56.4ms, 2.11 MiB", False),
        (f"   SGE + Sparse Core:  OLS slope={p1['ols_mul_mod_n']['sge_peel']['slope']:.4f}; d=512: 2.43M muls (18.4x win), 8.8ms, 21.8 KiB", False),
        (f"   Scalar Wiedemann:   OLS slope={p1['ols_mul_mod_n']['scalar_wiedemann']['slope']:.4f}; d=512: 3.93M muls ({p1['d512_scalar_wiedemann_vs_dense_mul_speedup']:.2f}x win), depth=1024, 1534 mv", False),
        (f"   Block Wied (b=4):   OLS slope={p1['ols_mul_mod_n']['block_wiedemann_4']['slope']:.4f}; d=512: 7.12M muls ({p1['d512_block_wiedemann_vs_dense_mul_speedup']:.2f}x win), depth=268 ({p1['d512_block_vs_scalar_krylov_depth_reduction']:.2f}x shallower)", False),
        (f"   Lanczos mod N:      OLS slope={p1['ols_mul_mod_n']['lanczos_mod_n']['slope']:.4f}; d=512: 3.93M muls ({p1['d512_lanczos_vs_dense_mul_speedup']:.2f}x win), 512 mv ({p1['d512_lanczos_vs_scalar_matvec_reduction']:.2f}x fewer), 28.7 KiB RAM", False),
        ("", False),
        ("2. Panel 2 - Structural Matrix Contrast: F_p^* Power-Law vs Cold E(F_p) Uniform Weight-2 / Weight-3 [pcc:unverified]", True),
        (f"   F_p^* L[1/2] (20..28b, 10 safe primes, 50/50 DLP verified): top_col={p2['fp_star_mean_top_col_frac']*100:.1f}%, CV={p2['fp_star_mean_col_deg_cv']:.3f}, SGE dim={p2['fp_star_mean_sge_dim_compression']:.2f}x (min {p2['fp_star_min_sge_dim_compression']:.2f}x), LA ops={p2['fp_star_mean_sge_mul_reduction']:.1f}x", False),
        (f"   E(F_p) m=2 (w=2, 24 curves): top_col={p2['ec_m2_mean_top_col_frac']*100:.2f}%, CV={p2['ec_m2_mean_col_deg_cv']:.3f} (uniform), SGE core_rows={p2['ec_m2_max_sge_core_rows']} (O(|B|) forest+cycle, {p3['rung_18b_m2_sge_vs_dense_la_speedup']:.0f}x LA cut)", False),
        (f"   E(F_p) m=3 (w=3, 24 curves): top_col={p2['ec_m3_mean_top_col_frac']*100:.2f}%, CV={p2['ec_m3_mean_col_deg_cv']:.3f} (uniform), 2-core={p2['ec_m3_mean_two_core_frac']*100:.1f}% (3-XORSAT c_3=0.818 stall, {p3['rung_18b_m3_sge_vs_dense_la_speedup']:.1f}x SGE LA cut)", False),
        ("", False),
        ("3. Panel 3 - Cold Prime-Field E(F_p) Zero-LA Harvest Floor (24 curves 12b..18b, 288/288 verified [k_rec]G==Q) [pcc:unverified]", True),
        (f"   Pollard Rho W=16 (<-1>): OLS={p3['ols_ops']['pollard_rho_w16']['slope']:.4f} (A/A {p3['ols_ops']['pollard_rho_w16_aa']['slope']:.4f}), 608 B O(1) RAM, 18b med={r18['median_rho_ops']:.1f} ops", False),
        (f"   EC-IC m=2 (LA=0!):       OLS={p3['ols_ops']['ec_ic_m2_harvest_zero_la']['slope']:.4f} (R^2=0.9974), loses 24/24 curves, 18b med={r18['median_m2_harvest_ops']:.1f} ({r18['m2_zero_la_vs_rho']:.1f}x rho)", False),
        (f"   EC-IC m=3 (LA=0!):       OLS={p3['ols_ops']['ec_ic_m3_harvest_zero_la']['slope']:.4f} (R^2=0.9990), loses 24/24 curves, 18b med={r18['median_m3_harvest_ops']:.1f} ({r18['m3_zero_la_vs_rho']:.1f}x rho)", False),
        (f"   EC-IC m=2 Free-S3+LA=0:  OLS={p3['ols_ops']['ec_ic_m2_oracle_zero_la']['slope']:.4f} (R^2=0.9998), loses 4/4 rung medians (2.29x/2.42x/2.60x/{r18['m2_oracle_vs_rho']:.2f}x rho)", False),
        ("", False),
        ("4. Panel 4 - Zero-Dep Core Lean 4 v4.34.1 Formalization (127 constructive 0-sorry theorems, 3.14s build) [pcc:unverified]", True),
        ("   Proved: Wiedemann/Krylov soundness + zero-root deflation; Block Wiedemann b=4 depth (2d+3)/4; Lanczos 3-term M-orthogonality;", False),
        ("   SGE row/leaf/doubleton kernel preservation; Integer AM-GM (B^2+2p)^2>=8pB^2 (C^2>=8p > 1.253^2*p); m=3 4C^3>=27p^2;", False),
        ("   Universal a-table MITM Zero-LA floor: C^(2a-1) >= p^a (strict super-sqrt gap 2a > 2a-1 for ALL a>=1). transfers_to_prime_field_fp=false.", False),
    ]

    stream_lines = ["BT", "/F1 9 Tf", "36 756 Td", "13 TL"]
    for text, bold in rows:
        font = "/F2 9.5 Tf" if bold else "/F1 8.5 Tf"
        stream_lines.append(font)
        stream_lines.append(f"({pdf_escape(text)}) Tj T*")
    stream_lines.append("ET")
    stream = "\n".join(stream_lines).encode("latin-1", errors="replace")

    objs = [
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n",
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n",
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >> endobj\n",
        b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n",
        b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >> endobj\n",
        f"6 0 obj << /Length {len(stream)} >> stream\n".encode("ascii") + stream + b"\nendstream endobj\n",
    ]

    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer << /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    return bytes(out)


def main() -> None:
    svg_path = STUDY / "REPORT.svg"
    pdf_path = STUDY / "REPORT.pdf"
    svg_path.write_text(build_svg())
    pdf_path.write_bytes(build_minimal_pdf())
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
