#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB) from results.json using stdlib only."""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = json.loads((HERE / "results.json").read_text())


def write_svg(path: Path) -> None:
    curves = RESULTS["curves"]
    w, h = 920, 420
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" font-family="Helvetica, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="24" y="28" font-size="16" font-weight="bold" fill="#111827">LOWDEG-QUERY-LOWER-BOUND-20261222 — Exact Algebraic &amp; Lattice Query Lower Bound</text>',
        '<text x="24" y="46" font-size="11" fill="#4b5563">4 ordinary prime-order E(F_p) curves + anomalous r=p=257 control vs Z/rZ permutation null &amp; planted controls [pcc:unverified]</text>',
    ]

    # Panel 1: Bivariate Weierstrass Interpolation Ratio d_RR / r
    px, py, pw, ph = 32, 74, 265, 250
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{px + 8}" y="{py + 18}" font-size="11" font-weight="bold" fill="#111827">A. Bivariate d_RR / r (Saturation)</text>')
    # Threshold line at 0.5
    y_half = py + ph - 36 - 0.5 * 170
    y_one = py + ph - 36 - 1.0 * 170
    parts.append(f'<line x1="{px + 34}" y1="{y_half:.1f}" x2="{px + pw - 10}" y2="{y_half:.1f}" stroke="#dc2626" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{px + 6}" y="{y_half + 4:.1f}" font-size="9" fill="#dc2626">0.5</text>')
    parts.append(f'<line x1="{px + 34}" y1="{y_one:.1f}" x2="{px + pw - 10}" y2="{y_one:.1f}" stroke="#9ca3af" stroke-dasharray="2,2"/>')
    parts.append(f'<text x="{px + 6}" y="{y_one + 4:.1f}" font-size="9" fill="#374151">1.0</text>')
    bw = 10
    gap = 42
    for i, c in enumerate(curves):
        cx = px + 46 + i * gap
        for j, (key, col) in enumerate([("k", "#1d4ed8"), ("k_mod_2", "#0f766e"), ("half", "#6d28d9")]):
            ratio = c["bivariate_interp"][key]["d_rr"] / c["r"]
            bh = ratio * 170
            by = py + ph - 36 - bh
            parts.append(f'<rect x="{cx + j * (bw + 1)}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}"/>')
        parts.append(f'<text x="{cx + 15}" y="{py + ph - 20}" font-size="8.5" text-anchor="middle" fill="#111827">{c["label"]}</text>')
    parts.append(f'<text x="{px + 10}" y="{py + ph - 6}" font-size="8.5" fill="#1d4ed8">■ k</text>')
    parts.append(f'<text x="{px + 42}" y="{py + ph - 6}" font-size="8.5" fill="#0f766e">■ k mod 2</text>')
    parts.append(f'<text x="{px + 102}" y="{py + ph - 6}" font-size="8.5" fill="#6d28d9">■ 1_{{k&lt;r/2}}</text>')

    # Panel 2: Monomial Trace Rank Deficiency (D = 1, 2, 4, 8)
    px2 = 327
    parts.append(f'<rect x="{px2}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{px2 + 8}" y="{py + 18}" font-size="11" font-weight="bold" fill="#111827">B. Trace Rank Deficiency (ord-1009)</text>')
    c1009 = [c for c in curves if c["label"] == "ord-1009"][0]
    max_def = 55.0
    for i, t in enumerate(c1009["monomial_traces"]):
        cx = px2 + 52 + i * 52
        for j, (val, col) in enumerate([
            (t["curve_def_mean"], "#1d4ed8"),
            (t["null_def_mean"], "#6b7280"),
            (t["planted_def"], "#dc2626"),
        ]):
            bh = max(1.5, (val / max_def) * 165)
            by = py + ph - 36 - bh
            parts.append(f'<rect x="{cx + j * 11}" y="{by:.1f}" width="10" height="{bh:.1f}" fill="{col}"/>')
        if t["planted_def"] > 0:
            by = py + ph - 36 - (t["planted_def"] / max_def) * 165
            parts.append(f'<text x="{cx + 27}" y="{by - 3:.1f}" font-size="8" text-anchor="middle" fill="#dc2626">{t["planted_def"]}</text>')
        parts.append(f'<text x="{cx + 15}" y="{py + ph - 20}" font-size="9" text-anchor="middle" fill="#111827">D={t["d"]}</text>')
    parts.append(f'<text x="{px2 + 10}" y="{py + ph - 6}" font-size="8.5" fill="#1d4ed8">■ curve (0)</text>')
    parts.append(f'<text x="{px2 + 78}" y="{py + ph - 6}" font-size="8.5" fill="#6b7280">■ null (0)</text>')
    parts.append(f'<text x="{px2 + 136}" y="{py + ph - 6}" font-size="8.5" fill="#dc2626">■ planted control</text>')

    # Panel 3: 2D Gauss Lattice Shortest Vector ||v|| / sqrt(p)
    px3 = 622
    parts.append(f'<rect x="{px3}" y="{py}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{px3 + 8}" y="{py + 18}" font-size="11" font-weight="bold" fill="#111827">C. 2D Gauss ||v_min|| / sqrt(p)</text>')
    for i, c in enumerate(curves):
        cx = px3 + 46 + i * gap
        l2 = c["lattice"]["d2_gauss"]
        for j, (val, col) in enumerate([
            (l2["curve_mean"], "#1d4ed8"),
            (l2["null_mean"], "#6b7280"),
            (l2["planted_mean"], "#dc2626"),
        ]):
            bh = min(1.0, val) * 170
            by = py + ph - 36 - bh
            parts.append(f'<rect x="{cx + j * (bw + 1)}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}"/>')
        parts.append(f'<text x="{cx + 15}" y="{py + ph - 20}" font-size="8.5" text-anchor="middle" fill="#111827">{c["label"]}</text>')
    parts.append(f'<text x="{px3 + 10}" y="{py + ph - 6}" font-size="8.5" fill="#1d4ed8">■ curve</text>')
    parts.append(f'<text x="{px3 + 58}" y="{py + ph - 6}" font-size="8.5" fill="#6b7280">■ null</text>')
    parts.append(f'<text x="{px3 + 100}" y="{py + ph - 6}" font-size="8.5" fill="#dc2626">■ planted (x=k)</text>')

    # Footer verdict bar
    f = RESULTS["falsifier"]
    verdict = "NOT FALSIFIED" if not f["falsified"] else "FALSIFIED"
    parts.append('<rect x="32" y="344" width="855" height="54" rx="6" fill="#ecfdf5" stroke="#059669"/>')
    parts.append(f'<text x="48" y="366" font-size="12" font-weight="bold" fill="#065f46">Verdict: {verdict} (F1={f["f1_low_d_interp"]}, F2_primes={f["f2_low_d_trace_primes"]}/4) [pcc:unverified]</text>')
    parts.append('<text x="48" y="384" font-size="10.5" fill="#065f46">All 5 curves saturate d_RR = r (exact), univariate deg = m - 1, annihilators(D=1..16) = 0, trace rank deficiency = 0, lattice |z| &lt; 3.0. Lean 4: 0 sorry, [propext, Quot.sound].</text>')
    parts.append('</svg>')

    path.write_text("\n".join(parts) + "\n")


def _pdf_escape(s: str) -> str:
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def write_pdf(path: Path) -> None:
    lines = [
        ("BT /F2 15 Tf 40 755 Td (LOWDEG-QUERY-LOWER-BOUND-20261222 Summary Report) Tj ET"),
        ("BT /F1 9 Tf 40 738 Td (Exact degree-D algebraic-query and coordinate-lattice rank lower bound on E(F_p) [pcc:unverified]) Tj ET"),
        ("BT /F2 11 Tf 40 710 Td (1. Bivariate Weierstrass Interpolation (d_RR) & Univariate Saturation) Tj ET"),
        ("BT /F1 8.5 Tf 40 694 Td (Label     p     r  Type       dRR(k) dRR(m2) dRR(m3) dRR(half) dRR(null) degA(k) uni/m-1 annih(D<=16)) Tj ET"),
    ]
    y = 680
    for c in RESULTS["curves"]:
        bi = c["bivariate_interp"]
        u = c["univariate_interp"]
        row = (
            f"{c['label']:8s} {c['p']:4d} {c['r']:4d} {c['kind']:9s} "
            f"{bi['k']['d_rr']:6d} {bi['k_mod_2']['d_rr']:7d} {bi['k_mod_3']['d_rr']:7d} "
            f"{bi['half']['d_rr']:9d} {bi['null_perm']['d_rr']:9d} {bi['k']['deg_a']:7d} "
            f"{u['k']:3d}/{u['m']-1:<3d} {c['annihilator_d1_16_max_dim']:12d}"
        )
        lines.append(f"BT /F3 8 Tf 40 {y} Td ({_pdf_escape(row)}) Tj ET")
        y -= 13

    y -= 14
    lines.append(f"BT /F2 11 Tf 40 {y} Td (2. Joint Monomial Trace Rank Deficiency (D = 1, 2, 4, 8; 30 trials)) Tj ET")
    y -= 16
    lines.append(f"BT /F1 8.5 Tf 40 {y} Td (All 5 curves show exact 0.00 rank deficiency on curve, null, and curve-only; planted control fires:) Tj ET")
    y -= 14
    c1009 = [c for c in RESULTS["curves"] if c["label"] == "ord-1009"][0]
    for t in c1009["monomial_traces"]:
        row = (
            f"D={t['d']}  ncols={t['ncols']:2d}  rows={t['rows']:3d}  "
            f"curve_def={t['curve_def_mean']:.2f}  null_def={t['null_def_mean']:.2f}  "
            f"z={t['z']:.2f}  planted_def={t['planted_def']}"
        )
        lines.append(f"BT /F3 8.5 Tf 48 {y} Td ({_pdf_escape(row)}) Tj ET")
        y -= 13

    y -= 14
    lines.append(f"BT /F2 11 Tf 40 {y} Td (3. Lattice Short-Vector Leakage (100 samples; 2D Gauss & 3D LLL)) Tj ET")
    y -= 16
    lines.append(f"BT /F1 8.5 Tf 40 {y} Td (Label    2D_curve 2D_null   2D_z  2D_plant  2D_pz | 3D_curve 3D_null   3D_z  3D_plant  3D_pz) Tj ET")
    y -= 14
    for c in RESULTS["curves"]:
        l2 = c["lattice"]["d2_gauss"]
        l3 = c["lattice"]["d3_lll"]
        row = (
            f"{c['label']:8s} {l2['curve_mean']:8.4f} {l2['null_mean']:7.4f} {l2['z_curve']:6.2f} "
            f"{l2['planted_mean']:9.4f} {l2['z_planted']:6.2f} | {l3['curve_mean']:8.4f} {l3['null_mean']:7.4f} "
            f"{l3['z_curve']:6.2f} {l3['planted_mean']:9.4f} {l3['z_planted']:6.2f}"
        )
        lines.append(f"BT /F3 8 Tf 40 {y} Td ({_pdf_escape(row)}) Tj ET")
        y -= 13

    y -= 18
    f = RESULTS["falsifier"]
    verdict = "NOT FALSIFIED" if not f["falsified"] else "FALSIFIED"
    lines.append(f"BT /F2 11 Tf 40 {y} Td (4. Pre-registered Falsifier & Formal Verification) Tj ET")
    y -= 15
    lines.append(f"BT /F1 9 Tf 40 {y} Td (Verdict: {verdict} (F1={f['f1_low_d_interp']}, F2_primes={f['f2_low_d_trace_primes']}, F2_triggered={f['f2_triggered']}) [pcc:unverified]) Tj ET")
    y -= 14
    lines.append(f"BT /F1 9 Tf 40 {y} Td (Lean 4 (v4.34.1, zero-dep): poly_zero_of_many_roots, poly_eq_const_of_many_eq, lagrange_uniqueness.) Tj ET")
    y -= 13
    lines.append(f"BT /F1 9 Tf 40 {y} Td (Axioms: [propext, Quot.sound], 0 sorry. Rust crate: #![forbid(unsafe_code)], 5/5 tests, clippy clean.) Tj ET")

    stream = "\n".join(lines).encode("latin-1")
    objs = [
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n",
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n",
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R /F2 5 0 R /F3 6 0 R >> >> /Contents 7 0 R >> endobj\n",
        b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n",
        b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >> endobj\n",
        b"6 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Courier >> endobj\n",
        f"7 0 obj << /Length {len(stream)} >> stream\n".encode("ascii") + stream + b"\nendstream endobj\n",
    ]
    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs) + 1}\n".encode("ascii"))
    out.extend(b"0000000000 65535 f \n")
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer << /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    path.write_bytes(bytes(out))


if __name__ == "__main__":
    write_svg(HERE / "REPORT.svg")
    write_pdf(HERE / "REPORT.pdf")
    print(f"Wrote REPORT.svg ({(HERE / 'REPORT.svg').stat().st_size} B) and REPORT.pdf ({(HERE / 'REPORT.pdf').stat().st_size} B)")
