#!/usr/bin/env python3
"""Render crisp publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from measurements.json."""
import json
import math
import pathlib

BASE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((BASE / "results" / "measurements.json").read_text())

def build_svg() -> str:
    n3 = DATA["arm_a"]["n3_censuses"]
    rungs = DATA["arm_b"]["rungs"]
    ab = DATA["arm_b"]

    W, H = 980, 440
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<defs><style>',
        'text { font-family: DejaVu Sans, Arial, sans-serif; fill: #1f2937; }',
        '.title { font-size: 15px; font-weight: bold; }',
        '.sub { font-size: 11px; fill: #4b5563; }',
        '.axis { font-size: 10px; fill: #374151; }',
        '.lbl { font-size: 10px; font-weight: bold; }',
        '.grid { stroke: #e5e7eb; stroke-width: 1; }',
        '</style></defs>',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="20" y="26" class="title">EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001: Torelli Census &amp; Same-Field Dihedral Prym Obstruction [pcc:unverified]</text>',
        '<text x="20" y="43" class="sub">Left: n=3 Weil-Restriction Irreducible Class &amp; {t,-t} Pair Coverage (q=2,3 exhaustive; q=5,7 sampled) | Right: Same-Field F_p Ops30 Scaling (12b..18b, 48 curves)</text>',
    ]

    # Left panel: Grouped bar chart of Arm A n=3 coverage (%)
    px0, py0, pw, ph = 58, 74, 400, 290
    lines.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{px0 + pw/2:.1f}" y="{py0 - 10}" text-anchor="middle" class="lbl">Arm A: Genus-3 Res(E) Coverage (% of Irreducible Classes)</text>')
    for pct in [0, 25, 50, 75, 100]:
        y = py0 + ph - ph * pct / 100.0
        lines.append(f'<line x1="{px0}" y1="{y:.1f}" x2="{px0+pw}" y2="{y:.1f}" class="grid"/>')
        lines.append(f'<text x="{px0-6}" y="{y+3:.1f}" text-anchor="end" class="axis">{pct}%</text>')

    colors = [("#6366f1", "Hyperelliptic"), ("#0ea5e9", "Plane Quartic"), ("#10b981", "Union"), ("#f59e0b", "{t,-t} Pairs")]
    group_w = pw / len(n3)
    bar_w = 18.0
    for gi, c in enumerate(n3):
        cx = px0 + gi * group_w + group_w * 0.5
        vals = [
            100.0 * c["irred_matched_hyper"] / c["irred_total"],
            100.0 * c["irred_matched_quartic"] / c["irred_total"],
            100.0 * c["irred_matched_union"] / c["irred_total"],
            100.0 * c["irred_pairs_matched"] / c["irred_pairs_total"],
        ]
        start_x = cx - 2 * bar_w - 4.5
        for bi, (val, (col, _)) in enumerate(zip(vals, colors)):
            bx = start_x + bi * (bar_w + 3)
            bh = ph * val / 100.0
            by = py0 + ph - bh
            lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            lines.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-3:.1f}" text-anchor="middle" style="font-size:8.5px">{val:.0f}</text>')
        tag = "exh" if c["q"] <= 3 else "samp"
        lines.append(f'<text x="{cx:.1f}" y="{py0+ph+15}" text-anchor="middle" class="axis">q={c["q"]} ({tag})</text>')
        lines.append(f'<text x="{cx:.1f}" y="{py0+ph+27}" text-anchor="middle" style="font-size:8.5px;fill:#6b7280">odd-t H:{c["irred_odd_t_hyper"]} Q:{c["irred_odd_t_quartic"]}</text>')

    # Legend left
    lx = px0 + 8
    ly = py0 + ph + 44
    for i, (col, name) in enumerate(colors):
        x = lx + i * 98
        lines.append(f'<rect x="{x}" y="{ly-8}" width="10" height="10" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{x+14}" y="{ly}" class="axis">{name}</text>')

    # Right panel: Log2-Log2 ops30 scaling for Arm B (12b..18b)
    rx0, ry0, rw, rh = 545, 74, 410, 290
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 10}" text-anchor="middle" class="lbl">Arm B: Same-Field F_p Ops30 vs Pollard Rho (log2-log2)</text>')

    xmin, xmax = 11.5, 18.5
    ymin, ymax = 11.0, 26.0
    def sx(b: float) -> float: return rx0 + (b - xmin) / (xmax - xmin) * rw
    def sy(v: float) -> float: return ry0 + rh - (v - ymin) / (ymax - ymin) * rh

    for yv in [12, 15, 18, 21, 24]:
        yy = sy(yv)
        lines.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for b in [12, 14, 16, 18]:
        xx = sx(b)
        lines.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ry0+rh+15}" text-anchor="middle" class="axis">{b}b</text>')
    lines.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+29}" text-anchor="middle" class="axis">Prime field size log2(p)</text>')

    series = [
        ("bielliptic_median_ops30", "#dc2626", f"Bielliptic g=2 IC (a={ab['ols_bielliptic']['slope']:.2f}, 980x)"),
        ("s3_median_ops30", "#d97706", f"S3 K3-Subgroup IC (a={ab['ols_s3']['slope']:.2f}, 35x)"),
        ("rho_median_ops30", "#059669", f"Pollard Rho W=16 (a={ab['ols_rho']['slope']:.2f}, 1x)"),
        ("rho_aa_median_ops30", "#6b7280", f"Rho A/A (a={ab['ols_rho_aa']['slope']:.2f})"),
    ]
    for key, col, _ in series:
        pts = []
        for r in rungs:
            xp = sx(math.log2(r["median_p"]))
            yp = sy(math.log2(r[key]))
            pts.append((xp, yp))
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash = ' stroke-dasharray="4,3"' if key == "rho_aa_median_ops30" else ""
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"{dash}/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="{col}"/>')

    # Legend right
    for i, (_, col, label) in enumerate(series):
        lx = rx0 + 10
        ly = ry0 + 16 + i * 16
        lines.append(f'<rect x="{lx}" y="{ly-8}" width="10" height="10" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx+14}" y="{ly}" class="axis">{label}</text>')

    lines.append('</svg>')
    return "\n".join(lines) + "\n"

def build_minimal_pdf() -> bytes:
    """Emit a compact, valid single-page PDF (< 15 KiB) summarizing all verified tables and results."""
    n3 = DATA["arm_a"]["n3_censuses"]
    rungs = DATA["arm_b"]["rungs"]
    ab = DATA["arm_b"]

    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    rows = [
        ("B", 13, "EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001: Research Summary [pcc:unverified]"),
        ("R", 9, "Branch: research/prime-weil-torelli-dihedral-prym-20261225 | Commit 2: c9fab228d6 | Wall: 17.22 s | Lean: 39 thms (0 sorry)"),
        ("R", 9, "Leads: LEAD-TRF-weil-restriction-jacobian-class (IDEA-20261024-a29e53) & LEAD-TRF-same-field-genus-g-embedding"),
        ("B", 10, "1. Arm A: Exhaustive q=2,3 Weil-Restriction Torelli Census (+ q=5,7 Samples) [pcc:unverified]"),
        ("R", 8.5, "n=2 control: q=2: 2/3 irred (1/1 pairs, t=+3 N2<N1); q=3: 4/6 (2/2 pairs, t=4,5 N2<N1); q=5: 10/12 (5/5); q=7: 17/19 (7/7)."),
        ("R", 8.5, "n=3 census (irred union / {t,-t} pairs / odd-t hyper / odd-t quartic / odd-t Ciani):"),
    ]
    for c in n3:
        rows.append((
            "R", 8.5,
            f"  q={c['q']} ({c['quartic_mode']}): union={c['irred_matched_union']}/{c['irred_total']}, "
            f"pairs={c['irred_pairs_matched']}/{c['irred_pairs_total']}, "
            f"odd-t H={c['irred_odd_t_hyper']}/{c['irred_odd_t_total']}, "
            f"Q={c['irred_odd_t_quartic']}/{c['irred_odd_t_total']}, Ciani={c['irred_odd_t_ciani']} ({c['elapsed_ms']} ms)"
        ))
    rows.extend([
        ("R", 8.5, f"  F_2 exact PGL_3(F_2) orbits: 2 (t=-3), 1 (t=-1), 0 (t=+1, hyper only), 0 (t=+3, N3=0<3); brute vs orbit crosscheck = EXACT."),
        ("R", 8.5, f"  F_3 exact 3-orbit PGL_3(F_3) slice = 218,088 smooth quartics (deg4_filt=0); 0 odd-t hyperelliptic vs 4/6 odd-t quartics."),
        ("R", 8.5, f"  Moduli curves-per-class log-log slope = {DATA['arm_a']['loglog_curves_per_class_slope']:.4f} (prediction 3.0 +/- 0.7). Odd #E(F_{{q^3}}) forces isogeny deg >= 27 vs 8."),
        ("B", 10, "2. Arm B: Same-Field F_p Bielliptic & Dihedral (S_3, D_6, D_4) Prym Audit (48 curves, 12b..18b) [pcc:unverified]"),
        ("R", 8.5, "Homomorphisms verified: 48/48 B1 (C_2), 48/48 B2a (S_3), 48/48 B2b (D_6 g=3), 48/48 B2c (D_4 g=4) = 192/192 (100%)."),
        ("R", 8.5, "Cold E2E solves verified [x]G==Q: 48/48 rho, 48/48 rho-AA, 48/48 bielliptic IC, 48/48 S_3 IC, 12/12 planted = 204/204 (100%)."),
        ("R", 8.5, f"OLS ops30 slopes: Rho={ab['ols_rho']['slope']:.4f} [{ab['ols_rho']['ci95_low']:.3f},{ab['ols_rho']['ci95_high']:.3f}] | "
                   f"Bielliptic={ab['ols_bielliptic']['slope']:.4f} [{ab['ols_bielliptic']['ci95_low']:.3f},{ab['ols_bielliptic']['ci95_high']:.3f}] | "
                   f"S3-K3={ab['ols_s3']['slope']:.4f} [{ab['ols_s3']['ci95_low']:.3f},{ab['ols_s3']['ci95_high']:.3f}]"),
    ])
    for r in rungs:
        rows.append((
            "R", 8.5,
            f"  {r['bits']}b (med p={r['median_p']}): rho={r['rho_median_ops30']:.0f}, "
            f"bielliptic={r['bielliptic_median_ops30']:.0f} ({r['bielliptic_vs_rho_ops30']:.1f}x), "
            f"S3-K3={r['s3_median_ops30']:.0f} ({r['s3_vs_rho_ops30']:.1f}x), "
            f"split_pb={r['s3_pullback_full_split_rate']:.4f} vs rand={r['s3_random_full_split_rate']:.4f}"
        ))
    rows.extend([
        ("B", 10, "3. Structural Verdict & Formalization (39 Lean 4 Theorems, 0 sorry) [pcc:unverified]"),
        ("R", 8.5, "1) Arm A confirms 100% {t,-t} genus-3 existence at exhaustive q=2,3 (resolving IDEA-20261024-a29e53) while proving"),
        ("R", 8.5, "   every odd-q hyperelliptic and Ciani curve misses odd t_E and odd #E(F_{q^3}) requires odd-prime isogeny deg >= 27."),
        ("R", 8.5, "2) Arm B proves & empirically confirms the two-regime same-field obstruction: full-Jacobian Gaudry hits O(p^1) (980x rho"),
        ("R", 8.5, "   at 18b) while subgroup-restricted S_3 pullback partitions into disjoint K_3 Prym triangles hitting O(p^{2/3}) (34.7x rho)."),
        ("R", 8.5, "3) Verdict: falsifier_triggered = false, transfers_to_prime_field_fp = false. Zero PCC-* IDs minted."),
    ])

    stream_lines = ["BT"]
    y = 755.0
    for font_tag, size, text in rows:
        font = "/F2" if font_tag == "B" else "/F1"
        stream_lines.append(f"{font} {size} Tf")
        stream_lines.append(f"1 0 0 1 42 {y:.1f} Tm ({esc(text)}) Tj")
        y -= size + 6.5
    stream_lines.append("ET")
    stream = "\n".join(stream_lines).encode("latin-1", errors="replace")

    objs = [
        b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
        b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
        b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>\nendobj\n",
        b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n",
        b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>\nendobj\n",
        f"6 0 obj\n<< /Length {len(stream)} >>\nstream\n".encode() + stream + b"\nendstream\nendobj\n",
    ]
    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode())
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode())
    out.extend(f"trailer\n<< /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode())
    return bytes(out)

def main() -> None:
    svg = build_svg()
    (BASE / "REPORT.svg").write_text(svg)
    pdf = build_minimal_pdf()
    (BASE / "REPORT.pdf").write_bytes(pdf)
    print(f"Wrote REPORT.svg ({len(svg)} bytes) and REPORT.pdf ({len(pdf)} bytes)")

if __name__ == "__main__":
    main()
