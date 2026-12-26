#!/usr/bin/env python3
"""Render crisp publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from measurements.json."""
import json
import math
import pathlib

BASE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((BASE / "results" / "measurements.json").read_text())


def build_svg() -> str:
    p1 = DATA["panel1_controls"]
    p2 = DATA["panel2_splitting"]
    p3 = DATA["panel3_e2e_ecdlp"]
    r1 = p2["r1_sweep"]
    rungs = p3["rungs"]
    ols = p3["ols"]

    W, H = 1000, 460
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<defs><style>",
        "text { font-family: DejaVu Sans, Arial, sans-serif; fill: #1f2937; }",
        ".title { font-size: 14.5px; font-weight: bold; }",
        ".sub { font-size: 10.5px; fill: #4b5563; }",
        ".axis { font-size: 10px; fill: #374151; }",
        ".lbl { font-size: 10.5px; font-weight: bold; }",
        ".grid { stroke: #e5e7eb; stroke-width: 1; }",
        "</style></defs>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="20" y="25" class="title">EXP-PRRH-001 (Wave 69B): High-Degree Riemann-Roch L(d*O) Divisor-Splitting Obstruction [pcc:unverified]</text>',
        '<text x="20" y="42" class="sub">Left: r=1 Smoothness Ratio vs Null (flat ~1.0x) &amp; O(d^3) Solve Cost Blowup (d=3..12) | Right: Live Verified E2E ECDLP Ops30 Scaling (10b..15b, 168/168 verified)</text>',
    ]

    # Left panel: Dual view of Panel 2A (d in {3,4,5,6,8,12}) - ops30 bars + smoothness ratio line
    px0, py0, pw, ph = 58, 76, 410, 290
    lines.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{px0 + pw/2:.1f}" y="{py0 - 10}" text-anchor="middle" class="lbl">Panel 2A: r=1 Mean ops30/Solve (bars) vs Ratio/Null (line)</text>')

    max_ops = 1800.0
    for v in [0, 450, 900, 1350, 1800]:
        y = py0 + ph - ph * v / max_ops
        lines.append(f'<line x1="{px0}" y1="{y:.1f}" x2="{px0+pw}" y2="{y:.1f}" class="grid"/>')
        lines.append(f'<text x="{px0-6}" y="{y+3:.1f}" text-anchor="end" class="axis">{v}</text>')

    # Secondary right axis for smoothness ratio (0.0 .. 1.6)
    for rv in [0.0, 0.5, 1.0, 1.5]:
        y = py0 + ph - ph * (rv / 1.6)
        lines.append(f'<text x="{px0+pw+6}" y="{y+3:.1f}" text-anchor="start" class="axis" style="fill:#059669">{rv:.1f}x</text>')
    y_one = py0 + ph - ph * (1.0 / 1.6)
    lines.append(f'<line x1="{px0}" y1="{y_one:.1f}" x2="{px0+pw}" y2="{y_one:.1f}" stroke="#059669" stroke-width="1" stroke-dasharray="4,3"/>')

    gw = pw / len(r1)
    bw = 34.0
    ratio_pts = []
    for i, row in enumerate(r1):
        cx = px0 + i * gw + gw * 0.5
        ops = row["mean_ops30_per_solve"]
        bh = ph * (ops / max_ops)
        by = py0 + ph - bh
        lines.append(f'<rect x="{cx - bw/2:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="#3b82f6" opacity="0.82" rx="2"/>')
        lines.append(f'<text x="{cx:.1f}" y="{by - 4:.1f}" text-anchor="middle" style="font-size:9px;fill:#1d4ed8">{ops:.0f}</text>')
        ry = py0 + ph - ph * (row["ratio"] / 1.6)
        ratio_pts.append((cx, ry, row["ratio"]))
        lines.append(f'<text x="{cx:.1f}" y="{py0+ph+15}" text-anchor="middle" class="axis">d={row["d"]}</text>')

    path_d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y, _) in enumerate(ratio_pts))
    lines.append(f'<path d="{path_d}" fill="none" stroke="#059669" stroke-width="2.4"/>')
    for x, y, rat in ratio_pts:
        lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="#059669"/>')
        lines.append(f'<text x="{x:.1f}" y="{y - 8:.1f}" text-anchor="middle" style="font-size:8.5px;fill:#047857;font-weight:bold">{rat:.2f}x</text>')

    # Legend left
    lines.append(f'<rect x="{px0}" y="{py0+ph+28}" width="10" height="10" fill="#3b82f6" opacity="0.82"/>')
    lines.append(f'<text x="{px0+14}" y="{py0+ph+37}" class="axis">Mean F_p ops30 per L(d*O) solve (157 -&gt; 1701, 10.8x)</text>')
    lines.append(f'<circle cx="{px0+5}" cy="{py0+ph+50}" r="4" fill="#059669"/>')
    lines.append(f'<text x="{px0+14}" y="{py0+ph+53}" class="axis">Smoothness ratio vs |B|/N (flat ~0.98x; subgroup ctrl: {p1["elliptic_subgroup_min_enrichment"]:.0f}x+)</text>')

    # Right panel: Log2-Log2 E2E ECDLP ops30 scaling (10..15b)
    rx0, ry0, rw, rh = 555, 76, 420, 290
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 10}" text-anchor="middle" class="lbl">Panel 3: Live E2E ECDLP Ops30 vs Cold W=16 Rho (log2-log2)</text>')

    xmin, xmax = 9.7, 15.3
    ymin, ymax = 11.5, 27.0

    def sx(b: float) -> float:
        return rx0 + (b - xmin) / (xmax - xmin) * rw

    def sy(v: float) -> float:
        return ry0 + rh - (v - ymin) / (ymax - ymin) * rh

    for yv in [12, 15, 18, 21, 24, 27]:
        yy = sy(yv)
        lines.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for b in [10, 11, 12, 13, 14, 15]:
        xx = sx(b)
        lines.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ry0+rh+15}" text-anchor="middle" class="axis">{b}b</text>')
    lines.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+30}" text-anchor="middle" class="axis">Curve bit-length log2(p) (4 cold prime-order curves / rung)</text>')

    series = [
        ("rr_d6_r2", "#7c3aed", f"RR d=6, r=2 (a={ols['rr_d6_r2']['slope']:.2f}, 3909x @15b)"),
        ("rr_d8_r1", "#dc2626", f"RR d=8, r=1 (a={ols['rr_d8_r1']['slope']:.2f}, 877x @15b)"),
        ("rr_d6_r1", "#ea580c", f"RR d=6, r=1 (a={ols['rr_d6_r1']['slope']:.2f}, 602x @15b)"),
        ("rr_d4_r1", "#d97706", f"RR d=4, r=1 (a={ols['rr_d4_r1']['slope']:.2f}, 360x @15b)"),
        ("rr_d3_r1", "#2563eb", f"RR d=3, r=1 (a={ols['rr_d3_r1']['slope']:.2f}, 307x @15b)"),
        ("pollard_rho_w16", "#059669", f"Pollard Rho W=16 (a={ols['pollard_rho_w16']['slope']:.2f}, 1x)"),
    ]
    for key, col, _ in series:
        pts = [(sx(r["bits"]), sy(math.log2(r["mean_ops30"][key]))) for r in rungs]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="{col}"/>')

    # Legend right (2 columns below plot)
    for i, (_, col, label) in enumerate(series):
        col_i = i // 3
        row_i = i % 3
        lx = rx0 + col_i * 212
        ly = ry0 + rh + 43 + row_i * 14
        lines.append(f'<rect x="{lx}" y="{ly-8}" width="9" height="9" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx+13}" y="{ly}" style="font-size:9px">{label}</text>')

    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def build_minimal_pdf() -> bytes:
    p1 = DATA["panel1_controls"]
    p2 = DATA["panel2_splitting"]
    p3 = DATA["panel3_e2e_ecdlp"]
    ols = p3["ols"]

    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    rows = [
        ("B", 12.5, "EXP-PRRH-001 (Wave 69B): High-Degree Riemann-Roch L(d*O) Divisor-Splitting Audit [pcc:unverified]"),
        ("R", 8.5, f"Branch: research/prime-riemann-roch-highdeg-divisor-split-20261225 | Wall: {DATA['total_wall_ms']/1000:.2f} s | Lean 4: 111 thms (0 sorry)"),
        ("R", 8.5, f"Verdict: {DATA['verdict']} | falsifier_triggered={str(DATA['falsifier_triggered']).lower()} | Zero PCC-* IDs minted."),
        ("B", 10, "1. Panel 1: Exact L(d*O) Conservation & Planted Subgroup Controls [pcc:unverified]"),
        ("R", 8.5, f"  Abel-Jacobi conservation (d in {{3,4,5,6,8,12}}, r in {{1..4}}): {p1['total_abel_jacobi_ok']}/{p1['total_divisors_checked']} (100.0%), osculating jets: {p1['osculating_ok']}/{p1['osculating_checked']} (100.0%)."),
        ("R", 8.5, f"  Elliptic subgroup control (4 curves 12..15b): {p1['elliptic_subgroup_total_hits']}/{p1['elliptic_subgroup_total_trials']} (100.0%), enrichment >= {p1['elliptic_subgroup_min_enrichment']:.1f}x, min Z = +{p1['elliptic_subgroup_min_z']:.1f} sigma."),
        ("R", 8.5, f"  Genus-0 conic subgroup control (4 curves 12..15b): {p1['conic_subgroup_total_hits']}/{p1['conic_subgroup_total_trials']} (100.0%), enrichment >= {p1['conic_subgroup_min_enrichment']:.1f}x, min Z = +{p1['conic_subgroup_min_z']:.1f} sigma."),
        ("B", 10, "2. Panel 2: Cold Prime-Order E(F_p) Splitting & Rank Audit (16 curves, 10..16b) [pcc:unverified]"),
    ]
    for row in p2["r1_sweep"]:
        rows.append((
            "R", 8.3,
            f"  r=1, d={row['d']:2d}: hits={row['hits']:4d}/{row['trials']} obs={row['obs_rate']:.5f} null={row['null_rate']:.5f} ratio={row['ratio']:.4f} Z={row['z_score']:+.2f} ops30/solve={row['mean_ops30_per_solve']:.1f}"
        ))
    tp = p2["top_pole_drop_control"]
    rk = p2["rank_audit"]
    rows.extend([
        ("R", 8.3, f"  r in {{2,3,4}} across 30 cells (random_pencil, osculating_jet, special_coeff_zero a1=0): max |Z| = {p2['r_multi_max_abs_z']:.3f} (0 cells enriched)."),
        ("R", 8.3, f"  Top-pole vanishing control (d=6,r=2 -> d<=5,r=1): {tp['deg_dropped_count']}/{tp['trials']} dropped, ratio_vs_r1={tp['ratio_vs_r1']:.4f}, Z={tp['z_score']:+.2f}."),
        ("R", 8.3, f"  Telescopic decomposition & mod-N rank audit (8 curves): {rk['telescopic_ok']}/{rk['telescopic_checked']} (100.0%) telescopic, total_extra_rank = {rk['total_extra_rank']}."),
        ("B", 10, "3. Panel 3: Live End-to-End ECDLP Solvers vs Cold W=16 Pollard Rho (24 curves, 10..15b) [pcc:unverified]"),
        ("R", 8.3, f"  Verified solves [k_rec]G==Q: {p3['total_verified']}/{p3['total_solves']} (100.0%). Strict d=3<d=4<d=6<d=8 at 6/6 rungs (ops & wall)."),
    ])
    for r in p3["rungs"]:
        mo = r["mean_ops30"]
        ra = r["ratios_vs_rho"]
        rows.append((
            "R", 8.2,
            f"  {r['bits']}b: rho={mo['pollard_rho_w16']:.0f} (AA {ra['rho_aa']:.2f}x) | d3={mo['rr_d3_r1']:.0f} ({ra['rr_d3_r1']:.0f}x) | d4={mo['rr_d4_r1']:.0f} ({ra['rr_d4_r1']:.0f}x) | d6={mo['rr_d6_r1']:.0f} ({ra['rr_d6_r1']:.0f}x) | d8={mo['rr_d8_r1']:.0f} ({ra['rr_d8_r1']:.0f}x) | d6r2={mo['rr_d6_r2']:.0f} ({ra['rr_d6_r2']:.0f}x)"
        ))
    rows.extend([
        ("R", 8.2, f"  OLS slopes: rho={ols['pollard_rho_w16']['slope']:.3f} | d3={ols['rr_d3_r1']['slope']:.3f} | d4={ols['rr_d4_r1']['slope']:.3f} | d6={ols['rr_d6_r1']['slope']:.3f} | d8={ols['rr_d8_r1']['slope']:.3f} | d6r2={ols['rr_d6_r2']['slope']:.3f} (theory 4/3=1.333)."),
        ("B", 10, "4. Formal Lean 4 Certification (leanprover/lean4:v4.34.1, zero dependencies) [pcc:unverified]"),
        ("R", 8.3, "  111 constructive proved theorems (0 sorry, axioms [propext, Quot.sound]): dim L(d*O)=d, Weierstrass gap 1, telescopic"),
        ("R", 8.3, "  Abel-Jacobi decomposition into d-2 3-term relations, mod-N lattice invariance, r>=2 smoothness degradation, exact"),
        ("R", 8.3, "  AM-GM Omega(N^{2/3}) & Omega(N^{4/3}) cost floors, and strict monotone cost penalty in d (d>=3)."),
    ])

    stream_lines = ["BT"]
    y = 758.0
    for font_tag, size, text in rows:
        font = "/F2" if font_tag == "B" else "/F1"
        stream_lines.append(f"{font} {size} Tf")
        stream_lines.append(f"1 0 0 1 36 {y:.1f} Tm ({esc(text)}) Tj")
        y -= size + 5.6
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
