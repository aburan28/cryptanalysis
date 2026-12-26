#!/usr/bin/env python3
"""Render compact publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from Wave 74D results.json."""
import json
import math
import pathlib

STUDY = pathlib.Path(__file__).resolve().parent
REPO = STUDY.parent.parent
DATA = json.loads(
    (REPO / "benchmarks" / "20261225-prime-modular-curve-param-heegner-lift" / "results.json").read_text()
)


def build_svg() -> str:
    lw = DATA["panel4_cold_audit"]["lift_wall"]
    lw_rungs = lw["rungs"]
    e2 = DATA["panel4_cold_audit"]["e2e_benchmarks"]
    e2_rungs = e2["rungs"]
    p1_pl = DATA["panel1_cremona"]["planted_control"]

    W, H = 1020, 460
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<defs><style>",
        "text { font-family: DejaVu Sans, Arial, sans-serif; fill: #1f2937; }",
        ".title { font-size: 14.5px; font-weight: bold; }",
        ".sub { font-size: 10.5px; fill: #4b5563; }",
        ".axis { font-size: 10px; fill: #374151; }",
        ".lbl { font-size: 11px; font-weight: bold; }",
        ".grid { stroke: #e5e7eb; stroke-width: 1; }",
        "</style></defs>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="20" y="24" class="title">Wave 74D (EXP-PMCH-001): Modular Curves, Heegner Lift &amp; Serre Galois vs Cold Prime-Order E(F_p) [pcc:unverified]</text>',
        '<text x="20" y="40" class="sub">Left: Cold Lift Discriminant / Conductor Blowup (60 curves, 12b..20b) | Right: Matched E2E Ops30 Scaling (48 cold + 12 planted, 12b..18b)</text>',
    ]

    # Left panel: Lift-Wall log2-log2 scaling (12b..20b)
    lx0, ly0, lw_w, lw_h = 60, 72, 420, 310
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lw_w}" height="{lw_h}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(
        f'<text x="{lx0 + lw_w/2:.1f}" y="{ly0 - 10}" text-anchor="middle" class="lbl">Cold Prime-Order Minimal-Lift Blowup (log2 vs log2 p)</text>'
    )
    xmin1, xmax1 = 11.0, 20.4
    ymin1, ymax1 = 4.0, 62.0

    def sx1(v: float) -> float:
        return lx0 + (v - xmin1) / (xmax1 - xmin1) * lw_w

    def sy1(v: float) -> float:
        return ly0 + lw_h - (v - ymin1) / (ymax1 - ymin1) * lw_h

    for yv in [10, 20, 30, 40, 50, 60]:
        yy = sy1(yv)
        lines.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw_w}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{lx0-6}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for b in [12, 14, 16, 18, 20]:
        xx = sx1(b)
        lines.append(f'<line x1="{xx:.1f}" y1="{ly0}" x2="{xx:.1f}" y2="{ly0+lw_h}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ly0+lw_h+15}" text-anchor="middle" class="axis">{b}b</text>')
    lines.append(f'<text x="{lx0+lw_w/2:.1f}" y="{ly0+lw_h+31}" text-anchor="middle" class="axis">Prime field bit-size log2(p)</text>')

    # Reference line sqrt(p) = 0.5 * log2(p)
    lines.append(
        f'<line x1="{sx1(11.4):.1f}" y1="{sy1(5.7):.1f}" x2="{sx1(20.0):.1f}" y2="{sy1(10.0):.1f}" stroke="#9ca3af" stroke-width="1.4" stroke-dasharray="4,3"/>'
    )
    lines.append(f'<text x="{sx1(19.8):.1f}" y="{sy1(8.2):.1f}" text-anchor="end" style="font-size:9px;fill:#6b7280">sqrt(p) rho floor (0.50)</text>')

    left_series = [
        ("med_log2_naive_disc", "#dc2626", f"Naive |Delta| (a={lw['ols_naive_disc']['slope']:.2f})"),
        ("med_log2_lll_disc", "#ea580c", f"2D-LLL |Delta| (a={lw['ols_lll_disc']['slope']:.2f})"),
        ("med_log2_min_iso_disc", "#7c3aed", f"Global-Min |Delta| (a={lw['ols_min_iso_disc']['slope']:.2f})"),
        ("med_log2_min_iso_rad", "#2563eb", f"Global-Min rad(D) (a={lw['ols_min_iso_rad']['slope']:.2f})"),
        ("med_log2_qexp_m", "#059669", f"q-exp M=sqrt(rad) (a={lw['ols_qexp_m_min']['slope']:.2f})"),
    ]
    for key, col, _ in left_series:
        pts = [(sx1(r["med_log2_p"]), sy1(r[key])) for r in lw_rungs]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')
    for i, (_, col, label) in enumerate(left_series):
        x = lx0 + 8
        y = ly0 + 16 + i * 15
        lines.append(f'<rect x="{x}" y="{y-8}" width="9" height="9" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{x+13}" y="{y}" class="axis">{label}</text>')

    # Right panel: E2E Ops30 Scaling (12b..18b)
    rx0, ry0, rw, rh = 555, 72, 440, 310
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(
        f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 10}" text-anchor="middle" class="lbl">Matched E2E Live ECDLP Ops30 Scaling (12b..18b)</text>'
    )
    xmin2, xmax2 = 11.4, 18.6
    ymin2, ymax2 = 6.0, 22.5

    def sx2(v: float) -> float:
        return rx0 + (v - xmin2) / (xmax2 - xmin2) * rw

    def sy2(v: float) -> float:
        return ry0 + rh - (v - ymin2) / (ymax2 - ymin2) * rh

    for yv in [8, 11, 14, 17, 20]:
        yy = sy2(yv)
        lines.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for b in [12, 14, 16, 18]:
        xx = sx2(b)
        lines.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ry0+rh+15}" text-anchor="middle" class="axis">{b}b</text>')
    lines.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+31}" text-anchor="middle" class="axis">Prime field bit-size log2(p)</text>')

    # Planted O(1) lift control medians per rung
    planted_by_b = {}
    for row in p1_pl["rows"]:
        planted_by_b.setdefault(row["bits"], []).append(row["lift_ops30"])
    planted_pts = []
    for b in [12, 14, 16, 18]:
        vals = sorted(planted_by_b[b])
        med = vals[len(vals) // 2]
        planted_pts.append((sx2(b), sy2(math.log2(max(med, 1)))))

    right_series = [
        ("x0_ic_med_ops30", "#dc2626", f"X_0(ell) Corr. IC (a={e2['ols_x0_ic_ops30']['slope']:.2f}, {e2['r18_x0_ic_vs_rho_ops30']:.0f}x)", ""),
        ("cold_mod_med_ops30", "#d97706", f"Cold Mod. Lift (a={e2['ols_cold_mod_ops30']['slope']:.2f}, {e2['r18_cold_mod_vs_rho_ops30']:.0f}x)", ""),
        ("rho_med_ops30", "#059669", f"<-1>-Rho W=16 (a={e2['ols_rho_ops30']['slope']:.2f}, 1.0x)", ""),
        ("rho_aa_med_ops30", "#6b7280", f"<-1>-Rho A/A (a={e2['ols_rho_aa_ops30']['slope']:.2f}, {e2['r18_aa_ratio']:.2f}x)", ' stroke-dasharray="4,3"'),
    ]
    for key, col, _, dash in right_series:
        pts = [(sx2(r["bits"]), sy2(math.log2(max(r[key], 1.0)))) for r in e2_rungs]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"{dash}/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')

    # Planted O(1) curve
    d_pl = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(planted_pts))
    lines.append(f'<path d="{d_pl}" fill="none" stroke="#2563eb" stroke-width="2.1" stroke-dasharray="6,2"/>')
    for x, y in planted_pts:
        lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#2563eb"/>')

    legend_r = [(col, lbl) for _, col, lbl, _ in right_series] + [
        ("#2563eb", f"Planted O(1) Lift (a={p1_pl['lift_gops_ols']['slope']:.2f}, 51x faster)")
    ]
    for i, (col, label) in enumerate(legend_r):
        x = rx0 + 8
        y = ry0 + 16 + i * 15
        lines.append(f'<rect x="{x}" y="{y-8}" width="9" height="9" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{x+13}" y="{y}" class="axis">{label}</text>')

    # Footer bar
    lines.append(
        '<text x="20" y="446" class="sub">Verdict: CLOSED_OBSTRUCTED (falsifier=false, transfers_to_prime_field_fp=false) | 0/180 Serre eig-1 | 0/64 X_0(ell) rank gain | 112 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def build_minimal_pdf() -> bytes:
    p1 = DATA["panel1_cremona"]
    p2 = DATA["panel2_x0_velu"]
    p3 = DATA["panel3_serre_galois"]
    p4 = DATA["panel4_cold_audit"]
    lw = p4["lift_wall"]
    x0 = p4["x0_correspondence_nullity"]
    e2 = p4["e2e_benchmarks"]

    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    rows = [
        ("B", 12.5, "Wave 74D (EXP-PMCH-001): Modular Curves, Heegner Lift & Serre Galois Audit [pcc:unverified]"),
        ("R", 8.5, "Branch: research/prime-modular-curve-param-heegner-lift-20261225 | Benchrec: 0.67 s (commit_dirty=false) | Lean 4: 112 thms (0 sorry)"),
        ("B", 10, "1. Live Positive Controls A, B, C (All Exact 100%) [pcc:unverified]"),
        ("R", 8.5, f"  Control A (Cremona 11a1..53a1, q<=250): {p1['hasse_exact_count']}/{p1['total_trace_pairs']} Hasse & bad-Euler exact; {p1['eta_terms_matched']}/{p1['eta_terms_checked']} eta-product terms exact."),
        ("R", 8.5, f"  Live Heegner Phi_E(tau_-7) on 37a1/43a1/53a1: {p1['heegner_curves_exact']}/3 exact to <=1.05e-15 (Atkin-Lehner diff <=2.03e-14)."),
        ("R", 8.5, f"  Planted O(1) lift control (12b..18b): {p1['planted_control']['lift_verified']}/12 verified, lift OLS={p1['planted_control']['lift_gops_ols']['slope']:.4f} vs rho OLS={p1['planted_control']['rho_gops_ols']['slope']:.4f}, 18b speedup={p1['planted_control']['bits_18_median_gops_speedup']:.2f}x."),
        ("R", 8.5, f"  Control B (X_0(ell) Velu, ell in {{2,3,5}}): {p2['phi_exact']}/36 Phi_ell=0, {p2['tate_exact']}/36 Tate #E'=#E, {p2['hom_exact']}/36 hom, {p2['ker_exact']}/36 kernel exact."),
        ("R", 8.5, f"  Control C (Serre eig-1 PH): 12/12 single-ell (ell=2: {p3['single_ell_median_speedup']['ell2']:.2f}x, ell=3: {p3['single_ell_median_speedup']['ell3']:.2f}x, ell=5: {p3['single_ell_median_speedup']['ell5']:.2f}x), 12/12 composite ({p3['composite_median_speedup']:.2f}x)."),
        ("R", 8.5, f"  Sato-Tate moments (n={p3['sato_tate_moments']['n']}): m1={p3['sato_tate_moments']['m1']:.4f}, m2={p3['sato_tate_moments']['m2']:.4f} (0.25), m4={p3['sato_tate_moments']['m4']:.4f} (0.125)."),
        ("B", 10, "2. Cold Prime-Order E(F_p) Conductor-Blowup Wall (60 curves, 12b..20b) [pcc:unverified]"),
        ("R", 8.5, f"  Naive centered lift:  log2|Delta| slope = {lw['ols_naive_disc']['slope']:.4f} [{lw['ols_naive_disc']['ci95_low']:.3f}, {lw['ols_naive_disc']['ci95_high']:.3f}], rad slope = {lw['ols_naive_rad']['slope']:.4f}."),
        ("R", 8.5, f"  2D-LLL short-box lift: log2|Delta| slope = {lw['ols_lll_disc']['slope']:.4f} [{lw['ols_lll_disc']['ci95_low']:.3f}, {lw['ols_lll_disc']['ci95_high']:.3f}]."),
        ("R", 8.5, f"  Exhaustive Global-Min (over all p-1 models): min|Delta| slope = {lw['ols_min_iso_disc']['slope']:.4f}, min rad = {lw['ols_min_iso_rad']['slope']:.4f} (~6/5=1.20)."),
        ("R", 8.5, f"  q-expansion truncation M=sqrt(rad_min): slope = {lw['ols_qexp_m_min']['slope']:.4f} (>0.50 rho floor even BEFORE Omega(p) lift search)."),
        ("B", 10, "3. Serre Prime-Order Exclusion & X_0(ell) Correspondence Nullity (60 curves) [pcc:unverified]"),
        ("R", 8.5, f"  Serre eig-1 on cold prime-order curves: {p4['cold_eig1_hits']}/{p4['cold_eig1_checks']} (0.0%); ell=2 100% inert (60/60), ell=3 38/60 inert 22/60 ramified."),
        ("R", 8.5, f"  X_0(ell) correspondences: 0 cold 2-isos, {x0['cold_3_isos_found']} cold 3-isos, {x0['cold_5_isos_found']} cold 5-isos ({x0['total_isos_checked']} checked)."),
        ("R", 8.5, f"  Verification: {x0['phi_exact']}/64 Phi_ell=0, {x0['tate_exact']}/64 Tate exact, {x0['hom_exact']}/64 hom, {x0['pushed_rels_hold']}/64 pushed rels hold, TOTAL RANK GAIN = {x0['total_rank_gain']}/64."),
        ("B", 10, "4. Matched End-to-End Live ECDLP Benchmarks (48 cold curves, 12b..18b) [pcc:unverified]"),
        ("R", 8.5, f"  100% exact [k]G==Q: 48/48 rho, 48/48 rho-AA, 48/48 cold_mod, 48/48 x0_ic (0 extra E' hits), 12/12 planted."),
        ("R", 8.5, f"  OLS ops30 slopes: <-1>-Rho={e2['ols_rho_ops30']['slope']:.4f} | A/A={e2['ols_rho_aa_ops30']['slope']:.4f} (18b ratio {e2['r18_aa_ratio']:.4f}x) | ColdMod={e2['ols_cold_mod_ops30']['slope']:.4f} ({e2['r18_cold_mod_vs_rho_ops30']:.1f}x) | X0-IC={e2['ols_x0_ic_ops30']['slope']:.4f} ({e2['r18_x0_ic_vs_rho_ops30']:.1f}x)."),
        ("R", 8.5, f"  OLS gops slopes:  <-1>-Rho={e2['ols_rho_gops']['slope']:.4f} | ColdMod={e2['ols_cold_mod_gops']['slope']:.4f} (R^2=1.0000) | X0-IC={e2['ols_x0_ic_gops']['slope']:.4f}."),
        ("B", 10, "5. Core Lean 4 Formalization & Verdict [pcc:unverified]"),
        ("R", 8.5, "  lean/ModularCurveHeegnerLift.lean (leanprover/lean4:v4.34.1): 112 constructive theorems, 0 sorry, 0 axioms, 1.84 s clean build."),
        ("R", 8.5, "  Verdict: CLOSED_OBSTRUCTED (falsifier_triggered=false, transfers_to_prime_field_fp=false). Modular curves cannot bypass Omega(sqrt(p))."),
    ]

    content_lines = ["BT"]
    y = 758.0
    for font_tag, size, text in rows:
        font = "/F2" if font_tag == "B" else "/F1"
        content_lines.append(f"{font} {size} Tf")
        content_lines.append(f"1 0 0 1 36 {y:.1f} Tm ({esc(text)}) Tj")
        y -= size + 7.5 if font_tag == "B" else size + 4.8
    content_lines.append("ET")
    stream = "\n".join(content_lines).encode("latin-1")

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
    out.extend(f"xref\n0 {len(offsets)}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer << /Size {len(offsets)} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    return bytes(out)


def main() -> None:
    svg_path = STUDY / "REPORT.svg"
    pdf_path = STUDY / "REPORT.pdf"
    svg_text = build_svg()
    pdf_bytes = build_minimal_pdf()
    svg_path.write_text(svg_text)
    pdf_path.write_bytes(pdf_bytes)
    print(f"Rendered {svg_path.name} ({len(svg_text.encode())} B) and {pdf_path.name} ({len(pdf_bytes)} B)")


if __name__ == "__main__":
    main()
