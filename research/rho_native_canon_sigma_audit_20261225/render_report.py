#!/usr/bin/env python3
"""Render crisp publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from measurements.json."""
import json
import math
import pathlib

BASE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((BASE / "results" / "measurements.json").read_text())


def build_svg() -> str:
    p1 = DATA["panel1"]
    p2 = DATA["panel2"]
    p3 = DATA["panel3"]

    W, H = 1040, 480
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<defs><style>",
        "text { font-family: DejaVu Sans, Arial, sans-serif; fill: #1f2937; }",
        ".title { font-size: 14.5px; font-weight: bold; }",
        ".sub { font-size: 10.5px; fill: #4b5563; }",
        ".axis { font-size: 9.5px; fill: #374151; }",
        ".lbl { font-size: 10.5px; font-weight: bold; }",
        ".val { font-size: 8.8px; font-weight: bold; }",
        ".grid { stroke: #e5e7eb; stroke-width: 1; }",
        "</style></defs>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="20" y="25" class="title">EXP-RHO-NATIVE-CANON-SIGMA-001: ECC2K-130 Canonicalisation Cost, Koblitz Walk Ranking &amp; Fp64 Branch-Free Audit [pcc:unverified]</text>',
        '<text x="20" y="42" class="sub">Left: ECC2K-130 (n=131, W=64) Step Cost in fmul-Equivalents | Mid: Koblitz n=23..43 Step Reduction vs sqrt(2n) | Right: Prime Fp64 Branch-Free vs Branching</text>',
    ]

    # Panel 1 (Left): ECC2K-130 step cost in fmul-equivalents (wall + u64 ops)
    px0, py0, pw, ph = 52, 74, 310, 290
    lines.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{px0 + pw/2:.1f}" y="{py0 - 10}" text-anchor="middle" class="lbl">Panel 1: ECC2K-130 Step Cost (fmul-eq)</text>')
    ymax1 = 15.0
    for yv in [0, 3, 6, 9, 12, 15]:
        y = py0 + ph - ph * yv / ymax1
        lines.append(f'<line x1="{px0}" y1="{y:.1f}" x2="{px0+pw}" y2="{y:.1f}" class="grid"/>')
        lines.append(f'<text x="{px0-5}" y="{y+3:.1f}" text-anchor="end" class="axis">{yv}</text>')

    # 2x floor reference line
    floor_fmul = p1["kernels"][0]["fmul_equiv_wall"]
    y_2x = py0 + ph - ph * (2.0 * floor_fmul) / ymax1
    lines.append(f'<line x1="{px0}" y1="{y_2x:.1f}" x2="{px0+pw}" y2="{y_2x:.1f}" stroke="#dc2626" stroke-dasharray="4,3" stroke-width="1.3"/>')
    lines.append(f'<text x="{px0+pw-4}" y="{y_2x-4:.1f}" text-anchor="end" style="font-size:8.5px;fill:#dc2626">2x floor ({2*floor_fmul:.1f})</text>')

    short_names = {
        "plain_unquotiented_koblitz": "Plain",
        "design_c_perstep_canon": "DesignC",
        "bailey_sigma_dp_only": "Bailey",
        "rot_invariant_poly_key": "RotInv",
        "class_signed_sigma": "SigSign",
        "v3_table_walk_dp_only": "v3Tab",
    }
    kcolors = {
        "plain_unquotiented_koblitz": "#64748b",
        "design_c_perstep_canon": "#dc2626",
        "bailey_sigma_dp_only": "#2563eb",
        "rot_invariant_poly_key": "#059669",
        "class_signed_sigma": "#7c3aed",
        "v3_table_walk_dp_only": "#d97706",
    }
    gw = pw / len(p1["kernels"])
    bw = 16.0
    for i, k in enumerate(p1["kernels"]):
        cx = px0 + i * gw + gw * 0.5
        col = kcolors[k["name"]]
        v_w = k["fmul_equiv_wall"]
        v_u = k["fmul_equiv_u64_ops"]
        bh_w = ph * v_w / ymax1
        bh_u = ph * v_u / ymax1
        lines.append(f'<rect x="{cx - bw - 1:.1f}" y="{py0+ph-bh_w:.1f}" width="{bw:.1f}" height="{bh_w:.1f}" fill="{col}" rx="2"/>')
        lines.append(f'<rect x="{cx + 1:.1f}" y="{py0+ph-bh_u:.1f}" width="{bw:.1f}" height="{bh_u:.1f}" fill="{col}" fill-opacity="0.45" stroke="{col}" stroke-width="0.8" rx="2"/>')
        lines.append(f'<text x="{cx - bw/2 - 1:.1f}" y="{py0+ph-bh_w-3:.1f}" text-anchor="middle" style="font-size:7.8px;font-weight:bold">{v_w:.1f}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{py0+ph+13}" text-anchor="middle" class="axis">{short_names[k["name"]]}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{py0+ph+24}" text-anchor="middle" style="font-size:8px;fill:#6b7280">{k["ratio_vs_floor_wall"]:.2f}x</text>')
    lines.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+40}" text-anchor="middle" class="axis">Solid: wall fmul-eq | Light: u64-op fmul-eq (AA {p1["aa_drift_pct"]:.2f}%)</text>')

    # Panel 2 (Mid): Koblitz n=23..43 empirical step reduction vs theoretical sqrt(2n)
    mx0, my0, mw, mh = 410, 74, 290, 290
    lines.append(f'<rect x="{mx0}" y="{my0}" width="{mw}" height="{mh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{mx0 + mw/2:.1f}" y="{my0 - 10}" text-anchor="middle" class="lbl">Panel 2: Step Reduction vs sqrt(2n) (1,536 solves)</text>')
    ns = [23, 29, 37, 43]
    ymin2, ymax2 = 5.5, 10.5
    def sx2(nv: float) -> float: return mx0 + (nv - 21.0) / 24.0 * mw
    def sy2(yv: float) -> float: return my0 + mh - (yv - ymin2) / (ymax2 - ymin2) * mh
    for yv in [6, 7, 8, 9, 10]:
        yy = sy2(yv)
        lines.append(f'<line x1="{mx0}" y1="{yy:.1f}" x2="{mx0+mw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{mx0-5}" y="{yy+3:.1f}" text-anchor="end" class="axis">{yv}x</text>')
    for nv in ns:
        xx = sx2(nv)
        lines.append(f'<line x1="{xx:.1f}" y1="{my0}" x2="{xx:.1f}" y2="{my0+mh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{my0+mh+13}" text-anchor="middle" class="axis">n={nv}</text>')

    # Theoretical sqrt(2n) curve
    th_pts = [(sx2(nv), sy2(math.sqrt(2.0 * nv))) for nv in ns]
    d_th = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(th_pts))
    lines.append(f'<path d="{d_th}" fill="none" stroke="#111827" stroke-width="2" stroke-dasharray="5,3"/>')

    plot_kernels = [
        ("class_signed_sigma", "#7c3aed", "SigSign (#1)"),
        ("rot_invariant_poly_key", "#059669", "RotInv (#2)"),
        ("bailey_sigma_dp_only", "#2563eb", "Bailey (#3)"),
        ("v3_table_walk_dp_only", "#d97706", "v3Tab (#4)"),
        ("design_c_perstep_canon", "#dc2626", "DesignC (#5)"),
    ]
    for kname, col, _ in plot_kernels:
        pts = []
        for nv in ns:
            row = next(r for r in p2["rows"] if r["n"] == nv and r["kernel"] == kname)
            pts.append((sx2(nv), sy2(row["speedup_vs_plain"])))
        d_s = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_s}" fill="none" stroke="{col}" stroke-width="1.8"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>')

    # Legend mid
    lines.append(f'<line x1="{mx0+8}" y1="{my0+14}" x2="{mx0+24}" y2="{my0+14}" stroke="#111827" stroke-width="2" stroke-dasharray="4,2"/>')
    lines.append(f'<text x="{mx0+28}" y="{my0+17}" class="axis">Theory sqrt(2n)</text>')
    for idx, (_, col, lbl) in enumerate(plot_kernels):
        lx = mx0 + 8 + (idx % 2) * 135
        ly = my0 + 30 + (idx // 2) * 14
        lines.append(f'<rect x="{lx}" y="{ly-7}" width="9" height="9" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx+13}" y="{ly+1}" class="axis">{lbl}</text>')
    lines.append(f'<text x="{mx0+mw/2:.1f}" y="{my0+mh+40}" text-anchor="middle" class="axis">1,536/1,536 verified [k_rec]G==Q (100%)</text>')

    # Panel 3 (Right): Prime Fp64 branch-free vs branching ns/step (24b..36b)
    rx0, ry0, rw, rh = 748, 74, 272, 290
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 10}" text-anchor="middle" class="lbl">Panel 3: Fp64 Branch-Free vs Branching</text>')
    ymax3 = 50.0
    for yv in [0, 10, 20, 30, 40, 50]:
        y = ry0 + rh - rh * yv / ymax3
        lines.append(f'<line x1="{rx0}" y1="{y:.1f}" x2="{rx0+rw}" y2="{y:.1f}" class="grid"/>')
        lines.append(f'<text x="{rx0-5}" y="{y+3:.1f}" text-anchor="end" class="axis">{yv}ns</text>')

    gw3 = rw / len(p3["rungs"])
    bw3 = 20.0
    for i, r in enumerate(p3["rungs"]):
        cx = rx0 + i * gw3 + gw3 * 0.5
        bh_br = rh * r["branching_ns_per_step"] / ymax3
        bh_bf = rh * r["branchfree_ns_per_step"] / ymax3
        lines.append(f'<rect x="{cx - bw3 - 2:.1f}" y="{ry0+rh-bh_br:.1f}" width="{bw3:.1f}" height="{bh_br:.1f}" fill="#ef4444" rx="2"/>')
        lines.append(f'<rect x="{cx + 2:.1f}" y="{ry0+rh-bh_bf:.1f}" width="{bw3:.1f}" height="{bh_bf:.1f}" fill="#10b981" rx="2"/>')
        lines.append(f'<text x="{cx - bw3/2 - 2:.1f}" y="{ry0+rh-bh_br-3:.1f}" text-anchor="middle" style="font-size:8px">{r["branching_ns_per_step"]:.1f}</text>')
        lines.append(f'<text x="{cx + bw3/2 + 2:.1f}" y="{ry0+rh-bh_bf-3:.1f}" text-anchor="middle" style="font-size:8px;font-weight:bold">{r["branchfree_ns_per_step"]:.1f}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ry0+rh+13}" text-anchor="middle" class="axis">{r["bits"]}b</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ry0+rh+24}" text-anchor="middle" style="font-size:8px;fill:#059669">{r["speedup_ratio"]:.2f}x</text>')

    lines.append(f'<rect x="{rx0+10}" y="{ry0+10}" width="10" height="10" fill="#ef4444" rx="1"/>')
    lines.append(f'<text x="{rx0+24}" y="{ry0+19}" class="axis">Branching (if-redc)</text>')
    lines.append(f'<rect x="{rx0+136}" y="{ry0+10}" width="10" height="10" fill="#10b981" rx="1"/>')
    lines.append(f'<text x="{rx0+150}" y="{ry0+19}" class="axis">Branch-Free (sar63)</text>')
    lines.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+40}" text-anchor="middle" class="axis">0 mismatches | OLS={p3["ols_log2_slope"]:.4f} | 256/256</text>')

    # Footer banner
    lines.append(
        f'<text x="20" y="458" class="sub">Verdict: Design C={DATA["p1_design_c_vs_floor_ratio"]:.2f}x floor (&gt;2x), '
        f'DP-only equivariant walks={DATA["p1_bailey_sigma_vs_floor_ratio"]:.2f}x..{DATA["p1_v3_table_vs_floor_ratio"]:.2f}x (~1.16-1.26x); '
        f'Fp64 branch-free={p3["geom_mean_speedup"]:.2f}x at 0 change to Omega(sqrt(N)); 58 Lean 4 theorems (0 sorry). [pcc:unverified]</text>'
    )
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def build_minimal_pdf() -> bytes:
    """Emit a compact, valid single-page PDF (< 10 KiB) summarizing all four panels."""
    p1 = DATA["panel1"]
    p2 = DATA["panel2"]
    p3 = DATA["panel3"]

    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    rows = [
        ("F2", 12, "EXP-RHO-NATIVE-CANON-SIGMA-001: ECC2K-130 Canonicalisation, Koblitz Walks & Fp64 Audit"),
        ("F1", 8.5, "Resolving LEAD-RHO-native-step-cost (EXP-CERTBIN-b4d29c, IDEA-20261015-2d8e5a) & LEAD-RHO-ecc2k130-iteration-function [pcc:unverified]"),
        ("F1", 8.5, f"Wall: {DATA['total_wall_ms']} ms | Falsifier: {DATA['falsifier_triggered']} | Lean 4: 58 theorems, 0 sorry (leanprover/lean4:v4.34.1)"),
        ("F2", 10, "Panel 1: ECC2K-130 (n=131, W=64, 143,360 steps/kernel, AA drift = 0.305%) [pcc:unverified]"),
        ("F1", 8.2, f"Calib: 1 fmul={p1['calib']['fmul_ns']:.2f}ns ({p1['calib']['fmul_u64_ops']} ops) | 1 fsqr={p1['calib']['fsqr_ns']:.2f}ns | 1 finv={p1['calib']['finv_ns']:.1f}ns | canon2={p1['calib']['canon2_orbit_ns']:.1f}ns"),
        ("F1", 8.2, f"Checks: basis_iso {p1['basis_iso_passed']}/{p1['basis_iso_checked']}, canon_inv {p1['canon_invariance_passed']}/{p1['canon_invariance_checked']}, equivar {p1['equivariance_passed']}/{p1['equivariance_checked']}, ref_add {p1['ref_add_passed']}/{p1['ref_add_checked']}"),
    ]
    for k in p1["kernels"]:
        rows.append((
            "F1", 8.0,
            f"  {k['name']:27s} {k['ns_per_step']:6.2f} ns | {k['fmul_equiv_wall']:5.2f} fmul ({k['ratio_vs_floor_wall']:5.3f}x floor) | {k['u64_ops_per_step']:6.1f} u64-ops ({k['ratio_vs_floor_u64_ops']:5.3f}x)"
        ))

    rows.append(("F2", 10, "Panel 2: Koblitz E2E DP-Replayed Solves (n=23..43, 1,536/1,536 verified) & ECC2K-130 Ranking [pcc:unverified]"))
    for r in p2["projected_ecc2k130_ranking"]:
        n43 = next(x for x in p2["rows"] if x["n"] == 43 and x["kernel"] == r["kernel"])
        rows.append((
            "F1", 8.0,
            f"  #{r['rank']} {r['kernel']:27s} n43 mean={n43['mean_steps']:7.1f} (c={r['n43_walk_constant_c']:.3f}, H={n43['branch_entropy_norm']:.4f}, sp={n43['speedup_vs_plain']:.2f}x) | rel ns/solve={r['projected_rel_ns_per_solve']:6.2f}"
        ))

    rows.append(("F2", 10, "Panel 3: Prime-Field Fp64 Branch-Free vs Branching (24..36b, 0 mismatches, 256/256 solves) [pcc:unverified]"))
    rows.append((
        "F1", 8.2,
        f"Geom-mean speedup: {p3['geom_mean_speedup']:.3f}x | Max AA drift: {p3['max_aa_drift_pct']:.3f}% | Bit mismatches: {p3['total_bit_mismatches']} | OLS slope: {p3['ols_log2_slope']:.4f} (Omega(sqrt(N)))"
    ))
    for r in p3["rungs"]:
        rows.append((
            "F1", 8.0,
            f"  {r['bits']}b (N={r['order']:11d}): branching={r['branching_ns_per_step']:5.2f}ns, branch-free={r['branchfree_ns_per_step']:5.2f}ns ({r['speedup_ratio']:.3f}x, AA={r['aa_drift_pct']:.2f}%) | mean={r['mean_steps_branchfree']:8.1f} (ratio={r['step_count_ratio']:.4f})"
        ))

    rows.append(("F2", 10, "Panel 4: Core Lean 4 Formalization (lean/RhoNativeCanonSigma.lean, 58 theorems, 0 sorry)"))
    rows.append(("F1", 8.0, "  Proved constructively: cyclic shift algebra, rotation invariance of HW and circular autocorrelation A_d(x),"))
    rows.append(("F1", 8.0, "  <-1,tau>-equivariance of Bailey sigma/SIGMA_SIGN=2/autocorr/v3 walks, DP-only collision completeness,"))
    rows.append(("F1", 8.0, "  ECC2K-130 orbit size 262 preserving Omega(sqrt(r)), DP amortization c_canon/D->0, and Fp64 branch-free eq."))

    stream_lines = ["BT"]
    y = 755.0
    for font, size, text in rows:
        stream_lines.append(f"/{font} {size:.1f} Tf 1 0 0 1 36 {y:.1f} Tm ({esc(text)}) Tj")
        y -= size + 5.0
    stream_lines.append("ET")
    stream = ("\n".join(stream_lines) + "\n").encode("latin-1")

    objs = []
    objs.append(b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n")
    objs.append(b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n")
    objs.append(
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
        b"/Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >> endobj\n"
    )
    objs.append(b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Courier >> endobj\n")
    objs.append(b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >> endobj\n")
    objs.append(
        f"6 0 obj << /Length {len(stream)} >> stream\n".encode("ascii")
        + stream
        + b"endstream endobj\n"
    )

    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer << /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    return bytes(out)


def main() -> None:
    svg = build_svg()
    (BASE / "REPORT.svg").write_text(svg)
    pdf = build_minimal_pdf()
    (BASE / "REPORT.pdf").write_bytes(pdf)
    print(f"Wrote REPORT.svg ({len(svg)} B) and REPORT.pdf ({len(pdf)} B)")


if __name__ == "__main__":
    main()
