#!/usr/bin/env python3
"""Render crisp publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each)
from benchmarks/20261225-prime-glv-secp256k1-mu6-mu4-orbit-ic/results.json."""
import json
import math
import pathlib

BASE = pathlib.Path(__file__).resolve().parent
REPO = BASE.parent.parent
RES_PATH = REPO / "benchmarks" / "20261225-prime-glv-secp256k1-mu6-mu4-orbit-ic" / "results.json"


def group_mean(rows, key_fn, val_fn):
    buckets = {}
    for r in rows:
        k = key_fn(r)
        buckets.setdefault(k, []).append(val_fn(r))
    return sorted((k, sum(v) / len(v)) for k, v in buckets.items())


def build_svg(data: dict) -> str:
    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p1_rows = data["panel1_curves"]
    p2_rows = data["panel2_rungs"]
    p3_rows = data["panel3_ic_curves"]

    W, H = 1140, 440
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<defs><style>",
        "text { font-family: DejaVu Sans, Arial, sans-serif; fill: #1f2937; }",
        ".title { font-size: 14.5px; font-weight: bold; }",
        ".sub { font-size: 10.5px; fill: #4b5563; }",
        ".axis { font-size: 9.5px; fill: #374151; }",
        ".lbl { font-size: 10.5px; font-weight: bold; }",
        ".leg { font-size: 9px; }",
        ".grid { stroke: #e5e7eb; stroke-width: 1; }",
        "</style></defs>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="18" y="24" class="title">EXP-PGLV-001: secp256k1 j=0 (mu_6) &amp; j=1728 (mu_4) GLV Orbits, 2D Gauss BSGS, &amp; Semaev S_3 IC [pcc:unverified]</text>',
        '<text x="18" y="40" class="sub">Left: W=16 Orbit Rho (O(1) shift, alpha~0.50) | Center: GLV 2D-BSGS Planted Short-Box (0.27) vs Cold Uniform (0.49) | Right: Orbit S_3 IC (0.64) vs Matched Rho (0.51)</text>',
    ]

    def draw_log2_panel(px0, py0, pw, ph, title, x_ticks, y_min, y_max, series):
        lines.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
        lines.append(f'<text x="{px0 + pw / 2:.1f}" y="{py0 - 8}" text-anchor="middle" class="lbl">{title}</text>')
        x_min, x_max = min(x_ticks), max(x_ticks)

        def sx(x):
            return px0 + 14 + (pw - 28) * (x - x_min) / max(1.0, (x_max - x_min))

        def sy(y):
            return py0 + ph - 12 - (ph - 24) * (y - y_min) / max(1.0, (y_max - y_min))

        y_step = 2 if (y_max - y_min) <= 14 else 3
        yv = math.ceil(y_min)
        while yv <= y_max:
            yy = sy(yv)
            lines.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0 + pw}" y2="{yy:.1f}" class="grid"/>')
            lines.append(f'<text x="{px0 - 5}" y="{yy + 3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
            yv += y_step

        for xt in x_ticks:
            xx = sx(xt)
            lines.append(f'<line x1="{xx:.1f}" y1="{py0}" x2="{xx:.1f}" y2="{py0 + ph}" class="grid"/>')
            lines.append(f'<text x="{xx:.1f}" y="{py0 + ph + 14}" text-anchor="middle" class="axis">{xt}b</text>')
        lines.append(f'<text x="{px0 + pw / 2:.1f}" y="{py0 + ph + 28}" text-anchor="middle" class="axis">Prime subgroup bit-length</text>')

        for idx, (label, color, dash, pts) in enumerate(series):
            if not pts:
                continue
            coords = " ".join(f"{sx(x):.1f},{sy(math.log2(max(1.0, y))):.1f}" for x, y in pts)
            da = f' stroke-dasharray="{dash}"' if dash else ""
            lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.1"{da} points="{coords}"/>')
            for x, y in pts:
                cx, cy = sx(x), sy(math.log2(max(1.0, y)))
                lines.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.0" fill="{color}"/>')
            ly = py0 + 16 + idx * 14
            lines.append(f'<line x1="{px0 + 10}" y1="{ly - 3}" x2="{px0 + 26}" y2="{ly - 3}" stroke="{color}" stroke-width="2.2"{da}/>')
            lines.append(f'<text x="{px0 + 30}" y="{ly}" class="leg">{label}</text>')

    # Panel 1: Orbit Pollard Rho (12b..20b)
    j0_p1 = [r for r in p1_rows if r["family"] == "j0_mu6"]
    j4_p1 = [r for r in p1_rows if r["family"] == "j1728_mu4"]
    s1 = [
        (f"j=0 raw rho (a={p1['ols_j0_raw']['slope']:.2f})", "#9ca3af", "4,3", group_mean(j0_p1, lambda r: r["bit_len"], lambda r: r["raw_mean_ops"])),
        (f"j=0 mu_2 rho ({p1['j0_mu6_speedup_vs_mu2']:.2f}x slower)", "#f59e0b", "2,2", group_mean(j0_p1, lambda r: r["bit_len"], lambda r: r["mu2_mean_ops"])),
        (f"j=1728 mu_4 rho ({p1['j1728_mu4_speedup_vs_raw']:.2f}x)", "#0ea5e9", "", group_mean(j4_p1, lambda r: r["bit_len"], lambda r: r["orb_mean_ops"])),
        (f"j=0 mu_6 rho ({p1['j0_mu6_speedup_vs_raw']:.2f}x, a={p1['ols_j0_mu6']['slope']:.2f})", "#10b981", "", group_mean(j0_p1, lambda r: r["bit_len"], lambda r: r["orb_mean_ops"])),
    ]
    draw_log2_panel(46, 72, 326, 290, "Panel 1: Orbit-Quotient W=16 Rho (60 curves)", [12, 14, 16, 18, 20], 4, 12, s1)

    # Panel 2: GLV 2D-BSGS Planted Short-Box vs Cold Uniform & mu_6-Rho (12b..32b)
    j0_p2 = [r for r in p2_rows if r["family"] == "j0_mu6"]
    s2 = [
        (f"j=0 mu_6 rho (cold, a~0.50)", "#6366f1", "4,2", [(r["bit_len"], r["short_rho_mean_ops"]) for r in j0_p2]),
        (f"Cold uniform 2D-BSGS (a={p2['ols_j0_cold_bsgs']['slope']:.2f})", "#ef4444", "", [(r["bit_len"], r["cold_bsgs_mean_ops"]) for r in j0_p2 if not r["is_extended"]]),
        (f"Planted short-box 2D-BSGS (a={p2['ols_j0_short_bsgs']['slope']:.2f})", "#10b981", "", [(r["bit_len"], r["short_bsgs_mean_ops"]) for r in j0_p2]),
    ]
    draw_log2_panel(420, 72, 326, 290, "Panel 2: GLV 2D-BSGS Short-Box vs Cold Uniform", [12, 16, 20, 24, 28, 32], 2, 19, s2)

    # Panel 3: Orbit-Quotient S_3 IC vs Matched Orbit Rho (12b..18b)
    j0_p3 = [r for r in p3_rows if r["family"] == "j0_mu6"]
    j4_p3 = [r for r in p3_rows if r["family"] == "j1728_mu4"]
    s3 = [
        (f"j=0 unq mu_2-IC (a={p3['ols_j0_unq_ic']['slope']:.2f})", "#dc2626", "4,3", group_mean(j0_p3, lambda r: r["bit_len"], lambda r: r["unq_mean_ops"])),
        (f"j=1728 mu_4-IC ({p3['j1728_ic_orbit_compression']:.2f}x, a={p3['ols_j1728_mu4_ic']['slope']:.2f})", "#f59e0b", "", group_mean(j4_p3, lambda r: r["bit_len"], lambda r: r["orb_mean_ops"])),
        (f"j=0 mu_6-IC ({p3['j0_ic_orbit_compression']:.2f}x, a={p3['ols_j0_mu6_ic']['slope']:.2f})", "#7c3aed", "", group_mean(j0_p3, lambda r: r["bit_len"], lambda r: r["orb_mean_ops"])),
        (f"j=0 mu_6-rho (a={p3['ols_j0_mu6_rho']['slope']:.2f}, wins 48/48)", "#10b981", "", group_mean(j0_p3, lambda r: r["bit_len"], lambda r: r["rho_mean_ops"])),
    ]
    draw_log2_panel(794, 72, 326, 290, "Panel 3: Orbit S_3 IC vs Matched Rho (48 curves)", [12, 14, 16, 18], 4, 15, s3)

    proj = p3["secp256k1_projection"]
    lines.append(
        f'<text x="18" y="422" class="sub">secp256k1 (256b) [pcc:unverified]: mu_6-rho W=16 ~ 2^{proj["mu6_rho_w16_log2_ops"]:.2f} ops (O(1) RAM) vs '
        f'mu_6-IC AM-GM LB >= 2^{proj["mu6_ic_amgm_lb_log2_ops"]:.2f} ops (deficit +{proj["mu6_ic_deficit_vs_rho_bits"]:.1f} bits) | '
        f'S_3 descent deg inflation: j=0 (2->6 in u=x^3), j=1728 (2->4 in v=x^2) | Lean 4: 119 theorems, 0 sorry</text>'
    )
    lines.append("</svg>\n")
    return "\n".join(lines)


def build_minimal_pdf(data: dict) -> bytes:
    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    proj = p3["secp256k1_projection"]

    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    rows = [
        ("B", 12, "PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225 (EXP-PGLV-001) [pcc:unverified]"),
        ("R", 8.5, f"Wave 75B Audit | End-to-end Rust zero-dep wall time: {data['wall_s']:.3f} s | Lean 4 v4.34.1: 119 theorems (0 sorry) [pcc:unverified]"),
        ("B", 10, "1. Panel 1: Exact mu_6/mu_4 Algebra & Orbit-Quotient W=16 Pollard Rho (12b..20b, 60 curves) [pcc:unverified]"),
        ("R", 8.5, f"   Algebra: {p1['exact_auto_points']}/{p1['total_alg_points']} exact phi/psi=[lambda]P, {p1['exact_orbit_points']}/{p1['total_alg_points']} exact 6/4/2-orbits, {p1['exact_inv_points']}/{p1['total_alg_points']} u=x^3/v=x^2 inv."),
        ("R", 8.5, f"   Rho solves: {p1['total_rho_verified']}/{p1['total_rho_trials']} verified [k_rec]G == Q (O(1) RAM)."),
        ("R", 8.5, f"   j=0 mu_6 speedup: {p1['j0_mu6_speedup_vs_raw']:.3f}x vs raw (~sqrt(6)=2.449), {p1['j0_mu6_speedup_vs_mu2']:.3f}x vs mu_2 (~sqrt(3)=1.732), alpha={p1['ols_j0_mu6']['slope']:.3f} (R^2={p1['ols_j0_mu6']['r2']:.3f})."),
        ("R", 8.5, f"   j=1728 mu_4 speedup: {p1['j1728_mu4_speedup_vs_raw']:.3f}x vs raw (~2.000), {p1['j1728_mu4_speedup_vs_mu2']:.3f}x vs mu_2 (~1.414), alpha={p1['ols_j1728_mu4']['slope']:.3f} (R^2={p1['ols_j1728_mu4']['r2']:.3f})."),
        ("B", 10, "2. Panel 2: Exact 2D GLV Gauss Decomposition & Short-Box O(N^{1/4}) vs Cold Uniform (12b..32b) [pcc:unverified]"),
        ("R", 8.5, f"   Gauss exactness: {p2['gauss_exact_verified']}/{p2['gauss_scalars_tested']} verified k == k1+k2*lambda mod N, {p2['gauss_within_sqrt_n']}/{p2['gauss_scalars_tested']} within sqrt(N) (fill {p2['mean_box_fill_j0']:.3f}/{p2['mean_box_fill_j1728']:.3f})."),
        ("R", 8.5, f"   Planted short-box (|k1|,|k2|<=N^{{1/4}}): {p2['short_box_bsgs_verified']}/{p2['short_box_trials']} BSGS & {p2['short_box_rho_verified']}/{p2['short_box_trials']} rho verified."),
        ("R", 8.5, f"   Short-box 2D-BSGS slope: j=0 {p2['ols_j0_short_bsgs']['slope']:.3f} ({p2['j0_32b_short_speedup_vs_rho']:.1f}x faster than mu_6-rho at 32b), j=1728 {p2['ols_j1728_short_bsgs']['slope']:.3f} ({p2['j1728_32b_short_speedup_vs_rho']:.1f}x at 32b)."),
        ("R", 8.5, f"   Cold uniform 2D-BSGS (12b..20b): {p2['cold_bsgs_verified']}/{p2['cold_bsgs_trials']} verified, slope j=0 {p2['ols_j0_cold_bsgs']['slope']:.3f} / j=1728 {p2['ols_j1728_cold_bsgs']['slope']:.3f} (Theta(sqrt(N)) RAM)."),
        ("B", 10, "3. Panel 3A: Semaev S_3 Invariant-Descent Audit (u=x^3 for j=0, v=x^2 for j=1728) [pcc:unverified]"),
        ("R", 8.5, f"   j=0 diagonal mu_3-covariance S_3(bx)=b*S_3(x): {p3['s3_j0_diag_exact']}/{p3['s3_j0_triples']} exact; independent non-invariance: {p3['s3_j0_indep_noninv']}/{p3['s3_j0_triples']} (99.98%)."),
        ("R", 8.5, f"   j=0 mu_3^2-norm resultant exact in u=x^3: {p3['s3_j0_resultant_exact_deg6_u']} (deg_x=18 -> deg_u=6 vs 2, tot_u=12 vs 4, tot_x=36: 3x inflation)."),
        ("R", 8.5, f"   j=1728 diagonal mu_2-invariance: {p3['s3_j1728_diag_exact']}/{p3['s3_j1728_triples']} exact; independent non-inv: {p3['s3_j1728_indep_noninv']}/{p3['s3_j1728_triples']}; deg_v=4 (2x inflation): {p3['s3_j1728_resultant_exact_deg4_v']}."),
        ("B", 10, "4. Panel 3B: Live Orbit-Quotient S_3 IC vs Matched Orbit Rho (12b..18b, 48 curves) [pcc:unverified]"),
        ("R", 8.5, f"   Solves: {p3['ic_orb_verified']}/{p3['ic_total_targets']} orb-IC, {p3['ic_unq_verified']}/{p3['ic_total_targets']} unq-IC, {p3['ic_rho_verified']}/{p3['ic_total_targets']} rho verified; S_3=0 on {p3['ic_s3_relations_verified']}/{p3['ic_s3_relations_total']} relations."),
        ("R", 8.5, f"   Orbit IC compression: j=0 mu_6 {p3['j0_ic_orbit_compression']:.3f}x (~3x), j=1728 mu_4 {p3['j1728_ic_orbit_compression']:.3f}x (~2x)."),
        ("R", 8.5, f"   OLS exponents: j=0 mu_6-IC {p3['ols_j0_mu6_ic']['slope']:.3f} / unq {p3['ols_j0_unq_ic']['slope']:.3f}; j=1728 mu_4-IC {p3['ols_j1728_mu4_ic']['slope']:.3f}; generic {p3['ols_generic_mu2_ic']['slope']:.3f} (~2/3)."),
        ("R", 8.5, f"   Head-to-head: orbit-IC loses to matched orbit-rho on 48/48 curves (min ratio {p3['min_ic_vs_rho_ratio']:.2f}x, all_lose={p3['all_curves_ic_lose_to_rho']})."),
        ("B", 10, "5. secp256k1 (256-bit) Projection & Certified Obstruction Verdict [pcc:unverified]"),
        ("R", 8.5, f"   secp256k1 W=16 mu_6-rho: 2^{proj['mu6_rho_w16_log2_ops']:.2f} ops (O(1) RAM) vs raw 2^{proj['raw_rho_log2_ops']:.2f} (saves < 1.3b) / mu_2 2^{proj['mu2_rho_log2_ops']:.2f} (saves < 0.80b)."),
        ("R", 8.5, f"   secp256k1 idealized m=2 mu_6-IC AM-GM lower bound: >= 2^{proj['mu6_ic_amgm_lb_log2_ops']:.2f} ops (deficit +{proj['mu6_ic_deficit_vs_rho_bits']:.2f} bits vs mu_6-rho)."),
        ("R", 8.5, "   Verdict: CM automorphisms (mu_6, mu_4) provide strictly O(1) compression in prime-field rho and S_3 IC; zero sub-sqrt speedup on cold uniform keys."),
    ]

    stream_lines = ["BT"]
    y = 758.0
    for font_tag, size, text in rows:
        font = "/F2" if font_tag == "B" else "/F1"
        stream_lines.append(f"{font} {size} Tf")
        stream_lines.append(f"1 0 0 1 38 {y:.1f} Tm ({esc(text)}) Tj")
        y -= size + 6.2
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
    out.extend(f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode())
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode())
    out.extend(f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode())
    return bytes(out)


def main() -> None:
    data = json.loads(RES_PATH.read_text())
    svg = build_svg(data)
    pdf = build_minimal_pdf(data)
    (BASE / "REPORT.svg").write_text(svg)
    (BASE / "REPORT.pdf").write_bytes(pdf)
    print(f"Wrote REPORT.svg ({len(svg)} bytes) and REPORT.pdf ({len(pdf)} bytes)")


if __name__ == "__main__":
    main()
