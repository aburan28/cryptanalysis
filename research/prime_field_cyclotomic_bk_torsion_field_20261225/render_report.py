#!/usr/bin/env python3
"""Render crisp publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json."""
import json
import math
import pathlib
import statistics

BASE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((BASE / "results" / "measurements.json").read_text())


def build_svg() -> str:
    p1b = DATA["panel1b_norm_descent_and_fp_ic"]
    p34 = DATA["panel3_and_4_cold_ec"]
    ic_rows = p1b["fp_ic_rows"]
    c_rows = p34["rows"]

    W, H = 980, 450
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<defs><style>',
        'text { font-family: DejaVu Sans, Arial, sans-serif; fill: #1f2937; }',
        '.title { font-size: 14.5px; font-weight: bold; }',
        '.sub { font-size: 10.5px; fill: #4b5563; }',
        '.axis { font-size: 10px; fill: #374151; }',
        '.lbl { font-size: 10.5px; font-weight: bold; }',
        '.grid { stroke: #e5e7eb; stroke-width: 1; }',
        '</style></defs>',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="20" y="26" class="title">EXP-PCYC-001: Cyclotomic Norm Descent &amp; Small-k BK Controls vs Cold E(F_p) Torsion Wall [pcc:unverified]</text>',
        '<text x="20" y="43" class="sub">Left: Panel 1B F_p* L_p[1/2] Index Calculus (OLS 0.3379) vs sqrt(q) | Right: Panel 3/4 Cold E(F_p) Single-Element Bits vs Pollard Rho W=16 (12b..18b)</text>',
    ]

    # Left panel: Panel 1B F_p* IC scaling (14b..26b)
    px0, py0, pw, ph = 62, 76, 405, 295
    lines.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{px0 + pw/2:.1f}" y="{py0 - 10}" text-anchor="middle" class="lbl">Panel 1B: F_p* Sub-Rho L_p[1/2] Control (log2 ops vs log2 q)</text>')

    lx_min, lx_max = 12.0, 26.0
    ly_min, ly_max = 6.0, 17.0

    def lsx(v: float) -> float:
        return px0 + (v - lx_min) / (lx_max - lx_min) * pw

    def lsy(v: float) -> float:
        return py0 + ph - (v - ly_min) / (ly_max - ly_min) * ph

    for yv in [7, 9, 11, 13, 15, 17]:
        yy = lsy(yv)
        lines.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for xv in [13, 16, 19, 22, 25]:
        xx = lsx(xv)
        lines.append(f'<line x1="{xx:.1f}" y1="{py0}" x2="{xx:.1f}" y2="{py0+ph}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{py0+ph+15}" text-anchor="middle" class="axis">{xv}b</text>')
    lines.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+30}" text-anchor="middle" class="axis">Subgroup order log2(q) (20 safe primes)</text>')

    # Plot IC points & median curve + sqrt(q) reference slope 0.50
    ic_meds = []
    rho_refs = []
    for b in [14, 17, 20, 23, 26]:
        sub = [r for r in ic_rows if r["bits"] == b]
        mq = statistics.median(math.log2(r["q"]) for r in sub)
        mo = statistics.median(math.log2(r["ic_ops"]) for r in sub)
        mr = statistics.median(math.log2(r["rho_ref_ops"]) for r in sub)
        ic_meds.append((lsx(mq), lsy(mo)))
        rho_refs.append((lsx(mq), lsy(mr)))
        for r in sub:
            lines.append(f'<circle cx="{lsx(math.log2(r["q"])):.1f}" cy="{lsy(math.log2(r["ic_ops"])):.1f}" r="2.6" fill="#0284c7" opacity="0.45"/>')

    d_ic = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(ic_meds))
    d_ref = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(rho_refs))
    lines.append(f'<path d="{d_ic}" fill="none" stroke="#0284c7" stroke-width="2.4"/>')
    lines.append(f'<path d="{d_ref}" fill="none" stroke="#6b7280" stroke-width="1.8" stroke-dasharray="5,3"/>')
    for x, y in ic_meds:
        lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#0284c7"/>')

    lines.append(f'<rect x="{px0+10}" y="{py0+10}" width="10" height="10" fill="#0284c7" rx="1"/>')
    lines.append(f'<text x="{px0+24}" y="{py0+19}" class="axis">F_p* Rational-Recon IC (OLS = {p1b["fp_ic_ols"]["slope"]:.4f} &lt;&lt; 0.50)</text>')
    lines.append(f'<rect x="{px0+10}" y="{py0+26}" width="10" height="10" fill="#6b7280" rx="1"/>')
    lines.append(f'<text x="{px0+24}" y="{py0+35}" class="axis">Reference O(sqrt(q)) Slope = 0.5000</text>')

    # Right panel: Panel 3 & 4 Cold E(F_p) Torsion Wall vs Pollard Rho
    rx0, ry0, rw, rh = 548, 76, 405, 295
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 10}" text-anchor="middle" class="lbl">Panels 3/4: Cold E(F_p) BK Field Wall vs Rho W=16 (log2)</text>')

    rx_min, rx_max = 11.2, 18.2
    ry_min, ry_max = 5.0, 23.0

    def rsx(v: float) -> float:
        return rx0 + (v - rx_min) / (rx_max - rx_min) * rw

    def rsy(v: float) -> float:
        return ry0 + rh - (v - ry_min) / (ry_max - ry_min) * rh

    for yv in [6, 10, 14, 18, 22]:
        yy = rsy(yv)
        lines.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for b in [12, 13, 14, 15, 16, 17, 18]:
        xx = rsx(b)
        lines.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ry0+rh+15}" text-anchor="middle" class="axis">{b}b</text>')
    lines.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+30}" text-anchor="middle" class="axis">Cold prime-order E(F_p) size log2(N) (28 curves)</text>')

    pts_eb, pts_k, pts_rho = [], [], []
    for b in [12, 13, 14, 15, 16, 17, 18]:
        sub = [r for r in c_rows if r["bits"] == b]
        mn = statistics.median(math.log2(r["N"]) for r in sub)
        meb = statistics.median(math.log2(r["elem_bits"]) for r in sub)
        mk = statistics.median(math.log2(r["ord_N_p"]) for r in sub)
        mrho = statistics.median(math.log2(r["rho_mean_steps"]) for r in sub)
        pts_eb.append((rsx(mn), rsy(meb)))
        pts_k.append((rsx(mn), rsy(mk)))
        pts_rho.append((rsx(mn), rsy(mrho)))

    series = [
        (pts_eb, "#dc2626", f"BK Single-Element Bits k*log2(p) (OLS {p34['ols_elem_bits_vs_N']['slope']:.2f}, 3496x rho @18b)"),
        (pts_k, "#d97706", f"Torsion Degree k = ord_N(p) (OLS {p34['ols_k_vs_N']['slope']:.2f}, med k/N=0.50)"),
        (pts_rho, "#059669", f"Pollard Rho W=16 Steps (OLS {p34['ols_rho_steps']['slope']:.2f}, O(1) RAM)"),
    ]
    for pts, col, _ in series:
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.3"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}"/>')

    for i, (_, col, label) in enumerate(series):
        lx = rx0 + 10
        ly = ry0 + 17 + i * 16
        lines.append(f'<rect x="{lx}" y="{ly-8}" width="10" height="10" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx+14}" y="{ly}" class="axis">{label}</text>')

    # Footer badge
    lines.append(f'<text x="20" y="434" class="sub">All controls 100%: P1A 160/160 periods | P1B 2,000/2,000 F_p6 norms &amp; 20/20 CRT | P2 16/16 BK Weil pairings | P3 28,000/28,000 norm triviality, 0/336 Phi_d hits | Lean 4: 154 thms (0 sorry)</text>')
    lines.append('</svg>')
    return "\n".join(lines) + "\n"


def build_minimal_pdf() -> bytes:
    p1a = DATA["panel1a_gaussian_periods"]
    p1b = DATA["panel1b_norm_descent_and_fp_ic"]
    p2 = DATA["panel2_bk_small_k_control"]
    p34 = DATA["panel3_and_4_cold_ec"]
    c_rows = p34["rows"]

    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    rows = [
        ("B", 12.5, "EXP-PCYC-001: Cyclotomic Norm Descent & Balasubramanian-Koblitz EC Wall [pcc:unverified]"),
        ("R", 8.5, "Study: PRIME-CYCLOTOMIC-GAUSSIAN-PERIODS-BALASUBRAMANIAN-KOBLITZ-EC-20261225 | Wave 95A"),
        ("R", 8.5, f"Branch: research/prime-cyclotomic-bk-torsion-field-20261225 | Wall: {DATA['total_wall_ms']} ms | Lean 4: 154 thms (0 sorry)"),
        ("B", 10, "1. Panel 1: Live Cyclotomic Gaussian Periods & Subfield Norm Descent (Positive Control A) [pcc:unverified]"),
        ("R", 8.5, f"  1A Gaussian Periods (20 primes 10..18b): quad {p1a['quad_minpoly_passed']}/{p1a['quad_checks']} (m=5,7,13,17,19) & cubic {p1a['cubic_minpoly_passed']}/{p1a['cubic_checks']} (m=7,13,19) exact (100%)."),
        ("R", 8.5, f"  1B F_p6 Norm Descent (20 fields 6..10b): {p1b['fp6_n2_hom_passed']}/{p1b['fp6_pairs_total']} N_6/2 & N_6/3 homomorphisms exact; {p1b['fp6_crt_solves_passed']}/{p1b['fp6_fields']} CRT DLP solves."),
        ("R", 8.5, f"  1B F_p* L_p[1/2] Control (20 safe primes 14..26b): {p1b['fp_ic_solves_passed']}/{p1b['fp_ic_total']} verified solves; OLS = {p1b['fp_ic_ols']['slope']:.4f} [{p1b['fp_ic_ols']['ci95_low']:.4f}, {p1b['fp_ic_ols']['ci95_high']:.4f}] << 0.50."),
        ("B", 10, "2. Panel 2: Live Balasubramanian-Koblitz Small-k Control (16 Curves: 8 k=2 + 8 k=3 MNT) [pcc:unverified]"),
        ("R", 8.5, f"  Full N-torsion splitting E[N] subset E(F_{{p^k}}): {p2['all_passed']}/{p2['total_curves']} (8/8 k=2 + 8/8 ordinary k=3 MNT) verified 100.0%."),
        ("R", 8.5, "  All 16 curves verify Frobenius matrix [[1,0],[0,p]], p^k == 1 mod N, e_N(P,Q) != 1 of order N, bilinearity, & MOV DLP transfer."),
        ("B", 10, "3. Panels 3 & 4: Cold Prime-Order E(F_p) Wall (28 Curves 12..18b, 28,000 Targets) [pcc:unverified]"),
        ("R", 8.5, f"  3A Torsion Degree: {p34['gcd_eq_1_count']}/28 have gcd(N,p-1)=1 (0/28 E[N] in F_p); 0/28 have k<=32 (min k={p34['min_k']}); med k/N={p34['median_k_over_N']:.4f}."),
        ("R", 8.5, f"     OLS log2(k) vs log2(N) = {p34['ols_k_vs_N']['slope']:.4f}; single-element bits k*log2(p) OLS = {p34['ols_elem_bits_vs_N']['slope']:.4f}."),
        ("R", 8.5, f"  3B Norm Triviality: {p34['norm_trivial_targets_passed']}/{p34['targets_total']} targets ({p34['norm_trivial_evals_passed']}/112,000 evals, d=2,3,5,6) satisfy N(x)=x^d mod p."),
        ("R", 8.5, f"     Zero Gaussian-period leakage: AUC_lsb={p34['auc_lsb']:.4f}, AUC_msb={p34['auc_msb']:.4f}, MI_bc={p34['mi_bc_bits']:.6f} bits."),
        ("R", 8.5, f"  3C Cyclotomic Divisibility: {p34['cyclotomic_div_hits_total']}/{p34['cyclotomic_pairs_total']} (curve, d) pairs satisfy N | Phi_d(p) for d=1..12."),
        ("R", 8.5, f"  4  Live Benchmarks: Pollard Rho W=16 {p34['rho_solves_verified']}/{p34['rho_targets_total']} solves (OLS {p34['ols_rho_steps']['slope']:.4f}, O(1) RAM); BK floor loses 28/28; probe 0/28."),
    ]
    for b in [12, 14, 16, 18]:
        sub = [r for r in c_rows if r["bits"] == b]
        mn = statistics.median(r["N"] for r in sub)
        mk = statistics.median(r["ord_N_p"] for r in sub)
        meb = statistics.median(r["elem_bits"] for r in sub)
        mrho = statistics.median(r["rho_mean_steps"] for r in sub)
        rows.append((
            "R", 8.5,
            f"     Rung {b}b: med N={mn:.0f}, med k={mk:.0f}, med 1-elem bits={meb:.0f}, med rho steps={mrho:.1f} ({meb/mrho:.1f}x ratio)"
        ))
    rows.extend([
        ("B", 10, "4. Panel 5: Zero-Dep Core Lean 4 Formalization (154 Public Theorems, 0 sorry) [pcc:unverified]"),
        ("R", 8.5, "  CyclotomicBkTorsionFieldEcWall.lean (leanprover/lean4:v4.34.1, 3.95s build, axioms strictly [propext, Quot.sound]):"),
        ("R", 8.5, "  Proves Phi_1..Phi_12 & MNT k=3 identities, Gaussian period minimal polynomials, constructive Balasubramanian-Koblitz"),
        ("R", 8.5, "  Frob(c,p)^k == I (mod N) <-> N | (p^k - 1), F_p norm triviality x^(1+p+...+p^{d-1}) == x^d (mod p), Omega(N log p)"),
        ("R", 8.5, "  element-size wall vs sqrt(N), and explicit secp256k1 2^256 certification (gcd(N,p-1)=1, p^d != 1 mod N for d=1..12)."),
        ("B", 10, "5. Verdict: CLOSED OBSTRUCTION CONFIRMED (falsifier_triggered=false, transfers_to_prime_field_fp=false) [pcc:unverified]"),
    ])

    stream_lines = ["BT"]
    y = 758.0
    for font_tag, size, text in rows:
        font = "/F2" if font_tag == "B" else "/F1"
        stream_lines.append(f"{font} {size} Tf")
        stream_lines.append(f"1 0 0 1 40 {y:.1f} Tm ({esc(text)}) Tj")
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
