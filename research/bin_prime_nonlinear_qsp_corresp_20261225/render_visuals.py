#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-bin-prime-nonlinear-qsp-corresp/results.json.
"""
import json
import math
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
        (repo_root / "benchmarks" / "20261225-bin-prime-nonlinear-qsp-corresp" / "results.json").read_text()
    )
    p1_rows = data["panel1_rows"]
    p2a_rows = data["panel2a_rows"]
    p2b_ms = data["panel2b_msolve_rows"]
    p2b_sum = data["panel2b_summary"]
    p3_ms = data["panel3_msolve_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 790
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="26" class="title">Wave 58B: Non-Linearized &amp; Correspondence-Defined QSP Obstruction Audit on E(F_{2^n}) &amp; E(F_p)</text>',
        '<text x="22" y="42" class="subtitle">BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225 | Resolves LEAD-ICB-quasi-subfield-polynomials &amp; IDEA-20260916-a17f43 | Live msolve 0.11.0 + 111 Lean 4 theorems [pcc:unverified]</text>',
    ]

    # Four 540 x 342 cards in 2x2 grid
    cards = [
        (20, 56, 542, 344),
        (578, 56, 542, 344),
        (20, 416, 542, 354),
        (578, 416, 542, 354),
    ]
    for x, y, w, h in cards:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # ---------------- PANEL A: Composite Collapse vs Prime-Degree F4 Blowup (log10 Macaulay cells)
    px, py, pw, ph = cards[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live msolve 0.11.0 F4 Macaulay Cells: True Subfield vs Non-Linearized / Corresp</text>')
    gx0, gy0, gw, gh = px + 60, py + 42, 464, 212
    # Log10 scale from 10^3 to 10^7
    y_min, y_max = 3.0, 7.0
    def y_log(val: float) -> float:
        lv = math.log10(max(val, 1000.0))
        return gy0 + gh - (lv - y_min) / (y_max - y_min) * gh

    for lv in [3, 4, 5, 6, 7]:
        yy = y_log(10 ** lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{lv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Groups: n=12, n=14, n=16 (Composite true vs rand) + n=11, n=13 (Prime lin vs Tr(x^7) vs Rat)
    groups = [
        ("n=12*", [(p1_rows[0]["true_subfield_peak_cells"], "#059669"), (p1_rows[0]["random_subspace_peak_cells"], "#64748b")]),
        ("n=14*", [(p1_rows[1]["true_subfield_peak_cells"], "#059669"), (p1_rows[1]["random_subspace_peak_cells"], "#64748b")]),
        ("n=16*", [(p1_rows[2]["true_subfield_peak_cells"], "#059669"), (p1_rows[2]["random_subspace_peak_cells"], "#64748b")]),
        ("n=11p", [
            (next(r["peak_cells"] for r in p2b_ms if r["n"] == 11 and r["encoding"] == "linearized_subspace"), "#2563eb"),
            (next(r["peak_cells"] for r in p2b_ms if r["n"] == 11 and r["encoding"] == "nonlinear_tr_x7"), "#d97706"),
            (next(r["peak_cells"] for r in p2b_ms if r["n"] == 11 and r["encoding"] == "rational_correspondence"), "#dc2626"),
        ]),
        ("n=13p", [
            (next(r["peak_cells"] for r in p2b_ms if r["n"] == 13 and r["encoding"] == "linearized_subspace"), "#2563eb"),
            (next(r["peak_cells"] for r in p2b_ms if r["n"] == 13 and r["encoding"] == "nonlinear_tr_x7"), "#d97706"),
            (next(r["peak_cells"] for r in p2b_ms if r["n"] == 13 and r["encoding"] == "rational_correspondence"), "#dc2626"),
        ]),
    ]
    gstep = gw / len(groups)
    # Divider between composite and prime
    div_x = gx0 + 3 * gstep
    svg.append(f'<line x1="{div_x:.1f}" y1="{gy0}" x2="{div_x:.1f}" y2="{gy0+gh}" stroke="#94a3b8" stroke-dasharray="4,3"/>')
    for gi, (gname, bars) in enumerate(groups):
        cx = gx0 + (gi + 0.5) * gstep
        bw = 20 if len(bars) == 2 else 17
        tot_w = len(bars) * (bw + 3) - 3
        x0 = cx - tot_w / 2.0
        for bi, (val, col) in enumerate(bars):
            bx = x0 + bi * (bw + 3)
            by = y_log(val)
            bh = gy0 + gh - by
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(gname)}</text>')
    # Ratio annotations
    svg.append(f'<text x="{gx0+1.5*gstep:.1f}" y="{gy0+14}" text-anchor="middle" class="note" style="fill:#047857;font-weight:700">47x–61x True-Subfield Collapse (100% parity)</text>')
    svg.append(f'<text x="{gx0+4.0*gstep:.1f}" y="{gy0+14}" text-anchor="middle" class="note" style="fill:#b91c1c;font-weight:700">11.5x–34.7x Corresp Blowup</text>')

    ly = gy0 + gh + 32
    leg_a = [("#059669", "True F_{2^k}"), ("#64748b", "Rand k-sub"), ("#2563eb", "Prime V_lin"), ("#d97706", "Tr(x^7)=0"), ("#dc2626", "Rat Corresp")]
    lx = gx0
    for col, txt in leg_a:
        svg.append(f'<rect x="{lx}" y="{ly}" width="9" height="9" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+12}" y="{ly+8}" class="note">{esc(txt)}</text>')
        lx += 91
    svg.append(f'<text x="{gx0}" y="{ly+24}" class="note">*Composite n=2k (beta=0); p=Prime degree (no subfield). All solves exact, 0 timeouts.</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Peak Macaulay Cells (log10)</text>')

    # ---------------- PANEL B: Prime Degrees n=53..131 HKPYY Cost vs Tau-Rho
    px, py, pw, ph = cards[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Exact Prime-Degree Euler–Petit Census (17 Primes n = 53..131)</text>')
    gx0, gy0, gw, gh = px + 56, py + 42, 466, 212
    x_min_n, x_max_n = 50.0, 134.0
    y_min_b, y_max_b = 0.0, 140.0
    def x_n(n: float) -> float:
        return gx0 + (n - x_min_n) / (x_max_n - x_min_n) * gw
    def y_bits(b: float) -> float:
        return gy0 + gh - (b - y_min_b) / (y_max_b - y_min_b) * gh

    for bv in [0, 35, 70, 105, 140]:
        yy = y_bits(bv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{bv}</text>')
    for nv in [53, 73, 89, 107, 127, 131]:
        xx = x_n(nv)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{nv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Polylines: HKPYY (beta=3/4), Best F2-divisor optimistic floor, Tau-Rho
    pts_hk = " ".join(f"{x_n(r['n']):.1f},{y_bits(r['hkpyy_cost_bits_beta075']):.1f}" for r in p2a_rows)
    pts_f2 = " ".join(f"{x_n(r['n']):.1f},{y_bits(min(r['hkpyy_cost_exp_best_f2_div']*r['n'], 138.0)):.1f}" for r in p2a_rows)
    pts_rh = " ".join(f"{x_n(r['n']):.1f},{y_bits(r['rho_cost_bits']):.1f}" for r in p2a_rows)
    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.1" points="{pts_hk}"/>')
    svg.append(f'<polyline fill="none" stroke="#d97706" stroke-width="1.6" stroke-dasharray="4,2" points="{pts_f2}"/>')
    svg.append(f'<polyline fill="none" stroke="#059669" stroke-width="2.1" points="{pts_rh}"/>')
    for r in p2a_rows:
        cx, cy_h = x_n(r["n"]), y_bits(r["hkpyy_cost_bits_beta075"])
        col = "#dc2626" if r["artin_primitive"] else "#7c3aed"
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy_h:.1f}" r="3.1" fill="{col}"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{y_bits(r["rho_cost_bits"]):.1f}" r="2.6" fill="#059669"/>')

    # ECC2K-130 annotation
    x131 = x_n(131)
    y131_h = y_bits(126.0)
    y131_r = y_bits(60.81)
    svg.append(f'<line x1="{x131:.1f}" y1="{y131_h+4:.1f}" x2="{x131:.1f}" y2="{y131_r-4:.1f}" stroke="#0f172a" stroke-width="1" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{x131-8:.1f}" y="{(y131_h+y131_r)/2:.1f}" text-anchor="end" class="note" style="font-weight:700;fill:#0f172a">ECC2K-130: +65.2b gap</text>')
    svg.append(f'<text x="{x131-8:.1f}" y="{(y131_h+y131_r)/2+12:.1f}" text-anchor="end" class="note">(2^126.0 vs 2^60.8 rho)</text>')

    ly = gy0 + gh + 32
    svg.append(f'<line x1="{gx0}" y1="{ly+4}" x2="{gx0+16}" y2="{ly+4}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+20}" y="{ly+8}" class="note">HKPYY (beta&gt;=3/4, exp&gt;=0.96)</text>')
    svg.append(f'<line x1="{gx0+176}" y1="{ly+4}" x2="{gx0+192}" y2="{ly+4}" stroke="#d97706" stroke-width="1.8" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{gx0+196}" y="{ly+8}" class="note">Best F_2-div (omega=1 floor)</text>')
    svg.append(f'<line x1="{gx0+348}" y1="{ly+4}" x2="{gx0+364}" y2="{ly+4}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+368}" y="{ly+8}" class="note">Tau-Rho O(2^(n/2))</text>')
    svg.append(f'<text x="{gx0}" y="{ly+24}" class="note">8/17 Artin-primitive primes (red): 0 nontrivial F_2 divisors; 9/17 non-primitive (purple) still &gt;= 0.66n &gt; rho.</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Attack Cost (log2 ops)</text>')

    # ---------------- PANEL C: Relation-Yield Null Parity Across ALL 10 Families (Binary + Prime)
    px, py, pw, ph = cards[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Relation-Yield Null Parity (Mean |Z| vs Matched Random, m=2 &amp; m=3)</text>')
    gx0, gy0, gw, gh = px + 56, py + 42, 466, 206
    z_max = 2.5
    def y_z(z: float) -> float:
        return gy0 + gh - (z / z_max) * gh
    for zv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        yy = y_z(zv)
        cls = "grid" if zv != 2.0 else ""
        if zv == 2.0:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="5,3"/>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:.1f}</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_z(2.0)-4:.1f}" text-anchor="end" class="note" style="fill:#dc2626;font-weight:700">|Z| = 2.0 significance threshold</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    fams = [
        ("Tr(x^7)", p2b_sum["per_family_mean_abs_z"]["trace_power"]["m2"], p2b_sum["per_family_mean_abs_z"]["trace_power"]["m3"], "bin"),
        ("NonLin", p2b_sum["per_family_mean_abs_z"]["sparse_nonlinear_qsp"]["m2"], p2b_sum["per_family_mean_abs_z"]["sparse_nonlinear_qsp"]["m3"], "bin"),
        ("Dickson", p2b_sum["per_family_mean_abs_z"]["dickson_chebyshev"]["m2"], p2b_sum["per_family_mean_abs_z"]["dickson_chebyshev"]["m3"], "bin"),
        ("RatMap", p2b_sum["per_family_mean_abs_z"]["rational_correspondence"]["m2"], p2b_sum["per_family_mean_abs_z"]["rational_correspondence"]["m3"], "bin"),
        ("2-Iso", p2b_sum["per_family_mean_abs_z"]["elliptic_correspondence"]["m2"], p2b_sum["per_family_mean_abs_z"]["elliptic_correspondence"]["m3"], "bin"),
        ("PowRes", p3_sum["per_family_mean_abs_z"]["power_residue"]["m2"], p3_sum["per_family_mean_abs_z"]["power_residue"]["m3"], "fp"),
        ("FpDick", p3_sum["per_family_mean_abs_z"]["dickson_chebyshev"]["m2"], p3_sum["per_family_mean_abs_z"]["dickson_chebyshev"]["m3"], "fp"),
        ("FpRat", p3_sum["per_family_mean_abs_z"]["rational_image"]["m2"], p3_sum["per_family_mean_abs_z"]["rational_image"]["m3"], "fp"),
        ("FpIso", p3_sum["per_family_mean_abs_z"]["isogeny_pullback"]["m2"], p3_sum["per_family_mean_abs_z"]["isogeny_pullback"]["m3"], "fp"),
        ("FpInt", p3_sum["per_family_mean_abs_z"]["x_interval"]["m2"], p3_sum["per_family_mean_abs_z"]["x_interval"]["m3"], "fp"),
    ]
    fstep = gw / len(fams)
    div_x = gx0 + 5 * fstep
    svg.append(f'<line x1="{div_x:.1f}" y1="{gy0}" x2="{div_x:.1f}" y2="{gy0+gh}" stroke="#94a3b8" stroke-dasharray="4,3"/>')
    for fi, (fname, z2, z3, kind) in enumerate(fams):
        cx = gx0 + (fi + 0.5) * fstep
        c2 = "#2563eb" if kind == "bin" else "#7c3aed"
        c3 = "#60a5fa" if kind == "bin" else "#c4b5fd"
        for off, zv, col in [(-11.5, z2, c2), (1.5, z3, c3)]:
            by = y_z(zv)
            bh = gy0 + gh - by
            svg.append(f'<rect x="{cx+off:.1f}" y="{by:.1f}" width="11" height="{bh:.1f}" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(fname)}</text>')

    svg.append(f'<text x="{gx0+2.5*fstep:.1f}" y="{gy0+14}" text-anchor="middle" class="note" style="font-weight:700;fill:#1d4ed8">Binary E(F_{{2^n}}) (10 curves)</text>')
    svg.append(f'<text x="{gx0+7.5*fstep:.1f}" y="{gy0+14}" text-anchor="middle" class="note" style="font-weight:700;fill:#6d28d9">Prime E(F_p) (28 curves)</text>')
    ly = gy0 + gh + 32
    for lx, col, txt in [(gx0, "#2563eb", "Binary m=2"), (gx0+90, "#60a5fa", "Binary m=3"), (gx0+180, "#7c3aed", "Prime F_p m=2"), (gx0+285, "#c4b5fd", "Prime F_p m=3")]:
        svg.append(f'<rect x="{lx}" y="{ly}" width="9" height="9" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+12}" y="{ly+8}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0}" y="{ly+24}" class="note">All 10 structured families obey |V|&lt;=deg_alg, exact deg(P_B)==|B| over F_p, and mean |Z| &lt;= 1.18 &lt; 2.0.</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Pooled Mean |Z| vs Random Null</text>')

    # ---------------- PANEL D: Prime-Field F_p msolve S_3 Blowup + Formal Verification Summary
    px, py, pw, ph = cards[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Prime-Field E(F_p) S_3 + Membership F4 Blowup &amp; Lean 4 Closure</text>')
    gx0, gy0, gw, gh = px + 60, py + 42, 462, 165
    y_max_c = 7000.0
    def y_cell(c: float) -> float:
        return gy0 + gh - (c / y_max_c) * gh
    for cv in [0, 1500, 3000, 4500, 6000]:
        yy = y_cell(cv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{cv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    lbl_map = [
        ("B=4", "fp_s3_vanishing_B4", "#2563eb"),
        ("B=6", "fp_s3_vanishing_B6", "#2563eb"),
        ("B=8", "fp_s3_vanishing_B8", "#2563eb"),
        ("B=10", "fp_s3_vanishing_B10", "#2563eb"),
        ("B=12", "fp_s3_vanishing_B12", "#1d4ed8"),
        ("Dick3(4)", "fp_s3_dickson3_corresp_I4", "#d97706"),
        ("Pow3(4)", "fp_s3_powres3_corresp_S4", "#dc2626"),
    ]
    bstep = gw / len(lbl_map)
    for bi, (short_l, key, col) in enumerate(lbl_map):
        row = next(r for r in p3_ms if r["label"] == key)
        cx = gx0 + (bi + 0.5) * bstep
        by = y_cell(row["peak_cells"])
        bh = gy0 + gh - by
        svg.append(f'<rect x="{cx-18:.1f}" y="{by:.1f}" width="36" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick" style="font-weight:700">{row["peak_cells"]}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{short_l}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Peak Macaulay Cells (F_p)</text>')

    # Formal Verification + Closure summary card inside bottom of Panel D
    bx, by = gx0 - 6, gy0 + gh + 26
    svg.append(f'<rect x="{bx}" y="{by}" width="{gw+8}" height="96" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{bx+10}" y="{by+16}" class="note" style="font-weight:700;fill:#0f172a">Constructive Lean 4 (v4.34.1) &amp; Lead Closure Summary [pcc:unverified]:</text>')
    svg.append(f'<text x="{bx+10}" y="{by+32}" class="note">• 111 proved theorems, 0 sorry, 0 axiom, 0 native_decide (standard axioms only, 10.8 s build).</text>')
    svg.append(f'<text x="{bx+10}" y="{by+47}" class="note">• Proved: |Roots(f)|&lt;=deg(f), |phi(S)|&lt;=|S|, |phi^-1(S)|&lt;=d|S|, gcd(2^n0-1, 2^n-1)=1 (n prime).</text>')
    svg.append(f'<text x="{bx+10}" y="{by+62}" class="note">• Proved: F_p Frobenius triviality (a^p=a =&gt; p-poly collapses to c*x, 0 nontrivial subspaces).</text>')
    svg.append(f'<text x="{bx+10}" y="{by+77}" class="note">• E(F_p) rho: 112/112 verified solves across 28 prime-order curves (transfers_to_prime_field_fp=false).</text>')
    svg.append(f'<text x="{bx+10}" y="{by+90}" class="note" style="font-weight:700;fill:#b91c1c">• Verdict: LEAD-ICB-quasi-subfield-polynomials &amp; IDEA-20260916-a17f43 CLOSED_OBSTRUCTED.</text>')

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
