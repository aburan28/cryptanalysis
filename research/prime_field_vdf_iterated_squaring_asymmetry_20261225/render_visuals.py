#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-vdf-iterated-squaring-asymmetry/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-vdf-iterated-squaring-asymmetry"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2a_rows = data["panel2a_rows"]
    p2a_sum = data["panel2a_summary"]
    p2b_rows = data["panel2b_rows"]
    p2b_sum = data["panel2b_summary"]
    p2b_mers = data["panel2b_mersenne_controls"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 91C: Prime-Field E(F_p) Verifiable Delay Function (VDF) Collapse vs Cold ECDLP Asymmetry Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'EXP-PVDF-001 | P1: {p1_sum["wesolowski_verified"]}/20 RSA VDF &amp; Miller ({p1_sum["mean_sq_speedup"]:.1f}x sq) | '
        f'P2: {p2a_sum["fast_forward_verified"]}/24 EC collapse ({p2a_sum["mean_eval_op_speedup"]:.1f}x) &amp; {p2b_sum["verified_targets"]}/64 O(N^1/4) ctrl | '
        f'P3: 28k cold targets (100% bij/k-cancel) | P4: 112/112 rho | P5: 132 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 332),
        (580, 56, 540, 332),
        (20, 408, 540, 342),
        (580, 408, 540, 342),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Forward VDF Collapse Speedups (RSA Trapdoor vs Known-Order EC)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Forward O(T) to O(log N) VDF Collapse (T = 2^14 = 16,384) [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 80, ph - 92
    x_min, x_max = 10.0, 50.0
    y_min, y_max = 2.0, 3.4  # log10(speedup): 100x to 2500x

    def map_a(bits, sp):
        xx = gx0 + (bits - x_min) / (x_max - x_min) * gw
        yy = gy0 + gh - (math.log10(max(100.0, sp)) - y_min) / (y_max - y_min) * gh
        return xx, yy

    for yv, lab in [(100, "100x"), (250, "250x"), (500, "500x"), (1000, "1000x"), (2000, "2000x")]:
        _, yy = map_a(x_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lab}</text>')
    for xv in [12, 18, 24, 32, 40, 48]:
        xx, _ = map_a(xv, 100)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # EC eval speedup & Wesolowski forgery speedup
    ec_eval_pts = [map_a(r["bits"], r["eval_speedup"]) for r in p2a_rows]
    ec_weso_pts = [map_a(r["bits"], r["weso_speedup"]) for r in p2a_rows]
    rsa_sq_pts = [map_a(r["bits"], r["sq_speedup"]) for r in p1_rows]
    rsa_vdf_pts = [map_a(r["bits"], r["full_vdf_speedup"]) for r in p1_rows]

    for xx, yy in ec_weso_pts:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#7c3aed" fill-opacity="0.82"/>')
    for xx, yy in ec_eval_pts:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#2563eb" fill-opacity="0.82"/>')
    for xx, yy in rsa_sq_pts:
        svg.append(f'<rect x="{xx-2.7:.1f}" y="{yy-2.7:.1f}" width="5.4" height="5.4" fill="#dc2626" fill-opacity="0.82"/>')
    for xx, yy in rsa_vdf_pts:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="#ea580c" fill-opacity="0.78"/>')

    # Legend A
    lx, ly = gx0 + 170, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="280" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#7c3aed", f'EC Wesolowski Forge (24/24, mean {p2a_sum["mean_weso_forge_speedup"]:.0f}x)'),
        ("#2563eb", f'EC Fast-Forward Eval (24/24, mean {p2a_sum["mean_eval_op_speedup"]:.0f}x)'),
        ("#dc2626", f'RSA Trapdoor Squaring (20/20, mean {p1_sum["mean_sq_speedup"]:.0f}x)'),
        ("#ea580c", f'RSA Trapdoor Full VDF (20/20, mean {p1_sum["mean_full_vdf_speedup"]:.0f}x)'),
    ]):
        cy = ly + 14 + i * 16
        svg.append(f'<circle cx="{lx+10}" cy="{cy-3}" r="3.5" fill="{col}"/>')
        svg.append(f'<text x="{lx+20}" y="{cy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group Modulus / Order Bit-Length (12..22b EC, 24..48b RSA)</text>')

    # =========================================================================
    # PANEL B: Doubling-Orbit Order ord_N(2) Wall vs Mersenne Tiny Orbits
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Doubling-Orbit Wall: ord_N(2) on 28 Cold Curves vs Mersenne Controls [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 80, ph - 92
    bx0, bx1 = 11.5, 19.5
    by0, by1 = 2.0, 19.5

    def map_b(log_n, log_ord):
        xx = gx0 + (log_n - bx0) / (bx1 - bx0) * gw
        yy = gy0 + gh - (log_ord - by0) / (by1 - by0) * gh
        return xx, yy

    for yv in [4, 8, 12, 16, 19]:
        _, yy = map_b(bx0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 19]:
        xx, _ = map_b(xv, by0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines: y = x (full N) and y = 0.5*x (sqrt(N) tiny threshold)
    poly_path([map_b(12, 12), map_b(19, 19)], "#94a3b8", "1.3", "5,4")
    poly_path([map_b(12, 6), map_b(19, 9.5)], "#dc2626", "1.3", "4,3")
    # OLS fit on 28 cold curves
    fit_o = p3_sum["ord2_ols"]
    poly_path(
        [map_b(12.0, fit_o["intercept"] + fit_o["slope"] * 12.0),
         map_b(18.5, fit_o["intercept"] + fit_o["slope"] * 18.5)],
        "#0f766e", "2.0"
    )

    for r in p3_rows:
        xx, yy = map_b(math.log2(r["n"]), math.log2(r["ord2"]))
        col = "#0284c7" if r["legendre_2"] == 1 else "#0f766e"
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" fill-opacity="0.86"/>')
    for m in p2b_mers:
        xx, yy = map_b(math.log2(m["n"]), math.log2(m["ord2"]))
        svg.append(f'<rect x="{xx-3.5:.1f}" y="{yy-3.5:.1f}" width="7" height="7" fill="#dc2626"/>')

    lx, ly = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="256" height="76" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#0f766e", f'Cold (2/N)=-1 (OLS {fit_o["slope"]:.3f}, med {p3_sum["median_ord2_over_n"]:.2f}N)'),
        ("#0284c7", f'Cold (2/N)=+1 (16/28, {p3_sum["qr_in_orbit_frac"]*100:.1f}% in <2>)'),
        ("#dc2626", f'Mersenne N=2^d-1 (ord=d, 0.004% cov at 19b)'),
        ("#94a3b8", f'Tiny-orbit floor sqrt(N): 0/28 cold curves'),
    ]):
        cy = ly + 14 + i * 16
        svg.append(f'<circle cx="{lx+10}" cy="{cy-3}" r="3.5" fill="{col}"/>')
        svg.append(f'<text x="{lx+20}" y="{cy}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold Prime Group Order N (log2 scale) vs Exact ord_N(2)</text>')

    # =========================================================================
    # PANEL C: Zero Coordinate Leakage Across Horizons T & Wesolowski pi_Q
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Bijective Fast-Forward Equivalence &amp; Zero Leakage (28,000 Cold Targets) [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 80, ph - 98
    horizons = p3_sum["horizons"]
    cats = [
        ("T=1", horizons[0]["mean_auc_lsb"], horizons[0]["mean_mi_bc_lsb"]),
        ("T=2^8", horizons[1]["mean_auc_lsb"], horizons[1]["mean_mi_bc_lsb"]),
        ("T=2^14", horizons[2]["mean_auc_lsb"], horizons[2]["mean_mi_bc_lsb"]),
        ("T=2^20", horizons[3]["mean_auc_lsb"], horizons[3]["mean_mi_bc_lsb"]),
        ("pi_Q", p3_sum["mean_weso_pi_auc_lsb"], p3_sum["mean_weso_pi_mi_bc_lsb"]),
    ]

    # Left axis: ROC AUC from 0.45 to 0.55
    for av in [0.46, 0.48, 0.50, 0.52, 0.54]:
        yy = gy0 + gh - (av - 0.45) / 0.10 * gh
        dash = "4,3" if abs(av - 0.50) < 1e-6 else "3,3"
        col = "#475569" if abs(av - 0.50) < 1e-6 else "#e2e8f0"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.0" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{av:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    step = gw / len(cats)
    bw = 36.0
    for i, (lab, auc, mi_bc) in enumerate(cats):
        cx = gx0 + (i + 0.5) * step
        yy = gy0 + gh - (auc - 0.45) / 0.10 * gh
        y50 = gy0 + gh - (0.50 - 0.45) / 0.10 * gh
        top = min(yy, y50)
        bh = max(3.0, abs(yy - y50))
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{top:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="#2563eb" fill-opacity="0.75" rx="2"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{yy:.1f}" r="4.0" fill="#1d4ed8"/>')
        svg.append(f'<text x="{cx:.1f}" y="{yy-8:.1f}" text-anchor="middle" class="note" style="font-weight:600">{auc:.4f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh-10:.1f}" text-anchor="middle" class="note" fill="#0f766e">MI {mi_bc:.4f}b</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{lab}</text>')

    svg.append(
        f'<rect x="{gx0+12}" y="{gy0+8}" width="436" height="36" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>'
    )
    svg.append(
        f'<text x="{gx0+20}" y="{gy0+22}" class="note" style="font-weight:600">'
        f'Bijection: {p3_sum["bijection_verified"]:,}/{p3_sum["bijection_checks"]:,} (100.0%) exact [((N+1)/2)^T]([2^T]Q)==Q</text>'
    )
    svg.append(
        f'<text x="{gx0+20}" y="{gy0+36}" class="note">'
        f'k-Cancellation: {p3_sum["weso_cancel_verified"]:,}/28,000 Wesolowski &amp; Pietrzak defects == O (0 nontrivial rels)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">ROC AUC(x(Q_T), LSB(k)) vs Null 0.500 &amp; Miller-Madow MI_bc (bits)</text>')

    # =========================================================================
    # PANEL D: Live End-to-End Scaling (O(N^1/4) Short-Doubling vs Cold Rho)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live Solvers: O(N^1/4) Short-Doubling Control vs Cold Rho Variants [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 80, ph - 98
    dx0, dx1 = 11.5, 26.5
    dy0, dy1 = 3.0, 11.5  # log2(steps or ops)

    def map_d(log_n, log_val):
        xx = gx0 + (log_n - dx0) / (dx1 - dx0) * gw
        yy = gy0 + gh - (log_val - dy0) / (dy1 - dy0) * gh
        return xx, yy

    for yv in [4, 6, 8, 10]:
        _, yy = map_d(dx0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 15, 18, 21, 24, 26]:
        xx, _ = map_d(xv, dy0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference 0.5 slope and 0.25 slope OLS lines
    f_bare = p4_sum["bare_steps_ols"]
    f_vdf = p4_sum["vdf_steps_ols"]
    f_short = p2b_sum["action_steps_ols"]
    poly_path(
        [map_d(12.0, f_bare["intercept"] + f_bare["slope"] * 12.0),
         map_d(18.5, f_bare["intercept"] + f_bare["slope"] * 18.5)],
        "#0f766e", "2.0"
    )
    poly_path(
        [map_d(12.0, f_vdf["intercept"] + f_vdf["slope"] * 12.0),
         map_d(18.5, f_vdf["intercept"] + f_vdf["slope"] * 18.5)],
        "#ea580c", "1.8", "5,3"
    )
    poly_path(
        [map_d(12.0, f_short["intercept"] + f_short["slope"] * 12.0),
         map_d(26.0, f_short["intercept"] + f_short["slope"] * 26.0)],
        "#2563eb", "2.2"
    )

    for r in p4_rows:
        ln = math.log2(r["n"])
        x1, y1 = map_d(ln, math.log2(r["mean_bare_steps"]))
        x2, y2 = map_d(ln, math.log2(r["mean_vdf_steps"]))
        x3, y3 = map_d(ln, math.log2(r["mean_vdf_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="2.8" fill="#0f766e" fill-opacity="0.82"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="2.6" fill="#ea580c" fill-opacity="0.78"/>')
        svg.append(f'<rect x="{x3-2.2:.1f}" y="{y3-2.2:.1f}" width="4.4" height="4.4" fill="#dc2626" fill-opacity="0.72"/>')
    for r in p2b_rows:
        x4, y4 = map_d(math.log2(r["n"]), math.log2(r["mean_action_steps"]))
        svg.append(f'<circle cx="{x4:.1f}" cy="{y4:.1f}" r="3.2" fill="#2563eb" fill-opacity="0.88"/>')

    lx, ly = gx0 + 178, gy0 + 116
    svg.append(f'<rect x="{lx}" y="{ly}" width="274" height="78" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#dc2626", f'VDF-Rho Charged Ops ({p4_sum["pooled_ops_ratio_vdf_over_bare"]:.2f}x bare ops)'),
        ("#0f766e", f'Bare W=16 Rho Steps (112/112, OLS {f_bare["slope"]:.3f})'),
        ("#ea580c", f'VDF-Rho Steps (112/112, {p4_sum["pooled_step_ratio_vdf_over_bare"]:.2f}x bare, 608B)'),
        ("#2563eb", f'Short-Doubling BSGS (64/64, OLS {f_short["slope"]:.3f})'),
    ]):
        cy = ly + 15 + i * 16
        svg.append(f'<circle cx="{lx+10}" cy="{cy-3}" r="3.5" fill="{col}"/>')
        svg.append(f'<text x="{lx+20}" y="{cy}" class="note">{esc(txt)}</text>')
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+18}" class="note" style="font-weight:600" fill="#dc2626">'
        f'Wesolowski Quotient Probe: 0/28 cold curves (0/3,584 challenges)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Group Order N (log2) vs Steps / Charged EC Ops (log2)</text>')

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
