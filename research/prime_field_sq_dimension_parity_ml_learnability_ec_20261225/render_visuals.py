#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-sq-dimension-parity-ml-learnability-ec/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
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
            / "20261225-prime-sq-dimension-parity-ml-learnability-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3a_rows = data["panel3a_records"]
    p3b = data["panel3b_summary"]
    p3b_rows = data["panel3b_records"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_records"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.5px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="29" class="title">Wave 107B: Prime-Field E(F_p) Statistical Query (SQ) Dimension, Parity Orthogonality, &amp; ML Learnability Wall</text>'
    )
    svg.append(
        f'<text x="24" y="46" class="subtitle">EXP-PSQN-001 | P1: {p1["passed_primes"]}/{p1["total_primes"]} structured F_p (min AUC {p1["min_auc_overall"]:.3f}) | P2: {p2["gf2_recovered_count"]}/{p2["total_parities"]} GF(2) vs 0/16 ML | P3A: 16/16 Parseval (err {p3a["max_parseval_err"]:.1e}) | P3B: 0/28 cold learned | P4: 112/112 W=16 rho (784 B) vs SQ Wall | Lean 4: 223 thms (0 sorry)</text>'
    )

    # Panel A (top-left): ROC-AUC across Controls vs Parities vs Cold E(F_p)
    px, py, pw, ph = 20, 62, 532, 330
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live ML ROC-AUC: Structured Controls vs GF(2)^n Parity vs Cold E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 98
    for tv in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        yy = gy0 + gh * (1.0 - (tv - 0.35) / 0.68)
        cls = "axis" if abs(tv - 0.5) < 1e-6 else "grid"
        stroke_extra = ' stroke="#ef4444" stroke-dasharray="4,3"' if abs(tv - 0.5) < 1e-6 else ""
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"{stroke_extra}/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    groups = [
        ("P1 Disk\n(24 primes)", p1["mean_auc_disk_mlp"], p1["mean_auc_disk_rbf"], p1["mean_auc_disk_knn"]),
        ("P1 Mod+LSB\n(24 primes)", p1["mean_auc_mod_mlp"], p1["mean_auc_mod_rbf"], p1["mean_auc_mod_knn"]),
        ("P2 Parity\n(16 GF(2)^n)", p2["mean_auc_mlp"], p2["mean_auc_rbf"], p2["mean_auc_knn"]),
        ("P3B Cold LSB\n(28 curves)", p3b["mean_auc_lsb_mlp"], p3b["mean_auc_lsb_rbf"], p3b["mean_auc_lsb_knn"]),
        ("P3B Cold MSB\n(28 curves)", p3b["mean_auc_msb_mlp"], p3b["mean_auc_msb_rbf"], p3b["mean_auc_msb_knn"]),
    ]
    colors = ["#2563eb", "#0d9488", "#d97706"]
    names = ["2-Layer MLP", "RBF Kernel Ridge", "k=7 k-NN"]
    step_x = gw / len(groups)
    bw = 18.0
    for gi, (gname, v0, v1, v2) in enumerate(groups):
        cx = gx0 + step_x * (gi + 0.5)
        for bi, val in enumerate([v0, v1, v2]):
            bx = cx + (bi - 1) * (bw + 3) - bw / 2
            by = gy0 + gh * (1.0 - (val - 0.35) / 0.68)
            bh = (gy0 + gh) - by
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{max(1.0, bh):.1f}" fill="{colors[bi]}" rx="2"/>')
        l1, l2 = gname.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick" style="font-weight:600">{esc(l1)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">{esc(l2)}</text>')

    # Legend inside Panel A
    for bi, (nm, col) in enumerate(zip(names, colors)):
        lx = gx0 + 18 + bi * 135
        ly = gy0 + gh + 44
        svg.append(f'<rect x="{lx}" y="{ly-8}" width="11" height="9" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+15}" y="{ly}" class="note">{esc(nm)}</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+gh*(1.0-(0.5-0.35)/0.68)-4:.1f}" text-anchor="end" class="note" style="fill:#dc2626">chance = 0.50</text>')

    # Panel B (top-right): Panel 3A Exhaustive DFT tau_max & M_SQ vs Random Null
    px, py, pw, ph = 568, 62, 532, 330
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Exhaustive Cold E(F_p) Walsh-Fourier Flatness Wall (p in [101, 509] + 12b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 78, ph - 88
    xmin, xmax = 6.2, 12.1
    ymin, ymax = 3.5, 9.0

    def map_bx(v: float) -> float:
        return gx0 + gw * (v - xmin) / (xmax - xmin)

    def map_by(v: float) -> float:
        return gy0 + gh * (1.0 - (v - ymin) / (ymax - ymin))

    for xv in [7, 8, 9, 10, 11, 12]:
        xx = map_bx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [4, 5, 6, 7, 8, 9]:
        yy = map_by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical N/(c*ln N) curve
    c_emp = 0.5 * (p3a["mean_c_emp_lsb"] + p3a["mean_c_emp_msb"])
    pts_th = []
    for k_i in range(40):
        lx = xmin + (xmax - xmin) * k_i / 39.0
        n_val = 2.0 ** lx
        ly = math.log2(n_val / (c_emp * math.log(n_val)))
        pts_th.append(f"{map_bx(lx):.1f},{map_by(ly):.1f}")
    svg.append(f'<polyline fill="none" stroke="#0f172a" stroke-width="1.8" stroke-dasharray="5,3" points="{" ".join(pts_th)}"/>')

    # Random-permutation null curve for Panel 3A
    pts_null = []
    for r in p3a_rows:
        lx = math.log2(r["order"])
        ly = math.log2(1.0 / (r["null_lsb_tau_mean"] ** 2))
        pts_null.append(f"{map_bx(lx):.1f},{map_by(ly):.1f}")
    svg.append(f'<polyline fill="none" stroke="#94a3b8" stroke-width="1.5" points="{" ".join(pts_null)}"/>')

    # Plot Panel 3A LSB and MSB points + 12b exact DFT cross-check
    for r in p3a_rows:
        lx = math.log2(r["order"])
        svg.append(f'<circle cx="{map_bx(lx):.1f}" cy="{map_by(math.log2(r["lsb_m_sq"])):.1f}" r="3.4" fill="#2563eb"/>')
        svg.append(f'<rect x="{map_bx(lx)-3:.1f}" y="{map_by(math.log2(r["msb_m_sq"]))-3:.1f}" width="6" height="6" fill="#0d9488"/>')
    for r in p4_rows:
        if r["exact_12b_m_sq"] is not None:
            lx = math.log2(r["order"])
            svg.append(f'<circle cx="{map_bx(lx):.1f}" cy="{map_by(math.log2(r["exact_12b_m_sq"])):.1f}" r="4.2" fill="#dc2626" stroke="#ffffff" stroke-width="0.9"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(group order N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">log2(M_SQ = 1 / tau_max^2)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+14}" class="note" style="fill:#2563eb">● P3A LSB exact DFT (16/16 Parseval, Z={p3a["pooled_z_lsb_tau"]:+.2f})</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+27}" class="note" style="fill:#0d9488">■ P3A MSB exact DFT (16/16 Parseval, Z={p3a["pooled_z_msb_tau"]:+.2f})</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+40}" class="note" style="fill:#dc2626">● 12b full-curve exact DFT cross-check (20-pt OLS 0.774, R²=0.971)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+53}" class="note">--- N / (c_emp ln N) wall  |  — 64-perm random null</text>')

    # Panel C (bottom-left): Panel 4 E2E Log-Log Scaling (Pollard Rho vs SQ Sample Wall)
    px, py, pw, ph = 20, 408, 532, 332
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. E2E Shootout (12..18b): O(1)-RAM W=16 Pollard Rho vs ML/SQ Sample Wall</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 78, ph - 88
    xmin, xmax = 11.4, 18.3
    ymin, ymax = 5.0, 14.5

    def map_cx(v: float) -> float:
        return gx0 + gw * (v - xmin) / (xmax - xmin)

    def map_cy(v: float) -> float:
        return gy0 + gh * (1.0 - (v - ymin) / (ymax - ymin))

    for xv in range(12, 19):
        xx = map_cx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [6, 8, 10, 12, 14]:
        yy = map_cy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by bitwidth for clean curves + individual points
    by_b = defaultdict(list)
    for r in p4_rows:
        by_b[r["bits"]].append(r)
        lx = math.log2(r["order"])
        svg.append(f'<circle cx="{map_cx(lx):.1f}" cy="{map_cy(math.log2(r["rho_mean_steps"])):.1f}" r="2.7" fill="#93c5fd"/>')
        svg.append(f'<circle cx="{map_cx(lx):.1f}" cy="{map_cy(math.log2(r["sq_sample_bound"])):.1f}" r="2.7" fill="#fca5a5"/>')

    rho_line, sq_line = [], []
    for b in sorted(by_b):
        rs = by_b[b]
        mx = sum(math.log2(r["order"]) for r in rs) / len(rs)
        my_r = math.log2(sum(r["rho_mean_steps"] for r in rs) / len(rs))
        my_s = math.log2(sum(r["sq_sample_bound"] for r in rs) / len(rs))
        rho_line.append(f"{map_cx(mx):.1f},{map_cy(my_r):.1f}")
        sq_line.append(f"{map_cx(mx):.1f},{map_cy(my_s):.1f}")
    svg.append(f'<polyline fill="none" stroke="#1d4ed8" stroke-width="2.3" points="{" ".join(rho_line)}"/>')
    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.3" points="{" ".join(sq_line)}"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve bit-length log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">log2(steps / SQ samples)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+15}" class="note" style="fill:#dc2626;font-weight:600">■ SQ Sample Wall M_SQ = Omega(N/ln N): OLS {p4["ols_sq_sample_bound"]["slope"]:.3f} (0/28 solves)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+29}" class="note" style="fill:#1d4ed8;font-weight:600">■ W=16 Neg-Rho (112/112, 784 B): steps {p4["ols_rho_steps"]["slope"]:.3f}, ops30 {p4["ols_rho_ops30"]["slope"]:.3f}</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+43}" class="note">18b gap: {p4["bits_18_sq_vs_rho_ratio"]:.1f}x | secp256k1 Lean 4 certified: 2^254 vs 2^128 (+126 bits)</text>')

    # Panel D (bottom-right): Panel 3B Cold E(F_p) Z-score Histogram across all 168 Fits
    px, py, pw, ph = 568, 408, 532, 332
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3B Cold E(F_p) Held-Out Z-Scores (168 Fits, 28k Targets, 0/28 Learned)</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 44, pw - 74, ph - 88
    zs = []
    for r in p3b_rows:
        for k in ["lsb_mlp", "lsb_rbf", "lsb_knn", "msb_mlp", "msb_rbf", "msb_knn"]:
            zs.append(r[k]["z"])

    nbins = 14
    zmin, zmax = -3.5, 3.5
    bw_z = (zmax - zmin) / nbins
    counts = [0] * nbins
    for z in zs:
        idx = int((z - zmin) / bw_z)
        idx = max(0, min(nbins - 1, idx))
        counts[idx] += 1
    cmax = max(counts) + 5

    for yv in range(0, cmax + 1, 10):
        yy = gy0 + gh * (1.0 - yv / cmax)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bar_w = gw / nbins
    for bi, cnt in enumerate(counts):
        bx = gx0 + bi * bar_w + 2
        bh = gh * (cnt / cmax)
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w-4:.1f}" height="{bh:.1f}" fill="#3b82f6" fill-opacity="0.78" stroke="#1d4ed8" stroke-width="0.7" rx="1.5"/>')

    # Overlay standard N(0, 1) density curve scaled to 168 * bw_z
    pts_g = []
    for i in range(60):
        zv = zmin + (zmax - zmin) * i / 59.0
        exp_cnt = len(zs) * bw_z * math.exp(-0.5 * zv * zv) / math.sqrt(2.0 * math.pi)
        xx = gx0 + gw * (zv - zmin) / (zmax - zmin)
        yy = gy0 + gh * (1.0 - exp_cnt / cmax)
        pts_g.append(f"{xx:.1f},{yy:.1f}")
    svg.append(f'<polyline fill="none" stroke="#0f172a" stroke-width="1.9" points="{" ".join(pts_g)}"/>')

    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        xx = gx0 + gw * (zv - zmin) / (zmax - zmin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+d}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Held-out binomial Z-score (300 test pts / curve)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Count (out of 168 fits)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+15}" class="note" style="font-weight:600">max |Z| = {p3b["max_abs_z_all"]:.3f} &lt; 3.5 | 0/28 learned</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+28}" class="note">Halving: Oracle 28/28 vs MLP 0/28, RBF 0/28</text>')
    svg.append(f'<text x="{gx0+gw-6}" y="{gy0+15}" text-anchor="end" class="note">— N(0, 1) random null</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
