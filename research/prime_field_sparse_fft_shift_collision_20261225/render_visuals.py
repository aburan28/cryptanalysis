#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-sparse-fft-shift-collision/results.json.
"""
import json
import math
import statistics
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
        (repo_root / "benchmarks" / "20261225-prime-sparse-fft-shift-collision" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3_alpha = data["panel3_alpha_rows"]
    p3_ov = data["panel3_overlap_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 60C: Prime-Field E(F_p) Sparse-FFT / Prony Shift-Detection &amp; M = Theta(sqrt(N)) Overlap Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-SPARSE-FFT-SHIFT-COLLISION-20261225 | P1: {p1["control1a_exact_recoveries"]}/{p1["control1a_total"]} Prony + '
        f'{p1["control1b_verified_ec"]}/{p1["control1b_total"]} Smart | P2: 24 curves (9..14b) Bluestein DFT &amp; Hankel SVD | '
        f'P3: 640 alpha + 7,168 overlap trials | P4: 78 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Exact Bluestein DFT Wiener Spectral Flatness (9..14b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Bluestein DFT Wiener Spectral Flatness vs Matched Nulls (24 Curves)</text>')
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 8.5, 14.5
    ymin, ymax = 0.0, 0.65

    def map_a(bx: float, fy: float):
        return gx0 + (bx - xmin) / (xmax - xmin) * gw, gy0 + gh - (fy - ymin) / (ymax - ymin) * gh

    for yv in [0.0, 0.15, 0.30, 0.45, 0.60]:
        _, yy = map_a(9, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for bv in [9, 10, 11, 12, 13, 14]:
        xx, _ = map_a(bv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theory reference lines
    _, y_chi1 = map_a(9, p2["theory_sf_chi1"])
    _, y_exp = map_a(9, p2["theory_sf_exp"])
    svg.append(f'<line x1="{gx0}" y1="{y_chi1:.1f}" x2="{gx0+gw}" y2="{y_chi1:.1f}" stroke="#2563eb" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_exp:.1f}" x2="{gx0+gw}" y2="{y_exp:.1f}" stroke="#9333ea" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_exp-5:.1f}" text-anchor="end" class="note" style="fill:#7e22ce">exp(-gamma) = 0.5615 (complex white noise)</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_chi1+12:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8">exp(-gamma-ln 2) = 0.2807 (even chi_1^2 null)</text>')

    # Per-curve scatter + bit means
    for r in p2_rows:
        xx, yy = map_a(r["bits"] + ((r["n"] % 17) - 8) * 0.015, r["sf_ec"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#dc2626" fill-opacity="0.55"/>')
        xx2, yy2 = map_a(r["bits"], r["sf_perm_null"])
        svg.append(f'<circle cx="{xx2:.1f}" cy="{yy2:.1f}" r="2.4" fill="#9333ea" fill-opacity="0.45"/>')

    pts_ec, pts_neg, pts_perm = [], [], []
    for bv in [9, 10, 11, 12, 13, 14]:
        sub = [r for r in p2_rows if r["bits"] == bv]
        pts_ec.append(map_a(bv, statistics.mean(r["sf_ec"] for r in sub)))
        pts_neg.append(map_a(bv, statistics.mean(r["sf_neg_null"] for r in sub)))
        pts_perm.append(map_a(bv, statistics.mean(r["sf_perm_null"] for r in sub)))
    poly_path(pts_perm, "#9333ea", "1.8")
    poly_path(pts_neg, "#2563eb", "1.8")
    poly_path(pts_ec, "#dc2626", "2.2")
    # s-sparse floor indicator
    _, y_zero = map_a(9, 0.012)
    svg.append(f'<rect x="{gx0+6}" y="{y_zero-8:.1f}" width="218" height="14" fill="#ecfdf5" stroke="#059669" stroke-width="0.8" rx="3"/>')
    svg.append(f'<text x="{gx0+11}" y="{y_zero+2:.1f}" class="note" style="fill:#047857;font-weight:600">Control 1A s-sparse: SF = 0.000, sv_{"{s+1}"} &lt; 4e-16</text>')

    # Legend box
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="248" height="44" fill="#ffffff" fill-opacity="0.9" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+15}" x2="{gx0+32}" y2="{gy0+15}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+18}" class="note">E(F_p) mean = {p2["wiener_sf_ec_mean"]:.4f} (Z = {p2["wiener_sf_pooled_z_vs_neg_null"]:+.2f} vs even null)</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+28}" x2="{gx0+32}" y2="{gy0+28}" stroke="#2563eb" stroke-width="1.8"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+31}" class="note">Negation-sym null = {p2["wiener_sf_neg_null_mean"]:.4f} | Perm null = {p2["wiener_sf_perm_null_mean"]:.4f}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+43}" class="note">Hankel SVD (r=16,32,64): 72/72 rank &gt; 1e-6 (Z={p2["hankel_sv_ratio_pooled_z"]:+.2f})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order bit-length log2(N) | Wiener Spectral Flatness</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Top-K Spectral Energy Decay (Log-Log, 9..14b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Top-K Spectral Energy Fraction Decay vs N (Log-Log)</text>')
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 80, ph - 88
    xmin, xmax = 8.4, 14.3
    ymin, ymax = -10.5, 0.5

    def map_b(lx: float, ly: float):
        return gx0 + (lx - xmin) / (xmax - xmin) * gw, gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for yv in [-10, -8, -6, -4, -2, 0]:
        _, yy = map_b(9, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl = "100%" if yv == 0 else f"2^{yv}"
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for xv in [9, 10, 11, 12, 13, 14]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Control 1A 100% energy line at y = 0
    _, y100 = map_b(9, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y100:.1f}" x2="{gx0+gw}" y2="{y100:.1f}" stroke="#059669" stroke-width="2.0" stroke-dasharray="6,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y100+12:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:600">Control 1A s-sparse (K=s): 100% energy (slope 0.00)</text>')

    # OLS trend line for top_sqrt(N)
    ols = p2["top_sqrt_energy_ols"]
    poly_path(
        [map_b(8.6, ols["intercept"] + ols["slope"] * 8.6),
         map_b(14.1, ols["intercept"] + ols["slope"] * 14.1)],
        "#dc2626", "2.0", "5,3"
    )

    series = [
        ("top_sqrt_ec", "#dc2626", "Top floor(sqrt(N)) E(F_p)"),
        ("top16", "#2563eb", "Top-16 modes E(F_p)"),
        ("top4", "#d97706", "Top-4 modes E(F_p)"),
        ("top1", "#64748b", "Top-1 mode E(F_p)"),
    ]
    for key, col, _ in series:
        pts = []
        for r in sorted(p2_rows, key=lambda x: x["n"]):
            lx = math.log2(r["n"])
            ly = math.log2(max(r[key], 1e-9))
            xx, yy = map_b(lx, ly)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.5" fill="{col}" fill-opacity="0.78"/>')
            pts.append((xx, yy))
        if key != "top_sqrt_ec":
            poly_path(pts, col, "1.3")
    # Also plot neg_sym_null top_sqrt as dashed blue-gray
    null_pts = [map_b(math.log2(r["n"]), math.log2(r["top_sqrt_neg_null"])) for r in sorted(p2_rows, key=lambda x: x["n"])]
    poly_path(null_pts, "#0f172a", "1.3", "2,2")

    svg.append(f'<rect x="{gx0+6}" y="{gy0+gh-76}" width="246" height="70" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+gh-64}" r="3" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-61}" class="note">Top sqrt(N): slope {ols["slope"]:.4f} (R^2={ols["r2"]:.4f})</text>')
    svg.append(f'<line x1="{gx0+11}" y1="{gy0+gh-50}" x2="{gx0+22}" y2="{gy0+gh-50}" stroke="#0f172a" stroke-width="1.4" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-47}" class="note">Negation-sym null top sqrt(N) (14b: 7.8%)</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+gh-36}" r="3" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-33}" class="note">Top-16 modes (14b: 1.57%)</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+gh-22}" r="3" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-19}" class="note">Top-4 (0.47%) | Top-1 grey (0.125% at 14b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group order N (log2) vs Captured AC Energy Fraction</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Sub-Rho Aliased Cross-Correlation vs Strided BSGS Phase Transition
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Phase Transition at alpha = 0.50: Strided BSGS vs Aliased XCorr (16 Curves)</text>')
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 0.22, 0.58
    ymin, ymax = -0.04, 1.08

    def map_c(ax: float, ry: float):
        return gx0 + (ax - xmin) / (xmax - xmin) * gw, gy0 + gh - (ry - ymin) / (ymax - ymin) * gh

    # Shaded sub-rho region
    x_half, _ = map_c(0.50, 0.0)
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{x_half-gx0:.1f}" height="{gh}" fill="#fef2f2" fill-opacity="0.55"/>')
    svg.append(f'<line x1="{x_half:.1f}" y1="{gy0}" x2="{x_half:.1f}" y2="{gy0+gh}" stroke="#991b1b" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{x_half-5:.1f}" y="{gy0+15}" text-anchor="end" class="note" style="fill:#991b1b;font-weight:600">Sub-rho (alpha &lt; 0.50)</text>')

    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_c(0.25, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(yv*100)}%</text>')
    for av in [0.25, 0.35, 0.45, 0.50, 0.55]:
        xx, _ = map_c(av, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{av:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_bsgs = [map_c(r["alpha"], r["strided_rate"]) for r in p3_alpha]
    pts_xcorr_nov = [map_c(r["alpha"], r["aliased_non_ov_rec"] / r["trials"]) for r in p3_alpha]
    pts_dil = [map_c(r["alpha"], r["aliased_dil_rec"] / r["trials"]) for r in p3_alpha]
    poly_path(pts_bsgs, "#059669", "2.4")
    poly_path(pts_xcorr_nov, "#dc2626", "2.0", "5,3")
    poly_path(pts_dil, "#2563eb", "1.6", "2,2")

    for r in p3_alpha:
        xx, yy = map_c(r["alpha"], r["strided_rate"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="#059669"/>')
        dy = -8 if r["strided_rate"] < 0.9 else 14
        dx = -8 if r["alpha"] == 0.55 else 0
        svg.append(f'<text x="{xx+dx:.1f}" y="{yy+dy:.1f}" text-anchor="middle" class="note" style="fill:#047857;font-weight:600">{r["strided_rate"]*100:.1f}%</text>')
        xx2, yy2 = map_c(r["alpha"], r["aliased_non_ov_rec"] / r["trials"])
        svg.append(f'<rect x="{xx2-3.2:.1f}" y="{yy2-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+32}" width="256" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+45}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+48}" class="note">Strided BSGS (exact M): 99.2% at 0.50, 100% at 0.55</text>')
    svg.append(f'<rect x="{gx0+13}" y="{gy0+56}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+62}" class="note">Aliased Shift XCorr (non-ov): 0/633 (0.0%)</text>')
    svg.append(f'<line x1="{gx0+11}" y1="{gy0+76}" x2="{gx0+22}" y2="{gy0+76}" stroke="#2563eb" stroke-width="1.8" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+79}" class="note">Aliased Dilation XCorr: 0/640 (0.0%); Z matches null</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Sample budget exponent alpha (M = floor(N^alpha), 128 trials/alpha)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Empirical Overlap Probability Curve (7,168 Trials)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Empirical Overlap Law vs Birthday &amp; BSGS Theory (7,168 Trials)</text>')
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    xmin, xmax = 0.0, 2.10
    ymin, ymax = -0.04, 1.08

    def map_d(rx: float, pyv: float):
        return gx0 + (rx - xmin) / (xmax - xmin) * gw, gy0 + gh - (pyv - ymin) / (ymax - ymin) * gh

    x1, _ = map_d(1.0, 0.0)
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{x1-gx0:.1f}" height="{gh}" fill="#fefce8" fill-opacity="0.55"/>')
    svg.append(f'<line x1="{x1:.1f}" y1="{gy0}" x2="{x1:.1f}" y2="{gy0+gh}" stroke="#a16207" stroke-width="1.2" stroke-dasharray="4,3"/>')

    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_d(0.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for rv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        xx, _ = map_d(rv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{rv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Smooth theory curves
    th_birth_pts = [map_d(i * 0.04, 1.0 - math.exp(-(i * 0.04) ** 2)) for i in range(53)]
    th_str_pts = [map_d(i * 0.04, min(1.0, (i * 0.04) ** 2)) for i in range(53)]
    poly_path(th_str_pts, "#059669", "1.8", "5,3")
    poly_path(th_birth_pts, "#1d4ed8", "1.8", "5,3")

    for r in p3_ov:
        xs, ys = map_d(r["rho"], r["strided_bsgs_rate"])
        svg.append(f'<circle cx="{xs:.1f}" cy="{ys:.1f}" r="3.8" fill="#059669"/>')
        xr, yr = map_d(r["rho"], r["random_shift_rate"])
        svg.append(f'<rect x="{xr-3.3:.1f}" y="{yr-3.3:.1f}" width="6.6" height="6.6" fill="#dc2626"/>')
        xd, yd = map_d(r["rho"], r["random_dilation_rate"])
        svg.append(f'<polygon points="{xd:.1f},{yd-4.0:.1f} {xd+3.8:.1f},{yd+3.2:.1f} {xd-3.8:.1f},{yd+3.2:.1f}" fill="#2563eb"/>')

    svg.append(f'<rect x="{gx0+gw-252}" y="{gy0+gh-82}" width="246" height="76" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+gw-241}" cy="{gy0+gh-68}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+gw-232}" y="{gy0+gh-65}" class="note">Strided BSGS vs min(1, rho^2) (max err {data["panel3_summary"]["max_err_strided_bsgs"]:.3f})</text>')
    svg.append(f'<rect x="{gx0+gw-244}" y="{gy0+gh-55}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+gw-232}" y="{gy0+gh-49}" class="note">Random Shift vs 1-e^(-rho^2) (err {data["panel3_summary"]["max_err_shift_birthday"]:.3f})</text>')
    svg.append(f'<polygon points="{gx0+gw-241},{gy0+gh-39} {gx0+gw-237.5},{gy0+gh-32} {gx0+gw-244.5},{gy0+gh-32}" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+gw-232}" y="{gy0+gh-33}" class="note">Random Dilation vs 1-e^(-rho^2) (err {data["panel3_summary"]["max_err_dilation_birthday"]:.3f})</text>')
    svg.append(f'<text x="{gx0+gw-244}" y="{gy0+gh-17}" class="note" style="font-weight:600">Lean 4 bound: Pr[hit] &lt;= M^2/N; 0 non-ov rec</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized sample ratio rho = M / sqrt(N) (1,024 trials/point)</text>')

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
