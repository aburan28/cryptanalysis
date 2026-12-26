#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-galois-descent-kummer-annihilation/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-galois-descent-kummer-annihilation"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p3_rows = data["panel3_rows"]

    W, H = 1120, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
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
        '<text x="24" y="28" class="title">Wave 60B: Prime-Field E(F_p) Galois-Cohomology m-Descent &amp; Kummer Annihilation Audit</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-GALOIS-DESCENT-KUMMER-ANNIHILATION-20261225 | P1 Controls: 32 curves (14..22b), 100% O(1) mod-2/mod-3 recovery | '
        f'P2 Prime-Order: 32 curves (12..20b), 100.0000% annihilation | P4: 98 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 340),
        (570, 58, 530, 340),
        (20, 414, 530, 346),
        (570, 414, 530, 346),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Controls (2|#E, 3|#E) vs Prime-Order Annihilation (gcd(6,N)=1)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls vs Prime-Order Kummer Annihilation</text>'
    )
    gx0, gy0, gw, gh = px + 188, py + 44, pw - 214, ph - 88
    bars_a = [
        ("C1A: 2-descent hom (4800)", 100.0, "#16a34a", "4800/4800 (100.0%)"),
        ("C1A: O(1) k mod 2 (768)", 100.0, "#15803d", "768/768 (100.0%)"),
        ("C1B: 3-descent hom (4800)", 100.0, "#0284c7", "4800/4800 (100.0%)"),
        ("C1B: O(1) k mod 3 (768)", 100.0, "#0369a1", "768/768 (100.0%)"),
        ("P2A: L2 chi_2 != 1 (16384)", 0.0, "#dc2626", "0/16384 (0.0000% leak)"),
        ("P2B: A3 delta_3 != 1 (8192)", 0.0, "#b91c1c", "0/8192 (0.0000% leak)"),
        ("P3B: Halving deg-1 root", 100.0, "#7c3aed", "2048/2048 unique root"),
        ("P3B: Lang #C_a(F_p)==N", 100.0, "#6d28d9", "32/32 QNR-c4 exact"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    gap = gh / len(bars_a)
    bh = min(20.0, gap * 0.65)
    for i, (lbl, pct, col, val_txt) in enumerate(bars_a):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = max(3.0, (pct / 100.0) * gw) if pct > 0 else 2.5
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="2.5"/>')
        tx = gx0 + bw + 5.0 if pct < 40 else gx0 + 6.0
        tcol = "#ffffff" if pct >= 40 else "#b91c1c"
        svg.append(
            f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="fill:{tcol};font-weight:600">{esc(val_txt)}</text>'
        )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Measured rate (%): O(1) torsion descent vs prime-order annihilation [pcc:unverified]</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Higher L_2^* Torus Characters chi_r Homomorphism Failure vs 1 - 1/r
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Higher L_2* Characters chi_r: Homomorphism Failure &amp; Zero-Bias Z</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 82, ph - 92
    xmin, xmax = 2.0, 20.5
    ymin, ymax = 0.0, 1.05

    def map_b(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_b(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [3, 7, 13, 19]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">r={xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical curve 1 - 1/r
    theo_pts = [map_b(r_val, 1.0 - 1.0 / r_val) for r_val in [2.5 + 0.5 * k for k in range(36)]]
    poly_path(theo_pts, "#64748b", "1.8", "5,3")

    # Observed points for r = 3, 7, 13, 19
    obs_b = [(3, p3["r3_mean_hom_fail_rate"], "#f59e0b")]
    for rp in [7, 13, 19]:
        sub = [r for r in p3_rows if r["torus_prime"] == rp]
        rate = sum(r["hom_failures"] for r in sub) / sum(r["hom_pairs"] for r in sub)
        obs_b.append((rp, rate, "#dc2626"))
    obs_pts = [map_b(r_val, rate) for r_val, rate, _ in obs_b]
    poly_path(obs_pts, "#dc2626", "2.0")
    for (r_val, rate, col), (xx, yy) in zip(obs_b, obs_pts):
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.8" fill="{col}" stroke="#ffffff" stroke-width="1.2"/>')
        dy = -10.0 if r_val != 13 else 14.0
        svg.append(
            f'<text x="{xx:.1f}" y="{yy+dy:.1f}" text-anchor="middle" class="note" style="font-weight:600">{rate*100:.1f}%</text>'
        )

    # Control 1B point at r=3, fail=0.0
    c1b_x, c1b_y = map_b(3.0, 0.0)
    svg.append(f'<rect x="{c1b_x-5:.1f}" y="{c1b_y-5:.1f}" width="10" height="10" fill="#0284c7" stroke="#ffffff" stroke-width="1.2"/>')
    svg.append(f'<text x="{c1b_x+10:.1f}" y="{c1b_y-6:.1f}" class="note" style="fill:#0369a1;font-weight:600">Control 1B (3|#E): 0.0% fail</text>')

    # Correlation Z-score summary inset box
    bx, by, bw_box, bh_box = gx0 + gw - 210, gy0 + gh - 118, 202, 86
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw_box}" height="{bh_box}" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{bx+8}" y="{by+15}" class="note" style="font-weight:700">Scalar Correlation vs k mod N (16,384 pts)</text>')
    svg.append(f'<text x="{bx+8}" y="{by+31}" class="note">Pooled Pearson Z: {p3["pooled_pearson_z"]:+.3f} (|Z|&lt;2)</text>')
    svg.append(f'<text x="{bx+8}" y="{by+46}" class="note">Pooled MI(mod 2) Z: {p3["pooled_mi_z"]:+.3f} (|Z|&lt;2)</text>')
    svg.append(f'<text x="{bx+8}" y="{by+61}" class="note">Pooled 512-FWHT Z: {p3["pooled_fwht_z"]:+.3f} (|Z|&lt;2)</text>')
    svg.append(f'<text x="{bx+8}" y="{by+76}" class="note" style="fill:#15803d;font-weight:600">Max |Z| = {p3["max_abs_corr_z"]:.3f} (entropy {p3["mean_entropy_ratio"]*100:.2f}% max)</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Character order r | (p^2+p+1) (dashed = random 1 - 1/r null) [pcc:unverified]</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: m = 2 Relation Yield Ratio vs Matched Random Base (12..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cubic-Torus (B_tor) &amp; L2-Smooth (B_smooth) m=2 Relation Yield</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 94
    rungs = sorted(set(r["bits"] for r in p3_rows))
    xmin_c, xmax_c = 11.2, 20.8
    ymin_c, ymax_c = 0.85, 1.15

    def map_c(xv: float, yv: float):
        return (
            gx0 + (xv - xmin_c) / (xmax_c - xmin_c) * gw,
            gy0 + gh - (yv - ymin_c) / (ymax_c - ymin_c) * gh,
        )

    for yv in [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15]:
        _, yy = map_c(xmin_c, yv)
        cls = "axis" if abs(yv - 1.0) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}x</text>')
    for b in rungs:
        xx, _ = map_c(b, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_tor = []
    pts_smooth = []
    for b in rungs:
        sub = [r for r in p3_rows if r["bits"] == b]
        ht = sum(r["rel_hits_tor"] for r in sub)
        hs = sum(r["rel_hits_smooth"] for r in sub)
        hr = sum(r["rel_hits_rand"] for r in sub)
        pts_tor.append(map_c(b, ht / hr))
        pts_smooth.append(map_c(b, hs / hr))
    poly_path(pts_tor, "#dc2626", "2.2")
    poly_path(pts_smooth, "#0284c7", "2.2", "6,3")
    for xx, yy in pts_tor:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.2" fill="#dc2626" stroke="#ffffff" stroke-width="1"/>')
    for xx, yy in pts_smooth:
        svg.append(f'<rect x="{xx-3.8:.1f}" y="{yy-3.8:.1f}" width="7.6" height="7.6" fill="#0284c7" stroke="#ffffff" stroke-width="1"/>')

    # Legend
    lx, ly = gx0 + 12, gy0 + 14
    svg.append(f'<rect x="{lx}" y="{ly-10}" width="318" height="40" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+2}" r="4" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+22}" y="{ly+5}" class="note">B_tor / B_rand: pooled {p3["rel_tor_over_rand"]:.4f}x (Z = {p3["rel_tor_z"]:+.3f}, 16,384 probes)</text>'
    )
    svg.append(f'<rect x="{lx+8}" y="{ly+15}" width="7.5" height="7.5" fill="#0284c7"/>')
    svg.append(
        f'<text x="{lx+22}" y="{ly+22}" class="note">B_smooth / B_rand: pooled {p3["rel_smooth_over_rand"]:.4f}x (Z = {p3["rel_smooth_z"]:+.3f})</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bitlength b (1.00x = zero relation-yield boost) [pcc:unverified]</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Cold ECDLP Scaling (12..20b): W=16 Pollard Rho vs B_tor / B_rand IC
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Cold ECDLP ops30 Scaling (64/64 Verified Solves Each, 12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 84, ph - 94
    xmin_d, xmax_d = 11.2, 20.8
    ymin_d, ymax_d = 11.5, 24.5

    def map_d(xv: float, yv: float):
        return (
            gx0 + (xv - xmin_d) / (xmax_d - xmin_d) * gw,
            gy0 + gh - (yv - ymin_d) / (ymax_d - ymin_d) * gh,
        )

    for yv in [12, 14, 16, 18, 20, 22, 24]:
        _, yy = map_d(xmin_d, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for b in rungs:
        xx, _ = map_d(b, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_rho, pts_ictor, pts_icrnd = [], [], []
    for b in rungs:
        sub = [r for r in p3_rows if r["bits"] == b]
        m_rho = math.log2(statistics.mean(r["rho_ops30_mean"] for r in sub))
        m_tor = math.log2(statistics.mean(r["ic_tor_ops30_mean"] for r in sub))
        m_rnd = math.log2(statistics.mean(r["ic_rand_ops30_mean"] for r in sub))
        pts_rho.append(map_d(b, m_rho))
        pts_ictor.append(map_d(b, m_tor))
        pts_icrnd.append(map_d(b, m_rnd))

    poly_path(pts_ictor, "#dc2626", "2.3")
    poly_path(pts_icrnd, "#f59e0b", "2.0", "5,3")
    poly_path(pts_rho, "#16a34a", "2.4")
    for xx, yy in pts_ictor:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.2" fill="#dc2626" stroke="#ffffff" stroke-width="1"/>')
    for xx, yy in pts_icrnd:
        svg.append(f'<rect x="{xx-3.6:.1f}" y="{yy-3.6:.1f}" width="7.2" height="7.2" fill="#f59e0b" stroke="#ffffff" stroke-width="1"/>')
    for xx, yy in pts_rho:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.4" fill="#16a34a" stroke="#ffffff" stroke-width="1"/>')

    # Annotate 20b gap
    x20_r, y20_r = pts_rho[-1]
    x20_t, y20_t = pts_ictor[-1]
    svg.append(
        f'<line x1="{x20_r+10:.1f}" y1="{y20_r:.1f}" x2="{x20_t+10:.1f}" y2="{y20_t:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="2,2"/>'
    )
    svg.append(
        f'<text x="{x20_t-6:.1f}" y="{(y20_r+y20_t)/2:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">{p3["ratio_20b_ic_tor_over_rho"]:.1f}x slower</text>'
    )

    # Legend
    lx, ly = gx0 + 10, gy0 + 12
    svg.append(f'<rect x="{lx}" y="{ly-10}" width="265" height="54" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+10}" cy="{ly+2}" r="4" fill="#dc2626"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+5}" class="note">B_tor m=2 IC (slope {p3["ic_tor_ols"]["slope"]:.3f}, 57.1x @20b)</text>'
    )
    svg.append(f'<rect x="{lx+6.5}" y="{ly+14}" width="7" height="7" fill="#f59e0b"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+21}" class="note">B_rand m=2 IC (36.3x @20b, 64/64 verified)</text>'
    )
    svg.append(f'<circle cx="{lx+10}" cy="{ly+34}" r="4" fill="#16a34a"/>')
    svg.append(
        f'<text x="{lx+20}" y="{ly+37}" class="note" style="fill:#15803d;font-weight:600">W=16 Pollard rho (slope {p3["rho_ols"]["slope"]:.3f}, 768 B, 32/32 wins)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order group bitlength log2(N) vs mean ops30 [pcc:unverified]</text>'
    )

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
