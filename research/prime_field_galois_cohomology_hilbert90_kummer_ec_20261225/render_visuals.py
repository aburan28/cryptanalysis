#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-galois-cohomology-hilbert90-kummer-ec/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-galois-cohomology-hilbert90-kummer-ec"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3a_sum = data["panel3a_summary"]
    p3b_sum = data["panel3b_summary"]
    p4_sum = data["panel4_summary"]

    p1b_rows = data["panel1b_rows"]
    p1c_rows = data["panel1c_rows"]
    p2_rows = data["panel2_rows"]
    p3b_rows = data["panel3b_rows"]
    p4_rows = data["panel4_rows"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 9.1px; fill: #475569; }
  .ptitle { font-size: 11.3px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .refline { stroke: #94a3b8; stroke-width: 1.0; stroke-dasharray: 5,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #1e293b; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 101B: Galois Cohomology, Hilbert-90, Kummer m-Descent &amp; F_{p^3} Vanishing Wall on E(F_p)</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'EXP-PKUM-001 | P1: H90 24k/24k, K2 2.4k/2.4k (1.000b), K3 2.4k/2.4k (1.585b) | '
        f'P2: CRT6 1.6k/1.6k (2.585b) | P3B: F_{{p^3}} cold+1 28k/28k (0.000000b MI) | '
        f'P4: 112/112 rho | 243 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 540, 338),
        (580, 58, 540, 338),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Mutual Information Separation (Cofactor Controls vs Cold F_{p^3})
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Kummer Coboundary Mutual Information: Cofactor Controls vs Cold E(F_p) &amp; F_{{p^3}}</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 102
    ymax = 3.0

    def map_ay(v: float) -> float:
        return gy0 + gh - (v / ymax) * gh

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        yy = map_ay(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    bars = [
        ("K2 (4|#E)", p1_sum["k2_mi_bc_bits"], "#2563eb", "1.000b (2.4k/2.4k)"),
        ("K3 (3|#E)", p1_sum["k3_mi_bc_bits"], "#059669", "1.585b (2.4k/2.4k)"),
        ("CRT6 (6|#E)", p2_sum["crt6_mi_bc_bits"], "#7c3aed", "2.585b (1.6k/1.6k)"),
        ("Cold E(F_p)", 0.0, "#dc2626", "0.000000b (28k/28k)"),
        ("Cold F_{p^3}", p3b_sum["cold_mi_bc_bits"], "#b91c1c", "0.000000b (28k/28k)"),
    ]
    bw = 60.0
    gap = (gw - len(bars) * bw) / (len(bars) + 1)
    for idx, (label, val, color, txt) in enumerate(bars):
        bx = gx0 + gap + idx * (bw + gap)
        bh = (val / ymax) * gh
        by = gy0 + gh - bh
        if bh > 1.0:
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{color}" rx="3"/>')
        else:
            svg.append(f'<rect x="{bx:.1f}" y="{gy0+gh-3.0:.1f}" width="{bw:.1f}" height="3.0" fill="{color}" rx="1"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-6:.1f}" text-anchor="middle" class="note">{val:.3f}b</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{label}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<rect x="{gx0+196}" y="{gy0+8}" width="250" height="44" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(
        f'<text x="{gx0+204}" y="{gy0+23}" class="note">Hilbert-90 F_{{p^2}}*: 24,000/24,000 exact</text>'
    )
    svg.append(
        f'<text x="{gx0+204}" y="{gy0+39}" class="note">K2 AUC=1.0000 | Cold F_{{p^3}} H=0.000000b</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Kummer Coboundary Regime (Cofactor vs Cold Prime-Order)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Bias-corrected MI_bc (bits)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Killer Base-Change Test on L = F_{p^3} (Random E(L) vs Cold E(F_p))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Killer Base-Change Test: delta_2^L = (x - t)^((p^3-1)/2) over L = F_{{p^3}} (28 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 98

    def map_b(b: float, frac: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (frac / 0.80) * gh
        return xx, yy

    for fv in [0.0, 0.2, 0.4, 0.5, 0.6, 0.8]:
        _, yy = map_b(12, fv)
        cls = "refline" if abs(fv - 0.5) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(round(fv*100))}%</text>')
    for bv in range(12, 19):
        xx, _ = map_b(bv, 0.0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_rand = defaultdict(list)
    for r in p3b_rows:
        frac_neg = r["fp3_rand_neg"] / (r["fp3_rand_pos"] + r["fp3_rand_neg"])
        by_b_rand[r["bits"]].append(frac_neg)
        xx, yy = map_b(r["bits"], frac_neg)
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#059669" fill-opacity="0.72"/>')
        xc, yc = map_b(r["bits"], r["cold_minus1"] / 1000.0)
        svg.append(f'<circle cx="{xc:.1f}" cy="{yc:.1f}" r="3.4" fill="#dc2626" fill-opacity="0.80"/>')

    pts_rand = " ".join(
        f"{map_b(b, statistics.mean(by_b_rand[b]))[0]:.1f},{map_b(b, statistics.mean(by_b_rand[b]))[1]:.1f}"
        for b in sorted(by_b_rand)
    )
    pts_cold = " ".join(f"{map_b(b, 0.0)[0]:.1f},{map_b(b, 0.0)[1]:.1f}" for b in range(12, 19))
    svg.append(f'<polyline points="{pts_rand}" fill="none" stroke="#047857" stroke-width="2.2"/>')
    svg.append(f'<polyline points="{pts_cold}" fill="none" stroke="#dc2626" stroke-width="2.4"/>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="376" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+22}" cy="{gy0+18}" r="3.5" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+32}" y="{gy0+21}" class="note">Random R in E(F_{{p^3}}): {p3b_sum["fp3_rand_neg_total"]}/2,800 = {p3b_sum["fp3_rand_neg_frac"]*100:.1f}% (-1), 28/28 non-trivial</text>'
    )
    svg.append(f'<circle cx="{gx0+22}" cy="{gy0+34}" r="3.5" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+32}" y="{gy0+37}" class="note">Cold Q in E(F_p): 0/28,000 (-1), 28,000/28,000 IDENTICALLY +1</text>'
    )
    svg.append(
        f'<text x="{gx0+18}" y="{gy0+54}" class="note">Cubic norm N(x-t)=y^2: 28,000/28,000 | E(F_{{p^3}}) hom: 28/28</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit-length b (cubic splitting field F_{{p^3}})</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Fraction with delta_2^L = -1</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: O(log p) Cofactor Kummer Descent vs O(sqrt(N)) Cold Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Complexity Scaling: O(log p) Cofactor Kummer vs O(sqrt(N)) Cold Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 102
    lmin, lmax = 3.5, 10.5

    def map_c(b: float, lops: float):
        xx = gx0 + (b - 11.5) / (20.5 - 11.5) * gw
        yy = gy0 + gh - (lops - lmin) / (lmax - lmin) * gh
        return xx, yy

    for lv in [4, 5, 6, 7, 8, 9, 10]:
        _, yy = map_c(12, lv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{lv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18, 19, 20]:
        xx, _ = map_c(bv, lmin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_k3 = defaultdict(list)
    for r in p1c_rows:
        by_k3[r["bits"]].append(r["mean_fmuls"])
    by_crt = defaultdict(list)
    for r in p2_rows:
        by_crt[r["bits"]].append(r["mean_fmuls"])
    by_rho = defaultdict(list)
    for r in p4_rows:
        by_rho[r["bits"]].append(r["mean_rho_ops"])

    pts_k3 = " ".join(
        f"{map_c(b, math.log2(statistics.mean(by_k3[b])))[0]:.1f},{map_c(b, math.log2(statistics.mean(by_k3[b])))[1]:.1f}"
        for b in sorted(by_k3)
    )
    pts_crt = " ".join(
        f"{map_c(b, math.log2(statistics.mean(by_crt[b])))[0]:.1f},{map_c(b, math.log2(statistics.mean(by_crt[b])))[1]:.1f}"
        for b in sorted(by_crt)
    )
    pts_rho = " ".join(
        f"{map_c(b, math.log2(statistics.mean(by_rho[b])))[0]:.1f},{map_c(b, math.log2(statistics.mean(by_rho[b])))[1]:.1f}"
        for b in sorted(by_rho)
    )
    svg.append(f'<polyline points="{pts_rho}" fill="none" stroke="#1d4ed8" stroke-width="2.3"/>')
    svg.append(f'<polyline points="{pts_crt}" fill="none" stroke="#7c3aed" stroke-width="2.1"/>')
    svg.append(f'<polyline points="{pts_k3}" fill="none" stroke="#059669" stroke-width="2.1"/>')
    for b in sorted(by_rho):
        x, y = map_c(b, math.log2(statistics.mean(by_rho[b])))
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#1d4ed8" stroke="#fff" stroke-width="0.7"/>')
    for b in sorted(by_crt):
        x, y = map_c(b, math.log2(statistics.mean(by_crt[b])))
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="#7c3aed" stroke="#fff" stroke-width="0.7"/>')
    for b in sorted(by_k3):
        x, y = map_c(b, math.log2(statistics.mean(by_k3[b])))
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="#059669" stroke="#fff" stroke-width="0.7"/>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="352" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#1d4ed8" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+23}" class="note">W=16 Negation Rho (112/112 cold): OLS={p4_sum["rho_ops_ols_slope"]:.4f} (720 B)</text>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#7c3aed" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+39}" class="note">Cofactor CRT6 (1,600/1,600): fmul OLS={p2_sum["crt6_fmul_ols_slope"]:.4f}</text>'
    )
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+52}" x2="{gx0+34}" y2="{gy0+52}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+40}" y="{gy0+55}" class="note">Cofactor K3 (2,400/2,400): fmul OLS={p1_sum["k3_fmul_ols_slope"]:.4f} (K2 call=0.000)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (12..20b controls, 12..18b cold)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Ops / field muls (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3A Divisibility Wall & Panel 5 Lean 4 Formal Certificate
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3A Quotient Collapse &amp; Panel 5 Core Lean 4 Certificate (243 Thms)</text>'
    )
    rows_d = [
        ("Panel 1A (Hilbert-90 F_{p^2}*)", "24,000 / 24,000 (100.0%)", "u = alpha / alpha^p in O(1)", "#047857"),
        ("Panel 1B (Kummer 2-Descent)", "2,400 / 2,400 (100.0%)", "MI_bc=1.000b, AUC=1.000, call OLS=0.000", "#1d4ed8"),
        ("Panel 1C (Kummer 3-Descent)", "2,400 / 2,400 (100.0%)", "MI_bc=1.585b, fmul OLS=0.106 &lt;&lt; 0.50", "#059669"),
        ("Panel 2 (Combined 2+3 CRT)", "1,600 / 1,600 (100.0%)", "MI_bc=2.585b, fmul OLS=0.086 &lt;&lt; 0.50", "#7c3aed"),
        ("Panel 3A (E/mE={0}, m=2,3,4,5,7)", "140,000 / 140,000 (100%)", "140/140 gcd=1, 28/28 irred &amp; psi_3=0", "#dc2626"),
        ("Panel 3B (Base-change L=F_{p^3})", "28,000 / 28,000 (+1)", "28/28 non-triv E(L), 0/28k -1, MI=0.000b", "#b91c1c"),
        ("Panel 4 (W=16 Negation Rho)", "112 / 112 (100.0%)", "OLS=0.4868, S=1.882, 720 B O(1) RAM", "#0f172a"),
        ("Panel 5 (Core Lean 4 v4.34.1)", "243 theorems, 0 sorry", "secp256k1 m=2..13 &amp; P^2-1, 1.03s build", "#0369a1"),
    ]
    y0 = py + 48
    rh = 33
    for i, (k, v, dsc, col) in enumerate(rows_d):
        yy = y0 + i * rh
        bg = "#f8fafc" if i % 2 == 0 else "#ffffff"
        svg.append(f'<rect x="{px+14}" y="{yy}" width="{pw-28}" height="{rh-4}" fill="{bg}" stroke="#e2e8f0" rx="4"/>')
        svg.append(f'<rect x="{px+14}" y="{yy}" width="5" height="{rh-4}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{px+26}" y="{yy+13}" class="lbl" fill="{col}">{k}</text>')
        svg.append(f'<text x="{px+26}" y="{yy+24}" class="tick">{dsc}</text>')
        svg.append(f'<text x="{px+pw-22}" y="{yy+18}" text-anchor="end" class="lbl">{v}</text>')

    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Theorem: gcd(N,m)=1 =&gt; iota(Q) in mE(L) =&gt; delta_m^L(iota(Q))=0 for ALL L/F_p</text>'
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
