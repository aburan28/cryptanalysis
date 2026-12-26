#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-vieta-slope-line-sieve/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-vieta-slope-line-sieve" / "results.json").read_text()
    )

    p1a_sum = data["panel1a_summary"]
    p1b_rows = data["panel1b_rows"]
    p1b_sum = data["panel1b_summary"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1120, 760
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

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 64A: Prime-Field E(F_p) O(1)-RAM Vieta Slope Sieve (m = 2, 3) &amp; Last-Coefficient Wraparound Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-VIETA-SLOPE-LINE-SIEVE-20261225 | P1A: 100.0% recall (155/155 m=2, 10/10 m=3) | '
        f'P1B: 10/10 F_p* 2D line sieve | P2: 307.5k m=2 + 481.9k m=3 | P3: 64/64 verified | P4: 85 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 338),
        (570, 404, 530, 338),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control 1B - Live 2D Line Sieving in F_p^* vs Pollard rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control 1B: F_p* 2D Line Sieve vs Pollard rho (24..32b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 21.5, 31.8
    ymin, ymax = 10.5, 17.2

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [11, 12, 13, 14, 15, 16, 17]:
        _, yy = map_a(22, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [22, 24, 26, 28, 30]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    mm_ols = p1b_sum["sieve_modmul_ols"]
    rho_ols = p1b_sum["rho_ops_ols"]
    poly_path(
        [map_a(22.0, mm_ols["intercept"] + mm_ols["slope"] * 22.0),
         map_a(31.2, mm_ols["intercept"] + mm_ols["slope"] * 31.2)],
        "#059669", "1.9", "5,3"
    )
    poly_path(
        [map_a(22.0, rho_ols["intercept"] + rho_ols["slope"] * 22.0),
         map_a(31.2, rho_ols["intercept"] + rho_ols["slope"] * 31.2)],
        "#dc2626", "1.9", "5,3"
    )

    for r in p1b_rows:
        lq = math.log2(r["q"])
        x1, y1 = map_a(lq, math.log2(r["line_sieve_mod_muls"]))
        x2, y2 = map_a(lq, math.log2(r["rho_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.6" fill="#059669"/>')
        svg.append(f'<rect x="{x2-3.2:.1f}" y="{y2-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626"/>')

    # Legend A
    lx0, ly0 = gx0 + 10, gy0 + 12
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="268" height="52" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx0+12}" cy="{ly0+15}" r="3.6" fill="#059669"/>')
    svg.append(f'<text x="{lx0+22}" y="{ly0+18}" class="note">2D Line Sieve mod-muls (slope {mm_ols["slope"]:.3f}, 30-32b {p1b_sum["bits_30_32_mean_modmul_speedup"]:.2f}x win)</text>')
    svg.append(f'<rect x="{lx0+8.8}" y="{ly0+27.8}" width="6.4" height="6.4" fill="#dc2626"/>')
    svg.append(f'<text x="{lx0+22}" y="{ly0+34}" class="note">Pollard rho F_p* (slope {rho_ols["slope"]:.3f}, 40/40 verified)</text>')
    svg.append(f'<text x="{lx0+10}" y="{ly0+47}" class="note" style="fill:#0f766e">No mod-p wraparound: L(1/2) beats rho on 6/6 (28..32b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subgroup order log2(q) [bits]</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Modular multiplications (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 Last-Coefficient Wraparound Uniformity Histogram (m = 2)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Prime-Order E(F_p) m=2 Last-Coefficient e_2(m) mod p (307.5k Slopes)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 80, ph - 92
    bins2 = p2_sum["m2_hist_bins"]
    nb = len(bins2)
    mean_b = p2_sum["m2_total_slopes"] / nb
    ymin_b, ymax_b = 0.85, 1.15

    def map_b(idx_f: float, ratio: float):
        xx = gx0 + (idx_f / nb) * gw
        yy = gy0 + gh - (ratio - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for rv in [0.90, 0.95, 1.00, 1.05, 1.10]:
        _, yy = map_b(0, rv)
        cls = "axis" if abs(rv - 1.0) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{rv:.2f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # +-2 sigma uniform band around 1.0
    sig2 = 2.0 / math.sqrt(mean_b)
    _, y_hi = map_b(0, 1.0 + sig2)
    _, y_lo = map_b(0, 1.0 - sig2)
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo-y_hi:.1f}" fill="#10b981" fill-opacity="0.12"/>')

    bar_w = gw / nb - 2.0
    _, y_base = map_b(0, ymin_b)
    for i, cnt in enumerate(bins2):
        rat = cnt / mean_b
        xx, yy = map_b(i + 0.1, rat)
        h_bar = max(1.0, y_base - yy)
        svg.append(f'<rect x="{xx:.1f}" y="{yy:.1f}" width="{bar_w:.1f}" height="{h_bar:.1f}" fill="#2563eb" fill-opacity="0.72"/>')
    for xv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx = gx0 + xv * gw
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')

    # Annotation box B
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="{gw-16}" height="44" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+21}" class="note">m=2: chi2={p2_sum["m2_chi2"]:.2f} (p={p2_sum["m2_chi2_p"]:.3f}), KS p={p2_sum["m2_ks_p"]:.3f}, Box Z={p2_sum["m2_e2_box_z"]:+.2f}, Rels Z={p2_sum["m2_rels_z"]:+.2f} (302/293.7)</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+37}" class="note">m=3 (481.9k pairs): 1 hit vs 0.725 exp (Z={p2_sum["m3_hits_z"]:+.2f}); small-(m,b): {p2_sum["small_mb_half_hits"]}/{p2_sum["rand_null_half_hits"]} (Z={p2_sum["small_mb_enrichment_z"]:+.2f})</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized residue e_2(m) / p in [0, 1) (32 uniform bins; green = +-2 sigma)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Bin count / uniform mean</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 Cold ECDLP Scaling (12..18b, 16 Curves, 64/64 Verified)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold ECDLP Shootout: ops30 Scaling (12..18b, 64/64 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_c, xmax_c = 10.8, 18.2
    ymin_c, ymax_c = 9.5, 25.5

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [10, 13, 16, 19, 22, 25]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [11, 12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols3 = p3_sum["ols_ops30"]
    series = [
        ("vieta_slope_sieve_m2_ic", "#dc2626", "Vieta m=2 IC (O(1) RAM)"),
        ("mitm_hash_m2_ic", "#d97706", "MITM Hash m=2 IC (O(L) RAM)"),
        ("pollard_rho_w16", "#059669", "Pollard rho W=16 (neg-map)"),
    ]
    for key, col, _ in series:
        o = ols3[key]
        poly_path(
            [map_c(11.1, o["intercept"] + o["slope"] * 11.1),
             map_c(17.9, o["intercept"] + o["slope"] * 17.9)],
            col, "1.9", "5,3"
        )
    for r in p3_rows:
        ln = math.log2(r["n"])
        xv, yv = map_c(ln, math.log2(r["vieta_m2"]["ops30"]))
        xm, ym = map_c(ln, math.log2(r["mitm_m2"]["ops30"]))
        xr, yr = map_c(ln, math.log2(r["pollard_rho_w16"]["mean_ops30"]))
        svg.append(f'<circle cx="{xv:.1f}" cy="{yv:.1f}" r="3.4" fill="#dc2626"/>')
        svg.append(f'<rect x="{xm-2.8:.1f}" y="{ym-2.8:.1f}" width="5.6" height="5.6" fill="#d97706"/>')
        svg.append(f'<polygon points="{xr:.1f},{yr-3.8:.1f} {xr-3.5:.1f},{yr+3.2:.1f} {xr+3.5:.1f},{yr+3.2:.1f}" fill="#059669"/>')

    # Legend C
    lx0, ly0 = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="252" height="54" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    for idx_s, (key, col, label) in enumerate(series):
        yy = ly0 + 15 + idx_s * 15
        svg.append(f'<line x1="{lx0+8}" y1="{yy-3}" x2="{lx0+22}" y2="{yy-3}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<text x="{lx0+28}" y="{yy}" class="note">{esc(label)}: slope {ols3[key]["slope"]:.3f}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve prime order log2(N) [bits]</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total ops30 = fmul + 30 finv (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: 18-Bit Cold ECDLP Overhead & Vieta Compression vs Conservation
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 18-Bit Cold ECDLP Cost Ratio vs Pollard rho &amp; Summary Gates</text>'
    )
    gx0, gy0, gw, gh = px + 146, py + 44, pw - 216, 146
    r18 = [r for r in p3_rows if r["bits"] == 18]
    rho_18 = statistics.mean(r["pollard_rho_w16"]["mean_ops30"] for r in r18)
    mitm_18 = statistics.mean(r["mitm_m2"]["ops30"] for r in r18)
    vieta_18 = statistics.mean(r["vieta_m2"]["ops30"] for r in r18)

    bars = [
        ("Pollard rho W=16", 1.0, "2.5 KiB", "#059669"),
        ("MITM Hash m=2 IC", mitm_18 / rho_18, "5.6 KiB", "#d97706"),
        ("Vieta Slope m=2 IC", vieta_18 / rho_18, "128 B*", "#dc2626"),
    ]
    max_log = math.log10(10000.0)
    for xv in [1, 10, 100, 1000, 10000]:
        xx = gx0 + math.log10(xv) / max_log * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 26.0
    gap = gh / len(bars)
    for i, (lbl, rat, mem, col) in enumerate(bars):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = max(6.0, math.log10(max(1.0, rat)) / max_log * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(
            f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{rat:.1f}x ({mem})</text>'
        )

    # Bottom summary box inside Panel D
    by = gy0 + gh + 26
    svg.append(f'<rect x="{px+14}" y="{by}" width="{pw-28}" height="106" fill="#f8fafc" stroke="#cbd5e1" rx="5"/>')
    lines = [
        f'Control 1A (Vieta Completeness): m=2 155/155 (100.0%, comp {p1a_sum["min_m2_compression"]:.1f}x..{p1a_sum["max_m2_compression"]:.1f}x); m=3 10/10 (100.0%, {p1a_sum["min_m3_compression_9l3"]:.1f}x..{p1a_sum["max_m3_compression_9l3"]:.1f}x)',
        f'Control 1B (F_p* 2D Line Sieve): 10/10 verified, mod-mul slope 0.317 vs rho 0.518 (2.13x win at 30-32b)',
        f'Panel 2 (Last-Coeff Wraparound): m=2 e_2 uniform (p_chi2={p2_sum["m2_chi2_p"]:.3f}, Z_rel={p2_sum["m2_rels_z"]:+.2f}); m=3 1 hit / 481.9k pairs (Omega(p))',
        f'Panel 3 (18b Cold ECDLP, 64/64): Vieta 18.33M ops30 (21.7x > MITM, 3,711x > rho; *128 B finder RAM)',
        'Panel 4 (Core Lean 4 v4.34.1): 85 constructive theorems, 0 sorry, [propext, Quot.sound]: W_m2 >= 2cN, W_m3 >= 6cLN >> sqrt(N)',
    ]
    for i, ln in enumerate(lines):
        svg.append(f'<text x="{px+22}" y="{by+18+i*19}" class="note">{esc(ln)}</text>')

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
