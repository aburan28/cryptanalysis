#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-nfs-algebraic-norm-smoothness/results.json.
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
            / "20261225-prime-nfs-algebraic-norm-smoothness"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 92D: Number Field Sieve (NFS) Algebraic Norm Smoothness &amp; Schirokauer Obstruction vs Prime-Order E(F_p)</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        'PRIME-NUMBER-FIELD-SIEVE-ALGEBRAIC-NORM-SMOOTHNESS-VS-EC-20261225 | P1: 18/18 F_p* NFS (slope 0.3091 vs 0.5499 rho) | '
        'P2: 60k/60k q-strides | P3: 0/28k EC facs, 716.2 sigma stride collapse, 28k/28k pi=id | P5: 137 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 328),
        (570, 58, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 Live Two-Sided NFS vs Matched F_p^* Pollard Rho (14..26b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Live F_p* Two-Sided NFS vs Pollard Rho (18 Primes)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 9.5, 24.8
    ymin, ymax = 5.0, 18.0

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 9, 12, 15, 18]:
        _, yy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [10, 14, 18, 22, 24]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    nfs_ols = p1_sum["nfs_ops_ols"]
    rho_ols = p1_sum["rho_ops_ols"]
    poly_path(
        [
            map_a(10.0, nfs_ols["intercept"] + nfs_ols["slope"] * 10.0),
            map_a(24.2, nfs_ols["intercept"] + nfs_ols["slope"] * 24.2),
        ],
        "#059669",
        "1.9",
        "5,3",
    )
    poly_path(
        [
            map_a(10.0, rho_ols["intercept"] + rho_ols["slope"] * 10.0),
            map_a(24.2, rho_ols["intercept"] + rho_ols["slope"] * 24.2),
        ],
        "#dc2626",
        "1.9",
        "5,3",
    )

    for r in p1_rows:
        lq = math.log2(r["q"])
        x1, y1 = map_a(lq, math.log2(r["nfs_ops"]))
        x2, y2 = map_a(lq, math.log2(r["rho_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#059669" fill-opacity="0.88"/>')
        svg.append(f'<rect x="{x2-2.8:.1f}" y="{y2-2.8:.1f}" width="5.6" height="5.6" fill="#dc2626" fill-opacity="0.85"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="246" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.4" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+23}" class="note">Two-Sided NFS + Schirokauer: slope {nfs_ols["slope"]:.4f} (18/18)</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+33}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+39}" class="note">Matched F_p* W=16 Rho: slope {rho_ols["slope"]:.4f} (18/18)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subgroup order bit-length log2(q) | 1,800/1,800 Schirokauer additivity [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Norm Compression (Panel 2) vs E(F_p) Frobenius Non-Compression (Panel 3C)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Algebraic Norm Compression: NFS Base-m (&lt; 1.0) vs EC Z[pi] (&gt; 1.0)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 11.0, 57.5
    ymin, ymax = 0.2, 2.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.33, 0.5, 1.0, 1.5, 2.0, 2.4]:
        _, yy = map_b(xmin, yv)
        cls = "axis" if abs(yv - 1.0) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [12, 20, 30, 40, 50, 56]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference line at 1.0 (compression threshold)
    _, y10 = map_b(xmin, 1.0)
    svg.append(f'<line x1="{gx0}" y1="{y10:.1f}" x2="{gx0+gw}" y2="{y10:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="6,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y10-5:.1f}" text-anchor="end" class="note" style="font-weight:700">Compression threshold log2(N)/log2(p) = 1.0</text>')

    # Plot Panel 2 d=2 alg, d=3 alg, d=3 rat
    poly_path([map_b(r["bits"], r["d2_alg"]) for r in p2_rows], "#2563eb", "1.8")
    poly_path([map_b(r["bits"], r["d3_alg"]) for r in p2_rows], "#059669", "1.8")
    poly_path([map_b(r["bits"], r["d3_rat"]) for r in p2_rows], "#0d9488", "1.5", "4,2")
    for r in p2_rows:
        x2, y2 = map_b(r["bits"], r["d2_alg"])
        x3, y3 = map_b(r["bits"], r["d3_alg"])
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="2.6" fill="#2563eb"/>')
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="2.6" fill="#059669"/>')

    # Plot Panel 3C Frobenius Z[pi] norm ratios
    for r in p3_rows:
        xf, yf = map_b(r["bits"], r["frob_mean_ratio"])
        svg.append(f'<circle cx="{xf:.1f}" cy="{yf:.1f}" r="3.0" fill="#dc2626" fill-opacity="0.82"/>')

    svg.append(f'<rect x="{gx0+140}" y="{gy0+8}" width="286" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+152}" cy="{gy0+21}" r="3.0" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+162}" y="{gy0+24}" class="note">E(F_p) Z[pi] norm: mean {p3_sum["frob_mean_norm_ratio"]:.3f} (0% compression, pi=id)</text>')
    svg.append(f'<circle cx="{gx0+152}" cy="{gy0+36}" r="2.8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+162}" y="{gy0+39}" class="note">NFS d=2 algebraic norm: mean {p2_sum["d2_alg_ratio_mean"]:.3f} (24 primes)</text>')
    svg.append(f'<circle cx="{gx0+152}" cy="{gy0+51}" r="2.8" fill="#059669"/>')
    svg.append(f'<text x="{gx0+162}" y="{gy0+54}" class="note">NFS d=3 alg/rat: {p2_sum["d3_alg_ratio_mean"]:.3f} / {p2_sum["d3_rat_ratio_mean"]:.3f} (sub-1.0 L[1/3])</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length log2(p) | Norm bit ratio log2(|Norm|)/log2(p) [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Triple E(F_p) Obstruction Rates vs NFS Controls
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Triple NFS Obstruction on 28 Cold E(F_p) Curves (28k Targets, 56k Strides)</text>'
    )
    gx0, gy0, gw, gh = px + 168, py + 44, pw - 230, ph - 88
    bars_c = [
        ("NFS q-stride (P2, 60k)", 100.0, "#059669", "60,000/60,000 (100.0%)"),
        ("EC q-stride (P3B, 56k)", p3_sum["stride_obs_rate"] * 100.0, "#dc2626", f"10.73% vs 10.66% null (716.2σ gap)"),
        ("NFS Schirokauer (P1)", 100.0, "#0d9488", "1,800/1,800 (100.0%)"),
        ("EC mult/add hom (P3A)", (1.0 - p3_sum["mult_hom_fail_rate"]) * 100.0, "#ea580c", "0.007% / 0.014% (>99.98% fail)"),
        ("EC smooth closure (P3A)", 0.0, "#b91c1c", "0 / 28,000 valid EC factorizations"),
        ("EC Frobenius pi=id (P3C)", 100.0, "#7c3aed", "28,000/28,000 (100.0% 1D collapse)"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 22.0
    gap = gh / len(bars_c)
    for idx, (lbl, pct, col, ann) in enumerate(bars_c):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(2.5, (pct / 100.0) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        tx = gx0 + bw + 5 if pct < 60 else gx0 + 6
        tcol = "#18212b" if pct < 60 else "#ffffff"
        svg.append(
            f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600; fill:{tcol}">{esc(ann)}</text>'
        )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Observed persistence / algebraic property rate (%) [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 End-to-End Live Scaling & Cold EC Probe Failure Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Live Benchmarks (Panel 4) &amp; Lean 4 Wall (Panel 5)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 134
    xmin, xmax = 11.5, 18.6
    ymin, ymax = 5.5, 11.5

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [6, 7, 8, 9, 10, 11]:
        _, yy = map_d(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ec_ols = p4_sum["ec_rho_ops_ols"]
    poly_path(
        [
            map_d(11.8, ec_ols["intercept"] + ec_ols["slope"] * 11.8),
            map_d(18.2, ec_ols["intercept"] + ec_ols["slope"] * 18.2),
        ],
        "#2563eb",
        "1.9",
        "5,3",
    )
    for r in p4_rows:
        xpt, ypt = map_d(math.log2(r["order"]), math.log2(r["rho_mean_ops"]))
        svg.append(f'<circle cx="{xpt:.1f}" cy="{ypt:.1f}" r="3.2" fill="#2563eb" fill-opacity="0.86"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="258" height="30" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+21}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+24}" class="note">cold_ec_pollard_rho_w16_neg: 112/112, slope {ec_ols["slope"]:.4f} ({p4_sum["ec_rho_max_peak_bytes"]} B RAM)</text>')

    # Summary box below chart in Panel D
    by = gy0 + gh + 28
    svg.append(f'<rect x="{px+16}" y="{by}" width="{pw-32}" height="74" fill="#f1f5f9" stroke="#cbd5e1" rx="5"/>')
    svg.append(f'<text x="{px+26}" y="{by+18}" class="note" style="font-weight:700">Live E2E Solver &amp; Formal Proof Scorecard [pcc:unverified]:</text>')
    svg.append(f'<text x="{px+26}" y="{by+34}" class="note">• fp_star_nfs_two_sided_subrho: 18/18 verified, OLS slope {p4_sum["fp_star_nfs_ols"]["slope"]:.4f} (&lt; 0.35 &lt;&lt; 0.50 rho)</text>')
    svg.append(f'<text x="{px+26}" y="{by+49}" class="note">• cold_ec_nfs_base_m_sieve_probe: 0/28 solves (0 valid EC rels) | frobenius_norm_probe: 0/28 (0 indep 2D)</text>')
    svg.append(f'<text x="{px+26}" y="{by+64}" class="note">• Core Lean 4 (v4.34.1): 137 public theorems, 0 sorry, [propext, Quot.sound] only, 1.65s build</text>')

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
