#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-pairing-distortion-verheul-bk/results.json.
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
            / "20261225-prime-pairing-distortion-verheul-bk"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p2a = data["panel2a_summary"]
    p2b = data["panel2b_summary"]
    buckets = data["panel2b_buckets"]
    p3 = data["panel3_summary"]
    modes = data["panel3_modes"]
    solves = data["panel3_solve_rows"]

    W, H = 1140, 780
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
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 60D: Prime-Field E(F_p) Pairing Degeneracy, Verheul Impossibility, BK k=ord_N(p) &amp; Miller Audit</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-PAIRING-DISTORTION-VERHEUL-BK-20261225 | P1A/1B MOV: {p1a["mov_solved"]}/{p1a["total_targets"]} &amp; {p1b["mov_solved"]}/{p1b["total_targets"]} | '
        f'P2A Verheul: {p2a["tate_self_one"]}/{p2a["total_endo_checks"]} Tate &amp; Weil=1 | '
        f'P2B BK (n=2048): slope {p2b["ols_log2k_vs_log2n"]["slope"]:.4f} | '
        f'P3 Miller: {p3["overall_bilin_mismatch_rate"]*100:.4f}% mis, 64/64 IC vs rho | Lean 4: 96 thms (0 sorry) [pcc:unverified]'
        f"</text>"
    )

    panels = [
        (20, 62, 542, 342),
        (578, 62, 542, 342),
        (20, 420, 542, 342),
        (578, 420, 542, 342),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Control 1A/1B & Verheul 2A Verification Matrix (100% vs 0%)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Pairing Controls vs Ordinary Verheul Annihilation</text>'
    )
    gx0, gy0, gw, gh = px + 168, py + 44, pw - 218, ph - 88
    bars_a = [
        ("1A: SS k=2 MOV solve", 100.0 * p1a["mov_solved"] / p1a["total_targets"], f'{p1a["mov_solved"]}/{p1a["total_targets"]}', "#059669"),
        ("1B: Ord k=2,3,4,6 G2 MOV", 100.0 * p1b["mov_solved"] / p1b["total_targets"], f'{p1b["mov_solved"]}/{p1b["total_targets"]}', "#0d9488"),
        ("1B: Ord F_p-Endo e=1", 100.0 * p1b["trivial_self_pairings"] / p1b["total_self_pairings"], f'{p1b["trivial_self_pairings"]}/{p1b["total_self_pairings"]}', "#dc2626"),
        ("2A: Frob commutes (32c)", 100.0 * p2a["frob_commutes_ok"] / p2a["total_endo_checks"], f'{p2a["frob_commutes_ok"]}/{p2a["total_endo_checks"]}', "#2563eb"),
        ("2A: Tate self-pair = 1", 100.0 * p2a["tate_self_one"] / p2a["total_endo_checks"], f'{p2a["tate_self_one"]}/{p2a["total_endo_checks"]}', "#dc2626"),
        ("2A: Weil self-pair = 1", 100.0 * p2a["weil_self_one"] / p2a["total_endo_checks"], f'{p2a["weil_self_one"]}/{p2a["total_endo_checks"]}', "#b91c1c"),
        ("3: Raw F_p Miller bilin=1", 100.0 * (1.0 - p3["overall_bilin_mismatch_rate"]), f'{(1.0-p3["overall_bilin_mismatch_rate"])*100:.4f}%', "#7c3aed"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    bh = 22.0
    gap = gh / len(bars_a)
    for idx, (lbl, pct, txt, col) in enumerate(bars_a):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(3.0, (pct / 100.0) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Exact empirical verification rate (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: BK Embedding-Degree Explosion & NFS vs Pollard Rho (12..24b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Balasubramanian-Koblitz k=ord_N(p) Explosion (2,048 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 86, ph - 88
    xmin, xmax = 11.7, 24.3
    ymin, ymax = 0.0, 29.0  # log2 scale of (bits/ops): log2(log2(p^k)), log2(NFS), log2(rho), log2(k)
    def map_bx(v: float) -> float:
        return gx0 + (v - xmin) / (xmax - xmin) * gw
    def map_by(v: float) -> float:
        return gy0 + gh - (v - ymin) / (ymax - ymin) * gh

    for xv in [12, 14, 16, 18, 20, 22, 24]:
        xx = map_bx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [0, 5, 10, 15, 20, 25]:
        yy = map_by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Three curves: log2(F_{p^k} bit-length = k*log2 p), log2(median k), log2(NFS log-work), log2(sqrt(N) = rho)
    series_b = [
        ("Single F_{p^k} elem bits (k log_2 p)", [math.log2(b["median_log2_pk_bits"]) for b in buckets], "#7c3aed"),
        ("Median k = ord_N(p) (slope 0.992)", [math.log2(b["median_k"]) for b in buckets], "#dc2626"),
        ("log_2(L_{p^k}(1/3)) bits (NFS)", [math.log2(b["median_log2_nfs_l13"]) for b in buckets], "#d97706"),
        ("Pollard rho log_2(sqrt(N))", [math.log2(b["median_log2_rho"]) for b in buckets], "#059669"),
    ]
    for lbl, ys, col in series_b:
        pts_str = " ".join(f"{map_bx(b['bits']):.1f},{map_by(y):.1f}" for b, y in zip(buckets, ys))
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1" points="{pts_str}"/>')
        for b, y in zip(buckets, ys):
            svg.append(f'<circle cx="{map_bx(b["bits"]):.1f}" cy="{map_by(y):.1f}" r="3.0" fill="{col}"/>')

    # Legend box
    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="228" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (lbl, _, col) in enumerate(series_b):
        yy = ly + 14 + idx * 16
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="note">{esc(lbl)}</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="font-weight:600">'
        f'Pr[k=N-1]={p2b["frac_primitive_root"]:.3f} (Artin 0.374) | 20..24b k&lt;=log^2 N: 0'
        f"</text>"
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve bit-length (12..24b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Magnitude (log_2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 Truncated F_p-Only Miller Leakage Z-Scores (200-perm null)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Raw F_p-Only Miller Leakage Audit (32,768 pts, 200-Perm Null)</text>'
    )
    gx0, gy0, gw, gh = px + 96, py + 44, pw - 126, ph - 88
    zmin, zmax = -3.5, 3.5
    def map_cx(z: float) -> float:
        return gx0 + (z - zmin) / (zmax - zmin) * gw

    # Shaded +/- 2.0 null band
    x_m2, x_p2 = map_cx(-2.0), map_cx(2.0)
    svg.append(f'<rect x="{x_m2:.1f}" y="{gy0}" width="{x_p2-x_m2:.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.55"/>')
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        xx = map_cx(zv)
        cls = "axis" if zv == 0 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+d}σ</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    step_y = gh / len(modes)
    for idx, m in enumerate(modes):
        yy = gy0 + (idx + 0.5) * step_y
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note">{esc(m["label"])}</text>')
        for off, zval, col in [
            (-7.0, m["pooled_pearson_z"], "#2563eb"),
            (0.0, m["pooled_mi_z"], "#d97706"),
            (7.0, m["pooled_walsh_z"], "#059669"),
        ]:
            x0 = map_cx(0.0)
            x1 = map_cx(max(zmin + 0.1, min(zmax - 0.1, zval)))
            svg.append(f'<line x1="{x0:.1f}" y1="{yy+off:.1f}" x2="{x1:.1f}" y2="{yy+off:.1f}" stroke="{col}" stroke-width="2.0"/>')
            svg.append(f'<circle cx="{x1:.1f}" cy="{yy+off:.1f}" r="3.4" fill="{col}"/>')

    # Legend
    lx, ly = gx0 + 6, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="176" height="54" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (lbl, col) in enumerate([("Pearson r(f, k)", "#2563eb"), ("8x8 Mutual Info", "#d97706"), ("LSB Walsh Bias", "#059669")]):
        yy = ly + 14 + idx * 16
        svg.append(f'<circle cx="{lx+12}" cy="{yy-3}" r="3.4" fill="{col}"/>')
        svg.append(f'<text x="{lx+22}" y="{yy}" class="note">{lbl}</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="font-weight:600">'
        f'B_mil vs B_rand rel-rate: {p3["rel_rate_mil_frac"]*100:.2f}% vs {p3["rel_rate_rand_frac"]*100:.2f}% (Z={p3["rel_rate_z"]:+.2f})'
        f"</text>"
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Pooled Z-score vs 200-permutation null (green = +/-2σ)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Live 64/64 Verified Solves: W=16 Pollard Rho vs Miller-FB IC
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live 64/64 Solves: W=16 Pollard Rho vs Miller-FB IC (12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 88, ph - 88
    xmin, xmax = 11.5, 20.5
    ymin, ymax = 11.0, 22.0  # log2(ops30)
    def map_dx(v: float) -> float:
        return gx0 + (v - xmin) / (xmax - xmin) * gw
    def map_dy(v: float) -> float:
        return gy0 + gh - (v - ymin) / (ymax - ymin) * gh

    for xv in [12, 14, 16, 18, 20]:
        xx = map_dx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [12, 14, 16, 18, 20, 22]:
        yy = map_dy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Scatter all 64 points + OLS lines
    for r in solves:
        x = map_dx(math.log2(r["n"]))
        y_rho = map_dy(math.log2(r["rho_ops30"]))
        y_ic = map_dy(math.log2(r["mil_ic_ops30"]))
        svg.append(f'<circle cx="{x:.1f}" cy="{y_rho:.1f}" r="2.7" fill="#059669" fill-opacity="0.78"/>')
        svg.append(f'<circle cx="{x:.1f}" cy="{y_ic:.1f}" r="2.7" fill="#dc2626" fill-opacity="0.78"/>')

    for ols, col in [(p3["rho_ops30_ols"], "#059669"), (p3["mil_ic_ops30_ols"], "#dc2626")]:
        x1, x2 = 11.7, 20.1
        y1 = ols["slope"] * x1 + ols["intercept"]
        y2 = ols["slope"] * x2 + ols["intercept"]
        svg.append(f'<line x1="{map_dx(x1):.1f}" y1="{map_dy(y1):.1f}" x2="{map_dx(x2):.1f}" y2="{map_dy(y2):.1f}" stroke="{col}" stroke-width="2.1"/>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="256" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+15}" r="3.4" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+18}" class="note">Miller-FB IC (64/64, slope {p3["mil_ic_ops30_ols"]["slope"]:.3f}, {p3["mean_mil_ic_over_rho_ops30"]:.1f}x)</text>')
    svg.append(f'<circle cx="{lx+12}" cy="{ly+32}" r="3.4" fill="#059669"/>')
    svg.append(f'<text x="{lx+22}" y="{ly+35}" class="note">W=16 Pollard rho (64/64, slope {p3["rho_ops30_ols"]["slope"]:.3f}, O(1) RAM)</text>')

    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="font-weight:600">Miller-FB IC slower on {p3["mil_ic_slower_than_rho_count"]}/{p3["ic_total_targets"]} targets (100%)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime subgroup order log_2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total cost log_2(ops30)</text>')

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
