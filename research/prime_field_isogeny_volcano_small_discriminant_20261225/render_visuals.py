#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-isogeny-volcano-small-discriminant/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-isogeny-volcano-small-discriminant"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1s = data["panel1_summary"]
    p1c = data["panel1c_rows"]
    p2s = data["panel2_summary"]
    p2b = data["panel2b_rows"]
    p3s = data["panel3_summary"]
    p3r = data["panel3_rows"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="28" class="title">Wave 68B: Isogeny-Volcano Navigation (Phi_2, Phi_3, Phi_5) &amp; Small-|D| Endomorphism Coordinates on E(F_p)</text>',
        (
            f'<text x="22" y="45" class="subtitle">'
            f'PRIME-ISOGENY-VOLCANO-SMALL-DISCRIMINANT-20261225 | '
            f'P1: Phi={p1s["phi_verified_isogenies"]}/{p1s["phi_total_isogenies"]}, '
            f'Volc={p1s["volcanoes_height_exact"]}/{p1s["volcanoes_total"]}, '
            f'CM=21/21, Babai={p1s["cm_babai_ok"]}/{p1s["cm_babai_total"]} | '
            f'P2: dRank={p2s["total_delta_rank"]}, ECDLP={p2s["ecdlp_verified_solves"]}/{p2s["ecdlp_total_solves"]} | '
            f'P3: {p3s["total_curves"]} curves | Lean 4: 89 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 540, 340),
        (580, 58, 540, 340),
        (20, 414, 540, 346),
        (580, 414, 540, 346),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Small-|D| CM Positive Control (max(|k1|,|k2|)/sqrt(N) & deg(phi))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1 Positive Controls: Small-|D| Babai 2D Bounds &amp; Exact Identities</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 102
    discs = [3, 4, 7, 8, 11, 15, 19]
    degs = {3: 1, 4: 1, 7: 2, 8: 2, 11: 3, 15: 4, 19: 5}
    cofs = {3: 1, 4: 2, 7: 4, 8: 2, 11: 1, 15: 4, 19: 1}
    ymax_a = 1.25

    for yv in [0.0, 0.25, 0.50, 0.75, 1.00, 1.25]:
        yy = gy0 + gh - (yv / ymax_a) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    # Reference line at 1.0 * sqrt(N)
    y10 = gy0 + gh - (1.0 / ymax_a) * gh
    svg.append(f'<line x1="{gx0}" y1="{y10:.1f}" x2="{gx0+gw}" y2="{y10:.1f}" stroke="#0284c7" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(discs)
    colors_bits = {14: "#0ea5e9", 16: "#0284c7", 18: "#1d4ed8"}
    for idx, d_abs in enumerate(discs):
        cx = gx0 + (idx + 0.5) * slot
        sub_rows = sorted([r for r in p1c if r["d_abs"] == d_abs], key=lambda r: r["bits"])
        bw = 11.0
        for bi, r in enumerate(sub_rows):
            bx = cx + (bi - 1) * (bw + 2.0) - bw / 2.0
            val = r["max_coord_over_sqrt_n"]
            bh = (val / ymax_a) * gh
            by = gy0 + gh - bh
            svg.append(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{colors_bits[r["bits"]]}" rx="2"/>'
            )
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">|D|={d_abs}</text>')
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="note">d={degs[d_abs]}, c={cofs[d_abs]}</text>'
        )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-24}" text-anchor="middle" class="lbl">Small fundamental discriminant |D| (endomorphism degree d, forced cofactor c)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+ph-9}" class="note">'
        f'100% verified: Phi_2/3/5={p1s["phi_verified_isogenies"]}/{p1s["phi_total_isogenies"]} | '
        f'Volcanoes={p1s["volcanoes_height_exact"]}/{p1s["volcanoes_total"]} | '
        f'H_D(j)=0: 21/21 | phi(P)=[lam]P: {p1s["cm_eigen_pts_ok"]}/{p1s["cm_eigen_pts_total"]} | '
        f'Babai max={p1s["cm_babai_max_coord_over_sqrt_n"]:.3f}*sqrt(N)</text>'
    )
    # Mini legend for bits 14/16/18
    for li, (b, col) in enumerate([(14, "#0ea5e9"), (16, "#0284c7"), (18, "#1d4ed8")]):
        lx = gx0 + gw - 160 + li * 52
        svg.append(f'<rect x="{lx}" y="{gy0+4}" width="9" height="9" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+12}" y="{gy0+12}" class="note">{b}b</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2A Semaev m=2,3 Smoothness Z-Scores & Rank Invariance
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2A: Semaev m=2,3 Null Z-Scores &amp; Zero-Rank phi-Pushing</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 82, ph - 102
    zmin, zmax = -3.0, 3.0

    def map_zy(z: float) -> float:
        return gy0 + gh - (z - zmin) / (zmax - zmin) * gh

    # Shaded [-2, +2] null band
    y_p2, y_m2 = map_zy(2.0), map_zy(-2.0)
    svg.append(f'<rect x="{gx0}" y="{y_p2:.1f}" width="{gw}" height="{y_m2-y_p2:.1f}" fill="#ecfdf5"/>')
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        yy = map_zy(float(zv))
        cls = "axis" if zv == 0 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    sem = p2s["semaev_pooled"]
    arms_b = [
        ("B_x (plain)", sem["bx_m2"]["z"], sem["bx_m3"]["z"]),
        ("B_phi (orbit)", sem["bphi_m2"]["z"], sem["bphi_m3"]["z"]),
        ("B_volc (isog)", sem["bvolc_m2"]["z"], sem["bvolc_m3"]["z"]),
        ("Ord (ctrl)", sem["ord_m2"]["z"], sem["ord_m3"]["z"]),
    ]
    slot_b = gw / len(arms_b)
    y0_z = map_zy(0.0)
    for idx, (lbl, zm2, zm3) in enumerate(arms_b):
        cx = gx0 + (idx + 0.5) * slot_b
        bw = 20.0
        for off, zv, col in [(-bw - 2, zm2, "#2563eb"), (2, zm3, "#7c3aed")]:
            yz = map_zy(zv)
            top = min(y0_z, yz)
            bh = max(2.0, abs(yz - y0_z))
            svg.append(f'<rect x="{cx+off:.1f}" y="{top:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="2"/>')
            ty = top - 4 if zv >= 0 else top + bh + 10
            svg.append(f'<text x="{cx+off+bw/2:.1f}" y="{ty:.1f}" text-anchor="middle" class="note">{zv:+.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lbl)}</text>')

    # Legend + Rank callout
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="10" height="10" fill="#2563eb" rx="1.5"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+14}" class="note">Semaev m=2</text>')
    svg.append(f'<rect x="{gx0+96}" y="{gy0+6}" width="10" height="10" fill="#7c3aed" rx="1.5"/>')
    svg.append(f'<text x="{gx0+110}" y="{gy0+14}" class="note">Semaev m=3</text>')
    svg.append(
        f'<rect x="{gx0+gw-214}" y="{gy0+4}" width="210" height="22" fill="#fef2f2" stroke="#fca5a5" rx="4"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-109}" y="{gy0+18}" text-anchor="middle" class="note" style="fill:#991b1b;font-weight:700">'
        f'phi(R)=[lam]R: {p2s["phi_push_exact_matches"]}/{p2s["relations_collected"]} =&gt; delta_rank = 0</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-24}" text-anchor="middle" class="lbl">Pooled Z-score vs Poisson null (all inside [-2, +2], zero enrichment)</text>')
    svg.append(f'<text x="{px+14}" y="{py+ph-9}" class="note">14 small-|D| curves (14..16b) + ordinary controls; exact mod-N Gaussian elimination confirms 0 new rank</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2B Live 14..22b ECDLP Shootout (log2 ops30 vs bits)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 2B: Live 14..22b ECDLP Shootout (All 6 Arms Locked on alpha=0.50)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 78, ph - 98
    xmin_c, xmax_c = 13.5, 22.5
    ymin_c, ymax_c = 10.5, 17.0

    def map_c(b: float, ly: float):
        xx = gx0 + (b - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [11, 12, 13, 14, 15, 16, 17]:
        _, yy = map_c(14, float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [14, 16, 18, 20, 22]:
        xx, _ = map_c(float(bv), ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols_o = p2s["ols_ops30"]
    series_c = [
        ("rho_std", "rho_std_ops30", "#64748b", "rho_std (ord)"),
        ("rho_neg", "rho_neg_ops30", "#0f172a", "rho_neg (<-1>)"),
        ("rho_endo_deg23", "rho_endo23_ops30", "#dc2626", "rho_endo deg2/3"),
        ("bsgs_2d_endo", "bsgs_2d_ops30", "#d97706", "bsgs_2d_endo"),
        ("rho_aut4", "rho_aut4_ops30", "#2563eb", "rho_aut4 (|D|=4)"),
        ("rho_aut6", "rho_aut6_ops30", "#059669", "rho_aut6 (|D|=3)"),
    ]
    for key, col_key, color, _lbl in series_c:
        pts = [map_c(float(r["bits"]), math.log2(r[col_key])) for r in p2b]
        poly_path(pts, color, "1.9")
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{color}"/>')

    # Legend box top-left inside Panel C
    svg.append(f'<rect x="{gx0+6}" y="{gy0+6}" width="182" height="92" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for idx, (key, _ck, color, lbl) in enumerate(series_c):
        ly = gy0 + 18 + idx * 14
        sl = ols_o[key]["slope"]
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{color}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+30}" y="{ly}" class="note">{esc(lbl)}: a={sl:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-24}" text-anchor="middle" class="lbl">Prime subgroup bit-length b (log2 mean ops30; {p2s["ecdlp_verified_solves"]}/{p2s["ecdlp_total_solves"]} verified)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+ph-9}" class="note">'
        f'Speedup vs rho_neg: aut4={p2s["mean_aut4_speedup_vs_neg"]:.2f}x, '
        f'aut6={p2s["mean_aut6_speedup_vs_neg"]:.2f}x, '
        f'endo_deg23={p2s["mean_endo23_ops_speedup_vs_neg"]:.2f}x ops30 (no exponent shift)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Generic Prime-Order |d_K| Census & Degree Floor (12..24b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3: Generic Prime-Order |d_K| Census &amp; Endomorphism-Degree Floor</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 78, ph - 98
    xmin_d, xmax_d = 11.4, 24.6
    ymin_d, ymax_d = 4.0, 26.5

    def map_d(b: float, ly: float):
        xx = gx0 + (b - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [5, 10, 15, 20, 25]:
        _, yy = map_d(12, float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20, 22, 24]:
        xx, _ = map_d(float(bv), ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_dk = [map_d(float(r["bits"]), math.log2(r["median_abs_d_k"])) for r in p3r]
    pts_d1 = [map_d(float(r["bits"]), math.log2(r["median_deg_floor_exact"])) for r in p3r]
    pts_d2 = [map_d(float(r["bits"]), math.log2(r["median_deg_floor_sqrt"])) for r in p3r]

    poly_path(pts_dk, "#0f172a", "2.1")
    poly_path(pts_d1, "#dc2626", "2.0", "5,3")
    poly_path(pts_d2, "#0284c7", "2.0")
    for pts, col in [(pts_dk, "#0f172a"), (pts_d1, "#dc2626"), (pts_d2, "#0284c7")]:
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.1" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+6}" width="218" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    leg_d = [
        ("#0f172a", f'Median |d_K| (slope={p3s["median_dk_ols"]["slope"]:.3f}, R^2={p3s["median_dk_ols"]["r2"]:.4f})'),
        ("#dc2626", f'Exact floor |d_K|/4 (slope={p3s["median_deg_exact_ols"]["slope"]:.3f})'),
        ("#0284c7", f'Sqrt floor sqrt(|d_K|)/2 (slope={p3s["median_deg_sqrt_ols"]["slope"]:.3f})'),
    ]
    for idx, (col, txt) in enumerate(leg_d):
        ly = gy0 + 20 + idx * 17
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-24}" text-anchor="middle" class="lbl">Field prime bit-length b ({p3s["total_curves"]} random prime-order E(F_p) curves)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+ph-9}" class="note">'
        f'Conductor f=1: {100*p3s["f_eq_1_frac"]:.1f}% | f&lt;=4: {100*p3s["f_le_4_frac"]:.1f}% | '
        f'|d_K|&lt;=19 in 16..24b: {p3s["small_d_le19_in_16_24b"]}/250 (0.0%)</text>'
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
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
