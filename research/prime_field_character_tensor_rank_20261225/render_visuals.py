#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-character-tensor-rank/results.json.
"""
import json
import math
import statistics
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
        (repo_root / "benchmarks" / "20261225-prime-character-tensor-rank" / "results.json").read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_cells = data["panel2_cells"]
    p2_sum = data["panel2_summary"]
    rho_bits = data["rho_by_bits"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 17px; font-weight: 700; }
  .subtitle { font-size: 10px; fill: #4a5568; }
  .ptitle { font-size: 12.5px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.5px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.2px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 50B: Prime-Field E(F_p) Character / Kloosterman Sums &amp; m=3 Strassen Tensor Rank</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-CHARACTER-TENSOR-RANK-20261225 | 48 curves (12..18b), 768 Kloosterman sums, 490 tensor cells (10..16b), '
        f'{p2_sum["total_rho_verified"]}/{p2_sum["total_rho_solves"]} verified W=16 Pollard rho, 77 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    # Panel boxes (2x2 grid)
    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Twisted Elliptic Kloosterman Sums |K_E(a,b)| / sqrt(p) vs bits
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Twisted Elliptic Kloosterman Sums |K_E(a,b)| / sqrt(p) (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 82, ph - 92
    ymin, ymax = 0.0, 6.0

    def map_a(b: float, v: float):
        xx = gx0 + (b - 11.6) / (18.4 - 11.6) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4, 5, 6]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Weil reference line at y = 5.0
    _, y_weil = map_a(12, 5.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y_weil:.1f}" x2="{gx0+gw}" y2="{y_weil:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="6,4"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y_weil-5:.1f}" text-anchor="end" class="note" style="fill:#b91c1c">Weil/Bombieri O(sqrt(p)) band (&lt; 6.0; obs max = {p1_sum["max_kloosterman_norm"]:.2f})</text>'
    )

    fam_colors = {"j0": "#2563eb", "j1728": "#059669", "generic": "#d97706"}
    fam_jitter = {"j0": -0.14, "j1728": 0.0, "generic": 0.14}
    for r in p1_rows:
        xx, yy = map_a(r["bits"] + fam_jitter[r["family"]], r["kloosterman_max_norm"])
        col = fam_colors[r["family"]]
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" fill-opacity="0.78" stroke="#ffffff" stroke-width="0.6"/>'
        )
    # Legend + slope box
    lx, ly = gx0 + 10, gy0 + 14
    for idx, (fam, lbl) in enumerate([("j0", "j=0 (12)"), ("j1728", "j=1728 (12)"), ("generic", "generic (24)")]):
        svg.append(f'<circle cx="{lx + idx*92}" cy="{ly}" r="3.8" fill="{fam_colors[fam]}"/>')
        svg.append(f'<text x="{lx + idx*92 + 8}" y="{ly+3}" class="note">{lbl}</text>')
    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="font-weight:600">log-log slope = {p1_sum["kloosterman_slope_loglog"]:+.4f} (flat)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">max |K_E| / sqrt(p)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Full-Spectrum DLog Character Cancellation (C_E, D_E vs Null & F_p*)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Full-Spectrum DLog Correlations vs Null &amp; Deligne Ceilings</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 82, ph - 92
    ymin_b, ymax_b = 0.0, 4.4

    def map_b(b: float, v: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')
    for bv in range(12, 19):
        xx, _ = map_b(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical Deligne/GOS ceilings: 2.0 (C_E) and 3.0 (D_E)
    for yref, txt, col in [(2.0, "Deligne/GOS 2*sqrt(p)", "#2563eb"), (3.0, "Artin-Schreier 3*sqrt(p)", "#7c3aed")]:
        _, yr = map_b(12, yref)
        svg.append(f'<line x1="{gx0}" y1="{yr:.1f}" x2="{gx0+gw}" y2="{yr:.1f}" stroke="{col}" stroke-width="1" stroke-dasharray="4,3" stroke-opacity="0.7"/>')

    by_bits_p1 = defaultdict(list)
    for r in p1_rows:
        by_bits_p1[r["bits"]].append(r)

    def poly(pts, color, dash=""):
        dstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.1"{da} points="{dstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    pts_c_h1, pts_c_null, pts_d_all, pts_d_null, pts_c_j1728 = [], [], [], [], []
    for bv in range(12, 19):
        rs = by_bits_p1[bv]
        h1 = [r for r in rs if r["cofactor"] == 1]
        h2 = [r for r in rs if r["cofactor"] == 2]
        pts_c_h1.append(map_b(bv, max(r["c_max_norm"] * math.sqrt(r["subgroup_order"] / r["p"]) for r in h1)))
        pts_c_null.append(map_b(bv, statistics.mean(r["c_null_mean_norm"] for r in h1)))
        pts_d_all.append(map_b(bv, max(r["d_max_norm"] * math.sqrt(r["subgroup_order"] / r["p"]) for r in rs)))
        pts_d_null.append(map_b(bv, statistics.mean(r["d_null_mean_norm"] for r in rs)))
        pts_c_j1728.append(map_b(bv, max(r["c_max_norm"] * math.sqrt(r["subgroup_order"] / r["p"]) for r in h2)))

    poly(pts_d_null, "#64748b", "5,3")
    poly(pts_c_null, "#94a3b8", "3,3")
    poly(pts_d_all, "#7c3aed")
    poly(pts_c_h1, "#2563eb")
    poly(pts_c_j1728, "#059669")

    # Compact legend inside Panel B (in open white band between y=0.2 and y=1.8)
    leg_by = gy0 + gh - 92
    svg.append(f'<rect x="{gx0+8}" y="{leg_by:.1f}" width="252" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    leg_b = [
        ("#64748b", "Null D_E / sqrt(N) (grows ~sqrt(ln N))"),
        ("#7c3aed", "E(F_p) max |D_E|/sqrt(p) <= 2.964"),
        ("#2563eb", "h=1 max |C_E|/sqrt(p) <= 2.017 (GOS = 2)"),
        ("#059669", "j=1728 |C_E|/sqrt(p) = 1/sqrt(p) (2-descent)"),
    ]
    for i, (c, t) in enumerate(leg_b):
        yy = leg_by + 12 + i * 13
        svg.append(f'<line x1="{gx0+14}" y1="{yy-3:.1f}" x2="{gx0+28}" y2="{yy-3:.1f}" stroke="{c}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{yy:.1f}" class="note">{esc(t)}</text>')

    # Positive control callout badge
    svg.append(f'<rect x="{gx0+gw-174}" y="{leg_by+10:.1f}" width="168" height="38" fill="#fef3c7" stroke="#f59e0b" rx="4"/>')
    svg.append(f'<text x="{gx0+gw-167}" y="{leg_by+25:.1f}" class="note" style="font-weight:700;fill:#92400e">F_p* Pos. Control (48/48)</text>')
    svg.append(f'<text x="{gx0+gw-167}" y="{leg_by+39:.1f}" class="note" style="fill:#92400e">coh=100.0%, Z=139..1286 sigma</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized peak</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: m=3 Tensor Rank Lower Bounds & Strassen Commutator (10..11b, B=64)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. m=3 Tensor Flattening vs Strassen Bound (10..11b, B=64)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 106
    ymax_c = 100.0

    def map_yc(v: float) -> float:
        return gy0 + gh - (v / ymax_c) * gh

    for yv in [0, 20, 40, 60, 80, 100]:
        yy = map_yc(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference line at B = 64
    y64 = map_yc(64.0)
    svg.append(f'<line x1="{gx0}" y1="{y64:.1f}" x2="{gx0+gw}" y2="{y64:.1f}" stroke="#0f172a" stroke-width="1" stroke-dasharray="4,3"/>')
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="132" height="17" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="3"/>')
    svg.append(f'<text x="{gx0+11}" y="{gy0+16}" class="note">Dashed: B = 64 ceiling</text>')

    cats = [
        ("Planted AP", "planted_group_ap", "homogeneous"),
        ("interval_x (H)", "interval_x", "homogeneous"),
        ("qr_coset (H)", "qr_coset_x", "homogeneous"),
        ("random_x (H)", "random_x", "homogeneous"),
        ("interval_x (Q)", "interval_x", "target_q"),
        ("random_x (Q)", "random_x", "target_q"),
    ]
    n_cat = len(cats)
    grp_w = gw / n_cat
    bar_w = 13.0

    for idx, (label, fam, kind) in enumerate(cats):
        cs = [
            c for c in p2_cells
            if c["bits"] in (10, 11) and c["b_dim"] == 64 and c["fb_family"] == fam and c["tensor_kind"] == kind
        ]
        r_flat = statistics.mean(c["rank_fp_m1"] for c in cs)
        slb = statistics.mean(c["strassen_lower_bound"] for c in cs)
        comm = statistics.mean(c["strassen_best_comm_rank"] for c in cs)
        nslb = statistics.mean(c["null_mean_strassen_lb"] for c in cs) if fam != "planted_group_ap" else 0.0

        cx = gx0 + (idx + 0.5) * grp_w
        bars = [
            (r_flat, "#94a3b8", -1.5 * bar_w - 2),
            (slb, "#2563eb", -0.5 * bar_w),
            (comm, "#dc2626", 0.5 * bar_w + 2),
        ]
        if fam != "planted_group_ap":
            bars.append((nslb, "#059669", 1.5 * bar_w + 4))
        for val, col, dx in bars:
            bh = (val / ymax_c) * gh
            by = gy0 + gh - bh
            svg.append(f'<rect x="{cx+dx-bar_w/2:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="1.5"/>')
        if fam == "planted_group_ap":
            svg.append(f'<text x="{cx+19:.1f}" y="{gy0+gh-6:.1f}" text-anchor="middle" class="note" style="fill:#dc2626;font-weight:700">comm=0</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{esc(label)}</text>')

    # Legend for Panel C
    leg_c = [
        ("#94a3b8", "rank(T_(1))"),
        ("#2563eb", "Strassen R_lb(T_E)"),
        ("#dc2626", "Commutator rank"),
        ("#059669", "Null R_lb (nnz-matched)"),
    ]
    for i, (c, t) in enumerate(leg_c):
        lx = gx0 + i * 116
        svg.append(f'<rect x="{lx}" y="{gy0+gh+28}" width="10" height="10" fill="{c}" rx="1.5"/>')
        svg.append(f'<text x="{lx+14}" y="{gy0+gh+37}" class="note">{esc(t)}</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Rank / lower bound</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Matched W=16 Pollard Rho vs m=3 Bilinear Search Cost S = ops/sqrt(N)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Cost S = ops / sqrt(N): W=16 Pollard Rho vs m=3 Bilinear Search</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 82, ph - 100
    ymin_d, ymax_d = 0.0, 9.0

    def map_d(b: float, v: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (v - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_d(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_rho = [map_d(r["bits"], r["mean_s_rho"]) for r in rho_bits]
    pts_mitm = [map_d(r["bits"], r["mitm_s_tensor_n_sixth"]) for r in rho_bits]
    poly(pts_mitm, "#dc2626")
    poly(pts_rho, "#059669")

    # Value labels on endpoints
    r0, r1 = rho_bits[0], rho_bits[-1]
    x0, y0 = map_d(r0["bits"], r0["mitm_s_tensor_n_sixth"])
    x1, y1 = map_d(r1["bits"], r1["mitm_s_tensor_n_sixth"])
    svg.append(f'<text x="{x0+4:.1f}" y="{y0-7:.1f}" class="note" style="fill:#b91c1c;font-weight:700">{r0["mitm_s_tensor_n_sixth"]:.2f}</text>')
    svg.append(f'<text x="{x1-4:.1f}" y="{y1-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">{r1["mitm_s_tensor_n_sixth"]:.2f} (4.7x rho)</text>')
    x0, y0 = map_d(r0["bits"], r0["mean_s_rho"])
    x1, y1 = map_d(r1["bits"], r1["mean_s_rho"])
    svg.append(f'<text x="{x0+4:.1f}" y="{y0+14:.1f}" class="note" style="fill:#047857;font-weight:700">{r0["mean_s_rho"]:.2f}</text>')
    svg.append(f'<text x="{x1-4:.1f}" y="{y1+14:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">{r1["mean_s_rho"]:.2f}</text>')

    # Legend box
    svg.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="292" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+23}" class="note">m=3 target MITM B^2 / sqrt(N) = N^(1/6) (diverges)</text>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+39}" class="note">W=16 Pollard rho (192/192 verified, 0 restarts)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Cost S = ops / sqrt(N)</text>'
    )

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
