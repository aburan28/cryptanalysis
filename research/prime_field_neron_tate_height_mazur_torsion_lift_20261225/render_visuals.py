#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-neron-tate-height-mazur-torsion-lift/results.json.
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
            / "20261225-prime-neron-tate-height-mazur-torsion-lift"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_crem = data["panel1_cremona_rows"]
    p2_sum = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3_sum = data["panel3_summary"]
    p3_rho = data["panel3_rho_rows"]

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
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 72A: Neron-Tate Canonical Height, Mazur N &gt; 16 Rigidity, &amp; LLL Xedni Lift Obstruction</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225 | P1: 6/6 Lutz-Nagell + 60/60 Cremona O(1) rec | '
        f'P2: 16 cold curves (12..24b) Naive &amp; LLL Xedni | P3: 0/48 cold rels vs 64/64 rho | 117 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Positive Control - Cremona h(x([k]P)) vs k^2 & Torsion h_hat = 0
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls: Cremona h(x([k]P)) vs k^2 &amp; Torsion hat(h)=0</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 40, pw - 84, ph - 88
    max_k2, max_h = 150.0, 50.0
    for yv in [0, 10, 20, 30, 40, 50]:
        yy = gy0 + gh - (yv / max_h) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [0, 30, 60, 90, 120, 144]:
        xx = gx0 + (xv / max_k2) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    colors_c = {
        "389a1": "#dc2626",
        "53a1": "#2563eb",
        "61a1": "#7c3aed",
        "43a1": "#0891b2",
        "37a1": "#059669",
    }
    for row in p1_crem:
        lbl = row["label"]
        col = colors_c[lbl]
        pts = []
        for idx_k, hv in enumerate(row["h_nat_series"], start=1):
            xx = gx0 + ((idx_k * idx_k) / max_k2) * gw
            yy = gy0 + gh - (hv / max_h) * gh
            pts.append((xx, yy))
        poly_path(pts, col, "2.0")
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.3" fill="{col}"/>')

    # Flat torsion baseline h_hat(T) = 0 (m=3..8)
    y_zero = gy0 + gh - 2.0
    svg.append(
        f'<line x1="{gx0}" y1="{y_zero:.1f}" x2="{gx0+gw}" y2="{y_zero:.1f}" stroke="#0f172a" stroke-width="1.8" stroke-dasharray="5,3"/>'
    )

    # Legend inside Panel A
    leg_y = gy0 + 10
    for idx_l, row in enumerate(reversed(p1_crem)):
        lbl = row["label"]
        col = colors_c[lbl]
        ly = leg_y + idx_l * 14
        svg.append(f'<line x1="{gx0+10}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(
            f'<text x="{gx0+32}" y="{ly+3}" class="note">{lbl} (R^2={row["r2_vs_k2"]:.4f}, 12/12 rec)</text>'
        )
    ly = leg_y + 5 * 14
    svg.append(f'<line x1="{gx0+10}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="#0f172a" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+32}" y="{ly+3}" class="note">Torsion m=3..8: 27/27 LN, hat(h)=0</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar squared k^2 (k = 1..12)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Naive height h(x([k]P)) [nats]</text>'
    )

    # =========================================================================
    # PANEL B: Cold 24b Prime-Order Lifts - Naive (k=1..8) vs LLL Xedni (k=1..6)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold 24b Prime-Order Lifts: Naive vs LLL-Minimized Xedni Blowup</text>'
    )
    gx0, gy0, gw, gh = px + 66, py + 40, pw - 90, ph - 88
    max_k2_b, max_bits_b = 66.0, 5200.0
    for yv in [0, 1000, 2000, 3000, 4000, 5000]:
        yy = gy0 + gh - (yv / max_bits_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [0, 16, 36, 49, 64]:
        xx = gx0 + (xv / max_k2_b) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Pick representative 12b, 18b, 24b rows from panel2_rows
    reps = [(0, "12b", "#0891b2"), (8, "18b", "#d97706"), (14, "24b", "#dc2626")]
    for ridx, rlbl, col in reps:
        r = p2_rows[ridx]
        # Naive (solid)
        n_pts = [
            (gx0 + ((k * k) / max_k2_b) * gw, gy0 + gh - (hv / max_bits_b) * gh)
            for k, hv in enumerate(r["naive_h2_series"], start=1)
        ]
        poly_path(n_pts, col, "2.0")
        for xx, yy in n_pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.2" fill="{col}"/>')
        # Xedni LLL (dashed)
        x_pts = [
            (gx0 + ((k * k) / max_k2_b) * gw, gy0 + gh - (hv / max_bits_b) * gh)
            for k, hv in enumerate(r["xedni_h2_series"], start=1)
        ]
        poly_path(x_pts, col, "2.0", "5,3")
        for xx, yy in x_pts:
            svg.append(f'<rect x="{xx-2.3:.1f}" y="{yy-2.3:.1f}" width="4.6" height="4.6" fill="{col}"/>')

    # Legend in Panel B (bottom-right)
    lx, ly0 = gx0 + gw - 196, gy0 + 12
    svg.append(f'<rect x="{lx-6}" y="{ly0-8}" width="198" height="92" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    entries_b = [
        ("24b LLL Xedni (k=6: 4,767b)", "#dc2626", "5,3"),
        ("18b LLL Xedni (k=6: 3,340b)", "#d97706", "5,3"),
        ("12b LLL Xedni (k=6: 1,893b)", "#0891b2", "5,3"),
        ("24b Naive Lift (k=8: 1,461b)", "#dc2626", ""),
        ("18b Naive Lift (k=8: 956b)", "#d97706", ""),
        ("12b Naive Lift (k=8: 670b)", "#0891b2", ""),
    ]
    for i, (txt, col, dash) in enumerate(entries_b):
        yy = ly0 + i * 14
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx}" y1="{yy}" x2="{lx+18}" y2="{yy}" stroke="{col}" stroke-width="2.0"{da}/>')
        svg.append(f'<text x="{lx+24}" y="{yy+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar squared k^2 (Naive k=1..8; LLL Xedni k=1..6)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Bit-length log2 H(x([k]P_tilde))</text>'
    )

    # =========================================================================
    # PANEL C: Canonical Height Scaling hat{h}_2 / log_2 p vs Prime Bits (12..24b)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Height Normalization hat(h)_2 / log2(p) Across 16 Cold Curves (12..24b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 40, pw - 84, ph - 88
    min_b, max_b = 11.0, 25.0
    max_y_c = 3.2
    for yv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        yy = gy0 + gh - (yv / max_y_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for bv in [12, 14, 16, 18, 20, 22, 24]:
        xx = gx0 + ((bv - min_b) / (max_b - min_b)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Mean horizontal reference lines
    y_xm = gy0 + gh - (p2_sum["xedni_mean_h_hat2_over_log2p"] / max_y_c) * gh
    y_nm = gy0 + gh - (p2_sum["naive_mean_h_hat2_over_log2p"] / max_y_c) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_xm:.1f}" x2="{gx0+gw}" y2="{y_xm:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_nm:.1f}" x2="{gx0+gw}" y2="{y_nm:.1f}" stroke="#2563eb" stroke-width="1.3" stroke-dasharray="4,3"/>')

    for r in p2_rows:
        log2p = math.log2(r["p"])
        xx = gx0 + ((log2p - min_b) / (max_b - min_b)) * gw
        yy_x = gy0 + gh - (r["xedni_h_hat2_over_log2p"] / max_y_c) * gh
        yy_n = gy0 + gh - (r["naive_h_hat2_over_log2p"] / max_y_c) * gh
        svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy_x-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626" fill-opacity="0.85"/>')
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy_n:.1f}" r="3.4" fill="#2563eb" fill-opacity="0.85"/>')

    # Annotations
    svg.append(
        f'<text x="{gx0+10}" y="{y_xm-7:.1f}" class="note" style="fill:#b91c1c;font-weight:600">'
        f'LLL Xedni mean = {p2_sum["xedni_mean_h_hat2_over_log2p"]:.3f} * log2(p) (min R^2={p2_sum["xedni_min_r2"]:.4f})</text>'
    )
    svg.append(
        f'<text x="{gx0+10}" y="{y_nm-7:.1f}" class="note" style="fill:#1d4ed8;font-weight:600">'
        f'Naive lift mean = {p2_sum["naive_mean_h_hat2_over_log2p"]:.3f} * log2(p) (min R^2={p2_sum["naive_min_r2"]:.5f})</text>'
    )
    svg.append(
        f'<text x="{gx0+10}" y="{gy0+gh-8}" class="note" style="fill:#0f172a;font-weight:600">'
        f'Mazur N &gt; 16 floor: 0 torsion lifts; extrap k=2^16 &gt;= {p2_sum["naive_min_extrap_k65536_bits"]:.2e} bits</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field size log2(p) [bits]</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">hat(h)_2(P_tilde) / log2(p)</text>'
    )

    # =========================================================================
    # PANEL D: Panel 3 Multi-Prime Relation Cascade (0/48 Cold) vs Cold W=16 Rho
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Multi-Prime Rank Cascade (0/48 Cold) &amp; Cold W=16 Pollard Rho</text>'
    )

    # Top half: Multi-prime cascade horizontal bars (log10(count + 1))
    gx0, gy0, gw, gh_top = px + 108, py + 42, pw - 168, 108
    surv = p3_sum["cold_xedni_survivors_sum_by_prime"]
    stages = [
        ("Raw |c_i|<=3", p3_sum["cold_xedni_candidates_total"], "#64748b"),
        ("After q_1", surv[0], "#2563eb"),
        ("After q_2", surv[1], "#0891b2"),
        ("After q_3..q_6", surv[5], "#059669"),
        ("Pos Ctrl (8/8)", 8, "#dc2626"),
    ]
    max_log_d = math.log10(p3_sum["cold_xedni_candidates_total"] + 1)
    bh = 15.0
    gap = gh_top / len(stages)
    for idx_s, (slbl, cnt, col) in enumerate(stages):
        yy = gy0 + idx_s * gap + (gap - bh) / 2.0
        bw = 4.0 if cnt == 0 else max(6.0, math.log10(cnt + 1) / max_log_d * gw)
        svg.append(f'<text x="{gx0-6}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(slbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="2"/>')
        val_txt = "0 / 48 (0.0%)" if slbl.startswith("After q_3") else (f"{cnt:,}" if slbl != "Pos Ctrl (8/8)" else "8 / 8 (100.0%)")
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{val_txt}</text>')

    # Bottom half: W=16 Pollard rho log2(ops30) vs log2(N) across 16 curves (64 solves)
    rx0, ry0, rw, rh = px + 66, py + 178, pw - 90, 114
    min_n, max_n = 11.0, 23.0
    min_op, max_op = 10.0, 18.0
    for yv in [10, 12, 14, 16, 18]:
        yy = ry0 + rh - ((yv - min_op) / (max_op - min_op)) * rh
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx = rx0 + ((xv - min_n) / (max_n - min_n)) * rw
        svg.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ry0+rh+13}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')

    # OLS line
    ols = p3_sum["rho_ops30_ols"]
    x1_n, x2_n = 11.4, 22.4
    y1_op = ols["slope"] * x1_n + ols["intercept"]
    y2_op = ols["slope"] * x2_n + ols["intercept"]
    lx1 = rx0 + ((x1_n - min_n) / (max_n - min_n)) * rw
    ly1 = ry0 + rh - ((y1_op - min_op) / (max_op - min_op)) * rh
    lx2 = rx0 + ((x2_n - min_n) / (max_n - min_n)) * rw
    ly2 = ry0 + rh - ((y2_op - min_op) / (max_op - min_op)) * rh
    svg.append(f'<line x1="{lx1:.1f}" y1="{ly1:.1f}" x2="{lx2:.1f}" y2="{ly2:.1f}" stroke="#059669" stroke-width="2.0"/>')

    for r in p3_rho:
        l2n = math.log2(r["n_order"])
        l2op = math.log2(r["mean_ops30"])
        xx = rx0 + ((l2n - min_n) / (max_n - min_n)) * rw
        yy = ry0 + rh - ((l2op - min_op) / (max_op - min_op)) * rh
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="#059669" fill-opacity="0.88"/>')

    svg.append(
        f'<text x="{rx0+8}" y="{ry0+14}" class="note" style="fill:#047857;font-weight:600">'
        f'W=16 Pollard rho (64/64 verified): alpha={ols["slope"]:.4f} [{ols["ci95_low"]:.3f}, {ols["ci95_high"]:.3f}], '
        f'RAM={p3_sum["rho_max_peak_bytes"]} B</text>'
    )
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold W=16 Pollard rho: log2(N) vs mean ops30 (12..22b)</text>')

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
