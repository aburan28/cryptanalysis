#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hgj-representation-quotient-ec/results.json.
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
            / "20261225-prime-hgj-representation-quotient-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3b = data["panel3b_summary"]
    p3b_rows = data["panel3b_rows"]
    p3c = data["panel3c_summary"]
    p4 = data["panel4_summary"]
    p4_bits = data["panel4_by_bits"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 9.7px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.7px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 98C: Howgrave-Graham-Joux (HGJ) Representation Technique vs Prime-Order E(F_p) Quotient Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225 | 64 Subset-Sum, 2,400 EC reps, 28 cold curves (28k pairs), 161 Lean 4 thms | Wall {data["wall_s"]:.2f}s [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 346),
        (580, 56, 540, 346),
        (20, 418, 540, 346),
        (580, 418, 540, 346),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    def poly(pts, color, dash="", width=2.1):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{pstr}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="{color}"/>')

    # -------------------------------------------------------------------------
    # PANEL A (Top-Left): Live Subset-Sum Control A (MITM vs SS vs HGJ)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">A. Live Z/2^nZ Subset-Sum Control (64/64 Verified, n = 12..24)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 96
    xmin, xmax = 11.5, 24.5
    ymin, ymax = 5.0, 13.5

    def ax_x(v):
        return gx0 + (v - xmin) / (xmax - xmin) * gw

    def ax_y(v):
        return gy0 + gh - (v - ymin) / (ymax - ymin) * gh

    for yv in [6, 8, 10, 12]:
        yy = ax_y(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 16, 20, 24]:
        xx = ax_x(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_mitm = [(ax_x(r["n"]), ax_y(math.log2(r["mean_mitm_ops"]))) for r in p1_rows]
    pts_ss = [(ax_x(r["n"]), ax_y(math.log2(r["mean_ss_ops"]))) for r in p1_rows]
    pts_hgj = [(ax_x(r["n"]), ax_y(math.log2(r["mean_hgj_ops"]))) for r in p1_rows]
    pts_hgj1 = [(ax_x(r["n"]), ax_y(math.log2(r["mean_hgj_1trial_ops"]))) for r in p1_rows]

    poly(pts_mitm, "#dc2626", "", 2.2)
    poly(pts_ss, "#d97706", "5,3", 2.0)
    poly(pts_hgj, "#059669", "", 2.4)
    poly(pts_hgj1, "#0284c7", "3,3", 1.8)

    leg_a = [
        ("#dc2626", "", f'2-List MITM (OLS={p1["ols_slope_mitm"]:.3f}, RAM={p1["ols_slope_mitm_ram"]:.2f})'),
        ("#d97706", "5,3", f'Schroeppel-Shamir (OLS={p1["ols_slope_ss"]:.3f}, RAM={p1["ols_slope_ss_ram"]:.2f})'),
        ("#059669", "", f'Live HGJ Total (OLS={p1["ols_slope_hgj"]:.3f}, {p1["hgj_speedup_vs_mitm_n24"]:.2f}x at n=24)'),
        ("#0284c7", "3,3", f'HGJ Single-Trial (OLS={p1["ols_slope_hgj_1trial"]:.3f})'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_a):
        ly = gy0 + 16 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+10}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+34}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subset-Sum bit-length n (weight n/2)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean work (log2 operations)</text>')

    # -------------------------------------------------------------------------
    # PANEL B (Top-Right): Level-1 Hash-Join Mutual Information Collapse
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">B. Level-1 Quotient MI Collapse (28,000 Pairs, t = 3..6)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 96
    ymax_b = 6.5

    def by(v):
        return gy0 + gh - (v / ymax_b) * gh

    for yv in [0, 1, 2, 3, 4, 5, 6]:
        yy = by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    bar_w = 34
    for idx, r in enumerate(p3b_rows):
        cx = gx0 + (idx + 0.5) * (gw / len(p3b_rows))
        # Z/2^n Z MI_bc
        h_z = (r["z2n_mi_bc_bits"] / ymax_b) * gh
        svg.append(f'<rect x="{cx-bar_w-3:.1f}" y="{gy0+gh-h_z:.1f}" width="{bar_w}" height="{h_z:.1f}" fill="#059669" rx="2"/>')
        svg.append(f'<text x="{cx-bar_w/2-3:.1f}" y="{gy0+gh-h_z-5:.1f}" text-anchor="middle" class="tick">{r["z2n_mi_bc_bits"]:.2f}</text>')
        # Cold E(F_p) MI_bc (visually near 0, draw min 2px hairline)
        h_e = max(2.0, (r["ec_mi_bc_bits"] / ymax_b) * gh)
        svg.append(f'<rect x="{cx+3:.1f}" y="{gy0+gh-h_e:.1f}" width="{bar_w}" height="{h_e:.1f}" fill="#dc2626" rx="1"/>')
        svg.append(f'<text x="{cx+bar_w/2+3:.1f}" y="{gy0+gh-h_e-5:.1f}" text-anchor="middle" class="tick">{r["ec_mi_bc_bits"]:.5f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">t={r["t"]} (M={r["m_mod"]})</text>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="12" height="10" fill="#059669" rx="1"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+17}" class="note">Z/2^nZ (100% deterministic, H(v|u)=0.000 bits)</text>')
    svg.append(f'<rect x="{gx0+10}" y="{gy0+24}" width="12" height="10" fill="#dc2626" rx="1"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+33}" class="note">Cold E(F_p) (max MI_bc={p3b["ec_max_mi_bc_bits"]:.5f} bits, H~t)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Intermediate quotient bit-width t (mod 2^t)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Bias-corrected MI_bc (bits)</text>')

    # -------------------------------------------------------------------------
    # PANEL C (Bottom-Left): Representation Multiplicity vs Simple-Group Wall
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">C. Representation Multiplicity vs Simple-Group Quotient Wall</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 48, pw - 82, ph - 108

    bars_c = [
        ("EC Rep Splits\n(2,400/2,400)", 100.0, "#0284c7", "100.0%"),
        ("Z/2^nZ Quotients\n(392/392)", 100.0, "#059669", "100.0%"),
        ("Prime EC Quotients\n(0/28 curves)", 0.0, "#dc2626", "0.0% (0/1.69M)"),
        ("Cold EC L1 Post-Add\n(5/363 vs 1.56%)", p3c["l1_post_add_hit_rate"] * 100.0, "#d97706", f'{p3c["l1_post_add_hit_rate"]*100:.2f}%'),
        ("Cold EC HGJ Solves\n(0/28 curves)", 0.0, "#7c3aed", "0.0% (0/28)"),
    ]
    for yv in [0, 25, 50, 75, 100]:
        yy = gy0 + gh - (yv / 100.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    bw_c = 52
    for idx, (label, val, col, tag) in enumerate(bars_c):
        cx = gx0 + (idx + 0.5) * (gw / len(bars_c))
        bh = max(3.0, (val / 100.0) * gh)
        svg.append(f'<rect x="{cx-bw_c/2:.1f}" y="{gy0+gh-bh:.1f}" width="{bw_c}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh-bh-6:.1f}" text-anchor="middle" class="tick">{esc(tag)}</text>')
        l1, l2 = label.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">{esc(l2)}</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact rate (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL D (Bottom-Right): End-to-End 12..18b Benchmarks & secp256k1 Gap
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+16}" y="{py+24}" class="ptitle">D. End-to-End 12..18b Benchmarks &amp; secp256k1 41.7-Bit Gap</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 96
    xmin_d, xmax_d = 11.7, 18.3
    ymin_d, ymax_d = 3.5, 11.0

    def dx(v):
        return gx0 + (v - xmin_d) / (xmax_d - xmin_d) * gw

    def dy(v):
        return gy0 + gh - (v - ymin_d) / (ymax_d - ymin_d) * gh

    for yv in [4, 6, 8, 10]:
        yy = dy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx = dx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_rho = [(dx(r["bits"]), dy(math.log2(r["mean_rho_ops"]))) for r in p4_bits]
    pts_bf = [(dx(r["bits"]), dy(math.log2(r["mean_bf_l1_floor_ops"]))) for r in p4_bits]
    pts_hgj_ref = [(dx(b), dy(0.3371 * b)) for b in [12, 13, 14, 15, 16, 17, 18]]

    poly(pts_bf, "#dc2626", "5,3", 2.1)
    poly(pts_rho, "#0284c7", "", 2.3)
    poly(pts_hgj_ref, "#059669", "2,3", 1.9)

    leg_d = [
        ("#dc2626", "5,3", f'No-Quotient L1 Floor (2*sqrt(N), OLS={p4["ols_slope_bf_l1_floor"]:.3f}, O(sqrt(N)) RAM)'),
        ("#0284c7", "", f'W=16 Pollard rho (112/112, OLS={p4["ols_slope_rho"]:.3f}, 720 B O(1) RAM)'),
        ("#059669", "2,3", "Z/2^nZ HGJ Asymptotic Ref (0.337n; unreachable on prime EC)"),
        ("#475569", "", f'secp256k1 gap: +{p4["secp256k1_no_quotient_gap_bits"]:.1f} bits (128.0 vs 86.3) | 161 Lean thms'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_d):
        ly = gy0 + 16 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        if idx < 3:
            svg.append(f'<line x1="{gx0+10}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+34}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve bit-length n</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work cost (log2 operations)</text>')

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
