#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-schnorr-zk-forking-ros-ec-wall/results.json.
"""
import html
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-schnorr-zk-forking-ros-ec-wall"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
  .th { font-size: 9.2px; font-weight: 700; fill: #0f172a; }
  .td { font-size: 9.0px; fill: #1e293b; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 101D (EXP-PSCH-001): Schnorr / BIP-340 ZK Forking, Concurrent ROS, HNP LLL &amp; Perfect-HVZK Wall</text>',
        (
            f'<text x="24" y="44" class="subtitle">'
            f'P1: {p1["total_reuse_ok"]}/{p1["total_reuse_trials"]} PS reuse &amp; {p1["total_affine_ok"]}/{p1["total_affine_trials"]} affine (OLS 0.000), '
            f'{p1["total_ros_fresh_ok"]}/{p1["total_curves"]} ROS (OLS {p1["ros_ops_ols"]:.3f}) | '
            f'P2: {p2["total_hnp_recovered"]}/{p2["total_curves"]} biased HNP ({p2["mean_speedup_ops_22b"]:.1f}x ops at 22b) | '
            f'P3A: {p3a["curves_distinguished"]}/{p3a["total_curves"]} dist, {p3a["curves_leaked"]}/{p3a["total_curves"]} leak | '
            f'P4: {p4["total_rho_verified"]}/{p4["total_rho_targets"]} rho (OLS {p4["rho_ops_ols"]:.3f}) | 243 Lean 4 thms [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (24, 58, 526, 330),
        (570, 58, 526, 330),
        (24, 404, 526, 330),
        (570, 404, 526, 330),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # =========================================================================
    # Panel A (Top-Left): Scaling Separation (log2 ops vs log2 N)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Complexity Separation: O(1) PS, O(b) ROS/HNP vs O(sqrt(N)) Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 84
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    xmin, xmax = 11.2, 22.8
    ymin, ymax = 1.0, 12.8

    def sx_a(x: float) -> float:
        return gx0 + (x - xmin) / (xmax - xmin) * gw

    def sy_a(y: float) -> float:
        return gy0 + gh - (y - ymin) / (ymax - ymin) * gh

    for xv in [12, 14, 16, 18, 20, 22]:
        xx = sx_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [2, 4, 6, 8, 10, 12]:
        yy = sy_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')

    p1_b = defaultdict(list)
    for c in data["panel1_curves"]:
        p1_b[c["bits"]].append(c)
    p2_b = defaultdict(list)
    for c in data["panel2_curves"]:
        p2_b[c["bits"]].append(c)
    p4_b = defaultdict(list)
    for c in data["panel4_curves"]:
        p4_b[c["bits"]].append(c)

    def plot_series_a(pts, color, dash=""):
        path = " ".join(
            f'{"M" if i == 0 else "L"} {sx_a(x):.1f} {sy_a(y):.1f}'
            for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{path}" fill="none" stroke="{color}" stroke-width="2.1"{da}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{sx_a(x):.1f}" cy="{sy_a(y):.1f}" r="3.2" fill="{color}"/>')

    pts_rho_p2 = [
        (math.log2(sum(c["n"] for c in p2_b[b]) / len(p2_b[b])),
         math.log2(sum(c["rho_mean_ops"] for c in p2_b[b]) / len(p2_b[b])))
        for b in sorted(p2_b)
    ]
    pts_rho_p4 = [
        (math.log2(sum(c["n"] for c in p4_b[b]) / len(p4_b[b])),
         math.log2(sum(c["rho_mean_ops"] for c in p4_b[b]) / len(p4_b[b])))
        for b in sorted(p4_b)
    ]
    pts_hnp = [
        (math.log2(sum(c["n"] for c in p2_b[b]) / len(p2_b[b])),
         math.log2(sum(c["hnp_lll_swaps"] for c in p2_b[b]) / len(p2_b[b])))
        for b in sorted(p2_b)
    ]
    pts_ros = [
        (math.log2(sum(c["n"] for c in p1_b[b]) / len(p1_b[b])),
         math.log2(sum(c["ros_ops"] for c in p1_b[b]) / len(p1_b[b])))
        for b in sorted(p1_b)
    ]
    pts_ps = [
        (math.log2(sum(c["n"] for c in p1_b[b]) / len(p1_b[b])),
         math.log2(sum(c["reuse_mean_ops"] for c in p1_b[b]) / len(p1_b[b])))
        for b in sorted(p1_b)
    ]

    plot_series_a(pts_rho_p2, "#dc2626")
    plot_series_a(pts_rho_p4, "#f97316", "4,2")
    plot_series_a(pts_hnp, "#2563eb")
    plot_series_a(pts_ros, "#059669")
    plot_series_a(pts_ps, "#7c3aed")

    legend_a = [
        ("#dc2626", f'W=16 Rho (P2 14..22b, OLS {p2["rho_ops_ols"]:.3f})'),
        ("#f97316", f'W=16 Rho (P4 cold 12..18b, OLS {p4["rho_ops_ols"]:.3f})'),
        ("#2563eb", f'Biased HNP LLL swaps (OLS {p2["hnp_steps_ols"]:.3f})'),
        ("#059669", f'Active ROS forgery ops (OLS {p1["ros_ops_ols"]:.3f})'),
        ("#7c3aed", 'Pointcheval-Stern reuse (OLS 0.000)'),
    ]
    for i, (col, txt) in enumerate(legend_a):
        ly = gy0 + 10 + i * 14
        svg.append(f'<line x1="{gx0+8}" y1="{ly}" x2="{gx0+24}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+30}" y="{ly+3}" class="note">{html.escape(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve Group Order Bit Width log2(N)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work Units (log2 ops / swaps)</text>'
    )

    # =========================================================================
    # Panel B (Top-Right): Biased-Nonce HNP Speedup vs Matched W=16 Pollard Rho
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2: Biased-Nonce HNP (t=4, d=12) Speedup vs W=16 Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 84
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    bits_p2 = sorted(p2_b.keys())
    max_sp = 22.0

    def sy_b(v: float) -> float:
        return gy0 + gh - min(v, max_sp) / max_sp * gh

    for yv in [0, 5, 10, 15, 20]:
        yy = sy_b(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')

    # 10x threshold reference line
    y10 = sy_b(10.0)
    svg.append(f'<line x1="{gx0}" y1="{y10:.1f}" x2="{gx0+gw}" y2="{y10:.1f}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+6}" y="{y10-4:.1f}" class="note">10x speedup threshold</text>')

    group_w = gw / len(bits_p2)
    bar_w = group_w * 0.30
    for idx, b in enumerate(bits_p2):
        cx = gx0 + (idx + 0.5) * group_w
        sp_ops = sum(r["speedup_ops"] for r in p2_b[b]) / len(p2_b[b])
        sp_wall = sum(r["speedup_wall"] for r in p2_b[b]) / len(p2_b[b])

        y_o = sy_b(sp_ops)
        y_w = sy_b(sp_wall)
        svg.append(f'<rect x="{cx-bar_w-2:.1f}" y="{y_o:.1f}" width="{bar_w:.1f}" height="{gy0+gh-y_o:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<rect x="{cx+2:.1f}" y="{y_w:.1f}" width="{bar_w:.1f}" height="{gy0+gh-y_w:.1f}" fill="#059669" rx="2"/>')
        svg.append(f'<text x="{cx-bar_w/2-2:.1f}" y="{y_o-4:.1f}" text-anchor="middle" class="tick">{sp_ops:.1f}x</text>')
        svg.append(f'<text x="{cx+bar_w/2+2:.1f}" y="{y_w-4:.1f}" text-anchor="middle" class="tick">{sp_wall:.1f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="10" height="10" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+17}" class="note">Ops speedup (Rho EC ops / LLL swaps)</text>')
    svg.append(f'<rect x="{gx0+10}" y="{gy0+24}" width="10" height="10" fill="#059669"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+33}" class="note">Wall-time speedup (Rho us / LLL us)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+49}" class="note">Biased t=4: 24/24 recovered | Cold unbiased: 0/28 recovered</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve Bit Width (Panel 2: 24 Curves, 14..22b)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">HNP Speedup Over W=16 Rho</text>'
    )

    # =========================================================================
    # Panel C (Bottom-Left): Panel 3A Cold Perfect-HVZK & Zero-Leakage |Z| Wall
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3A: Cold Perfect-HVZK Indistinguishability &amp; Zero-Leakage |Z|</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 76, ph - 84
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    zmax = 4.6

    def sx_c(i: int) -> float:
        return gx0 + (i + 0.5) / 28.0 * gw

    def sy_c(z: float) -> float:
        return gy0 + gh - min(z, zmax) / zmax * gh

    for zv in [0, 1, 2, 3, 4]:
        yy = sy_c(zv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv}.0</text>')

    y_g1 = sy_c(3.5)
    y_g2 = sy_c(4.0)
    svg.append(f'<line x1="{gx0}" y1="{y_g1:.1f}" x2="{gx0+gw}" y2="{y_g1:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_g1-4:.1f}" text-anchor="end" class="note" fill="#dc2626">HVZK distinguish gate |Z|=3.5</text>')
    svg.append(f'<line x1="{gx0}" y1="{y_g2:.1f}" x2="{gx0+gw}" y2="{y_g2:.1f}" stroke="#9333ea" stroke-width="1.1" stroke-dasharray="3,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_g2-4:.1f}" text-anchor="end" class="note" fill="#9333ea">Leakage gate |Z|=4.0</text>')

    for c in data["panel3a_curves"]:
        xx = sx_c(c["idx"])
        yd = sy_c(c["dist_max_abs_z"])
        yl = sy_c(c["leak_max_abs_z"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yd:.1f}" r="3.4" fill="#2563eb"/>')
        svg.append(f'<rect x="{xx-3.0:.1f}" y="{yl-3.0:.1f}" width="6.0" height="6.0" fill="#059669" opacity="0.85"/>')

    for b_idx, lbl in enumerate(["12b (0..6)", "14b (7..13)", "16b (14..20)", "18b (21..27)"]):
        cx = gx0 + (b_idx + 0.5) / 4.0 * gw
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')

    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+14}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+24}" y="{gy0+17}" class="note">Real vs HVZK-sim max |Z| (mean AUC={p3a["mean_dist_auc"]:.4f}, max={p3a["max_dist_abs_z"]:.2f}, 0/28)</text>')
    svg.append(f'<rect x="{gx0+11}" y="{gy0+26}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{gx0+24}" y="{gy0+32}" class="note">Transcript vs k max |Z| (MI_bc={p3a["mean_leak_mi_bc"]:.4f} b, max={p3a["max_leak_abs_z"]:.2f}, 0/28)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">28 Cold Prime-Order E(F_p) Curves (28,000 Real + 28,000 Sim)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Per-Curve Max |Z| Across (x(R),y(R),c,s)</text>'
    )

    # =========================================================================
    # Panel D (Bottom-Right): Head-to-Head Control vs Cold Matrix & Lean 4 Cert
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Head-to-Head Attack Matrix &amp; Formal Core Lean 4 Certification</text>'
    )

    headers = ["Mechanism / Solver", "Control", "Cold E(F_p)", "OLS Slope", "Status"]
    col_x = [px + 16, px + 196, px + 282, px + 372, px + 448]
    y0 = py + 44
    svg.append(f'<rect x="{px+12}" y="{y0-14}" width="{pw-24}" height="22" fill="#e2e8f0" rx="3"/>')
    for x, htxt in zip(col_x, headers):
        svg.append(f'<text x="{x}" y="{y0+1}" class="th">{html.escape(htxt)}</text>')

    rows = [
        ("Pointcheval-Stern Reuse", f'{p1["total_reuse_ok"]}/{p1["total_reuse_trials"]}', f'{p3b["total_passive_ps_hits"]}/{p3b["total_passive_ps_pairs"]}', "0.000", "WALL"),
        ("Affine-Nonce Extraction", f'{p1["total_affine_ok"]}/{p1["total_affine_trials"]}', f'{p3b["passive_algebra_curves_broken"]}/28', "0.000", "WALL"),
        ("Concurrent ROS Forgery", f'{p1["total_ros_fresh_ok"]}/24', f'{p3b["hvzk_ros_k_recoveries"]}/28 k', f'{p1["ros_ops_ols"]:.3f}', "ORACLE"),
        ("Biased-Nonce LLL HNP", f'{p2["total_hnp_recovered"]}/24', f'{p3b["unbiased_hnp_recoveries"]}/28', f'{p2["hnp_steps_ols"]:.3f}', "WALL"),
        ("HVZK Transcript Audit", "28k/28k ok", f'{p3a["curves_distinguished"]}/28 dist', "AUC 0.501", "ZERO-LK"),
        ("W=16 Negation Rho", f'{p2["total_rho_verified"]}/48', f'{p4["total_rho_verified"]}/112', f'{p4["rho_ops_ols"]:.3f}', "O(sqrt N)"),
    ]
    for r_idx, row in enumerate(rows):
        ry = y0 + 16 + r_idx * 30
        bg = "#f8fafc" if r_idx % 2 == 0 else "#ffffff"
        svg.append(f'<rect x="{px+12}" y="{ry-2}" width="{pw-24}" height="26" fill="{bg}" stroke="#e2e8f0" stroke-width="0.6"/>')
        for c_idx, cell in enumerate(row):
            fill = ""
            cls = "td"
            if c_idx == 4:
                cls = "th"
                if cell in ("WALL", "ZERO-LK", "ORACLE"):
                    fill = ' fill="#059669"'
                else:
                    fill = ' fill="#dc2626"'
            svg.append(f'<text x="{col_x[c_idx]}" y="{ry+15}" class="{cls}"{fill}>{html.escape(cell)}</text>')

    svg.append(
        f'<text x="{px+16}" y="{py+ph-54}" class="note">'
        f'Panel 5 Lean 4 (v4.34.1): 243 constructive theorems, 0 sorry, 0 native_decide, [propext, Quot.sound] only.</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{py+ph-38}" class="note">'
        f'Proved: exact PS/affine extraction, HVZK N^2 bijection, distinct-nonce ne_k, ROS identity, secp256k1 2^128 wall.</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{py+ph-22}" class="note">'
        f'Verdict: CLOSED_ZERO_LEAKAGE — Passive Schnorr transcripts &amp; HVZK yield 0 bits / 0 sub-rho shortcut [pcc:unverified].</text>'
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
