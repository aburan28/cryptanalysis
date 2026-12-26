#!/usr/bin/env python3
"""Generate publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 106B."""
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
        / "20261225-prime-hensel-newton-padic-lifting-ec-wall"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    w, h = 1120, 740
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        "<style>",
        "  text { font-family: 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 16px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #475569; }",
        "  .ptitle { font-size: 12.5px; font-weight: 700; fill: #0f172a; }",
        "  .lbl { font-size: 10.5px; fill: #334155; }",
        "  .tick { font-size: 9.5px; fill: #475569; }",
        "  .note { font-size: 9.5px; fill: #1e293b; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #475569; stroke-width: 1.2; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#f8fafc"/>',
        f'<text x="24" y="28" class="title">{esc("Wave 106B: Hensel-Newton p-Adic Lifting vs Prime-Field E(F_p) Orthogonality Wall [pcc:unverified]")}</text>',
        f'<text x="24" y="46" class="sub">{esc("EXP-PHEN-001 | 24/24 Hensel q^16 | 24/24 E(Z/q^m Z) Ring Break (49.7x at 22-23b) | 1,600/1,600 E(Z/p^3 Z) Splits | 0/28 Cold E(F_p) Leaks/Boosts | 112/112 W=16 Rho | 189 Core Lean 4 Thms (0 sorry)")}</text>',
    ]

    panels = [
        (24, 62, 526, 314),
        (570, 62, 526, 314),
        (24, 396, 526, 320),
        (570, 396, 526, 320),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
        )

    def polyline(pts, color, width=2.0, dash=""):
        d_attr = f' stroke-dasharray="{dash}"' if dash else ""
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{d_attr} points="{pstr}"/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1B Positive Control — E(Z/q^m Z) Hensel O(m log q) vs Ring Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("A. Positive Control: E(Z/q^m Z) Hensel O(m log q) vs Ring Rho (24/24)")}</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 88
    xmin, xmax = 10.5, 23.0
    ymin, ymax = 4.0, 13.0

    def map_a(xval: float, yval: float):
        xx = gx0 + (xval - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (yval - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12]:
        _, yy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p1b = sorted(d["panel1b_rows"], key=lambda r: r["log2_group_order"])
    for r in p1b:
        xr, yr = map_a(r["log2_group_order"], math.log2(r["rho_ops"]))
        xh, yh = map_a(r["log2_group_order"], math.log2(r["hensel_ops"]))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.4" fill="#dc2626" fill-opacity="0.82"/>')
        svg.append(f'<circle cx="{xh:.1f}" cy="{yh:.1f}" r="3.4" fill="#059669" fill-opacity="0.88"/>')

    # OLS trendlines
    s_h = d["panel1b_summary"]["hensel_ols_slope"]
    s_r = d["panel1b_summary"]["rho_ols_slope"]
    mx = sum(r["log2_group_order"] for r in p1b) / len(p1b)
    my_h = sum(math.log2(r["hensel_ops"]) for r in p1b) / len(p1b)
    my_r = sum(math.log2(r["rho_ops"]) for r in p1b) / len(p1b)
    polyline(
        [map_a(11.0, my_r + s_r * (11.0 - mx)), map_a(22.5, my_r + s_r * (22.5 - mx))],
        "#dc2626",
        2.0,
    )
    polyline(
        [map_a(11.0, my_h + s_h * (11.0 - mx)), map_a(22.5, my_h + s_h * (22.5 - mx))],
        "#059669",
        2.2,
    )

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="250" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+20}" class="note" style="fill:#b91c1c;font-weight:700">{esc(f"Ring Pollard Rho: OLS = {s_r:.4f} (24/24)")}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+35}" class="note" style="fill:#047857;font-weight:700">{esc(f"Hensel Formal-Group: OLS = {s_h:.4f} (24/24)")}</text>')
    sp_mean = d["panel1b_summary"]["mean_speedup_22_23b"]
    sp_max = d["panel1b_summary"]["max_speedup"]
    svg.append(f'<text x="{gx0+14}" y="{gy0+50}" class="note">{esc(f"22-23b speedup: {sp_mean:.1f}x mean (max {sp_max:.1f}x)")}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(|E(Z/q^m Z)|) across q in &#123;11..29&#125;, m in &#123;3..5&#125;</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Group operations (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A Cold E(F_p) Upward-Hensel Kernel Orthogonality (28 curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("B. Cold E(F_p) Upward-Hensel E_1(Z/p^2 Z) Leakage Probe (28,000 Targets)")}</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 88
    xmin2, xmax2 = 11.5, 18.5
    ymin2, ymax2 = 0.42, 0.58

    def map_b(b: float, auc: float):
        xx = gx0 + (b - xmin2) / (xmax2 - xmin2) * gw
        yy = gy0 + gh - (auc - ymin2) / (ymax2 - ymin2) * gh
        return xx, yy

    for av in [0.44, 0.47, 0.50, 0.53, 0.56]:
        _, yy = map_b(12, av)
        cls = "axis" if abs(av - 0.50) < 1e-6 else "grid"
        dash = ' stroke-dasharray="4,3"' if abs(av - 0.50) < 1e-6 else ""
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"{dash}/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{av:.2f}</text>')
    for b in range(12, 19):
        xx, _ = map_b(b, 0.50)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Leak threshold lines (0.57 / 0.43)
    _, y_hi = map_b(12, 0.57)
    _, y_lo = map_b(12, 0.43)
    svg.append(f'<line x1="{gx0}" y1="{y_hi:.1f}" x2="{gx0+gw}" y2="{y_hi:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="5,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_lo:.1f}" x2="{gx0+gw}" y2="{y_lo:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="5,3"/>')

    p3a = d["panel3a_rows"]
    offsets = [-0.15, -0.05, 0.05, 0.15]
    by_bit = {}
    for r in p3a:
        by_bit.setdefault(r["bits"], []).append(r)
    for b, rows in sorted(by_bit.items()):
        for idx, r in enumerate(rows):
            xx, yy = map_b(b + offsets[idx % 4], r["auc_psi_msb_k"])
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="#2563eb" fill-opacity="0.82"/>')

    p3a_s = d["panel3a_summary"]
    p3a_auc = p3a_s["mean_auc"]
    p3a_mi = p3a_s["mean_mi_bc_bits"]
    p3a_mz = p3a_s["max_abs_z"]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+24}" width="298" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+39}" class="note" style="font-weight:700;fill:#1d4ed8">{esc(f"Mean AUC = {p3a_auc:.4f} | Mean MI_bc = {p3a_mi:.5f} bits")}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+54}" class="note">{esc(f"max |Z| = {p3a_mz:.3f} (< 3.5) | 0/28 leaking curves | 0/28 solves")}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+69}" class="note" style="fill:#047857">{esc("28/28 prime (0 factors) & gcd(N, p^k)=1 => Hom(Z/NZ, Z/p^k Z)={0}")}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold E(F_p) bit-length (28 curves, 1,000 targets/curve)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">ROC AUC: psi(Q) predicting k &gt;= N/2</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Auxiliary-Prime q-Reduction Semaev S_3 vs Random Expectation
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("C. Auxiliary-q Semaev S_3 Prefilter vs Random 1/p Null (28,000 Trials)")}</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 78, ph - 92
    ymax3 = 3.2

    def map_c_y(val: float):
        return gy0 + gh - (val / ymax3) * gh

    for yv in [0.0, 1.0, 2.0, 3.0]:
        yy = map_c_y(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p3b_s = d["panel3b_summary"]
    bars = [
        ("Expected 1/p", p3b_s["expected_random_hits"], "#64748b"),
        ("Aux-q S_3 Hits", float(p3b_s["mod_p_hits_aux_q"]), "#2563eb"),
        ("Uniform Null Hits", float(p3b_s["mod_p_hits_null"]), "#059669"),
    ]
    bw = 74
    gap = (gw - len(bars) * bw) / (len(bars) + 1)
    for i, (label, val, col) in enumerate(bars):
        bx = gx0 + gap + i * (bw + gap)
        by = map_c_y(val)
        bh = gy0 + gh - by
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" rx="4" fill="{col}" fill-opacity="0.85"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-6:.1f}" text-anchor="middle" class="note" style="font-weight:700">{val:.2f}</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="tick">{esc(label)}</text>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="318" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+23}" class="note" style="font-weight:700">{esc("28,000/28,000 satisfy S_3 == 0 mod q (q in {5,7,11,13})")}</text>')
    p3b_aux_r = p3b_s["obs_over_exp_aux_q"]
    p3b_null_r = p3b_s["obs_over_exp_null"]
    svg.append(f'<text x="{gx0+16}" y="{gy0+38}" class="note">{esc(f"112/112 gcd(p, q)=1 => obs/exp = {p3b_aux_r:.2f} (null {p3b_null_r:.2f})")}</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+53}" class="note" style="fill:#b91c1c;font-weight:600">{esc("0/28 boosted curves | 0/28 cold E(F_p) solves (CRT orthogonal)")}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Total S_3(x_1, x_2, x_Q) == 0 mod p hits across 28,000 cold trials</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total mod p hits</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Head-to-Head E2E W=16 Negation Pollard Rho (112/112) & Lean 4 Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("D. Cold E(F_p) W=16 Negation Pollard Rho (112/112) & Lean 4 Wall")}</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 78, ph - 92
    xmin4, xmax4 = 11.4, 18.2
    ymin4, ymax4 = 5.5, 10.5

    def map_d(b: float, log2_ops: float):
        xx = gx0 + (b - xmin4) / (xmax4 - xmin4) * gw
        yy = gy0 + gh - (log2_ops - ymin4) / (ymax4 - ymin4) * gh
        return xx, yy

    for yv in [6, 7, 8, 9, 10]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for b in range(12, 19):
        xx, _ = map_d(b, 6)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p4_bits = d["panel4_by_bits"]
    rho_pts = [map_d(r["mean_log2_n"], math.log2(r["mean_ops"])) for r in p4_bits]
    sqrt_pts = [map_d(r["mean_log2_n"], 0.5 * r["mean_log2_n"]) for r in p4_bits]
    polyline(sqrt_pts, "#94a3b8", 1.6, dash="5,3")
    polyline(rho_pts, "#059669", 2.2)
    for xpt, ypt in rho_pts:
        svg.append(f'<circle cx="{xpt:.1f}" cy="{ypt:.1f}" r="3.8" fill="#059669"/>')

    p4_s = d["panel4_summary"]
    p4_sl = p4_s["ols_slope"]
    p4_sr = p4_s["mean_s_rho"]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="72" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+21}" class="note" style="fill:#047857;font-weight:700">{esc(f"W=16 Negation Rho: 112/112 solves | OLS={p4_sl:.4f} | S_rho={p4_sr:.3f}")}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+36}" class="note" style="fill:#b91c1c;font-weight:600">{esc("Hensel Ring / Upward Z/p^2 Z / Aux-q S_3 on E(F_p): 0/28 solves")}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+51}" class="note" style="font-weight:700;fill:#0f172a">{esc("Core Lean 4 v4.34.1 (189 thms, 0 sorry, [propext, Quot.sound]):")}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+66}" class="note">{esc("Hensel lift + prime m=1 wall + Hom(Z/NZ,Z/p^k Z)={0} + secp256k1")}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit-length (28 curves, 112 targets)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean group ops (log2)</text>')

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
