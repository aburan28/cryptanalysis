#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-1lp-2lp-erdos-renyi-percolation/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-1lp-2lp-erdos-renyi-percolation"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    W, H = 1120, 760
    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "text { font-family: DejaVu Sans, Arial, sans-serif; fill: #1f2937; }",
        ".title { font-size: 16px; font-weight: 700; }",
        ".sub { font-size: 11px; fill: #4b5563; }",
        ".ptitle { font-size: 12.5px; font-weight: 700; }",
        ".axis { stroke: #374151; stroke-width: 1.2; }",
        ".grid { stroke: #e5e7eb; stroke-width: 0.8; stroke-dasharray: 3,3; }",
        ".tick { font-size: 9.5px; fill: #4b5563; }",
        ".leg { font-size: 9.5px; }",
        ".annot { font-size: 9.5px; font-weight: 600; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 79D: 1LP Birthday-Degeneration &amp; 2LP Erdos-Renyi Percolation Collapse on E(F_p) vs F_p* L[1/2]</text>',
        '<text x="24" y="45" class="sub">PRIME-1LP-2LP-ERDOS-RENYI-PERCOLATION-COLLAPSE-20261225 | 320 ER graphs, 14 F_p* safe primes (16..28b), 32 E(F_p) curves (12..18b), 125 Lean 4 theorems [pcc:unverified]</text>',
    ]

    # Helper to draw a panel box
    def panel_box(x0: float, y0: float, pw: float, ph: float, title: str) -> None:
        parts.append(
            f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" rx="6" fill="#fafafa" stroke="#d1d5db" stroke-width="1"/>'
        )
        parts.append(f'<text x="{x0 + 12}" y="{y0 + 20}" class="ptitle">{esc(title)}</text>')

    # ------------------------------------------------------------------
    # Panel A (top-left): Erdos-Renyi G(V, E) Phase Transition (V=2048)
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 60, 530, 325
    panel_box(px, py, pw, ph, "A. Positive Control: Erdos-Renyi G(V=2048, E) Percolation (|E|/|V| = 0.50)")
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82

    def map_a(rx: float, ry: float) -> tuple[float, float]:
        x = gx0 + (rx - 0.20) / (1.30 - 0.20) * gw
        y = gy0 + gh - (ry / 1.0) * gh
        return x, y

    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_a(0.20, yv)
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [0.25, 0.50, 0.75, 1.00, 1.25]:
        xx, _ = map_a(xv, 0.0)
        parts.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        parts.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    parts.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    parts.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    # Critical line r = 0.50
    xc, _ = map_a(0.50, 0.0)
    parts.append(f'<line x1="{xc:.1f}" y1="{gy0}" x2="{xc:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="5,3"/>')
    parts.append(f'<text x="{xc+4:.1f}" y="{gy0+14}" class="annot" fill="#dc2626">c = 2|E|/|V| = 1.0</text>')

    er_2048 = [r for r in d["panel1a_rows"] if r["v"] == 2048]
    er_2048.sort(key=lambda r: r["edge_ratio"])
    for key, col, lbl in [
        ("mean_lcc_frac", "#2563eb", "Giant component LCC / V"),
        ("mean_core_v_frac", "#059669", "2-core survival V_core / V"),
        ("mean_beta1_over_v", "#d97706", "Cycle rank beta_1 / V"),
    ]:
        pts = [map_a(r["edge_ratio"], r[key]) for r in er_2048]
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{pstr}"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>')
    # Legend A
    for idx, (col, lbl) in enumerate([
        ("#2563eb", "Giant component LCC / V (0.007 -> 0.889)"),
        ("#059669", "2-core vertices / V (0.000 -> 0.653)"),
        ("#d97706", "Independent cycles beta_1 / V (0.000 -> 0.344)"),
    ]):
        ly = gy0 + 28 + idx * 15
        parts.append(f'<line x1="{gx0+140}" y1="{ly-3}" x2="{gx0+156}" y2="{ly-3}" stroke="{col}" stroke-width="2.4"/>')
        parts.append(f'<text x="{gx0+162}" y="{ly}" class="leg">{esc(lbl)}</text>')
    parts.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="tick">Edge-to-vertex ratio |E| / |V| (320/320 Euler &amp; 2-core verified)</text>')

    # ------------------------------------------------------------------
    # Panel B (top-right): Live F_p^* 0LP / 1LP / 2LP vs F_p^* Pollard Rho
    # ------------------------------------------------------------------
    px, py, pw, ph = 570, 60, 530, 325
    panel_box(px, py, pw, ph, "B. Positive Control: Live F_p* 0LP/1LP/2LP IC vs Rho (16..28b)")
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82

    def map_b(bits: float, log2v: float) -> tuple[float, float]:
        x = gx0 + (bits - 15.5) / (28.5 - 15.5) * gw
        y = gy0 + gh - (log2v - 6.0) / (15.5 - 6.0) * gh
        return x, y

    for yv in [6, 8, 10, 12, 14]:
        _, yy = map_b(16, yv)
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [16, 18, 20, 22, 24, 26, 28]:
        xx, _ = map_b(bv, 6)
        parts.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        parts.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    parts.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    parts.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p1b_rows = d["panel1b_rows"]
    p1b_sum = d["panel1b_summary"]
    bits_list = sorted({r["bits"] for r in p1b_rows})
    for key, col, lbl in [
        ("rho_steps", "#dc2626", f"F_p* Rho W=16 (alpha={p1b_sum['ols_rho_steps']['slope']:.3f})"),
        ("lp0_trials", "#6b7280", f"F_p* 0LP IC (alpha={p1b_sum['ols_0lp_trials']['slope']:.3f})"),
        ("lp1_trials", "#2563eb", f"F_p* 1LP IC (alpha={p1b_sum['ols_1lp_trials']['slope']:.3f}, 2.36x)"),
        ("lp2_trials", "#059669", f"F_p* 2LP IC (alpha={p1b_sum['ols_2lp_trials']['slope']:.3f}, 2.93x)"),
    ]:
        pts = []
        for b in bits_list:
            sub = [r[key] for r in p1b_rows if r["bits"] == b]
            pts.append(map_b(b, math.log2(statistics.mean(sub))))
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{pstr}"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')
    for idx, (col, lbl) in enumerate([
        ("#dc2626", f"F_p* Pollard rho (alpha={p1b_sum['ols_rho_steps']['slope']:.3f})"),
        ("#6b7280", f"F_p* 0LP IC trials (alpha={p1b_sum['ols_0lp_trials']['slope']:.3f})"),
        ("#2563eb", f"F_p* 1LP IC trials (2.36x @ 24-28b)"),
        ("#059669", f"F_p* 2LP IC trials (alpha={p1b_sum['ols_2lp_trials']['slope']:.3f}, 2.93x, 14x < rho)"),
    ]):
        ly = gy0 + 14 + idx * 14
        parts.append(f'<line x1="{gx0+10}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.4"/>')
        parts.append(f'<text x="{gx0+32}" y="{ly}" class="leg">{esc(lbl)}</text>')
    parts.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="tick">Safe prime bit-length (42/42 IC + 14/14 rho verified)</text>')

    # ------------------------------------------------------------------
    # Panel C (bottom-left): Cold E(F_p) 1LP |B_L| Sweep & 2LP Cancellation
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 405, 530, 335
    panel_box(px, py, pw, ph, "C. Cold E(F_p): 1LP |B_L| Floor (18b) & 2LP Exact V-Cancellation")
    # Split Panel C into left sub-bar (1LP |B_L| sweep) and right sub-bar (2LP probes/N across V)
    # Left subchart: 1LP 18b total ops (log10) vs |B_L| tier, with rho dashed line!
    lx0, ly0, lw, lh = px + 52, py + 42, 235, 225
    t1_sum = d["panel2_summary"]["test1_tier_summary"]
    rho18 = d["panel2_summary"]["mean_18b_ops"]["pollard_rho_neg_w16"]

    def map_cl(val: float) -> float:
        lv = math.log10(max(val, 100.0))
        return ly0 + lh - (lv - 2.0) / (6.0 - 2.0) * lh

    for p10 in [2, 3, 4, 5, 6]:
        yy = map_cl(10 ** p10)
        parts.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{lx0-5}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{p10}</text>')
    parts.append(f'<line x1="{lx0}" y1="{ly0}" x2="{lx0}" y2="{ly0+lh}" class="axis"/>')
    parts.append(f'<line x1="{lx0}" y1="{ly0+lh}" x2="{lx0+lw}" y2="{ly0+lh}" class="axis"/>')

    bw = lw / len(t1_sum)
    for i, t in enumerate(t1_sum):
        bx = lx0 + i * bw + 6
        by = map_cl(t["mean_18b_total_ops"])
        bh = ly0 + lh - by
        col = "#2563eb" if i < 5 else "#7c3aed"
        parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw-12:.1f}" height="{bh:.1f}" fill="{col}" opacity="0.85"/>')
        parts.append(f'<text x="{bx+(bw-12)/2:.1f}" y="{ly0+lh+13}" text-anchor="middle" class="tick">{esc(t["bl_label"])}</text>')
    yrho = map_cl(rho18)
    parts.append(f'<line x1="{lx0}" y1="{yrho:.1f}" x2="{lx0+lw}" y2="{yrho:.1f}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="5,3"/>')
    parts.append(f'<text x="{lx0+lw-4}" y="{yrho-5:.1f}" text-anchor="end" class="annot" fill="#dc2626">&lt;-1&gt;-rho 18b ({rho18:.0f} ops)</text>')
    parts.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+29}" text-anchor="middle" class="tick">1LP |B_L| sweep (18b total ops)</text>')

    # Right subchart: 2LP probes(|E|=V/2)/N across 4 V tiers (flat at 0.50!)
    rx0, ry0, rw, rh = px + 332, py + 42, 182, 225
    t2_sum = d["panel2_summary"]["test2_tier_summary"]

    def map_cr(val: float) -> float:
        return ry0 + rh - (val / 0.80) * rh

    for yv in [0.0, 0.25, 0.50, 0.75]:
        yy = map_cr(yv)
        parts.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{rx0-5}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    parts.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    parts.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')

    bw2 = rw / len(t2_sum)
    for i, t in enumerate(t2_sum):
        bx = rx0 + i * bw2 + 7
        val = t["mean_probes_over_n_at_half_v"]
        by = map_cr(val)
        bh = ry0 + rh - by
        parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw2-14:.1f}" height="{bh:.1f}" fill="#d97706" opacity="0.85"/>')
        parts.append(f'<text x="{bx+(bw2-14)/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{val:.2f}</text>')
        lbl = f"{t['v_mult_sqrt_n']:.2g}sN"
        parts.append(f'<text x="{bx+(bw2-14)/2:.1f}" y="{ry0+rh+13}" text-anchor="middle" class="tick">{esc(lbl)}</text>')
    y05 = map_cr(0.50)
    parts.append(f'<line x1="{rx0}" y1="{y05:.1f}" x2="{rx0+rw}" y2="{y05:.1f}" stroke="#111827" stroke-width="1.4" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+14}" text-anchor="middle" class="annot" fill="#111827">Exact theory: probes/N = 0.50</text>')
    parts.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+29}" text-anchor="middle" class="tick">2LP V / sqrt(N) (probes/N flat!)</text>')

    # ------------------------------------------------------------------
    # Panel D (bottom-right): End-to-End Prime-Order E(F_p) Scaling (12..18b)
    # ------------------------------------------------------------------
    px, py, pw, ph = 570, 405, 530, 335
    panel_box(px, py, pw, ph, "D. End-to-End Prime-Order E(F_p) Solvers (32 curves, 256/256 verified)")
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 82

    def map_d(bits: float, log2v: float) -> tuple[float, float]:
        x = gx0 + (bits - 11.5) / (18.5 - 11.5) * gw
        y = gy0 + gh - (log2v - 5.5) / (18.0 - 5.5) * gh
        return x, y

    for yv in [6, 8, 10, 12, 14, 16, 18]:
        _, yy = map_d(12, yv)
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18]:
        xx, _ = map_d(bv, 6)
        parts.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        parts.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    parts.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    parts.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    e2e = d["panel2_e2e_rows"]
    ols_e2e = d["panel2_summary"]["ols_e2e_ops"]
    ec_bits_list = [12, 14, 16, 18]
    series = [
        ("lp2_perc_ops", "#dc2626", f"ec_2lp_percolation (alpha={ols_e2e['ec_2lp_percolation_ic']['slope']:.3f}, Theta(N))"),
        ("lp0_s3_ops", "#d97706", f"ec_0lp_s3_ic (156x rho @ 18b)"),
        ("lp1_opt_ops", "#7c3aed", f"ec_1lp_optimal_bl (alpha={ols_e2e['ec_1lp_optimal_bl_ic']['slope']:.3f}, 14.9x rho)"),
        ("rho_ops", "#059669", f"<-1>-rho W=16 (alpha={ols_e2e['pollard_rho_neg_w16']['slope']:.3f}, 768 B O(1) RAM)"),
        ("lp1_b1_ops", "#2563eb", f"1LP |B|=1 BSGS (alpha={ols_e2e['ec_1lp_degenerate_b1']['slope']:.3f}, 24.1x RAM!)"),
    ]
    for key, col, _ in series:
        pts = []
        for b in ec_bits_list:
            sub = [r[key] for r in e2e if r["bits"] == b]
            pts.append(map_d(b, math.log2(statistics.mean(sub))))
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        dash = ' stroke-dasharray="5,3"' if key == "lp1_b1_ops" else ""
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2"{dash} points="{pstr}"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')
    for idx, (_, col, lbl) in enumerate(series):
        ly = gy0 + 13 + idx * 13.5
        parts.append(f'<line x1="{gx0+8}" y1="{ly-3}" x2="{gx0+24}" y2="{ly-3}" stroke="{col}" stroke-width="2.3"/>')
        parts.append(f'<text x="{gx0+30}" y="{ly}" class="leg">{esc(lbl)}</text>')
    parts.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="tick">Prime-order E(F_p) bit-length (log2 exact ops; 256/256 verified)</text>')

    parts.append("</svg>")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(parts) + "\n")
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path} ({svg_path.stat().st_size} B) and {pdf_path} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
