#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-elliptic-divisibility-nets-ward/results.json.
"""
import json
import math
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-elliptic-divisibility-nets-ward"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1"]
    p2a = data["panel2a"]
    p2b = data["panel2b"]
    p3 = data["panel3"]
    p4 = data["panel4"]

    W, H = 1160, 800
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, sans-serif; fill: #0f172a; }
  .title { font-size: 16px; font-weight: 700; }
  .sub { font-size: 11px; fill: #475569; }
  .ptitle { font-size: 12.5px; font-weight: 700; fill: #0f172a; }
  .lbl { font-size: 10.5px; fill: #334155; }
  .tick { font-size: 9.5px; fill: #475569; }
  .note { font-size: 9.8px; fill: #1e293b; }
  .grid { stroke: #e2e8f0; stroke-width: 1; }
  .axis { stroke: #475569; stroke-width: 1.2; }
  .box { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="28" y="30" class="title">Wave 92B: Ward-Shipsey-Stange Elliptic Divisibility Sequences &amp; 2D Elliptic Nets vs Cold E(F_p) ECDLP Wall</text>'
    )
    svg.append(
        '<text x="28" y="48" class="sub">EXP-PEDS-001 | 24 Ward/Shipsey controls + 16 k=2 Stange Tate/T_2 IC controls + 37a1 Z-height + 28 cold curves (28,000 targets) + 194 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Scaling Comparison (log2 work vs bit-length b)
    # ------------------------------------------------------------------
    px, py, pw, ph = 24, 64, 548, 344
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live Scaling: Shipsey O(log N) &amp; k=2 Stange IC vs Cold W=16 Rho</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 40, pw - 86, ph - 88
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#fcfdff"/>')

    xmin, xmax = 11.5, 20.5
    ymin, ymax = 6.0, 22.0

    def tx_a(b: float) -> float:
        return gx0 + (b - xmin) / (xmax - xmin) * gw

    def ty_a(v: float) -> float:
        return gy0 + gh - (v - ymin) / (ymax - ymin) * gh

    for yv in [6, 10, 14, 18, 22]:
        yy = ty_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx = tx_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Aggregate means per bit-length
    def by_bits_mean(rows, field):
        buckets = defaultdict(list)
        for r in rows:
            buckets[r["bits"]].append(r[field])
        return sorted((b, sum(v) / len(v)) for b, v in buckets.items())

    seq_pts = [(b, math.log2(v)) for b, v in by_bits_mean(p1["rows"], "seq_muls_equiv")]
    ship_pts = [(b, math.log2(v)) for b, v in by_bits_mean(p1["rows"], "shipsey_muls")]
    k2_ic_pts = [(b, math.log2(v)) for b, v in by_bits_mean(p2a["rows"], "ic_trials")]
    cold_rho_pts = [(r["bits"], math.log2(r["mean_ops"])) for r in p4["rho_bits_summary"]]

    def draw_series(pts, color, dash=""):
        d = " ".join(
            f'{"M" if i == 0 else "L"} {tx_a(x):.1f} {ty_a(y):.1f}'
            for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.2"{da}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{tx_a(x):.1f}" cy="{ty_a(y):.1f}" r="3.4" fill="{color}"/>')

    draw_series(seq_pts, "#94a3b8", "4,3")
    draw_series(cold_rho_pts, "#dc2626")
    draw_series(k2_ic_pts, "#2563eb")
    draw_series(ship_pts, "#059669")

    # Legend A
    lx, ly = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    legend_a = [
        ("#94a3b8", f'Sequential EDS scan (OLS={p1["seq_linear_ols_slope"]:.3f})'),
        ("#dc2626", f'Cold W=16 <-1>-Pollard rho (OLS={p4["cold_rho_ols_slope"]:.3f}, 112/112)'),
        ("#2563eb", f'k=2 Stange Net T_2 IC (OLS={p2a["stange_t2_ic_ols_slope"]:.3f}, 16/16)'),
        ("#059669", f'Shipsey 8-term forward EDS (OLS={p1["shipsey_ols_slope"]:.3f}, 24/24)'),
    ]
    for i, (col, txt) in enumerate(legend_a):
        yy = ly + 15 + i * 16
        svg.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+24}" y2="{yy-3}" stroke="{col}" stroke-width="2.4"/>')
        svg.append(f'<text x="{lx+30}" y="{yy}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subgroup prime order bit-length b = ceil(log2 N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(work ops / smoothness trials)</text>')

    # ------------------------------------------------------------------
    # Panel B (Top-Right): 37a1 Over-Z Quadratic Height vs Mod-p Collapse
    # ------------------------------------------------------------------
    px, py, pw, ph = 588, 64, 548, 344
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2B (37a1 Over-Z) &amp; Panel 3A (F_p Berlekamp-Massey Wall)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 40, pw - 86, ph - 88
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#fcfdff"/>')

    # Plot Panel 3A BM complexity L(W) vs N on log2-log2 scale (16 curves 8b..11b)
    xmin_b, xmax_b = 7.0, 11.4
    ymin_b, ymax_b = 7.0, 11.4

    def tx_b(v: float) -> float:
        return gx0 + (v - xmin_b) / (xmax_b - xmin_b) * gw

    def ty_b(v: float) -> float:
        return gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh

    for v in [7, 8, 9, 10, 11]:
        xx, yy = tx_b(v), ty_b(v)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v}</text>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{v}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Reference line L = N and L = N/2
    svg.append(
        f'<line x1="{tx_b(7.1):.1f}" y1="{ty_b(7.1):.1f}" x2="{tx_b(11.1):.1f}" y2="{ty_b(11.1):.1f}" stroke="#0284c7" stroke-width="2" stroke-dasharray="5,3"/>'
    )
    svg.append(
        f'<line x1="{tx_b(8.0):.1f}" y1="{ty_b(7.0):.1f}" x2="{tx_b(11.3):.1f}" y2="{ty_b(10.3):.1f}" stroke="#94a3b8" stroke-width="1.4" stroke-dasharray="3,3"/>'
    )
    for row in p3["panel3a_rows"]:
        xn = math.log2(row["n"])
        yl = math.log2(row["bm_complexity"])
        svg.append(f'<circle cx="{tx_b(xn):.1f}" cy="{ty_b(yl):.1f}" r="4.0" fill="#7c3aed" stroke="#ffffff" stroke-width="0.9"/>')

    # Inset callout box with 37a1 Z-height + BM summary
    bx, by = gx0 + 12, gy0 + 10
    svg.append(f'<rect x="{bx}" y="{by}" width="290" height="84" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{bx+10}" y="{by+16}" class="note">Panel 3A (16 curves 8b..11b): Exact rank r = N (16/16), QP 16/16</text>')
    svg.append(f'<text x="{bx+10}" y="{by+32}" class="note">BM linear complexity L = N exactly: OLS={p3["panel3a_bm_ols_slope"]:.4f}, R^2={p3["panel3a_bm_r2"]:.6f}</text>')
    svg.append(f'<text x="{bx+10}" y="{by+50}" class="note">Panel 2B (37a1 over Z, W_1..W_25): R^2={p2b["fit_r2_full"]:.6f} vs k^2</text>')
    svg.append(f'<text x="{bx+10}" y="{by+66}" class="note">O(1) Z-index rec: {p2b["o1_index_recoveries"]}/{p2b["o1_index_total"]} (|W_25|={p2b["w25_bit_len"]}b) vs mod-p AUC={p2b["mod_p_recovery_destroyed_auc"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(Prime group order N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(F_p Berlekamp-Massey L)</text>')

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Cold E(F_p) Zero-Leakage Audit (28,000 targets)
    # ------------------------------------------------------------------
    px, py, pw, ph = 24, 424, 548, 352
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3B/3C: Cold E(F_p) Zero-Leakage &amp; Degeneracy Audit (28,000 targets)</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 44, pw - 178, ph - 112
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#fcfdff"/>')

    # Horizontal bar chart of AUC around 0.50 (range [0.48, 0.52])
    auc_items = [
        ("R_k vs MSB(k)", p3["rk_msb_auc"], p3["rk_msb_z"]),
        ("R_k vs LSB(k)", p3["rk_lsb_auc"], p3["rk_lsb_z"]),
        ("R_k vs MSB(W_k)", p3["rk_vs_wk_auc"], p3["rk_vs_wk_z"]),
        ("Stange u_k vs MSB(k)", p3["net_unred_msb_auc"], p3["net_unred_msb_z"]),
        ("Stange u_k vs LSB(k)", p3["net_unred_lsb_auc"], p3["net_unred_lsb_z"]),
    ]

    def tx_c(v: float) -> float:
        return gx0 + (v - 0.48) / 0.04 * gw

    # Null band [0.493, 0.507]
    svg.append(
        f'<rect x="{tx_c(0.493):.1f}" y="{gy0}" width="{tx_c(0.507)-tx_c(0.493):.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.55"/>'
    )
    svg.append(f'<line x1="{tx_c(0.50):.1f}" y1="{gy0}" x2="{tx_c(0.50):.1f}" y2="{gy0+gh}" stroke="#16a34a" stroke-width="1.5" stroke-dasharray="4,3"/>')

    for av in [0.48, 0.49, 0.50, 0.51, 0.52]:
        xx = tx_c(av)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{av:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(auc_items)
    for i, (name, auc, z) in enumerate(auc_items):
        cy = gy0 + (i + 0.5) * row_h
        x0 = tx_c(0.50)
        x1 = tx_c(auc)
        bx_bar = min(x0, x1)
        bw_bar = max(abs(x1 - x0), 2.0)
        svg.append(f'<rect x="{bx_bar:.1f}" y="{cy-9:.1f}" width="{bw_bar:.1f}" height="18" fill="#0284c7" rx="2"/>')
        svg.append(f'<text x="{gx0-8}" y="{cy+4:.1f}" text-anchor="end" class="note">{esc(name)}</text>')
        svg.append(f'<text x="{max(x0,x1)+6:.1f}" y="{cy+4:.1f}" class="tick">{auc:.4f} (Z={z:+.2f})</text>')

    svg.append(
        f'<text x="{px+16}" y="{py+ph-38}" class="note">Gauge W\'_n=c^(n^2-1)W_n: 280/280 Ward &amp; 280/280 c=-1 invariant | F_p Stange identity: 28,000/28,000</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{py+ph-20}" class="note">F_p reduced pairing = 1: 28,000/28,000 (100.0%) | max|Z_AUC|={p3["max_abs_z_auc"]:.3f} (&lt;2.5), max MI_bc={p3["max_mi_bc_bits"]:.6f} bits</text>'
    )

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Head-to-Head 5-Solver Summary & Rho S-Ratio
    # ------------------------------------------------------------------
    px, py, pw, ph = 588, 424, 548, 352
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Cold W=16 &lt;-1&gt;-Rho Normalized Cost S = ops/sqrt(N) &amp; Probe Scoreboard</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 144
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#fcfdff"/>')

    ymin_d, ymax_d = 0.0, 4.5

    def ty_d(v: float) -> float:
        return gy0 + gh - (v - ymin_d) / (ymax_d - ymin_d) * gh

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        yy = ty_d(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Mean line
    ym = ty_d(p4["cold_rho_mean_s_ratio"])
    svg.append(f'<line x1="{gx0}" y1="{ym:.1f}" x2="{gx0+gw}" y2="{ym:.1f}" stroke="#ea580c" stroke-width="1.6" stroke-dasharray="5,3"/>')

    rho_rows = p4["rho_bits_summary"]
    slot_w = gw / len(rho_rows)
    for i, r in enumerate(rho_rows):
        cx = gx0 + (i + 0.5) * slot_w
        bar_w = slot_w * 0.56
        ytop = ty_d(r["mean_s_ratio"])
        svg.append(f'<rect x="{cx-bar_w/2:.1f}" y="{ytop:.1f}" width="{bar_w:.1f}" height="{gy0+gh-ytop:.1f}" fill="#0284c7" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{ytop-5:.1f}" text-anchor="middle" class="tick">{r["mean_s_ratio"]:.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{r["bits"]}b</text>')

    # Scoreboard below chart
    sy = gy0 + gh + 34
    svg.append(f'<rect x="{px+14}" y="{sy}" width="{pw-28}" height="58" fill="#f1f5f9" stroke="#cbd5e1" rx="5"/>')
    svg.append(
        f'<text x="{px+24}" y="{sy+17}" class="note">Controls: Shipsey forward EDS {p4["shipsey_forward_verified"]}/{p4["shipsey_forward_total"]} (OLS={p4["shipsey_forward_ols"]:.3f}) | k=2 Stange Net T_2 IC {p4["stange_k2_verified"]}/{p4["stange_k2_total"]} (OLS={p4["stange_k2_ols"]:.3f})</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{sy+34}" class="note">Cold E(F_p): W=16 &lt;-1&gt;-Pollard rho {p4["cold_rho_verified"]}/{p4["cold_rho_total"]} (OLS={p4["cold_rho_ols_slope"]:.3f}, mean S={p4["cold_rho_mean_s_ratio"]:.3f}, O(1) RAM)</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{sy+51}" class="note">Cold Probes: cold_ec_eds_ratio_probe {p4["cold_eds_ratio_probe_solves"]}/{p4["cold_eds_ratio_probe_total"]} | cold_ec_stange_fp_net_probe {p4["cold_stange_fp_net_probe_solves"]}/{p4["cold_stange_fp_net_probe_total"]} | 194 Lean 4 theorems</text>'
    )

    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">S = ops / sqrt(N)</text>'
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
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
