#!/usr/bin/env python3
"""Render clean 4-panel Wave 92A SVG and PDF summary from results.json."""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
STUDY = Path(__file__).resolve().parent
RES_PATH = ROOT / "benchmarks" / "20261225-prime-sum-product-bsg-additive-energy" / "results.json"
SVG_PATH = STUDY / "REPORT.svg"
PDF_PATH = STUDY / "REPORT.pdf"


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> None:
    d = json.loads(RES_PATH.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    W, H = 1120, 760
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  text { font-family: Helvetica, Arial, sans-serif; fill: #18222f; }",
        "  .title { font-size: 16.5px; }",
        "  .sub { font-size: 11px; fill: #4a5a6a; }",
        "  .ptitle { font-size: 13px; fill: #0f2537; }",
        "  .lbl { font-size: 10px; fill: #2c3e50; }",
        "  .small { font-size: 9px; fill: #4a5a6a; }",
        "  .val { font-size: 9.8px; fill: #0f172a; }",
        "</style>",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 92A: Prime-Field E(F_p) Sum-Product Repulsion, Additive Energy &amp; BSG Core Wall [pcc:unverified]</text>',
        f'<text x="24" y="45" class="sub">EXP-PBKT-001 | 20 P1 Primes (10..16b) | 24 P2 Planted BSG Curves (12..18b) | 28 P3/P4 Cold Curves (336 bases, 112 rho) | 172 Lean 4 Theorems (0 sorry) | wall={d["total_wall_s"]:.3f}s</text>',
    ]

    # Panel boxes (2x2 grid)
    boxes = [
        (20, 62, 530, 326),
        (570, 62, 530, 326),
        (20, 408, 530, 326),
        (570, 408, 530, 326),
    ]
    for x, y, w, h in boxes:
        parts.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="8" fill="#ffffff" stroke="#d4dce6" stroke-width="1.2"/>'
        )

    # ------------------------------------------------------------------
    # PANEL A (Top-Left): P1 Sum-Product & EC-vs-F_p Coordinate Dissociation (16b, M=128)
    # ------------------------------------------------------------------
    px, py = 20, 62
    parts.append(f'<text x="{px+16}" y="{py+24}" class="ptitle">A. Panel 1 (16b, M=128): BKT Repulsion &amp; X(A_AP) Dissociation</text>')
    parts.append(f'<text x="{px+16}" y="{py+40}" class="small">60/60 exact 2M-1 doubling &amp; (2M^3+M)/3 energy on AP/GP/EC-AP vs random dual/x-coord expansion</text>')

    p1_16 = [r for r in d["panel1_rows"] if r["bits"] == 16 and r["m"] == 128]
    ap_add_k = sum(r["ap_add_doub"] for r in p1_16) / len(p1_16)
    ap_mul_k = sum(r["ap_mul_doub"] for r in p1_16) / len(p1_16)
    gp_mul_k = sum(r["gp_mul_doub"] for r in p1_16) / len(p1_16)
    gp_add_k = sum(r["gp_add_doub"] for r in p1_16) / len(p1_16)
    ec_ap_k = sum(r["ec_ap_doub"] for r in p1_16) / len(p1_16)
    x_add_k = sum(r["x_add_doub"] for r in p1_16) / len(p1_16)
    x_mul_k = sum(r["x_mul_doub"] for r in p1_16) / len(p1_16)

    bars_a = [
        ("F_p^+ AP: |A+A|/|A|", ap_add_k, "#1f77b4"),
        ("F_p^+ AP: |A*A|/|A| (BKT)", ap_mul_k, "#d62728"),
        ("F_p^* GP: |G*G|/|G|", gp_mul_k, "#2ca02c"),
        ("F_p^* GP: |G+G|/|G| (BKT)", gp_add_k, "#ff7f0e"),
        ("EC AP: |A_AP +_E A_AP|/M", ec_ap_k, "#17becf"),
        ("X(A_AP): |X +_Fp X|/M", x_add_k, "#9467bd"),
        ("X(A_AP): |X *_Fp X|/M", x_mul_k, "#8c564b"),
    ]
    bx0, by0, bw_max = px + 185, py + 62, 290.0
    max_k = 65.0
    for idx, (label, val, col) in enumerate(bars_a):
        y = by0 + idx * 34
        bw = (val / max_k) * bw_max
        parts.append(f'<text x="{bx0-8}" y="{y+15}" text-anchor="end" class="lbl">{esc(label)}</text>')
        parts.append(f'<rect x="{bx0}" y="{y+2}" width="{bw:.1f}" height="20" rx="3" fill="{col}" opacity="0.88"/>')
        parts.append(f'<text x="{bx0+bw+6:.1f}" y="{y+16}" class="val">{val:.2f}x</text>')
    # M/2 reference dashed line at 64
    rx_ref = bx0 + (64.0 / max_k) * bw_max
    parts.append(f'<line x1="{rx_ref:.1f}" y1="{by0-4}" x2="{rx_ref:.1f}" y2="{by0+238}" stroke="#64748b" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{rx_ref-2:.1f}" y="{by0+250}" text-anchor="end" class="small">M/2 = 64 random ceiling</text>')

    # ------------------------------------------------------------------
    # PANEL B (Top-Right): Additive Energy Ratio E_E(B) / E_rand (Log Scale)
    # ------------------------------------------------------------------
    px, py = 570, 62
    parts.append(f'<text x="{px+16}" y="{py+24}" class="ptitle">B. Additive Energy Excess E_E(B) / E_rand (Log Scale)</text>')
    parts.append(f'<text x="{px+16}" y="{py+40}" class="small">Planted EC AP (36.2x) &amp; 50%-AP BSG (5.86x at 18b) vs Cold Bases (~1.00x, 0/336 pop hits)</text>')

    p1_16_er = sum(r["ec_ap_e_over_rand"] for r in p1_16) / len(p1_16)
    p2_18_rows = [r for r in d["panel2_rows"] if r["bits"] == 18]
    p2_18_er = sum(r["energy_ratio"] for r in p2_18_rows) / len(p2_18_rows)
    p3_18_by_base = defaultdict(list)
    for r in d["panel3_rows"]:
        if r["bits"] == 18 and r["m_req"] == 128:
            p3_18_by_base[r["base"]].append(r["e_ratio"])

    bars_b = [
        ("EC AP A_AP (16b, M=128)", p1_16_er, "#0ea5e9"),
        ("Planted 50%-AP (18b, M=128)", p2_18_er, "#10b981"),
        ("Cold small_x (18b, M=128)", sum(p3_18_by_base["small_x"]) / len(p3_18_by_base["small_x"]), "#64748b"),
        ("Cold smooth_13 (18b, M=128)", sum(p3_18_by_base["smooth_13"]) / len(p3_18_by_base["smooth_13"]), "#ef4444"),
        ("Cold qr_x (18b, M=128)", sum(p3_18_by_base["qr_x"]) / len(p3_18_by_base["qr_x"]), "#f59e0b"),
        ("Cold low_hw (18b, M=128)", sum(p3_18_by_base["low_hw"]) / len(p3_18_by_base["low_hw"]), "#8b5cf6"),
    ]
    bx0, by0, bw_max = px + 185, py + 66, 285.0
    # Log10 scale from 0.5x to 60x
    lo_log, hi_log = math.log10(0.5), math.log10(60.0)
    x_one = bx0 + ((math.log10(1.0) - lo_log) / (hi_log - lo_log)) * bw_max
    parts.append(f'<line x1="{x_one:.1f}" y1="{by0-6}" x2="{x_one:.1f}" y2="{by0+228}" stroke="#dc2626" stroke-dasharray="4,3" stroke-width="1.2"/>')
    parts.append(f'<text x="{x_one+4:.1f}" y="{by0+240}" class="small" fill="#dc2626">1.00x random floor</text>')
    for idx, (label, val, col) in enumerate(bars_b):
        y = by0 + idx * 38
        frac = max(0.02, (math.log10(max(val, 0.5)) - lo_log) / (hi_log - lo_log))
        bw = frac * bw_max
        parts.append(f'<text x="{bx0-8}" y="{y+16}" text-anchor="end" class="lbl">{esc(label)}</text>')
        parts.append(f'<rect x="{bx0}" y="{y+2}" width="{bw:.1f}" height="22" rx="3" fill="{col}" opacity="0.88"/>')
        parts.append(f'<text x="{bx0+bw+6:.1f}" y="{y+17}" class="val">{val:.3f}x</text>')

    # ------------------------------------------------------------------
    # PANEL C (Bottom-Left): Panel 3 Cold Doubling K_E(B) & Max Diff at 18b
    # ------------------------------------------------------------------
    px, py = 20, 408
    parts.append(f'<text x="{px+16}" y="{py+24}" class="ptitle">C. Panel 3 Cold Wall (18b): Quadratic Doubling K_E &amp; Poisson Floor</text>')
    parts.append(f'<text x="{px+16}" y="{py+40}" class="small">All 4 coordinate bases sit directly on birthday expansion K_rand (max r_(B-B) &lt;= 6 vs tau = M/4)</text>')

    # Plot K_E(B) vs M in {64, 128, 256} for all 4 bases + EC AP control (K < 2)
    gx0, gy0, gw, gh = px + 62, py + 62, 430.0, 210.0
    parts.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#fcfdff" stroke="#cbd5e1"/>')
    for yv in [0, 30, 60, 90, 120]:
        yy = gy0 + gh - (yv / 130.0) * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="small">{yv}</text>')
    m_vals = [64, 128, 256]
    m_xs = {64: gx0 + 55.0, 128: gx0 + 215.0, 256: gx0 + 375.0}
    for m in m_vals:
        parts.append(f'<text x="{m_xs[m]:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="lbl">M = {m}</text>')

    p3_18_k = defaultdict(list)
    for r in d["panel3_rows"]:
        if r["bits"] == 18:
            p3_18_k[(r["base"], r["m_req"])].append(r["doubling"])

    base_styles = [
        ("small_x", "#2563eb", -12),
        ("smooth_13", "#dc2626", -4),
        ("qr_x", "#d97706", 4),
        ("low_hw", "#7c3aed", 12),
    ]
    for bname, col, dx in base_styles:
        pts_line = []
        for m in m_vals:
            kv = sum(p3_18_k[(bname, m)]) / len(p3_18_k[(bname, m)])
            yy = gy0 + gh - (kv / 130.0) * gh
            pts_line.append(f"{m_xs[m]+dx:.1f},{yy:.1f}")
            parts.append(f'<circle cx="{m_xs[m]+dx:.1f}" cy="{yy:.1f}" r="4" fill="{col}"/>')
        parts.append(f'<polyline points="{" ".join(pts_line)}" fill="none" stroke="{col}" stroke-width="2" opacity="0.85"/>')

    # EC AP K < 2 line
    ap_pts = []
    for m in m_vals:
        kv = (2 * m - 1) / m
        yy = gy0 + gh - (kv / 130.0) * gh
        ap_pts.append(f"{m_xs[m]:.1f},{yy:.1f}")
        parts.append(f'<rect x="{m_xs[m]-4:.1f}" y="{yy-4:.1f}" width="8" height="8" fill="#0d9488"/>')
    parts.append(f'<polyline points="{" ".join(ap_pts)}" fill="none" stroke="#0d9488" stroke-width="2" stroke-dasharray="5,3"/>')

    # Legend inside C
    parts.append(f'<text x="{gx0+12}" y="{gy0+18}" class="small" fill="#2563eb">[o] small_x / smooth_13 / qr_x / low_hw (117.4x at M=256)</text>')
    parts.append(f'<text x="{gx0+12}" y="{gy0+32}" class="small" fill="#0d9488">[#] Planted EC AP control: K_E = 1.99x (&lt; 2.0)</text>')
    parts.append(f'<text x="{gx0+12}" y="{gy0+46}" class="small" fill="#475569">18b max non-zero r_(B-B): M=64: &lt;=3, M=128: &lt;=4, M=256: &lt;=6</text>')

    # ------------------------------------------------------------------
    # PANEL D (Bottom-Right): Panel 4 Live Scaling (log2 ops30 vs log2 N)
    # ------------------------------------------------------------------
    px, py = 570, 408
    parts.append(f'<text x="{px+16}" y="{py+24}" class="ptitle">D. Panel 4 Live Scaling: Planted BSG vs Cold W=16 Pollard Rho</text>')
    parts.append(
        f'<text x="{px+16}" y="{py+40}" class="small">Planted BSG online OLS={p2["ols_online_ops30"]["slope"]:.3f} (24/24) vs Cold Rho OLS={p4["cold_rho_ols_ops30"]["slope"]:.3f} (112/112, 608 B) | Cold BSG: 0/28</text>'
    )

    gx0, gy0, gw, gh = px + 62, py + 62, 430.0, 210.0
    parts.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#fcfdff" stroke="#cbd5e1"/>')
    x_min, x_max = 11.0, 18.5
    y_min, y_max = 6.0, 19.0
    for yv in [8, 11, 14, 17]:
        yy = gy0 + gh - ((yv - y_min) / (y_max - y_min)) * gh
        parts.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="small">2^{yv}</text>')
    for xv in [12, 14, 16, 18]:
        xx = gx0 + ((xv - x_min) / (x_max - x_min)) * gw
        parts.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#f1f5f9"/>')
        parts.append(f'<text x="{xx:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="small">{xv}b</text>')

    def map_pt(lx: float, ly: float) -> tuple[float, float]:
        xx = gx0 + ((lx - x_min) / (x_max - x_min)) * gw
        yy = gy0 + gh - ((ly - y_min) / (y_max - y_min)) * gh
        return xx, yy

    # Cold Rho curve means
    for r in d["panel4_rho_rows"]:
        xx, yy = map_pt(math.log2(r["n"]), math.log2(max(r["mean_ops30"], 1.0)))
        parts.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.5" fill="#2563eb" opacity="0.8"/>')
    # Rho OLS line
    rho_ols = p4["cold_rho_ols_ops30"]
    x1, y1 = map_pt(11.4, rho_ols["intercept"] + rho_ols["slope"] * 11.4)
    x2, y2 = map_pt(18.0, rho_ols["intercept"] + rho_ols["slope"] * 18.0)
    parts.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#1d4ed8" stroke-width="2"/>')

    # Planted BSG online ops30
    for r in d["panel2_rows"]:
        xx, yy = map_pt(math.log2(r["n"]), math.log2(max(r["online_ops30"], 1.0)))
        parts.append(f'<rect x="{xx-3:.1f}" y="{yy-3:.1f}" width="6" height="6" fill="#059669" opacity="0.85"/>')
    on_ols = p2["ols_online_ops30"]
    x1, y1 = map_pt(11.4, on_ols["intercept"] + on_ols["slope"] * 11.4)
    x2, y2 = map_pt(18.0, on_ols["intercept"] + on_ols["slope"] * 18.0)
    parts.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#047857" stroke-width="2"/>')

    # Planted BSG total (extract + online) flat line
    tot_ols = p2["ols_total_ops30"]
    x1, y1 = map_pt(11.4, tot_ols["intercept"] + tot_ols["slope"] * 11.4)
    x2, y2 = map_pt(18.0, tot_ols["intercept"] + tot_ols["slope"] * 18.0)
    parts.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="4,3"/>')

    parts.append(f'<text x="{gx0+10}" y="{gy0+18}" class="small" fill="#64748b">--- Planted BSG total (M=128 scan, slope={tot_ols["slope"]:.4f}, 24/24)</text>')
    parts.append(f'<text x="{gx0+10}" y="{gy0+32}" class="small" fill="#1d4ed8">[o] Cold W=16 Pollard rho (slope={rho_ols["slope"]:.4f}, 112/112, 608 B)</text>')
    parts.append(f'<text x="{gx0+10}" y="{gy0+46}" class="small" fill="#047857">[#] Planted BSG online stride (slope={on_ols["slope"]:.4f}, 24/24)</text>')
    parts.append(f'<text x="{gx0+10}" y="{gy0+60}" class="small" fill="#dc2626">[x] Cold small_x &amp; smooth_13 BSG probes: 0/28 &amp; 0/28 solves</text>')

    parts.append("</svg>\n")
    SVG_PATH.write_text("\n".join(parts))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(PDF_PATH), str(SVG_PATH)], check=True)
    print(f"Wrote {SVG_PATH} ({SVG_PATH.stat().st_size} B) and {PDF_PATH} ({PDF_PATH.stat().st_size} B)")


if __name__ == "__main__":
    main()
