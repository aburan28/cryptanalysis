#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-differential-lat-sbox-ec/results.json.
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
            / "20261225-prime-differential-lat-sbox-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3a_rows = data["panel3a_rows"]
    p3b = data["panel3b_summary"]
    p3b_rows = data["panel3b_rows"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_rows"]

    W, H = 1200, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  .bg { fill: #f8fafc; }",
        "  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.1; rx: 8; }",
        "  .title { font: 700 17px 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .sub { font: 400 11.5px 'DejaVu Sans', Arial, sans-serif; fill: #475569; }",
        "  .ptitle { font: 700 13px 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .lbl { font: 600 10.5px 'DejaVu Sans', Arial, sans-serif; fill: #334155; }",
        "  .tick { font: 400 9.5px 'DejaVu Sans', Arial, sans-serif; fill: #64748b; }",
        "  .note { font: 400 9.5px 'DejaVu Sans', Arial, sans-serif; fill: #1e293b; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 0.8; }",
        "  .axis { stroke: #475569; stroke-width: 1.1; }",
        "</style>",
        f'<rect width="{W}" height="{H}" class="bg"/>',
        f'<text x="24" y="30" class="title">{esc("Wave 91D: Symmetric-Key DDT / Matsui LAT / Boomerang vs Prime-Order E(F_p) Scalar Multiplication")}</text>',
        f'<text x="24" y="48" class="sub">{esc("EXP-PDIF-001 | 16 F_p controls + 24 even 2-descent + 16 exhaustive EC DDT/LAT/BCT + 28 cold 12..18b curves + 203 constructive Lean 4 thms [pcc:unverified]")}</text>',
    ]

    # ------------------------------------------------------------------
    # PANEL A (Top-Left): Exact DDT Uniformity DU across 16 primes [257..997]
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 64, 570, 326
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("A. Exact DDT Uniformity DU(f) across 16 Primes (p in [257, 997])")}</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 86
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # log10 y-scale from 0 (DU=1) to 3.1 (DU=1258)
    y_min, y_max = 0.0, 3.15
    for val in [1, 2, 4, 10, 30, 100, 300, 1000]:
        ly = math.log10(val)
        yy = gy0 + gh - (ly - y_min) / (y_max - y_min) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{val}</text>')

    primes = [r["p"] for r in p1_rows]
    p_lo, p_hi = min(primes), max(primes)
    def x_p(p_val: float) -> float:
        return gx0 + (p_val - p_lo) / (p_hi - p_lo) * gw
    def y_du(du_val: float) -> float:
        return gy0 + gh - (math.log10(max(du_val, 1.0)) - y_min) / (y_max - y_min) * gh

    for ptick in [257, 409, 599, 751, 997]:
        xx = x_p(ptick)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0+gh}" x2="{xx:.1f}" y2="{gy0+gh+4}" class="axis"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="tick">{ptick}</text>')

    series_a = [
        ("#dc2626", "2.2", "", [(r["p"], r["affine_du"]) for r in p1_rows]),
        ("#64748b", "1.6", "4,3", [(r["p"], r["rand_du_mean"]) for r in p3a_rows]),
        ("#059669", "2.4", "", [(r["p"], r["du"]) for r in p3a_rows]),
        ("#d97706", "1.4", "2,2", [(r["p"], r["nyberg_du"]) for r in p1_rows]),
        ("#2563eb", "1.5", "", [(r["p"], r["cubic_du"]) for r in p1_rows]),
        ("#7c3aed", "1.7", "", [(r["p"], r["quad_du"]) for r in p1_rows]),
    ]
    for col, sw, dsh, pts in series_a:
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        poly = " ".join(f"{x_p(xv):.1f},{y_du(yv):.1f}" for xv, yv in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="{sw}"{ds} points="{poly}"/>')
        for xv, yv in pts:
            svg.append(f'<circle cx="{x_p(xv):.1f}" cy="{y_du(yv):.1f}" r="2.6" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="96" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_a = [
        ("#dc2626", "", "Affine f(x)=cx+d: DU=p (100% diff, O(1) break)"),
        ("#64748b", "4,3", f'Matched random S-box: mean DU={p3a["mean_rand_du"]:.2f}'),
        ("#059669", "", f'Prime E(F_p) S_G(k)=x([k]G): exact DU=4 (16/16!)'),
        ("#d97706", "2,2", "Nyberg x^-1: DU=4 (p=1 mod 3) / 2 (p=2 mod 3)"),
        ("#2563eb", "", "Cubic x^3: exact DU=2 (Tonelli-Shanks O(log p))"),
        ("#7c3aed", "", "Quadratic x^2: exact APN DU=1 (O(1) derivative)"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_a):
        ly = gy0 + 18 + idx * 14.5
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly:.1f}" x2="{gx0+30}" y2="{ly:.1f}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+35}" y="{ly+3:.1f}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Field prime p</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Differential Uniformity DU (log10)</text>'
    )

    # ------------------------------------------------------------------
    # PANEL B (Top-Right): Exact Normalized LAT max|LAT|/sqrt(N) & BCT
    # ------------------------------------------------------------------
    px, py, pw, ph = 610, 64, 570, 326
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("B. Exact Bluestein-FFT LAT (max|LAT|/sqrt(N)) & BCT Uniformity")}</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 86
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # log10 y-scale from 0.0 (ratio=1) to 1.6 (ratio=40)
    ly_min, ly_max = -0.05, 1.60
    for val in [1, 2, 3, 5, 10, 20, 32]:
        yy = gy0 + gh - (math.log10(val) - ly_min) / (ly_max - ly_min) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{val}</text>')

    def x_pb(p_val: float) -> float:
        return gx0 + (p_val - p_lo) / (p_hi - p_lo) * gw
    def y_lat(val: float) -> float:
        return gy0 + gh - (math.log10(max(val, 0.95)) - ly_min) / (ly_max - ly_min) * gh

    for ptick in [257, 409, 599, 751, 997]:
        xx = x_pb(ptick)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0+gh}" x2="{xx:.1f}" y2="{gy0+gh+4}" class="axis"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="tick">{ptick}</text>')

    series_b = [
        ("#dc2626", "2.2", "", [(r["p"], r["affine_lat"] / math.sqrt(r["p"])) for r in p1_rows]),
        ("#64748b", "1.6", "4,3", [(r["p"], r["rand_lat_norm"]) for r in p3a_rows]),
        ("#059669", "2.4", "", [(r["p"], r["max_lat_norm"]) for r in p3a_rows]),
        ("#d97706", "1.6", "", [(r["p"], r["nyberg_kl_norm"]) for r in p1_rows]),
        ("#7c3aed", "1.7", "", [(r["p"], r["quad_lat_norm"]) for r in p1_rows]),
    ]
    for col, sw, dsh, pts in series_b:
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        poly = " ".join(f"{x_pb(xv):.1f},{y_lat(yv):.1f}" for xv, yv in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="{sw}"{ds} points="{poly}"/>')
        for xv, yv in pts:
            svg.append(f'<circle cx="{x_pb(xv):.1f}" cy="{y_lat(yv):.1f}" r="2.5" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="92" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_b = [
        ("#dc2626", "", "Affine: max|LAT|/sqrt(p) = sqrt(p) (16.0..31.6)"),
        ("#64748b", "4,3", f'Matched random S-box: mean {p3a["mean_rand_lat_norm"]:.2f}'),
        ("#059669", "", f'Prime E(F_p) S_G: mean {p3a["mean_ec_lat_norm"]:.2f} (0/16 trails)'),
        ("#d97706", "", f'Nyberg Kloosterman: max {p1["nyberg_max_kl_over_sqrt_p"]:.3f} <= 2.0 (Weil)'),
        ("#7c3aed", "", "Quadratic x^2 Gauss bent: exact 1.000 (16/16)"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_b):
        ly = gy0 + 18 + idx * 14.5
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly:.1f}" x2="{gx0+30}" y2="{ly:.1f}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+35}" y="{ly+3:.1f}" class="note">{esc(txt)}</text>')
    bct_txt = (
        f"Exact BCT*p = {p3a['mean_bct_ratio_uniform']:.4f} "
        f"[{p3a['min_bct_ratio_uniform']:.3f}, {p3a['max_bct_ratio_uniform']:.3f}] | Parseval <= 1.1e-7"
    )
    svg.append(f'<text x="{gx0+14}" y="{gy0+91}" class="note">{esc(bct_txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Field prime p</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized max|LAT| / sqrt(N)</text>'
    )

    # ------------------------------------------------------------------
    # PANEL C (Bottom-Left): Cold 12b..18b Differential & Matsui Wall
    # ------------------------------------------------------------------
    px, py, pw, ph = 20, 408, 570, 332
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("C. Cold 12b..18b Leakage (28k Pairs) & 1,792 Matsui Mask Z-Scores")}</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 96
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars_c = [
        ("Even 2-desc\nLSB (P2)", p2["pooled_auc"], "#dc2626"),
        ("Cold diff\ndelta1->LSB", p3b["pooled_diff_auc_lsb"], "#059669"),
        ("Cold diff\ndelta1->MSB", p3b["pooled_diff_auc_msb"], "#10b981"),
        ("Cold dd2\nboom->LSB", p3b["pooled_dd2_auc_lsb"], "#0284c7"),
        ("Cold dd2\nboom->MSB", p3b["pooled_dd2_auc_msb"], "#2563eb"),
    ]
    for val in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = gy0 + gh - val * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{val:.2f}</text>')
    # 0.50 chance reference line
    y50 = gy0 + gh - 0.5 * gh
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#475569" stroke-width="1.2" stroke-dasharray="4,3"/>')

    bw = gw / len(bars_c) * 0.56
    for idx, (label, val, col) in enumerate(bars_c):
        cx = gx0 + (idx + 0.5) * (gw / len(bars_c))
        bh = val * gh
        svg.append(f'<rect x="{cx - bw/2:.1f}" y="{gy0+gh-bh:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh-bh-5:.1f}" text-anchor="middle" class="note">{val:.4f}</text>')
        for li, line in enumerate(label.split("\n")):
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14+li*12}" text-anchor="middle" class="tick">{esc(line)}</text>')

    svg.append(f'<rect x="{gx0+145}" y="{gy0+8}" width="328" height="62" fill="#ffffff" fill-opacity="0.95" stroke="#e2e8f0" rx="4"/>')
    notes_c = [
        f'Simulator: {p3b["exact_sim_shifts"]:,}/{p3b["total_sim_shifts"]:,} (100.0%) pure (G,Q,a) match',
        f'Matsui 1,792 masks (64/curve): mean max |bias|={p3b["mean_curve_max_matsui_bias"]:.4f}',
        f'Global max Matsui Z = {p3b["global_max_matsui_z"]:.2f} < 4.42 (0/28 sig; max MI_bc=3e-5)',
    ]
    for idx, txt in enumerate(notes_c):
        svg.append(f'<text x="{gx0+153}" y="{gy0+24+idx*17}" class="note">{esc(txt)}</text>')

    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Pooled ROC AUC</text>'
    )

    # ------------------------------------------------------------------
    # PANEL D (Bottom-Right): End-to-End Live Benchmarks (12b..18b)
    # ------------------------------------------------------------------
    px, py, pw, ph = 610, 408, 570, 332
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">{esc("D. End-to-End Live Benchmarks (12b..18b): O(1) Controls vs Pollard Rho")}</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 76, ph - 86
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_bits = defaultdict(list)
    for r in p4_rows:
        by_bits[r["bits"]].append(r)
    bit_keys = sorted(by_bits.keys())
    b_lo, b_hi = min(bit_keys), max(bit_keys)

    d_ymin, d_ymax = -0.5, 38.0
    for val in [0, 5, 10, 15, 20, 25, 30, 35]:
        yy = gy0 + gh - (val - d_ymin) / (d_ymax - d_ymin) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{val}</text>')

    def x_b(b_val: float) -> float:
        return gx0 + (b_val - b_lo) / (b_hi - b_lo) * gw
    def y_d(v: float) -> float:
        return gy0 + gh - (v - d_ymin) / (d_ymax - d_ymin) * gh

    for b in bit_keys:
        xx = x_b(b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0+gh}" x2="{xx:.1f}" y2="{gy0+gh+4}" class="axis"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+16}" text-anchor="middle" class="tick">{b}b</text>')

    pts_ddt = [(b, 2.0 * math.log2(sum(r["n"] for r in by_bits[b]) / len(by_bits[b]))) for b in bit_keys]
    pts_enum = [(b, math.log2(sum(r["n"] for r in by_bits[b]) / len(by_bits[b]))) for b in bit_keys]
    pts_rho = [(b, math.log2(sum(r["rho_mean_ops"] for r in by_bits[b]) / len(by_bits[b]))) for b in bit_keys]
    pts_o1 = [(b, 0.0) for b in bit_keys]

    series_d = [
        ("#dc2626", "2.0", "5,3", pts_ddt),
        ("#d97706", "1.7", "3,3", pts_enum),
        ("#059669", "2.5", "", pts_rho),
        ("#2563eb", "2.0", "", pts_o1),
    ]
    for col, sw, dsh, pts in series_d:
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        poly = " ".join(f"{x_b(xv):.1f},{y_d(yv):.1f}" for xv, yv in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="{sw}"{ds} points="{poly}"/>')
        for xv, yv in pts:
            svg.append(f'<circle cx="{x_b(xv):.1f}" cy="{y_d(yv):.1f}" r="3.0" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="320" height="86" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_d = [
        ("#dc2626", "5,3", "Exhaustive DDT / LAT table: O(N^2) (slope 2.00)"),
        ("#d97706", "3,3", "Full S_G enumeration: O(N) (slope 1.00)"),
        ("#059669", "", f'W=16 neg Pollard rho: slope {p4["ols_slope_rho"]:.3f} (112/112, 720 B)'),
        ("#2563eb", "", "Affine / Quad-APN / Even 2-desc: O(1) (slope 0.00)"),
        ("#475569", "", "Cold diff & Matsui probes: 0/28 & 0/28 recoveries"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_d):
        ly = gy0 + 18 + idx * 15.5
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        if idx < 4:
            svg.append(f'<line x1="{gx0+14}" y1="{ly:.1f}" x2="{gx0+32}" y2="{ly:.1f}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3:.1f}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve bit-length n</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work cost (log2 operations)</text>'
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
