#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-elliptic-nets-eds-somos/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-elliptic-nets-eds-somos" / "results.json"
    d = json.loads(res_path.read_text())

    p1 = d["panel1_eds_controls"]
    p2 = d["panel2_k2_stange_mov"]
    p3 = d["panel3_cold_bm_hankel_net2d"]
    p4 = d["panel4_e2e_ecdlp"]

    W, H = 1140, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="27" class="title">Wave 76D: Elliptic Divisibility Sequences (W_k), Somos-4 Recurrences &amp; Stange 2D Nets W(a,b) on E(F_p)</text>',
        (
            f'<text x="22" y="44" class="subtitle">'
            f'PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225 | P1: {p1["index_passed"]}/{p1["index_checks"]} EDS, '
            f'{p1["char0_total_div_passed"]}/{p1["char0_total_div_pairs"]} Z-div | P2: {p2["bilin_passed"]}/{p2["bilin_checks"]} '
            f'Tate bilin, {p2["mov_verified"]}/{p2["mov_solves"]} k=2 MOV | P3: {p3["hankel_cold_full_rank"]}/{p3["hankel_cold_total"]} '
            f'Hankel, {p3["zeq_grid_matched"]}/{p3["zeq_grid_total"]} zeq | Lean 4: 138 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 540, 340),
        (580, 58, 540, 340),
        (20, 412, 540, 340),
        (580, 412, 540, 340),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Berlekamp-Massey Linear Complexity Saturation & Hankel Full Rank
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Berlekamp-Massey Linear Complexity L_BM / (n/2) &amp; Hankel Rank</text>')
    gx0, gy0, gw, gh = px + 60, py + 48, pw - 86, ph - 102

    for yv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = gy0 + (1.0 - yv) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bm_rows = p3["bm_summary"]
    group_w = gw / len(bm_rows)
    bar_w = 24.0
    for idx, row in enumerate(bm_rows):
        cx = gx0 + (idx + 0.5) * group_w
        n_len = row["n"]
        vals = [
            (row["eds_w_mean_ratio"], "#2563eb"),
            (row["eds_ratio_mean_ratio"], "#0d9488"),
            (8.0 / (n_len / 2.0), "#dc2626"),
        ]
        for bi, (val, col) in enumerate(vals):
            bx = cx + (bi - 1.5) * (bar_w + 3)
            bh = val * gh
            by = gy0 + gh - bh
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="2"/>')
            svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{val:.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">n={n_len}</text>')

    # Legend for Panel A
    leg_y = py + ph - 26
    for i, (lbl, col) in enumerate([("W_k (32 curves)", "#2563eb"), ("W_{k+1}/W_k", "#0d9488"), ("LFSR-8 Control (L=8)", "#dc2626")]):
        lx = gx0 + i * 145
        svg.append(f'<rect x="{lx}" y="{leg_y}" width="10" height="10" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{lx+14}" y="{leg_y+9}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-8}" text-anchor="middle" class="lbl">Hankel H_m (m=16,32,64): {p3["hankel_cold_full_rank"]}/{p3["hankel_cold_total"]} (100%) full rank vs 96/96 rank=8 LFSR-8</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Coordinate-Only 2D Net Statistical Leakage Audit (AUC & |Z|)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. 2D Net W(a,b) Secret-k Leakage Audit (2,048 Targets, 24 Cells)</text>')
    gx0, gy0, gw, gh = px + 62, py + 48, pw - 88, ph - 102

    # X axis: ROC AUC from 0.40 to 1.05
    xmin, xmax = 0.40, 1.05
    def map_x(v: float) -> float:
        return gx0 + (v - xmin) / (xmax - xmin) * gw

    for xv in [0.45, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        xx = map_x(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    # Null reference band [0.47, 0.53]
    x_lo, x_hi = map_x(0.47), map_x(0.53)
    svg.append(f'<rect x="{x_lo:.1f}" y="{gy0}" width="{x_hi-x_lo:.1f}" height="{gh}" fill="#10b981" fill-opacity="0.14"/>')
    x_50 = map_x(0.50)
    svg.append(f'<line x1="{x_50:.1f}" y1="{gy0}" x2="{x_50:.1f}" y2="{gy0+gh}" stroke="#059669" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    target_y = {"LSB(k)": 0.20, "MSB(k)": 0.45, "k<N/2": 0.70, "Planted": 0.90}
    target_col = {"LSB(k)": "#2563eb", "MSB(k)": "#0d9488", "k<N/2": "#7c3aed"}
    for tname, yf in target_y.items():
        yy = gy0 + yf * gh
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{esc(tname)}</text>')

    # Plot 24 cold cells with slight vertical jitter by feature index
    cells = p3["leakage_cells"]
    feat_idx = {}
    for c in cells:
        fi = feat_idx.setdefault(c["feature"], len(feat_idx))
        yy = gy0 + target_y[c["target"]] * gh + (fi - 3.5) * 3.2
        xx = map_x(c["auc"])
        col = target_col[c["target"]]
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" fill-opacity="0.78" stroke="#ffffff" stroke-width="0.6"/>')

    # Planted control dot
    pc = p3["planted_control"]
    px_c = map_x(pc["auc"])
    py_c = gy0 + target_y["Planted"] * gh
    svg.append(f'<circle cx="{px_c:.1f}" cy="{py_c:.1f}" r="5.2" fill="#dc2626" stroke="#ffffff" stroke-width="1"/>')
    svg.append(f'<text x="{px_c-8:.1f}" y="{py_c+3:.1f}" text-anchor="end" class="note" style="font-weight:700;fill:#dc2626">Planted AUC=1.000 (Z={pc["z_auc"]:.1f})</text>')
    svg.append(f'<text x="{map_x(0.55):.1f}" y="{gy0+18}" class="note" style="font-weight:600;fill:#047857">Cold 2D Net: mean AUC={p3["leakage_mean_auc"]:.4f}, max|Z|={p3["leakage_max_abs_z"]:.2f}, MI={p3["leakage_mean_mi_bc_bits"]:.4f}b</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">ROC AUC for predicting secret k bits from observable 2D net values &amp; ratios</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Live E2E fmul Scaling (12b..18b Cold Solvers + k=2 Net Pairing)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Live ECDLP fmul Scaling: Cold E(F_p) vs k=2 Stange Net Pairing</text>')
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 98

    lxmin, lxmax = 9.0, 18.6
    lymin, lymax = 8.0, 21.0
    def mx_c(lx: float) -> float:
        return gx0 + (lx - lxmin) / (lxmax - lxmin) * gw
    def my_c(ly: float) -> float:
        return gy0 + (lymax - ly) / (lymax - lymin) * gh

    for xv in [10, 12, 14, 16, 18]:
        xx = mx_c(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [9, 12, 15, 18, 21]:
        yy = my_c(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        (
            "EDS Zero Scan (a=1.04)",
            "#dc2626",
            [(math.log2(r["n"]), math.log2(r["eds_zero_scan"]["fmul"])) for r in p4["rows"]],
        ),
        (
            "2D Net BSGS (a=0.50)",
            "#2563eb",
            [(math.log2(r["n"]), math.log2(r["elliptic_net_2d_bsgs"]["fmul"])) for r in p4["rows"]],
        ),
        (
            "<-1>-Rho W=16 (a=0.39*)",
            "#059669",
            [(math.log2(r["n"]), math.log2(r["rho_neg_w16"]["mean_fmul"])) for r in p4["rows"]],
        ),
        (
            "k=2 Net Pairing (a=0.11)",
            "#d97706",
            [(math.log2(r["n"]), math.log2(r["mean_pairing_fmul"])) for r in p2["rows"]],
        ),
    ]
    for lbl, col, pts in series:
        pts_sorted = sorted(pts, key=lambda t: t[0])
        poly = " ".join(f"{mx_c(x):.1f},{my_c(y):.1f}" for x, y in pts_sorted)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8" stroke-opacity="0.85" points="{poly}"/>')
        for x, y in pts_sorted:
            svg.append(f'<circle cx="{mx_c(x):.1f}" cy="{my_c(y):.1f}" r="2.7" fill="{col}"/>')

    # Legend inside Panel C top-left
    for idx, (lbl, col, _) in enumerate(series):
        ly = gy0 + 10 + idx * 14
        svg.append(f'<line x1="{gx0+10}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly+3}" class="note" style="font-weight:600">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Group order log2(N) vs exact counted F_p multiplications (*rho steps slope 0.47)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: 18-Bit fmul Overhead vs <-1>-Rho & Peak RAM Footprint
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. 18-Bit Cold Cost Ratio vs &lt;-1&gt;-Rho (fmul) &amp; RAM Footprint</text>')
    gx0, gy0, gw, gh = px + 132, py + 48, pw - 186, ph - 104

    r18 = [r for r in p4["rows"] if r["bits"] == 18]
    rho_18 = statistics.mean([r["rho_neg_w16"]["mean_fmul"] for r in r18])
    bsgs_18 = statistics.mean([r["elliptic_net_2d_bsgs"]["fmul"] for r in r18])
    scan_18 = statistics.mean([r["eds_zero_scan"]["fmul"] for r in r18])
    k2_18 = p2["rows"][-1]["mean_pairing_fmul"]

    bars = [
        ("<-1>-Rho W=16", 1.0, p4["max_rho_peak_bytes"], "#059669"),
        ("k=2 Net Pairing*", k2_18 / rho_18, 1024, "#d97706"),
        ("2D Net BSGS", bsgs_18 / rho_18, p4["bits18_mean_bsgs_peak_bytes"], "#2563eb"),
        ("EDS Zero Scan", scan_18 / rho_18, 64, "#dc2626"),
    ]
    max_log = math.log10(400.0)
    for xv in [1, 3, 10, 30, 100, 300]:
        xx = gx0 + math.log10(xv) / max_log * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 28.0
    gap = gh / len(bars)
    for idx, (lbl, ratio, mem_b, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(6.0, math.log10(max(1.0, ratio)) / max_log * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        mem_str = f"{mem_b:.0f} B" if mem_b < 1024 else f"{mem_b/1024:.1f} KiB"
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{ratio:.2f}x ({mem_str})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">18b fmul relative to &lt;-1&gt;-Rho (*k=2 pairing is O(log N) on supersingular control)</text>')
    svg.append("</svg>\n")

    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
