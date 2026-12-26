#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-bin-prime-learned-fb-selection-audit/results.json.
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
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-bin-prime-learned-fb-selection-audit"
            / "results.json"
        ).read_text()
    )

    p1_deg = data["panel1_degrees"]
    p1_sum = data["panel1_summary"]
    p2_cells = data["panel2_cells"]
    p2_e2e = data["panel2_koblitz_e2e"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p3_rows = data["panel3_curves"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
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
        '<text x="24" y="28" class="title">Wave 61A: Gated Ridge Cost-Model Factor-Base Selection Audit on Binary Koblitz &amp; Prime-Field E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225 | P1: {p1_sum["total_top1_hits"]}/{p1_sum["total_seeds"]} composite subfield top-1 ({p1_sum["min_subfield_speedup"]:.1f}x..112.5x) | '
        f'P2: {p2_sum["total_subspaces"]} prime subspaces (0 rig viol), {p2_sum["total_e2e_verified"]}/{p2_sum["total_e2e_solves"]} E2E | '
        f'P3: {p3_sum["total_e2e_verified"]}/{p3_sum["total_e2e_solves"]} F_p E2E, OOS R2={p3_sum["holdout_oos_r2_full"]:.4f} | '
        f'P4: 78 Lean 4 thms [pcc:unverified]</text>'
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

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control (Composite Subfield Speedup) vs Prime-Degree Null
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control (Composite F_2^k) vs Prime-Degree &amp; F_p Yield Ratio</text>'
    )
    gx0, gy0, gw, gh = px + 132, py + 44, pw - 178, ph - 88
    bars_a = [
        ("P1: n=12 Subfield", p1_deg[0]["subfield_speedup_vs_mean"], "#059669", "10/10 top-1"),
        ("P1: n=14 Subfield", p1_deg[1]["subfield_speedup_vs_mean"], "#047857", "10/10 top-1"),
        ("P1: n=16 Subfield", p1_deg[2]["subfield_speedup_vs_mean"], "#065f46", "10/10 top-1"),
        ("P2: Prime Norm m=2", 1.0 / p2_sum["mean_norm_m2_top1_over_mean"], "#2563eb", "R2=0.050"),
        ("P2: Raw vs HandRule", 1.0 / p2_sum["mean_raw_full_over_hand_max_fb"], "#6366f1", "0.01% delta"),
        ("P3: E(F_p) Matched", 1.0 / p3_sum["holdout_top1_over_mean"], "#dc2626", "R2=0.013"),
        ("P3: A/A Perm Null", 1.0 / p3_sum["holdout_aa_perm_top1_over_mean"], "#64748b", "null=1.00x"),
    ]
    max_log_a = math.log10(200.0)
    for xv in [1, 3, 10, 30, 100]:
        xx = gx0 + math.log10(xv) / max_log_a * gw
        col = "#dc2626" if xv == 10 else "#e2e8f0"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="0.9" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 20.0
    gap = gh / len(bars_a)
    for idx, (lbl, sp, col, tag) in enumerate(bars_a):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(5.0, math.log10(max(1.0, sp)) / max_log_a * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{sp:.2f}x ({esc(tag)})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Top-1 per-relation speedup over baseline (log10 scale; 10x gate red)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 Prime-Degree Koblitz E2E Solver Hierarchy (n = 13..23)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Prime-Degree Koblitz E2E Ops (64/64 Verified Solves, n=13..23)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 86, ph - 88
    xmin_b, xmax_b = 12.2, 23.8
    ymin_b, ymax_b = 3.0, 23.0

    def map_b(xv: float, yv: float):
        xx = gx0 + (xv - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (yv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [4, 8, 12, 16, 20]:
        _, yy = map_b(13, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [13, 17, 19, 23]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">n={xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_b = [
        ("Algebraic S_3 (ic-ridge)", "alg_s3_ridge_mean_ops", "#dc2626", ""),
        ("Pair-Table Charged (M=64)", "pt_ridge_charged_mean_ops", "#7c3aed", "4,2"),
        ("Pair-Table (ic-ridge)", "pt_ridge_mean_ops", "#2563eb", ""),
        ("Pair-Table (random V)", "pt_random_mean_ops", "#d97706", "5,3"),
        ("Koblitz <-1,tau> Rho", "tau_rho_mean_ops", "#059669", ""),
    ]
    for lbl, key, col, dash in series_b:
        pts = [map_b(r["n"], math.log2(r[key])) for r in p2_e2e]
        poly_path(pts, col, "2.1", dash)
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')

    # Legend inside Panel B (top-left)
    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="176" height="88" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    for i, (lbl, _, col, dash) in enumerate(series_b):
        yy = ly + 15 + i * 16
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy}" x2="{lx+26}" y2="{yy}" stroke="{col}" stroke-width="2.2"{da}/>')
        svg.append(f'<text x="{lx+32}" y="{yy+3}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime extension degree n (log2 mean E2E ops; rho wins 16/16)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 Cardinality Confound vs Fixed-Cardinality Collapse (k=5,6,7)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Prime-Degree Cardinality Confound Shrinkage (k=5..7) &amp; Norm Yield</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 88
    xmin_c, xmax_c = 4.6, 7.4
    ymin_c, ymax_c = 0.35, 1.15

    def map_c(xv: float, yv: float):
        xx = gx0 + (xv - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (yv - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0.40, 0.60, 0.80, 1.00]:
        _, yy = map_c(5, yv)
        col = "#dc2626" if yv == 1.00 else "#e2e8f0"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="0.9" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for kv in [5, 6, 7]:
        xx, _ = map_c(kv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">k={kv} (|B|~{1<<(kv-1)})</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ks = [5, 6, 7]
    def mean_by_k(key):
        return [statistics.mean([c[key] for c in p2_cells if c["k"] == kv]) for kv in ks]

    c_series = [
        ("Norm m=2 top-1/mean (ic-ridge)", mean_by_k("norm_m2_top1_over_mean"), "#059669", ""),
        ("Norm m=2 A/A perm null", mean_by_k("norm_m2_aa_perm_top1_over_mean"), "#64748b", "4,3"),
        ("Raw m=2 struct-only (no |B|)", mean_by_k("raw_m2_struct_only_top1_over_mean"), "#d97706", "5,3"),
        ("Raw m=2 ic-ridge-full (with |B|)", mean_by_k("raw_m2_full_top1_over_mean"), "#2563eb", ""),
        ("Raw m=2 hand-rule max |B|", mean_by_k("raw_m2_hand_max_fb_over_mean"), "#dc2626", "3,3"),
    ]
    for lbl, vals, col, dash in c_series:
        pts = [map_c(kv, v) for kv, v in zip(ks, vals)]
        poly_path(pts, col, "2.1", dash)
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')

    lx, ly = gx0 + 186, gy0 + 114
    svg.append(f'<rect x="{lx}" y="{ly}" width="224" height="90" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for i, (lbl, _, col, dash) in enumerate(c_series):
        yy = ly + 15 + i * 16
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy}" x2="{lx+26}" y2="{yy}" stroke="{col}" stroke-width="2.2"{da}/>')
        svg.append(f'<text x="{lx+32}" y="{yy+3}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subspace dim k (raw gain = trivial |B| hand-rule, shrinks toward 1.0)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Prime-Field E(F_p) Scaling (96/96 Verified Solves, 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Prime-Field E(F_p) Live E2E Ops (24 Curves, 96/96 Solves, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 86, ph - 88
    xmin_d, xmax_d = 11.2, 18.6
    ymin_d, ymax_d = 4.0, 17.5

    def map_d(xv: float, yv: float):
        xx = gx0 + (xv - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (yv - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [5, 8, 11, 14, 17]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # OLS trend lines
    for o, col, dash in [
        (p3_sum["ols_ic_ridge_adds"], "#2563eb", "4,3"),
        (p3_sum["ols_rho_w16_adds"], "#059669", "4,3"),
    ]:
        poly_path(
            [
                map_d(11.4, o["intercept"] + o["slope"] * 11.4),
                map_d(18.2, o["intercept"] + o["slope"] * 18.2),
            ],
            col,
            "1.7",
            dash,
        )

    for r in p3_rows:
        ln = math.log2(r["order"])
        for key, col, rad in [
            ("ic_ridge_charged_adds", "#7c3aed", 2.8),
            ("ic_ridge_e2e_adds", "#2563eb", 3.2),
            ("random_fb_e2e_adds", "#d97706", 2.5),
            ("rho_w16_adds", "#059669", 3.3),
        ]:
            xx, yy = map_d(ln, math.log2(r[key]))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="{rad}" fill="{col}" fill-opacity="0.82"/>')

    lx, ly = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="218" height="74" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    d_leg = [
        ("ic-ridge charged (M=64, 3.70x)", "#7c3aed"),
        (f'ic-ridge m=2 (slope {p3_sum["ols_ic_ridge_adds"]["slope"]:.3f})', "#2563eb"),
        (f'random_fb m=2 (slope {p3_sum["ols_random_fb_adds"]["slope"]:.3f})', "#d97706"),
        (f'Pollard rho W=16 (slope {p3_sum["ols_rho_w16_adds"]["slope"]:.3f})', "#059669"),
    ]
    for i, (lbl, col) in enumerate(d_leg):
        yy = ly + 15 + i * 16
        svg.append(f'<circle cx="{lx+12}" cy="{yy-2}" r="3.5" fill="{col}"/>')
        svg.append(f'<text x="{lx+22}" y="{yy+2}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve log2(N) (rho beats IC on 24/24 curves, &lt; 2 KiB RAM)</text>')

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
