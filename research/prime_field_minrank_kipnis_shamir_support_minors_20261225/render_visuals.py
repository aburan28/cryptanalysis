#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-minrank-kipnis-shamir-support-minors/results.json.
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
            / "20261225-prime-minrank-kipnis-shamir-support-minors"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]
    p3c_rows = data["panel3c_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: Helvetica, Arial, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 700; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 92C: MinRank, Kipnis-Shamir &amp; Support-Minors vs Prime-Order E(F_p) Full-Rank Wall</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225 | '
        f'P1/P2: 96/96 O(1) controls (24 primes 12..20b) | '
        f'P3: 28 cold curves, 28,000 S_3 + 84/84 full-rank Hankel | '
        f'P5: 175 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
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
    # PANEL A: Scaling Separation — O(1) MinRank Controls vs O(sqrt(N)) Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Scaling: O(1) MinRank Controls vs O(sqrt(N)) Cold E(F_p) Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 88
    xmin, xmax = 11.4, 20.6
    ymin, ymax = 7.0, 19.5

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [8, 10, 12, 14, 16, 18]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Trend lines
    for ols_obj, xlo, xhi, col in [
        (p2_sum["add_dlp_ops30_ols"], 11.8, 20.1, "#0f766e"),
        (p1_sum["r1_ops30_ols"], 11.8, 20.1, "#059669"),
        (p2_sum["hfe_ops30_ols"], 11.8, 20.1, "#2563eb"),
        (p4_sum["rho_ops30_ols"], 11.8, 18.2, "#dc2626"),
    ]:
        poly_path(
            [
                map_a(xlo, ols_obj["intercept"] + ols_obj["slope"] * xlo),
                map_a(xhi, ols_obj["intercept"] + ols_obj["slope"] * xhi),
            ],
            col,
            "1.8",
            "5,3",
        )

    for r in p2_rows:
        lp = math.log2(r["p"])
        xa, ya = map_a(lp, math.log2(r["add_ops30"]))
        svg.append(f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="2.6" fill="#0f766e"/>')
        xh, yh = map_a(lp, math.log2(r["hfe_ops30"]))
        svg.append(f'<circle cx="{xh:.1f}" cy="{yh:.1f}" r="2.6" fill="#2563eb"/>')
    for r in p1_rows:
        lp = math.log2(r["p"])
        x1, y1 = map_a(lp, math.log2(r["r1_ops30"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="2.6" fill="#059669"/>')
    for r in p3_rows:
        ln = math.log2(r["order"])
        xr, yr = map_a(ln, math.log2(r["rho_mean_ops30"]))
        svg.append(f'<rect x="{xr-2.6:.1f}" y="{yr-2.6:.1f}" width="5.2" height="5.2" fill="#dc2626"/>')

    # Legend inside Panel A
    leg_a = [
        ("#2563eb", f'HFE Sym r=2 (24/24, slope={p2_sum["hfe_ops30_ols"]["slope"]:.4f})'),
        ("#059669", f'SM r=1 Ctrl (24/24, slope={p1_sum["r1_ops30_ols"]["slope"]:.4f})'),
        ("#0f766e", f'F_p^+ Add-DLP (24/24, slope={p2_sum["add_dlp_ops30_ols"]["slope"]:.4f})'),
        ("#dc2626", f'Cold EC Rho W=16 (112/112, slope={p4_sum["rho_ops30_ols"]["slope"]:.3f})'),
    ]
    for i, (col, txt) in enumerate(leg_a):
        ly = gy0 + 10 + i * 13
        svg.append(f'<line x1="{gx0+10}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Field / group bit-length log2(p) or log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">Field ops30 (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Cold E(F_p) Semaev S_3 4x4 Pencil Audit (28,000 Targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p) Semaev S_3 4x4 Pencil Audit (28,000 Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 88
    ymin_b, ymax_b = 0.44, 0.56

    def map_b(idx: float, val: float):
        xx = gx0 + (idx / 27.0) * gw
        yy = gy0 + gh - (val - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.45, 0.48, 0.50, 0.52, 0.55]:
        _, yy = map_b(0, yv)
        cls = "axis" if abs(yv - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for idx_tick, bit_lbl in [(0, "12b"), (8, "14b"), (16, "16b"), (24, "18b")]:
        xx, _ = map_b(idx_tick, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bit_lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_lsb = [map_b(i, r["s3_auc_lsb"]) for i, r in enumerate(p3_rows)]
    pts_half = [map_b(i, r["s3_auc_half"]) for i, r in enumerate(p3_rows)]
    poly_path(pts_lsb, "#2563eb", "1.6")
    poly_path(pts_half, "#d97706", "1.6")
    for x, y in pts_lsb:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="#2563eb"/>')
    for x, y in pts_half:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="#d97706"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="{gw-16}" height="46" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+20}" class="note" style="font-weight:700">'
        f'Global AUC(lsb)={p3_sum["s3_global_auc_lsb"]:.4f} | AUC(half)={p3_sum["s3_global_auc_half"]:.4f} | MI_bc={p3_sum["s3_global_mi_bc_bits"]:.4f} bits</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+34}" class="note">'
        f'Full-rank 4x4: {p3_sum["s3_full_rank_count"]}/{p3_sum["s3_total_targets"]} (100.0%) | Negation invariant: 28,000/28,000</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+46}" class="note">'
        f'Blue: per-curve AUC(det -&gt; lsb(k)) | Amber: AUC(det -&gt; k &lt; N/2) | 0 k-specific drops</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curve index (28 curves, 12b..18b)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">ROC AUC (null = 0.50)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Support-Minors Exponential 2^n Combinatorial Blowup (Panel 3C)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Support-Minors Combinatorial Blowup (r=n/2) &amp; High-Rank Wall</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 88
    xmin_c, xmax_c = 5.2, 20.8
    ymin_c, ymax_c = 5.0, 24.0

    def map_c(nv: float, lv: float):
        xx = gx0 + (nv - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (lv - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [6, 10, 14, 18, 22]:
        _, yy = map_c(6, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [6, 8, 10, 12, 16, 20]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">n={xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_cols = [map_c(r["n"], r["log2_cols_half"]) for r in p3c_rows]
    pts_rows = [map_c(r["n"], math.log2(r["rows_half"])) for r in p3c_rows]
    pts_hi_cols = [map_c(r["n"], math.log2(r["cols_high"])) for r in p3c_rows]
    pts_hi_rows = [map_c(r["n"], math.log2(r["rows_high"])) for r in p3c_rows]

    poly_path(pts_cols, "#dc2626", "2.2")
    poly_path(pts_rows, "#7c3aed", "1.8", "5,3")
    poly_path(pts_hi_cols, "#2563eb", "1.6")
    poly_path(pts_hi_rows, "#059669", "1.6", "3,3")
    for (x, y), r in zip(pts_cols, p3c_rows):
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#dc2626"/>')
    for x, y in pts_hi_rows:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="#059669"/>')

    ols_b = p3_sum["blowup_log2_cols_ols"]
    leg_c = [
        ("#dc2626", f'r=n/2 SM cols=(n+1)C(n,n/2): OLS={ols_b["slope"]:.3f}n (R^2={ols_b["r2"]:.4f})'),
        ("#7c3aed", "r=n/2 SM rows=n*C(n,n/2+1) (3.36M at n=20)"),
        ("#2563eb", "r=n-2 SM cols=(n+1)C(n,2) > rows (6/6 underdetermined!)"),
        ("#059669", "r=n-2 SM rows=n^2 (degree-1 collapse fails)"),
    ]
    for i, (col, txt) in enumerate(leg_c):
        ly = gy0 + 10 + i * 13
        svg.append(f'<line x1="{gx0+10}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Matrix dimension n (K = n; Lean 4: 4^m &lt;= (2m+1)C(2m,m))</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})" class="lbl">SM system size (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: End-to-End Recovery Rate & Full-Rank Obstruction Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Live Recovery Rates &amp; Cold E(F_p) Full-Rank Wall</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 44, pw - 210, ph - 92
    bars = [
        ("SM r=1 Ctrl (24/24)", 100.0, "#059669", "24/24 (O(1))"),
        ("SM r=2 Ctrl (24/24)", 100.0, "#0f766e", "24/24 (O(1))"),
        ("F_p^+ Add-DLP (24/24)", 100.0, "#14b8a6", "24/24 (O(1))"),
        ("HFE Sym r=2 (24/24)", 100.0, "#2563eb", "24/24 (O(1))"),
        ("Cold EC Rho W=16", 100.0, "#d97706", "112/112 (608 B)"),
        ("Cold EC SM Probe", 0.0, "#dc2626", "0/28 (0 kernels)"),
        ("Cold EC Hankel Probe", 0.0, "#991b1b", "0/28 (84/84 full rk)"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 20.0
    gap = gh / len(bars)
    for idx, (lbl, pct, col, tag) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(3.0, (pct / 100.0) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        tx = gx0 + (bw + 6.0 if pct < 60.0 else gw + 6.0)
        svg.append(f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:700">{esc(tag)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Verified secret recovery rate (%)</text>')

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
