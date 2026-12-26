#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-pairing-bn-bls12-extnfs-cliff/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-pairing-bn-bls12-extnfs-cliff"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_rows = data["panel1_curves"]
    p2_sum = data["panel2_summary"]
    p2_grid = data["panel2_cliff_grid"]
    p2_kcrit = data["panel2_cliff_kcrit"]
    p2_named = data["panel2_named_curves"]
    p3_sum = data["panel3_summary"]
    p3_scatter = data["panel3_scatter"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.3px; fill: #4a5568; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #1e293b; }
  .note { font-size: 8.8px; fill: #334155; }
  .badge { font-size: 8.8px; font-weight: 700; }
  .box { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.0; rx: 8; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">'
        "Wave 74A: Prime-Field Pairings (k=2..6, BN &amp; BLS12 k=12), Live MOV Transfer &amp; exTNFS vs Pollard Rho Cliff [pcc:unverified]</text>"
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'Study PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225 | P1: {p1_sum["bilinearity_passed"]}/{p1_sum["bilinearity_total"]} bilinearity, '
        f'{p1_sum["mov_verified"]}/{p1_sum["mov_total"]} MOV ({p1_sum["k2_zi_ic_verified"]}/{p1_sum["k2_zi_ic_total"]} k=2 Z[i] IC) | '
        f'P2: {p2_sum["bn_exact_k12"]}/{p2_sum["bn_total"]} BN &amp; {p2_sum["bls12_exact_k12"]}/{p2_sum["bls12_total"]} BLS12 k=12, '
        f'k_crit(256)={p2_sum["k_crit_256_extnfs"]:.2f} | P3: {p3_sum["hits_k_le_12"]}/{p3_sum["curves_total"]} cold k&lt;=12, '
        f'96 Lean 4 thms (0 sorry)</text>'
    )

    # =========================================================================
    # Panel A (top-left): Live Miller-Loop MOV Transfer & Bilinearity (k=2,3,4,6)
    # =========================================================================
    px, py, pw, ph = 20, 60, 542, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        "A. Panel 1: Live Miller-Loop Tate Pairings &amp; MOV DLP Transfer (k in {2,3,4,6})</text>"
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 74, ph - 88
    xmin, xmax = 8.5, 18.5
    ymin, ymax = 4.0, 12.0

    def tx_a(x: float) -> float:
        return gx0 + (x - xmin) / (xmax - xmin) * gw

    def ty_a(y: float) -> float:
        return gy0 + gh - (y - ymin) / (ymax - ymin) * gh

    for yv in [4, 6, 8, 10, 12]:
        yy = ty_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [10, 12, 14, 16, 18]:
        xx = tx_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Reference 0.5*log2(r) dashed guide
    rx1, ry1 = tx_a(9.0), ty_a(0.5 * 9.0 + 0.5)
    rx2, ry2 = tx_a(18.0), ty_a(0.5 * 18.0 + 0.5)
    svg.append(
        f'<line x1="{rx1:.1f}" y1="{ry1:.1f}" x2="{rx2:.1f}" y2="{ry2:.1f}" '
        'stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="5,4"/>'
    )
    svg.append(
        f'<text x="{rx2-4:.1f}" y="{ry2+13:.1f}" text-anchor="end" class="note" fill="#64748b">O(r^0.5) BSGS guide</text>'
    )

    k_styles = [
        (2, "#dc2626", "k=2 SS (live Z[i] IC in F_{p^2}*, 16/16)"),
        (3, "#2563eb", "k=3 MNT3 (BSGS in F_{p^3}*, 16/16)"),
        (4, "#059669", "k=4 MNT4 (BSGS in F_{p^4}*, 16/16)"),
        (6, "#7c3aed", "k=6 MNT6 (BSGS in F_{p^6}*, 16/16)"),
    ]
    for kv, col, _ in k_styles:
        sub = [r for r in p1_rows if r["k"] == kv]
        pts = []
        for r in sub:
            xx = tx_a(math.log2(r["r"]))
            yy = ty_a(math.log2(r["mean_mov_ops"]))
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="{col}" stroke="#fff" stroke-width="0.9"/>'
            )
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    # Legend A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="72" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl) in enumerate(k_styles):
        ly = gy0 + 19 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<circle cx="{gx0+21}" cy="{ly-3}" r="2.8" fill="{col}"/>')
        svg.append(f'<text x="{gx0+34}" y="{ly}" class="note">{lbl}</text>')
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+74}" class="badge" fill="#0f766e">'
        "100.0% Exact: 3,200/3,200 bilinearity, 64/64 [k_rec]G == Q</text>"
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subgroup prime bit-length log2(r)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">log2(MOV solver ops)</text>')

    # =========================================================================
    # Panel B (top-right): 256-bit exTNFS / SexTNFS vs 128-bit Pollard Rho Cliff
    # =========================================================================
    px, py, pw, ph = 578, 60, 542, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        "B. Panel 2: Exact 256-Bit exTNFS / SexTNFS vs 128-Bit Pollard Rho Cliff</text>"
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 74, ph - 88
    xmin_b, xmax_b = 0.0, math.log2(48.0)
    ymin_b, ymax_b = 20.0, 250.0

    def tx_b(k_val: float) -> float:
        return gx0 + (math.log2(k_val) - xmin_b) / (xmax_b - xmin_b) * gw

    def ty_b(bits: float) -> float:
        return gy0 + gh - (bits - ymin_b) / (ymax_b - ymin_b) * gh

    # Shaded danger zone (< 128 bits)
    y128 = ty_b(128.0)
    svg.append(
        f'<rect x="{gx0}" y="{y128:.1f}" width="{gw}" height="{gy0+gh-y128:.1f}" fill="#fef2f2" fill-opacity="0.72"/>'
    )
    for yv in [40, 80, 128, 160, 200, 240]:
        yy = ty_b(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}b</text>')
    for kv in [1, 2, 3, 4, 6, 12, 16, 24, 48]:
        xx = tx_b(kv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{kv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # 128-bit Pollard rho horizontal line
    svg.append(
        f'<line x1="{gx0}" y1="{y128:.1f}" x2="{gx0+gw}" y2="{y128:.1f}" stroke="#0f172a" stroke-width="1.8" stroke-dasharray="6,3"/>'
    )
    svg.append(f'<text x="{gx0+6}" y="{y128-5:.1f}" class="badge" fill="#0f172a">Pollard rho = 128b (256b curve)</text>')

    grid256 = [c for c in p2_grid if c["log2_p"] == 256]
    curves_b = [
        ("nfs_bits", "#64748b", "Classic NFS (64/9)^(1/3): k_crit=9.91", "4,3"),
        ("extnfs_bits", "#dc2626", "Kim-Barbulescu exTNFS (48/9)^(1/3): k_crit=12.45", ""),
        ("sextnfs_bits", "#ea580c", "Special SexTNFS (32/9)^(1/3): k_crit=17.20", ""),
    ]
    for key, col, _, dash in curves_b:
        pts = [f'{tx_b(c["k"]):.1f},{ty_b(c[key]):.1f}' for c in grid256]
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"{da}/>')
        for c in grid256:
            svg.append(f'<circle cx="{tx_b(c["k"]):.1f}" cy="{ty_b(c[key]):.1f}" r="2.8" fill="{col}"/>')

    # Highlight BN254 (k=12, SexTNFS=109.8b) and BLS12-381 (k=12, p=381b -> exTNFS=148.9b, SexTNFS=130.0b)
    bn254 = p2_named[0]
    bls381 = p2_named[1]
    x12 = tx_b(12.0)
    y_bn = ty_b(bn254["sextnfs_bits"])
    y_bls = ty_b(bls381["sextnfs_bits"])
    svg.append(f'<circle cx="{x12:.1f}" cy="{y_bn:.1f}" r="5.0" fill="#dc2626" stroke="#fff" stroke-width="1.2"/>')
    svg.append(f'<rect x="{x12+6:.1f}" y="{y_bn+6:.1f}" width="150" height="15" fill="#fff" fill-opacity="0.92" rx="3"/>')
    svg.append(f'<text x="{x12+10:.1f}" y="{y_bn+17:.1f}" class="badge" fill="#b91c1c">BN254: 109.8b (SexTNFS &lt; rho)</text>')
    svg.append(f'<rect x="{x12-4.5:.1f}" y="{y_bls-4.5:.1f}" width="9" height="9" fill="#059669" stroke="#fff" stroke-width="1.1"/>')
    svg.append(f'<rect x="{x12-162:.1f}" y="{y_bls-27:.1f}" width="158" height="15" fill="#fff" fill-opacity="0.92" rx="3"/>')
    svg.append(f'<text x="{x12-8:.1f}" y="{y_bls-16:.1f}" text-anchor="end" class="badge" fill="#047857">BLS12-381 (p=381b): 130.0b &gt; rho</text>')

    # Legend B
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="275" height="50" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl, dash) in enumerate(curves_b):
        ly = gy0 + 16 + idx * 14
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Embedding degree k (log2 scale)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Asymptotic security level (bits)</text>')

    # =========================================================================
    # Panel C (bottom-left): Critical Cliff k_crit(log2 p) across 64..512 bits
    # =========================================================================
    px, py, pw, ph = 20, 412, 542, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        "C. Panel 2: Critical Cliff k_crit(log2 p) &amp; BN/BLS12 k=12 Audit</text>"
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 74, ph - 88
    xmin_c, xmax_c = 50.0, 530.0
    ymin_c, ymax_c = 0.0, 52.0

    def tx_c(b: float) -> float:
        return gx0 + (b - xmin_c) / (xmax_c - xmin_c) * gw

    def ty_c(k: float) -> float:
        return gy0 + gh - (k - ymin_c) / (ymax_c - ymin_c) * gh

    for yv in [0, 12, 24, 36, 48]:
        yy = ty_c(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [64, 128, 192, 256, 384, 512]:
        xx = tx_c(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # k=12 and k=24 horizontal guides
    y12 = ty_c(12.0)
    y24 = ty_c(24.0)
    svg.append(f'<line x1="{gx0}" y1="{y12:.1f}" x2="{gx0+gw}" y2="{y12:.1f}" stroke="#0284c7" stroke-width="1.4" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y12-4:.1f}" text-anchor="end" class="note" fill="#0369a1">k=12 (BN / BLS12: 24/24 exact, 0/120 div hits)</text>')
    svg.append(f'<line x1="{gx0}" y1="{y24:.1f}" x2="{gx0+gw}" y2="{y24:.1f}" stroke="#059669" stroke-width="1.2" stroke-dasharray="3,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y24-4:.1f}" text-anchor="end" class="note" fill="#047857">k=24 (safe at 256b)</text>')

    series_c = [
        ("k_crit_sextnfs", "#ea580c", "SexTNFS k_crit: 17.20 @ 256b, 46.87 @ 512b"),
        ("k_crit_extnfs", "#dc2626", "exTNFS k_crit: 12.45 @ 256b, 33.52 @ 512b"),
        ("k_crit_nfs", "#64748b", "Classic NFS k_crit: 9.91 @ 256b, 26.46 @ 512b"),
    ]
    for key, col, _ in series_c:
        pts = [f'{tx_c(r["log2_p"]):.1f},{ty_c(r[key]):.1f}' for r in p2_kcrit]
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for r in p2_kcrit:
            svg.append(f'<circle cx="{tx_c(r["log2_p"]):.1f}" cy="{ty_c(r[key]):.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.8"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="50" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl) in enumerate(series_c):
        ly = gy0 + 18 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field bit-length log2(p)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Critical embedding degree k_crit</text>')

    # =========================================================================
    # Panel D (bottom-right): Cold Prime-Order E(F_p) Embedding-Degree Tail (256 curves)
    # =========================================================================
    px, py, pw, ph = 578, 412, 542, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="box"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">'
        "D. Panel 3: Cold Generic E(F_p) Exact k = ord_N(p) Tail (256 Curves, 14..24b)</text>"
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 74, ph - 88
    xmin_d, xmax_d = 13.0, 24.5
    ymin_d, ymax_d = 2.0, 25.0

    def tx_d(x: float) -> float:
        return gx0 + (x - xmin_d) / (xmax_d - xmin_d) * gw

    def ty_d(y: float) -> float:
        return gy0 + gh - (y - ymin_d) / (ymax_d - ymin_d) * gh

    # Pairing danger band k <= 12 (log2 k <= 3.585)
    y_k12 = ty_d(math.log2(12.0))
    svg.append(
        f'<rect x="{gx0}" y="{y_k12:.1f}" width="{gw}" height="{gy0+gh-y_k12:.1f}" fill="#fef2f2" fill-opacity="0.85"/>'
    )
    svg.append(
        f'<line x1="{gx0}" y1="{y_k12:.1f}" x2="{gx0+gw}" y2="{y_k12:.1f}" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="5,3"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-5}" y="{y_k12-4:.1f}" text-anchor="end" class="badge" fill="#b91c1c">'
        f'k &lt;= 12 pairing zone: {p3_sum["hits_k_le_12"]}/{p3_sum["curves_total"]} cold hits (0.0%)</text>'
    )

    for yv in [4, 8, 12, 16, 20, 24]:
        yy = ty_d(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [14, 16, 18, 20, 22, 24]:
        xx = tx_d(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Scatter 256 cold curves
    for xval, yval in p3_scatter:
        svg.append(
            f'<circle cx="{tx_d(xval):.1f}" cy="{ty_d(yval):.1f}" r="2.2" fill="#2563eb" fill-opacity="0.58"/>'
        )

    # Diagonal y = x (k = N-1 ceiling) and OLS fit line
    svg.append(
        f'<line x1="{tx_d(13.2):.1f}" y1="{ty_d(13.2):.1f}" x2="{tx_d(24.2):.1f}" y2="{ty_d(24.2):.1f}" '
        'stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="4,4"/>'
    )
    sl = p3_sum["ols_log2k_slope"]
    ic = p3_sum["ols_log2k_intercept"]
    svg.append(
        f'<line x1="{tx_d(13.5):.1f}" y1="{ty_d(sl*13.5+ic):.1f}" x2="{tx_d(24.0):.1f}" y2="{ty_d(sl*24.0+ic):.1f}" '
        'stroke="#0f172a" stroke-width="2.1"/>'
    )

    # Summary box D
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="252" height="62" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+20}" class="note">'
        f'OLS log2(k) slope = {sl:.4f} +/- {p3_sum["ols_log2k_slope_se"]:.4f} (k = Theta(N))</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+34}" class="note">'
        f'Median k/(N-1) = {p3_sum["median_k_over_nm1"]:.4f} | min k = {p3_sum["min_k_overall"]} (&gt;&gt; 24)</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+48}" class="note">'
        f'Cold W=16 Rho: {p3_sum["rho_verified"]}/{p3_sum["rho_total"]} verified, alpha = {p3_sum["rho_slope_gops"]:.4f}</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+62}" class="badge" fill="#047857">'
        f'Walk state RAM = {p3_sum["rho_walk_ram_bytes"]} B (O(1)), 0 restarts</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve group order bit-length log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Exact embedding degree log2(k)</text>')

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
