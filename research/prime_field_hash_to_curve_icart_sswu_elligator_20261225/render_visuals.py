#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hash-to-curve-icart-sswu-elligator/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-hash-to-curve-icart-sswu-elligator"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    p1_ex = d["panel1_exhaustive"]
    p2_sum = d["panel2_summary"]
    p2_leak = d["panel2_leakage_cells"]
    p2_rel = d["panel2_relation_density"]
    p2_deg = d["panel2_degree_inflation"]
    p3_arms = d["panel3_rho_arms"]

    W, H = 1140, 780
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<defs><style>',
        'text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18202c; }',
        '.title { font-size: 16px; font-weight: 700; }',
        '.subtitle { font-size: 10.5px; fill: #4a5568; }',
        '.ptitle { font-size: 12.5px; font-weight: 700; fill: #1a202c; }',
        '.label { font-size: 10px; fill: #2d3748; }',
        '.small { font-size: 9px; fill: #4a5568; }',
        '.mono { font-size: 9.5px; font-weight: 700; }',
        '</style></defs>',
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 74B: RFC 9380 Hash-to-Curve (Icart, SSWU, Elligator 2) Prime-Field E(F_p) Obstruction Audit</text>',
        '<text x="24" y="45" class="subtitle">Zero-dep Rust (4.50s, 229,810/229,810 on-curve, 96,376/96,376 preimage round-trips, 320/320 rho solves) + 93-theorem Core Lean 4 (v4.34.1, 0 sorry) [pcc:unverified]</text>',
    ]

    # Panel boxes (2x2 layout)
    boxes = [
        (20, 62, 540, 332),
        (580, 62, 540, 332),
        (20, 412, 540, 344),
        (580, 412, 540, 344),
    ]
    for (bx, by, bw, bh) in boxes:
        out.append(
            f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )

    # =========================================================================
    # Panel 1 (Top-Left): Single-Map Coverage & TVD vs Two-Map Sum f(u1)+f(u2)
    # =========================================================================
    bx, by, bw, bh = boxes[0]
    out.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">Panel 1: Single-Map Non-Uniformity (&gt;242 sigma) vs Two-Map Sum Uniformity</text>'
    )
    out.append(
        f'<text x="{bx+14}" y="{by+37}" class="small">Exhaustive 10-12b exact convolution: single-map TVD (0.38-0.63) collapses 17x-63x to O(1/sqrt(p))</text>'
    )

    conv_rows = [r for r in p1_ex if r["has_conv"]]
    # Plot TVD (log scale from 0.005 to 1.0) grouped by map x bits
    px0, py0, pw, ph = bx + 60, by + 56, bw - 82, 195
    out.append(
        f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#ffffff" stroke="#e2e8f0"/>'
    )
    y_min_log, y_max_log = math.log10(0.004), math.log10(1.0)

    def y_tvd(v: float) -> float:
        lv = math.log10(max(v, 0.004))
        return py0 + ph * (1.0 - (lv - y_min_log) / (y_max_log - y_min_log))

    for tick in [0.005, 0.01, 0.03, 0.1, 0.3, 1.0]:
        yy = y_tvd(tick)
        out.append(
            f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-dasharray="3,3"/>'
        )
        out.append(
            f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="small">{tick:g}</text>'
        )
    out.append(
        f'<text x="{bx+16}" y="{py0+ph/2:.1f}" transform="rotate(-90 {bx+16} {py0+ph/2:.1f})" text-anchor="middle" class="label">Exact TVD (log10)</text>'
    )

    colors_single = {"icart": "#dc2626", "sswu": "#ea580c", "ell2": "#7c3aed"}
    colors_conv = {"icart": "#0284c7", "sswu": "#0d9488", "ell2": "#16a34a"}
    n_groups = len(conv_rows)
    step_x = pw / n_groups
    for idx, r in enumerate(conv_rows):
        cx = px0 + (idx + 0.5) * step_x
        bar_w = 15
        # Single-map TVD bar
        ys = y_tvd(r["single_tvd"])
        out.append(
            f'<rect x="{cx-bar_w-1:.1f}" y="{ys:.1f}" width="{bar_w}" height="{py0+ph-ys:.1f}" fill="{colors_single[r["map"]]}"/>'
        )
        # Two-map sum TVD bar
        yc = y_tvd(r["conv_tvd"])
        out.append(
            f'<rect x="{cx+1:.1f}" y="{yc:.1f}" width="{bar_w}" height="{py0+ph-yc:.1f}" fill="{colors_conv[r["map"]]}"/>'
        )
        out.append(
            f'<text x="{cx:.1f}" y="{py0+ph+13}" text-anchor="middle" class="small">{r["map"]}</text>'
        )
        out.append(
            f'<text x="{cx:.1f}" y="{py0+ph+24}" text-anchor="middle" class="small">{r["bits"]}b</text>'
        )
        out.append(
            f'<text x="{cx-bar_w/2-1:.1f}" y="{ys-3:.1f}" text-anchor="middle" class="small">{r["single_tvd"]:.2f}</text>'
        )
        out.append(
            f'<text x="{cx+bar_w/2+1:.1f}" y="{yc-3:.1f}" text-anchor="middle" class="small">{r["conv_tvd"]:.3f}</text>'
        )

    # Panel 1 legend & exact coverage strip
    ly = by + bh - 34
    out.append(
        f'<rect x="{px0}" y="{ly-9}" width="10" height="10" fill="#dc2626"/><text x="{px0+14}" y="{ly}" class="small">Single f(u): cov 62.0% Icart, 37.4% SSWU, 51.0% Ell2 (min Z=242.4 sigma)</text>'
    )
    out.append(
        f'<rect x="{px0}" y="{ly+7}" width="10" height="10" fill="#0284c7"/><text x="{px0+14}" y="{ly+16}" class="small">Two-Map f(u1)+f(u2): 100.0% coverage (9/9), TVD &lt;= 0.036, max |Z|=3.93</text>'
    )

    # =========================================================================
    # Panel 2A (Top-Right): Preimage Scalar-Leakage Audit (72 cells vs Planted)
    # =========================================================================
    bx, by, bw, bh = boxes[1]
    out.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">Panel 2A: Preimage Inversion Scalar-Leakage Audit (72 Cells vs Control)</text>'
    )
    out.append(
        f'<text x="{bx+14}" y="{by+37}" class="small">96,376/96,376 exact f(u)=Q round-trips (16 curves/map, 12-18b); zero signal vs planted +144.3 sigma</text>'
    )

    px0, py0, pw, ph = bx + 58, by + 56, bw - 78, 195
    out.append(
        f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#ffffff" stroke="#e2e8f0"/>'
    )
    # X-axis: AUC from 0.45 to 0.95; Y-axis: |Z| (log10(1 + |Z|) scale from 0 to 160)
    def x_auc(a: float) -> float:
        return px0 + pw * ((a - 0.45) / (0.95 - 0.45))

    def y_z(z: float) -> float:
        lv = math.log10(1.0 + abs(z))
        lmax = math.log10(1.0 + 180.0)
        return py0 + ph * (1.0 - lv / lmax)

    # Highlight null AUC band [0.49, 0.51]
    x49, x51 = x_auc(0.49), x_auc(0.51)
    out.append(
        f'<rect x="{x49:.1f}" y="{py0}" width="{x51-x49:.1f}" height="{ph}" fill="#dcfce7"/>'
    )
    out.append(
        f'<line x1="{x_auc(0.5):.1f}" y1="{py0}" x2="{x_auc(0.5):.1f}" y2="{py0+ph}" stroke="#15803d" stroke-dasharray="4,3"/>'
    )
    for tick in [0.5, 0.6, 0.7, 0.8, 0.9]:
        xx = x_auc(tick)
        out.append(f'<line x1="{xx:.1f}" y1="{py0}" x2="{xx:.1f}" y2="{py0+ph}" stroke="#e2e8f0"/>')
        out.append(f'<text x="{xx:.1f}" y="{py0+ph+13}" text-anchor="middle" class="small">{tick:.1f}</text>')
    for zt in [0, 2, 5, 20, 50, 150]:
        yy = y_z(zt)
        out.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-dasharray="2,2"/>')
        out.append(f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="small">{zt}s</text>')
    out.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+27}" text-anchor="middle" class="label">Per-Curve Mean ROC-AUC</text>')
    out.append(
        f'<text x="{bx+16}" y="{py0+ph/2:.1f}" transform="rotate(-90 {bx+16} {py0+ph/2:.1f})" text-anchor="middle" class="label">Stouffer |Z| (log1p)</text>'
    )

    map_col = {"icart": "#dc2626", "sswu": "#2563eb", "ell2": "#7c3aed"}
    for c in p2_leak:
        cx = x_auc(c["auc"])
        cy = y_z(c["z_score"])
        out.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="{map_col[c["map"]]}"/>'
        )
    # Planted positive control
    pxc = x_auc(p2_sum["planted_control_auc"])
    pyc = y_z(p2_sum["planted_control_z"])
    out.append(
        f'<circle cx="{pxc:.1f}" cy="{pyc:.1f}" r="6.5" fill="#f59e0b" stroke="#78350f" stroke-width="1.5"/>'
    )
    out.append(
        f'<text x="{pxc-10:.1f}" y="{pyc+4:.1f}" text-anchor="end" class="label" font-weight="700">Planted LSB ctrl (AUC=0.903, +144.3 sigma)</text>'
    )
    out.append(
        f'<text x="{x_auc(0.54):.1f}" y="{y_z(1.2):.1f}" class="small" fill="#166534">All 72 cold cells: AUC in [0.490, 0.514]</text>'
    )
    out.append(
        f'<text x="{x_auc(0.54):.1f}" y="{y_z(1.2)+13:.1f}" class="small" fill="#166534">mean |Z|=0.922, max |Z|=2.99 (Bonf p=0.20)</text>'
    )

    ly = by + bh - 26
    out.append(
        f'<circle cx="{px0+6}" cy="{ly}" r="3.5" fill="#dc2626"/><text x="{px0+14}" y="{ly+3}" class="small">Icart (24)</text>'
        f'<circle cx="{px0+82}" cy="{ly}" r="3.5" fill="#2563eb"/><text x="{px0+90}" y="{ly+3}" class="small">SSWU (24)</text>'
        f'<circle cx="{px0+164}" cy="{ly}" r="3.5" fill="#7c3aed"/><text x="{px0+172}" y="{ly+3}" class="small">Elligator 2 (24)</text>'
        f'<circle cx="{px0+266}" cy="{ly}" r="4.5" fill="#f59e0b" stroke="#78350f"/><text x="{px0+276}" y="{ly+3}" class="small">Planted control</text>'
    )

    # =========================================================================
    # Panel 2B/2C (Bottom-Left): S_3 o f Degree Inflation & B_u Relation Parity
    # =========================================================================
    bx, by, bw, bh = boxes[2]
    out.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">Panel 2B/2C: Pullback S_3 o f Degree Inflation &amp; B_u Relation Parity</text>'
    )
    out.append(
        f'<text x="{bx+14}" y="{by+37}" class="small">Left: cleared total degree (all 32/32 witness zeros); Right: B_u / B_x m=2 yield (8,000 targets/map)</text>'
    )

    # Sub-chart A: Degree inflation horizontal bars
    ax0, ay0, aw, ah = bx + 132, by + 56, 200, 210
    out.append(f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="#ffffff" stroke="#e2e8f0"/>')
    deg_items = [
        ("Std S_3(x1,x2)", 4, "#64748b"),
        ("Ell2 (b1b1/b2b2)", 8, "#7c3aed"),
        ("SSWU (all 3 br)", 16, "#2563eb"),
        ("Icart 1-var Res", 22, "#ea580c"),
        ("Icart 2-var Res", 96, "#dc2626"),
    ]
    row_h = ah / len(deg_items)
    for i, (lbl, td, col) in enumerate(deg_items):
        ry = ay0 + i * row_h + 10
        bar_len = aw * (td / 105.0)
        out.append(f'<text x="{ax0-6}" y="{ry+14:.1f}" text-anchor="end" class="small">{esc(lbl)}</text>')
        out.append(f'<rect x="{ax0+1}" y="{ry:.1f}" width="{bar_len:.1f}" height="20" fill="{col}" rx="2"/>')
        out.append(f'<text x="{ax0+bar_len+6:.1f}" y="{ry+14:.1f}" class="mono">{td} ({td/4:.1f}x)</text>')
    out.append(f'<text x="{ax0+aw/2:.1f}" y="{ay0+ah+16}" text-anchor="middle" class="label">Total Degree (vs 4)</text>')

    # Sub-chart B: B_u / B_x relation ratio
    rx0, ry0, rw, rh = bx + 365, by + 56, 155, 210
    out.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#ffffff" stroke="#e2e8f0"/>')

    def y_rat(v: float) -> float:
        return ry0 + rh * (1.0 - (v - 0.85) / (1.15 - 0.85))

    y1 = y_rat(1.0)
    out.append(f'<line x1="{rx0}" y1="{y1:.1f}" x2="{rx0+rw}" y2="{y1:.1f}" stroke="#15803d" stroke-width="1.3" stroke-dasharray="4,3"/>')
    for vt in [0.90, 0.95, 1.00, 1.05, 1.10]:
        yy = y_rat(vt)
        out.append(f'<text x="{rx0-4}" y="{yy+3:.1f}" text-anchor="end" class="small">{vt:.2f}</text>')
    for i, r in enumerate(p2_rel):
        cx = rx0 + (i + 0.5) * (rw / 3.0)
        val = r["ratio_bu_over_bx"]
        se = val * math.sqrt(1.0 / r["hits_bu"] + 1.0 / r["hits_bx"])
        yy = y_rat(val)
        y_hi = y_rat(val + 1.96 * se)
        y_lo = y_rat(val - 1.96 * se)
        col = map_col[r["map"]]
        out.append(f'<line x1="{cx:.1f}" y1="{y_hi:.1f}" x2="{cx:.1f}" y2="{y_lo:.1f}" stroke="{col}" stroke-width="2"/>')
        out.append(f'<circle cx="{cx:.1f}" cy="{yy:.1f}" r="4.5" fill="{col}"/>')
        out.append(f'<text x="{cx:.1f}" y="{ry0+rh+13}" text-anchor="middle" class="small">{r["map"]}</text>')
        out.append(f'<text x="{cx:.1f}" y="{y_hi-5:.1f}" text-anchor="middle" class="small">{val:.3f}x</text>')
    out.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+26}" text-anchor="middle" class="label">B_u / B_x Yield</text>')
    out.append(
        f'<text x="{bx+14}" y="{by+bh-14}" class="small">All 24,117/24,117 B_u/B_x hits verified S_3=0; pooled ratio 1.017x (Z=+1.31); Im(f) closure max|Z|=1.01</text>'
    )

    # =========================================================================
    # Panel 3 (Bottom-Right): Live 12..20b W=16 Pollard Rho (320/320 Verified)
    # =========================================================================
    bx, by, bw, bh = boxes[3]
    out.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">Panel 3: Live Cold W=16 Pollard Rho (12-20b, 320/320 Verified)</text>'
    )
    out.append(
        f'<text x="{bx+14}" y="{by+37}" class="small">Im(f)-filtered walks strictly slower in EC ops (1.23-1.97x) &amp; fmul (2.8-42.7x); all locked at Omega(sqrt(N))</text>'
    )

    px0, py0, pw, ph = bx + 58, by + 56, bw - 78, 200
    out.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#ffffff" stroke="#e2e8f0"/>')
    xmin, xmax = 10.5, 20.2
    ymin, ymax = 6.0, 13.0

    def x_b(v: float) -> float:
        return px0 + pw * ((v - xmin) / (xmax - xmin))

    def y_l2(v: float) -> float:
        return py0 + ph * (1.0 - (v - ymin) / (ymax - ymin))

    for xt in [12, 14, 16, 18, 20]:
        xx = x_b(xt)
        out.append(f'<line x1="{xx:.1f}" y1="{py0}" x2="{xx:.1f}" y2="{py0+ph}" stroke="#e2e8f0"/>')
        out.append(f'<text x="{xx:.1f}" y="{py0+ph+13}" text-anchor="middle" class="small">{xt}</text>')
    for yt in [6, 8, 10, 12]:
        yy = y_l2(yt)
        out.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-dasharray="2,2"/>')
        out.append(f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="small">2^{yt}</text>')
    out.append(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+27}" text-anchor="middle" class="label">log2(Group Order N)</text>')
    out.append(
        f'<text x="{bx+16}" y="{py0+ph/2:.1f}" transform="rotate(-90 {bx+16} {py0+ph/2:.1f})" text-anchor="middle" class="label">Mean EC Ops (log2)</text>'
    )

    # Reference slope 0.5 line: log2(2.0 * sqrt(N)) = 1 + 0.5 * log2(N)
    out.append(
        f'<line x1="{x_b(11.0):.1f}" y1="{y_l2(1.0 + 0.5*11.0):.1f}" x2="{x_b(20.0):.1f}" y2="{y_l2(1.0 + 0.5*20.0):.1f}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="5,4"/>'
    )

    arm_styles = {
        "std_rho_w16": ("#0f172a", "Std SW W=16 (1.00x)"),
        "icart_filtered_rho_w16": ("#dc2626", "Icart filt (1.52x EC, 42.7x fm)"),
        "sswu_filtered_rho_w16": ("#2563eb", "SSWU filt (1.97x EC, 8.2x fm)"),
        "ell2_std_rho_w16": ("#16a34a", "Std Ell2 W=16 (1.00x)"),
        "ell2_filtered_rho_w16": ("#7c3aed", "Ell2 filt (1.23x EC, 2.8x fm)"),
    }
    for a in p3_arms:
        col, _ = arm_styles[a["arm"]]
        pts = []
        for b in a["by_bit"]:
            cx = x_b(b["mean_log2_n"])
            cy = y_l2(math.log2(b["mean_ec_ops"]))
            pts.append(f"{cx:.1f},{cy:.1f}")
            out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="{col}"/>')
        dash = ' stroke-dasharray="4,2"' if "std" in a["arm"] else ""
        out.append(
            f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2"{dash}/>'
        )

    # Legend inside bottom-right panel
    ly1, ly2 = by + bh - 36, by + bh - 20
    entries = list(arm_styles.values())
    for i, (col, lbl) in enumerate(entries[:3]):
        lx = px0 + i * 155
        out.append(f'<line x1="{lx}" y1="{ly1}" x2="{lx+14}" y2="{ly1}" stroke="{col}" stroke-width="2.2"/>')
        out.append(f'<text x="{lx+18}" y="{ly1+3}" class="small">{esc(lbl)}</text>')
    for i, (col, lbl) in enumerate(entries[3:]):
        lx = px0 + i * 195
        out.append(f'<line x1="{lx}" y1="{ly2}" x2="{lx+14}" y2="{ly2}" stroke="{col}" stroke-width="2.2"/>')
        out.append(f'<text x="{lx+18}" y="{ly2+3}" class="small">{esc(lbl)}</text>')

    out.append("</svg>")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(out) + "\n")
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    svg_sz = svg_path.stat().st_size
    pdf_sz = pdf_path.stat().st_size
    print(f"Generated REPORT.svg ({svg_sz} bytes) and REPORT.pdf ({pdf_sz} bytes)")
    assert svg_sz < 65536, f"REPORT.svg too large: {svg_sz}"
    assert pdf_sz < 65536, f"REPORT.pdf too large: {pdf_sz}"


if __name__ == "__main__":
    main()
