#!/usr/bin/env python3
"""Render publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 58C."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-weakclass-instrument-calibration"
        / "results.json"
    )
    d = json.loads(res_path.read_text())
    i1 = d["i1_qtt_summary"]
    i2 = d["i2_charsum_summary"]
    i4 = d["i4_sumset_summary"]

    w, h = 1280, 820
    svg: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        "<style>",
        "  text { font-family: DejaVu Sans, Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 16px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #475569; }",
        "  .ptitle { font-size: 13px; font-weight: 700; fill: #1e293b; }",
        "  .lbl { font-size: 10.5px; fill: #334155; }",
        "  .tick { font-size: 9.5px; fill: #475569; }",
        "  .note { font-size: 9.5px; fill: #334155; }",
        "  .cell { font-size: 9.5px; font-weight: 700; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #334155; stroke-width: 1.2; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 58C: High-Power Prime-Order Weak-Class Instrument Calibration &amp; Detect-or-Blind Table [pcc:unverified]</text>',
        '<text x="24" y="45" class="sub">240 strictly prime-order 12..16b curves (48/class: A Anomalous, B MNT k in {3,4,6}, C j=0 CM, D Generic, D_AA Null) | 6 instruments | 65 Lean 4 theorems (0 sorry)</text>',
    ]

    panels = [
        (20, 60, 610, 360),
        (650, 60, 610, 360),
        (20, 440, 610, 360),
        (650, 440, 610, 360),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: I1 Non-Saturated QTT / MPS Middle-Bond SVD (L=12, chi_max=64)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. I1 Non-Saturated QTT SVD Effective Rank (L=12, chi_max=64)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 98
    for yv in [0, 16, 32, 48, 64]:
        yy = gy0 + gh - (yv / 68.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Saturation ceiling line at 64
    y64 = gy0 + gh - (64.0 / 68.0) * gh
    svg.append(f'<line x1="{gx0}" y1="{y64:.1f}" x2="{gx0+gw}" y2="{y64:.1f}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y64-4:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Bond saturation cap chi_max = 64 (strictly non-saturated)</text>')

    bars_a = [
        ("Per4", i1["l12_controls"]["per4_r_eff"], 0.0, "#10b981"),
        ("Rank4", i1["l12_controls"]["rank4_r_eff"], 0.0, "#059669"),
        ("Null", i1["l12_controls"]["null_r_eff_mean"], i1["l12_controls"]["null_r_eff_std"], "#64748b"),
        ("Cls A", i1["l12_a_vs_d"]["mean_a"], i1["l12_a_vs_d"]["std_a"], "#2563eb"),
        ("Cls B", i1["l12_b_vs_d"]["mean_a"], i1["l12_b_vs_d"]["std_a"], "#7c3aed"),
        ("Cls C", i1["l12_c_vs_d"]["mean_a"], i1["l12_c_vs_d"]["std_a"], "#d97706"),
        ("Cls D", i1["l12_a_vs_d"]["mean_b"], i1["l12_a_vs_d"]["std_b"], "#0f766e"),
        ("D_AA", i1["l12_aa_vs_d"]["mean_a"], i1["l12_aa_vs_d"]["std_a"], "#94a3b8"),
    ]
    step = gw / len(bars_a)
    bw = step * 0.56
    for idx, (lbl, val, sd, col) in enumerate(bars_a):
        cx = gx0 + (idx + 0.5) * step
        bh = (val / 68.0) * gh
        by = gy0 + gh - bh
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        if sd > 0:
            dy = (sd / 68.0) * gh
            svg.append(f'<line x1="{cx:.1f}" y1="{by-dy:.1f}" x2="{cx:.1f}" y2="{by+dy:.1f}" stroke="#0f172a" stroke-width="1.3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{by-5:.1f}" text-anchor="middle" class="tick">{val:.1f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Controls (Per4, Rank4) vs 40/class Zero-Wrap 13..16b Curves (160.7 sigma sep, natural p &gt;= 0.44)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Effective Rank r_eff = exp(S_vN)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: I2 Character-Sum Maximum & zeta_3 Spectral Degeneracy (48/class)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. I2 Character-Sum Max |C_E(a)|/sqrt(p) &amp; zeta_3 Correlation (48/class)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 98
    y_min, y_max = 1.4, 2.3
    for yv in [1.4, 1.6, 1.8, 2.0, 2.2]:
        yy = gy0 + gh - (yv - y_min) / (y_max - y_min) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_b = [
        ("Cls A", i2["a_vs_d"]["mean_a"], i2["a_vs_d"]["std_a"], "#2563eb"),
        ("Cls B", i2["b_vs_d"]["mean_a"], i2["b_vs_d"]["std_a"], "#7c3aed"),
        ("C (B_int)", i2["c_int_vs_d"]["mean_a"], i2["c_int_vs_d"]["std_a"], "#f59e0b"),
        ("C (B_zeta)", i2["c_zeta_vs_d"]["mean_a"], i2["c_zeta_vs_d"]["std_a"], "#dc2626"),
        ("C (B_rand)", i2["c_zeta_vs_c_rand"]["mean_b"], i2["c_zeta_vs_c_rand"]["std_b"], "#64748b"),
        ("Cls D", i2["a_vs_d"]["mean_b"], i2["a_vs_d"]["std_b"], "#0f766e"),
        ("D_AA", i2["aa_vs_d"]["mean_a"], i2["aa_vs_d"]["std_a"], "#94a3b8"),
    ]
    step_b = gw / len(pts_b)
    for idx, (lbl, m, sd, col) in enumerate(pts_b):
        cx = gx0 + (idx + 0.5) * step_b
        cy = gy0 + gh - (m - y_min) / (y_max - y_min) * gh
        dy = (sd / (y_max - y_min)) * gh
        svg.append(f'<line x1="{cx:.1f}" y1="{cy-dy:.1f}" x2="{cx:.1f}" y2="{cy+dy:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<line x1="{cx-6:.1f}" y1="{cy-dy:.1f}" x2="{cx+6:.1f}" y2="{cy-dy:.1f}" stroke="{col}" stroke-width="1.6"/>')
        svg.append(f'<line x1="{cx-6:.1f}" y1="{cy+dy:.1f}" x2="{cx+6:.1f}" y2="{cy+dy:.1f}" stroke="{col}" stroke-width="1.6"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.0" fill="{col}" stroke="#fff" stroke-width="1.2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{cy-dy-5:.1f}" text-anchor="middle" class="tick">{m:.3f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')

    # Callout box for exact corr_3 symmetry signal
    svg.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="375" height="44" fill="#fef2f2" stroke="#fca5a5" rx="4"/>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+22}" class="note" style="fill:#991b1b;font-weight:700">Class C B_zeta exact 3-fold degeneracy: corr_3 = 1.000000 (48/48)</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+38}" class="note" style="fill:#7f1d1d">vs B_int 0.0009 (t=+718, p=1.31e-96); max|C_E| vs B_rand p=0.0078</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve Class &amp; Factor Base (mean +/- 1 SD, Bluestein max err 1.13e-9)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">max_{{a != 0}} |C_E(a)| / sqrt(p)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: I4 m=2 Sumset / Self-Decomposition Yield Ratio (48/class)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. I4 m=2 Sumset Self-Decomposition Yield Y_self / Y_rand (48/class)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 98
    y_min_c, y_max_c = 0.6, 1.75
    for yv in [0.6, 0.8, 1.0, 1.2, 1.4, 1.6]:
        yy = gy0 + gh - (yv - y_min_c) / (y_max_c - y_min_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')
    y1 = gy0 + gh - (1.0 - y_min_c) / (y_max_c - y_min_c) * gh
    svg.append(f'<line x1="{gx0}" y1="{y1:.1f}" x2="{gx0+gw}" y2="{y1:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="5,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars_c = [
        ("Cls A", i4["ys_a_vs_d"]["mean_a"], i4["ys_a_vs_d"]["std_a"], "#2563eb"),
        ("Cls B", i4["ys_b_vs_d"]["mean_a"], i4["ys_b_vs_d"]["std_a"], "#7c3aed"),
        ("C (B_x)", i4["ys_c_int_vs_d"]["mean_a"], i4["ys_c_int_vs_d"]["std_a"], "#f59e0b"),
        ("C B_zeta", i4["ys_c_zeta_vs_d"]["mean_a"], i4["ys_c_zeta_vs_d"]["std_a"], "#dc2626"),
        ("C NT", i4["ys_c_zeta_nontrivial_vs_d"]["mean_a"], i4["ys_c_zeta_nontrivial_vs_d"]["std_a"], "#059669"),
        ("Cls D", i4["ys_a_vs_d"]["mean_b"], i4["ys_a_vs_d"]["std_b"], "#0f766e"),
        ("D_AA", i4["ys_aa_vs_d"]["mean_a"], i4["ys_aa_vs_d"]["std_a"], "#94a3b8"),
    ]
    step_c = gw / len(bars_c)
    bw_c = step_c * 0.56
    for idx, (lbl, m, sd, col) in enumerate(bars_c):
        cx = gx0 + (idx + 0.5) * step_c
        by = gy0 + gh - (m - y_min_c) / (y_max_c - y_min_c) * gh
        bh = (gy0 + gh) - by
        dy = (sd / (y_max_c - y_min_c)) * gh
        svg.append(f'<rect x="{cx-bw_c/2:.1f}" y="{by:.1f}" width="{bw_c:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<line x1="{cx:.1f}" y1="{by-dy:.1f}" x2="{cx:.1f}" y2="{by+dy:.1f}" stroke="#0f172a" stroke-width="1.3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{by-dy-4:.1f}" text-anchor="middle" class="tick">{m:.3f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="36" fill="#ecfdf5" stroke="#6ee7b7" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+20}" class="note" style="fill:#065f46;font-weight:700">B_zeta raw: 1.417x (t=+11.65, p=6.79e-18, AUC=0.948)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+34}" class="note" style="fill:#047857">Minus 4|B| trivial P+phi(P)+phi^2(P)=O -&gt; NT = 0.912x (16b: 0.976x)</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor Base &amp; Class (|B| ~ sqrt(p), exact integer m=2 convolution)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Yield Ratio Y_self(B) / Y_self(B_rand)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Complete 6-Instrument x 4-Class Detect-or-Blind Matrix
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Definitive 6-Instrument Detect-or-Blind Matrix (192 + 48 A/A Curves)</text>'
    )

    cols = ["Cls A\nAnom", "Cls B\nMNT k", "Cls C\nj=0 B_x", "Cls C\nj=0 B_z", "D_AA\nNull"]
    rows_m = [
        ("I1 QTT L12", [
            ("BLIND", "p=0.44", False, False),
            ("BLIND", "p=0.84", False, False),
            ("BLIND", "p=0.52", False, False),
            ("N/A", "x&lt;p/2", False, True),
            ("CLEAN", "p=0.48", False, True),
        ]),
        ("I2 CharSum", [
            ("BLIND", "p=0.58", False, False),
            ("BLIND", "p=0.31", False, False),
            ("BLIND", "p=0.09", False, False),
            ("DETECT", "p=1e-96", True, False),
            ("CLEAN", "p=0.65", False, True),
        ]),
        ("I3 PolyRk", [
            ("BLIND", "48/48", False, False),
            ("BLIND", "48/48", False, False),
            ("BLIND", "47/48*", False, False),
            ("CTRL", "lam:6/21", True, False),
            ("CLEAN", "48/48", False, True),
        ]),
        ("I4 m=2 Sum", [
            ("BLIND", "p=0.39", False, False),
            ("BLIND", "p=0.47", False, False),
            ("BLIND", "p=0.34", False, False),
            ("DETECT", "p=7e-18", True, False),
            ("CLEAN", "p=0.08", False, True),
        ]),
        ("I5 Smart", [
            ("DETECT", "48/48", True, False),
            ("0 FP", "0/48", False, True),
            ("0 FP", "0/48", False, True),
            ("0 FP", "0/48", False, True),
            ("0 FP", "0/48", False, True),
        ]),
        ("I6 MOV", [
            ("0 FP", "0/48", False, True),
            ("DETECT", "48/48", True, False),
            ("0 FP", "0/48", False, True),
            ("0 FP", "0/48", False, True),
            ("0 FP", "0/48", False, True),
        ]),
    ]

    tx0, ty0 = px + 102, py + 62
    cw, ch = 96, 40
    for j, cname in enumerate(cols):
        cx = tx0 + j * cw + cw / 2
        lines = cname.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{ty0-20}" text-anchor="middle" class="cell">{lines[0]}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{ty0-7}" text-anchor="middle" class="tick">{lines[1]}</text>')

    for i, (rname, cells) in enumerate(rows_m):
        ry = ty0 + i * ch
        svg.append(f'<text x="{tx0-8}" y="{ry+23}" text-anchor="end" class="cell">{rname}</text>')
        for j, (tag, sub, is_det, is_clean) in enumerate(cells):
            rx = tx0 + j * cw
            if is_det:
                bg, fg, bd = "#dcfce7", "#166534", "#86efac"
            elif is_clean:
                bg, fg, bd = "#eff6ff", "#1e40af", "#bfdbfe"
            else:
                bg, fg, bd = "#f1f5f9", "#475569", "#cbd5e1"
            svg.append(f'<rect x="{rx+2}" y="{ry+2}" width="{cw-4}" height="{ch-4}" rx="4" fill="{bg}" stroke="{bd}" stroke-width="1"/>')
            svg.append(f'<text x="{rx+cw/2:.1f}" y="{ry+17}" text-anchor="middle" class="cell" style="fill:{fg}">{tag}</text>')
            svg.append(f'<text x="{rx+cw/2:.1f}" y="{ry+30}" text-anchor="middle" class="tick" style="fill:{fg}">{sub}</text>')

    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="note">*1/48 Class C curve hit norm-3 CM endomorphism scalar (rank 18); 100% of I3 controls &amp; I5/I6 solves verified.</text>'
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
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
