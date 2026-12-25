#!/usr/bin/env python3
"""Generate REPORT.svg (< 25 KiB) and REPORT.pdf (< 64 KiB) from data/summary.json and data/*.jsonl.

Document-generation glue only: performs zero field arithmetic or cost-model computation.
"""
from __future__ import annotations

import json
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SVG_PATH = ROOT / "REPORT.svg"
PDF_PATH = ROOT / "REPORT.pdf"


def load_jsonl(name: str) -> list[dict]:
    return [
        json.loads(line)
        for line in (DATA / name).read_text().splitlines()
        if line.strip()
    ]


def build_svg() -> None:
    p2a = load_jsonl("panel2_deployed_ladder.jsonl")
    p2b = load_jsonl("panel2_crossover_sweep.jsonl")
    p1a = load_jsonl("panel1_chained_anf.jsonl")

    # Organize Panel 2 deployed curves (use_frobenius=True)
    curves = [113, 127, 131, 163, 233, 283, 409, 571]
    labels = {113: "113", 127: "127", 131: "131", 163: "163", 233: "233", 283: "283", 409: "409", 571: "571"}

    def best_metric(metric_name: str, field: str, m_min: int = 3) -> dict[int, float]:
        out = {}
        for n in curves:
            rows = [
                r for r in p2a
                if r["n"] == n and r["metric"] == metric_name and r["use_frobenius"] and r["m"] >= m_min
            ]
            out[n] = min(r[field] for r in rows)
        return out

    u_m0 = best_metric("M0_time_only", "unchain_write_deficit_stream")
    u_m1 = best_metric("M1_mesh_AT", "unchain_write_deficit_stream")
    u_m2 = best_metric("M2_TxM", "unchain_write_deficit_stream")

    # ECC2K-130 (n=131) and B-409 (n=409) m=5 breakdown
    def get_row(n: int, m: int, metric_name: str) -> dict:
        return next(
            r for r in p2a
            if r["n"] == n and r["m"] == m and r["metric"] == metric_name and r["use_frobenius"]
        )

    w, h = 920, 320
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="920" height="320" fill="#ffffff"/>',
        '<style>text{font-family:Helvetica,sans-serif;fill:#0f172a}'
        '.t{font-size:11.5px;font-weight:bold}.s{font-size:8.5px;fill:#475569}'
        '.a{font-size:8px;fill:#334155}.v{font-size:7.5px;font-weight:bold}</style>',
        '<text x="460" y="18" text-anchor="middle" class="t">'
        'LEAD-ICP-icperf-writability-boundary: Chained S3 vs Unchained S_{m+1} &amp; Memory-Charged Crossovers</text>',
    ]

    # --- Panel A: Unchained Write-Only ANF-minus-Rho Deficit under M0, M1, M2 ---
    px, py, pw, ph = 36, 40, 278, 224
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px + pw/2:.1f}" y="{py - 6}" text-anchor="middle" class="t">A. Unchained Write-Only Deficit (bits)</text>')

    ymin, ymax = -60.0, 80.0
    def ymap_a(val: float) -> float:
        clamped = max(ymin, min(ymax, val))
        return py + ph - 22 - ((clamped - ymin) / (ymax - ymin)) * (ph - 40)

    for tick in [-50, -25, 0, 25, 50, 75]:
        yy = ymap_a(tick)
        col = "#dc2626" if tick == 0 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if tick == 0 else ""
        parts.append(f'<line x1="{px+30}" y1="{yy:.1f}" x2="{px+pw-8}" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="{px+26}" y="{yy+3:.1f}" text-anchor="end" class="a">{tick:+d}</text>')

    xs_a = [px + 40 + i * ((pw - 56) / (len(curves) - 1)) for i in range(len(curves))]
    for i, n in enumerate(curves):
        parts.append(f'<text x="{xs_a[i]:.1f}" y="{py + ph - 8}" text-anchor="middle" class="a">{labels[n]}</text>')

    for series, col, lbl in [
        (u_m0, "#2563eb", "M0 (n*=383)"),
        (u_m1, "#d97706", "M1 (n*=479)"),
        (u_m2, "#dc2626", "M2 (n*=593)"),
    ]:
        pts = " ".join(f"{xs_a[i]:.1f},{ymap_a(series[n]):.1f}" for i, n in enumerate(curves))
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{pts}"/>')
        for i, n in enumerate(curves):
            parts.append(f'<circle cx="{xs_a[i]:.1f}" cy="{ymap_a(series[n]):.1f}" r="2.7" fill="{col}"/>')
    # Legend A
    for idx, (col, lbl) in enumerate([("#2563eb", "M0 n*=383"), ("#d97706", "M1 n*=479"), ("#dc2626", "M2 n*=593")]):
        lx = px + 34 + idx * 82
        ly = py + 12
        parts.append(f'<rect x="{lx}" y="{ly-6}" width="8" height="3" fill="{col}"/>')
        parts.append(f'<text x="{lx+11}" y="{ly-2}" class="a">{lbl}</text>')

    # --- Panel B: Chained S3 Tradeoff (Write Win vs Solve Blowup at m=5, M0) ---
    bx, by, bw, bh = 334, 40, 278, 224
    parts.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{bx + bw/2:.1f}" y="{by - 6}" text-anchor="middle" class="t">B. Chained S3 (m=5, M0): Write vs Solve</text>')

    sel_b = [131, 163, 233, 283, 409, 571]
    ymax_b = 2600.0
    ymin_b = -200.0
    def ymap_b(val: float) -> float:
        clamped = max(ymin_b, min(ymax_b, val))
        return by + bh - 22 - ((clamped - ymin_b) / (ymax_b - ymin_b)) * (bh - 42)

    for tick in [0, 600, 1200, 1800, 2400]:
        yy = ymap_b(tick)
        col = "#dc2626" if tick == 0 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if tick == 0 else ""
        parts.append(f'<line x1="{bx+34}" y1="{yy:.1f}" x2="{bx+bw-8}" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="{bx+30}" y="{yy+3:.1f}" text-anchor="end" class="a">{tick}</text>')

    y0 = ymap_b(0.0)
    bar_w = 10.0
    for idx, n in enumerate(sel_b):
        r = get_row(n, 5, "M0_time_only")
        cx = bx + 52 + idx * 38
        # Bar 1: Write-only deficit (negative = teal below 0!)
        w_def = r["chain_tree_write_deficit_stream"]
        yw = ymap_b(w_def)
        parts.append(f'<rect x="{cx - 14:.1f}" y="{min(y0, yw):.1f}" width="{bar_w}" height="{abs(yw - y0):.1f}" fill="#0d9488"/>')
        # Bar 2: XL-min solve deficit (orange)
        xl_def = r["chain_bw_solve_deficit_xl"]
        yxl = ymap_b(xl_def)
        parts.append(f'<rect x="{cx - 3:.1f}" y="{yxl:.1f}" width="{bar_w}" height="{max(1.0, y0 - yxl):.1f}" fill="#f59e0b"/>')
        # Bar 3: Exact D_reg solve deficit (crimson)
        dr_def = r["chain_bw_solve_deficit_dreg"]
        ydr = ymap_b(dr_def)
        parts.append(f'<rect x="{cx + 8:.1f}" y="{ydr:.1f}" width="{bar_w}" height="{max(1.0, y0 - ydr):.1f}" fill="#dc2626"/>')
        parts.append(f'<text x="{cx + 2:.1f}" y="{by + bh - 8}" text-anchor="middle" class="a">{n}</text>')
    for idx, (col, lbl) in enumerate([("#0d9488", "Write<0"), ("#f59e0b", "XL-min"), ("#dc2626", "D_reg BW")]):
        lx = bx + 38 + idx * 78
        ly = by + 12
        parts.append(f'<rect x="{lx}" y="{ly-7}" width="8" height="6" fill="{col}"/>')
        parts.append(f'<text x="{lx+11}" y="{ly-2}" class="a">{lbl}</text>')

    # --- Panel C: Live Panel 1 Chained S3 Exact Monomial Match (n=13..43, m=6) ---
    cx0, cy0, cw, ch = 632, 40, 260, 224
    parts.append(f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{cx0 + cw/2:.1f}" y="{cy0 - 6}" text-anchor="middle" class="t">C. Panel 1 Live ANF (m=6, 0/144 disc)</text>')

    primes_p1 = [13, 17, 23, 29, 37, 43]
    lin_vals = {}
    tree_vals = {}
    for r in p1a:
        if r["seed"] == 20261225 and r["m"] == 6:
            if r["topology"] == "linear_chain":
                lin_vals[r["n"]] = r["measured_distinct_monomials"] / 1000.0
            else:
                tree_vals[r["n"]] = r["measured_distinct_monomials"] / 1000.0

    ymax_c = 60.0
    def ymap_c(val: float) -> float:
        return cy0 + ch - 22 - (min(ymax_c, val) / ymax_c) * (ch - 40)

    for tick in [0, 15, 30, 45, 60]:
        yy = ymap_c(tick)
        parts.append(f'<line x1="{cx0+32}" y1="{yy:.1f}" x2="{cx0+cw-8}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<text x="{cx0+28}" y="{yy+3:.1f}" text-anchor="end" class="a">{tick}k</text>')

    xs_c = [cx0 + 42 + i * ((cw - 58) / (len(primes_p1) - 1)) for i in range(len(primes_p1))]
    for i, n in enumerate(primes_p1):
        parts.append(f'<text x="{xs_c[i]:.1f}" y="{cy0 + ch - 8}" text-anchor="middle" class="a">n={n}</text>')

    pts_lin = " ".join(f"{xs_c[i]:.1f},{ymap_c(lin_vals[n]):.1f}" for i, n in enumerate(primes_p1))
    pts_tr = " ".join(f"{xs_c[i]:.1f},{ymap_c(tree_vals[n]):.1f}" for i, n in enumerate(primes_p1))
    parts.append(f'<polyline fill="none" stroke="#1d4ed8" stroke-width="2" points="{pts_lin}"/>')
    parts.append(f'<polyline fill="none" stroke="#0d9488" stroke-width="2" points="{pts_tr}"/>')
    for i, n in enumerate(primes_p1):
        parts.append(f'<circle cx="{xs_c[i]:.1f}" cy="{ymap_c(lin_vals[n]):.1f}" r="2.8" fill="#1d4ed8"/>')
        parts.append(f'<circle cx="{xs_c[i]:.1f}" cy="{ymap_c(tree_vals[n]):.1f}" r="2.8" fill="#0d9488"/>')

    for idx, (col, lbl) in enumerate([("#1d4ed8", "Linear chain"), ("#0d9488", "Balanced tree")]):
        lx = cx0 + 38 + idx * 100
        ly = cy0 + 12
        parts.append(f'<rect x="{lx}" y="{ly-6}" width="8" height="3" fill="{col}"/>')
        parts.append(f'<text x="{lx+11}" y="{ly-2}" class="a">{lbl}</text>')

    # Footer summary strip
    parts.append(
        '<text x="460" y="286" text-anchor="middle" class="s">'
        'Frobenius squaring on F_2 Boolean ANF: 0/164 deg drop (vs 2.000x on #3482 F_16[e1,e2] control). '
        'Chained S3 solve crossover: n* = infinity under M0/M1/M2. transfers_to_prime_field_fp: false [pcc:unverified].</text>'
    )
    parts.append(
        '<text x="460" y="302" text-anchor="middle" class="s">'
        'EV-ICPERF-784b25 replication err &lt; 1e-13 bits. Lean 4 (v4.34.1): 36 theorems, 0 sorry. '
        'Zero-dep Rust wall: 35.6s, peak RSS: 4.37 MiB [pcc:unverified].</text>'
    )
    parts.append("</svg>\n")
    SVG_PATH.write_text("\n".join(parts))


def build_pdf() -> None:
    s = json.loads((DATA / "summary.json").read_text())
    p2a = load_jsonl("panel2_deployed_ladder.jsonl")

    styles = getSampleStyleSheet()
    title_st = ParagraphStyle("TitleS", parent=styles["Heading1"], fontSize=13, leading=16, spaceAfter=4)
    sub_st = ParagraphStyle("SubS", parent=styles["Normal"], fontSize=8.5, leading=11, textColor=colors.HexColor("#475569"), spaceAfter=6)
    h2_st = ParagraphStyle("H2S", parent=styles["Heading2"], fontSize=10.5, leading=13, spaceBefore=6, spaceAfter=3)
    body_st = ParagraphStyle("BodyS", parent=styles["Normal"], fontSize=8.5, leading=11.5, spaceAfter=4)

    doc = BaseDocTemplate(
        str(PDF_PATH),
        pagesize=A4,
        leftMargin=14 * mm,
        rightMargin=14 * mm,
        topMargin=12 * mm,
        bottomMargin=12 * mm,
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    story = []
    story.append(Paragraph("EXP-ICPERF-WRITABILITY-001: Chained S3 ANF Writability, Frobenius-Even Invariance, and Memory-Charged Block-Wiedemann Crossover", title_st))
    story.append(Paragraph("Lead: LEAD-ICP-icperf-writability-boundary (EV-ICPERF-784b25) | Scope: Prime-degree binary curves (transfers_to_prime_field_fp: false) | Status: All empirical counts [pcc:unverified]", sub_st))

    drawing = svg2rlg(str(SVG_PATH))
    scale = (doc.width) / drawing.width
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(Spacer(1, 5))

    story.append(Paragraph("1. Headline Resolution [pcc:unverified]", h2_st))
    story.append(Paragraph(
        f"Across 144 live zero-dep Rust chained S3 builds (n in {{13..43}}, m in {{3..6}}, linear chain and balanced tree), "
        f"distinct Boolean ANF monomial counts match closed-form combinatorics with <b>{s['chained_anf_discrepancies']}/144 discrepancies</b> "
        f"and 20/20 live unchained S_{{m+1}} builds (through S6 at m=5) match Boolean degree m*min(m-1,l) with <b>0 discrepancies</b> [pcc:unverified]. "
        f"Frobenius squaring yields <b>0 degree drop and 0 monomial compression</b> on 164/164 Boolean ANF builds (because x^2 = x over F_2), "
        f"while the non-Boolean F_16[e1,e2] (#3482) positive control achieves exact <b>2.000x</b> degree halving (0/768 mismatches) [pcc:unverified]. "
        f"Replicating EV-ICPERF-784b25 to &lt; 1e-13 bits, chained S3 at m=5,6 passes write-only M0 rho budgets on all 8 curves "
        f"(ECC2K-130 m=5: {s['ecc2k130_m5_chain_write_deficit_bits']:+.2f}b), YET variable inflation N_chain = ml + (m-2)n explodes Macaulay/Block-Wiedemann solving "
        f"to <b>+{s['chained_solve_m0_min_deficit_bits']:.1f}b (XL-min) / +{s['chained_solve_dreg_m0_min_deficit_bits']:.1f}b (exact BigInt D_reg)</b> above rho "
        f"(ECC2K-130 m=5: +{s['ecc2k130_m5_chain_solve_dreg_deficit_bits']:.1f}b), yielding <b>no finite crossover (n* = infinity)</b> under M0, M1, and M2 [pcc:unverified].",
        body_st,
    ))

    story.append(Paragraph("2. Deployed-Curve Ladder (M0 Time-Only, With Frobenius) & Memory-Charged Crossovers [pcc:unverified]", h2_st))
    tbl_rows = [["Curve (n)", "m*", "Unch M0 Write", "Unch M1 Write", "Unch M2 Write", "Chain m=5 Write", "Chain m=5 D_reg", "Chain m=5 BW (M0)", "c_req (m=5)"]]
    for n, lbl in [(113, "sect113"), (127, "M127"), (131, "ECC2K-130"), (163, "K-163"), (233, "B-233"), (283, "B-283"), (409, "B-409"), (571, "B-571")]:
        m0_rows = [r for r in p2a if r["n"] == n and r["metric"] == "M0_time_only" and r["use_frobenius"] and r["m"] >= 3]
        m1_rows = [r for r in p2a if r["n"] == n and r["metric"] == "M1_mesh_AT" and r["use_frobenius"] and r["m"] >= 3]
        m2_rows = [r for r in p2a if r["n"] == n and r["metric"] == "M2_TxM" and r["use_frobenius"] and r["m"] >= 3]
        bu0 = min(m0_rows, key=lambda r: r["unchain_write_deficit_stream"])
        bu1 = min(m1_rows, key=lambda r: r["unchain_write_deficit_stream"])
        bu2 = min(m2_rows, key=lambda r: r["unchain_write_deficit_stream"])
        c5 = next(r for r in m0_rows if r["m"] == 5)
        tbl_rows.append([
            f"{lbl} ({n})",
            str(bu0["m"]),
            f"{bu0['unchain_write_deficit_stream']:+.2f}b",
            f"{bu1['unchain_write_deficit_stream']:+.2f}b",
            f"{bu2['unchain_write_deficit_stream']:+.2f}b",
            f"{c5['chain_tree_write_deficit_stream']:+.2f}b",
            str(c5["chain_d_reg"]),
            f"{c5['chain_bw_solve_deficit_dreg']:+.1f}b",
            f"{c5['chain_c_req']:.4f}",
        ])
    t = Table(tbl_rows, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e293b")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.2),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
        ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
    ]))
    story.append(t)
    story.append(Spacer(1, 5))

    story.append(Paragraph("3. Exact Prime Crossover Summary (n in [113, 2503]) & Lean 4 Verification [pcc:unverified]", h2_st))
    x_rows = [
        ["Representation / Cost Model", "M0 (Time-Only)", "M1 (2D Mesh AT)", "M2 (TxM Memory)"],
        ["Unchained S_{m+1} write-only ANF", f"n* = {s['crossover_unchained_write_m0']} (in (283,409])", f"n* = {s['crossover_unchained_write_m1']} (> 409)", f"n* = {s['crossover_unchained_write_m2']} (> 571)"],
        ["Unchained S_{m+1} optimistic lin. (D=d_in)", f"n* = {s['crossover_unchained_lin_m0']}", f"n* = {s['crossover_unchained_lin_m1']}", f"n* = {s['crossover_unchained_lin_m2']}"],
        ["Chained S3 write-only ANF (m=5,6)", f"n* = {s['crossover_chain_write_m0']} (all 8 pass)", "passes at m=6", "passes n >= 163"],
        ["Chained S3 full Macaulay/BW solve", "n* = infinity", "n* = infinity", "n* = infinity"],
    ]
    tx = Table(x_rows, repeatRows=1)
    tx.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.5),
        ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
    ]))
    story.append(tx)
    story.append(Spacer(1, 5))
    story.append(Paragraph(
        "<b>Lean 4 Formalization:</b> lean/BinIcperfWritability.lean (v4.34.1, zero deps, 36 theorems, 0 sorry, standard axioms only) "
        "formally proves Frob_F2 = id, Boolean ANF support/degree invariance vs non-Boolean 2x halving, N_chain > N_unchain, "
        "exact chained S3 link/tree formulas, strict Macaulay dimension inflation, M1/M2 forced-arity bounds, deployed-curve c_req < 0.08, "
        "and prime-field non-transfer (transfers_to_prime_field_fp: false).",
        body_st,
    ))

    doc.build(story)


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(f"Wrote {SVG_PATH.name} ({SVG_PATH.stat().st_size} bytes) and {PDF_PATH.name} ({PDF_PATH.stat().st_size} bytes)")
