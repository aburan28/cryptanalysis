#!/usr/bin/env python3
"""Generate REPORT.svg (< 25 KiB) and REPORT.pdf (< 64 KiB) from data/ and REPORT.md.

Document-generation glue only: performs zero field arithmetic or rank computation.
"""
from __future__ import annotations

import html
import json
import re
from collections import defaultdict
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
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


def build_svg() -> None:
    summary = json.loads((DATA / "summary.json").read_text())
    cells = {(c["n"], c["D"]): c for c in summary["cells"]}
    ms_by = defaultdict(list)
    for line in (DATA / "arm_b_msolve.jsonl").read_text().splitlines():
        if line.strip():
            r = json.loads(line)
            ms_by[(r["n"], r["arm"])].append(r["max_deg_f4"])

    w, h = 920, 320
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="920" height="320" fill="#ffffff"/>',
        '<style>text{font-family:Helvetica,sans-serif;fill:#1e293b}'
        '.t{font-size:12px;font-weight:bold}.s{font-size:9px;fill:#475569}'
        '.a{font-size:8.5px;fill:#334155}.v{font-size:8px;font-weight:bold}</style>',
        '<text x="460" y="18" text-anchor="middle" class="t">'
        'Chained Semaev S3 Boolean Macaulay Deficits vs Matched Nulls &amp; Streaming Item C1 (n=15, D=6)</text>',
    ]

    # --- Panel A: D=5 Deficit Absorption Breakdown (n=7,9,11,12) ---
    px, py, pw, ph = 38, 42, 265, 220
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px + pw/2}" y="{py - 6}" text-anchor="middle" class="t">A. D=5 Generic Deficit Breakdown</text>')
    ns_d5 = [7, 9, 11, 12]
    max_val = 1400.0
    for tick in [0, 350, 700, 1050, 1400]:
        yy = py + ph - 24 - (tick / max_val) * (ph - 44)
        parts.append(f'<line x1="{px+34}" y1="{yy:.1f}" x2="{px+pw-8}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<text x="{px+30}" y="{yy+3:.1f}" text-anchor="end" class="a">{tick}</text>')
    bar_w = 34
    for idx, n in enumerate(ns_d5):
        c = cells[(n, 5)]
        d_gen = c["D_generic"]
        blk_abs = c["sr_pred"] - c["mean_block"]
        topo_extra = (c["mean_block"] - c["mean_topo"])
        resid = c["D_topo"]
        bx = px + 48 + idx * 54
        y_base = py + ph - 24
        scale = (ph - 44) / max_val
        h_blk = max(0.0, blk_abs * scale)
        h_top = max(0.0, topo_extra * scale)
        h_res = max(0.0, resid * scale)
        # Stacked: Block (blue) + Topo-extra (teal) + Residual Trace-Fall (orange)
        parts.append(f'<rect x="{bx}" y="{y_base - h_blk:.1f}" width="{bar_w}" height="{h_blk:.1f}" fill="#3b82f6"/>')
        parts.append(f'<rect x="{bx}" y="{y_base - h_blk - h_top:.1f}" width="{bar_w}" height="{h_top:.1f}" fill="#0d9488"/>')
        parts.append(f'<rect x="{bx}" y="{y_base - h_blk - h_top - h_res:.1f}" width="{bar_w}" height="{h_res:.1f}" fill="#f97316"/>')
        parts.append(f'<text x="{bx + bar_w/2}" y="{y_base + 12}" text-anchor="middle" class="a">n={n}</text>')
        ft = c["f_topo"] * 100.0
        parts.append(f'<text x="{bx + bar_w/2}" y="{y_base - h_blk - h_top - h_res - 4:.1f}" text-anchor="middle" class="v">{ft:.0f}%</text>')
    # Legend A
    lx, ly = px + 40, py + 12
    for dx, col, lbl in [(0, "#3b82f6", "Block"), (62, "#0d9488", "Topo+"), (126, "#f97316", "Trace resid")]:
        parts.append(f'<rect x="{lx+dx}" y="{ly-7}" width="8" height="8" fill="{col}"/>')
        parts.append(f'<text x="{lx+dx+11}" y="{ly}" class="a">{lbl}</text>')

    # --- Panel B: Relative Residual Deficit D_topo / sr_pred (%) vs n ---
    px2, py2, pw2, ph2 = 335, 42, 265, 220
    parts.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px2 + pw2/2}" y="{py2 - 6}" text-anchor="middle" class="t">B. Residual D_topo / sr_pred (%)</text>')
    max_pct = 2.6
    for tick in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        yy = py2 + ph2 - 24 - (tick / max_pct) * (ph2 - 44)
        parts.append(f'<line x1="{px2+34}" y1="{yy:.1f}" x2="{px2+pw2-8}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<text x="{px2+30}" y="{yy+3:.1f}" text-anchor="end" class="a">{tick:.1f}%</text>')
    x_map = {7: px2 + 48, 9: px2 + 95, 11: px2 + 142, 12: px2 + 175, 15: px2 + 240}
    for n, xx in x_map.items():
        parts.append(f'<text x="{xx}" y="{py2 + ph2 - 12}" text-anchor="middle" class="a">{n}</text>')
    for d_val, col, ns_list in [(5, "#dc2626", [7, 9, 11, 12]), (4, "#2563eb", [7, 9, 11, 12, 15]), (3, "#16a34a", [7, 9, 11, 12, 15])]:
        pts = []
        for n in ns_list:
            pct = cells[(n, d_val)]["rel_D_topo"] * 100.0
            xx = x_map[n]
            yy = py2 + ph2 - 24 - (pct / max_pct) * (ph2 - 44)
            pts.append(f"{xx:.1f},{yy:.1f}")
            parts.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="{col}"/>')
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')
    for dx, col, lbl in [(40, "#dc2626", "D=5"), (95, "#2563eb", "D=4"), (150, "#16a34a", "D=3")]:
        parts.append(f'<line x1="{px2+dx}" y1="{py2+10}" x2="{px2+dx+12}" y2="{py2+10}" stroke="{col}" stroke-width="2.5"/>')
        parts.append(f'<text x="{px2+dx+16}" y="{py2+13}" class="a">{lbl}</text>')

    # --- Panel C: Item C1 Peak RSS (GiB) vs 8 GiB Floor & msolve F4 ---
    px3, py3, pw3, ph3 = 632, 42, 260, 220
    parts.append(f'<rect x="{px3}" y="{py3}" width="{pw3}" height="{ph3}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{px3 + pw3/2}" y="{py3 - 6}" text-anchor="middle" class="t">C. Item C1 (n=15, D=6) RAM Floor</text>')
    max_gb = 14.0
    for tick in [0, 4, 8, 12]:
        yy = py3 + ph3 - 24 - (tick / max_gb) * (ph3 - 44)
        parts.append(f'<line x1="{px3+34}" y1="{yy:.1f}" x2="{px3+pw3-8}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<text x="{px3+30}" y="{yy+3:.1f}" text-anchor="end" class="a">{tick}G</text>')
    # 8 GiB floor dashed line
    y8 = py3 + ph3 - 24 - (8.0 / max_gb) * (ph3 - 44)
    parts.append(f'<line x1="{px3+34}" y1="{y8:.1f}" x2="{px3+pw3-8}" y2="{y8:.1f}" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{px3+pw3-12}" y="{y8-4:.1f}" text-anchor="end" class="v" fill="#dc2626">8 GiB Floor</text>')

    rss_gib = summary["c1_peak_rss_mib"] / 1024.0
    bars_c = [
        ("Py sem", 11.73, "#94a3b8"),
        ("Py null", 12.22, "#64748b"),
        ("Rust C1", rss_gib, "#16a34a"),
    ]
    for idx, (lbl, val, col) in enumerate(bars_c):
        bx = px3 + 52 + idx * 66
        bh = (val / max_gb) * (ph3 - 44)
        yb = py3 + ph3 - 24
        parts.append(f'<rect x="{bx}" y="{yb - bh:.1f}" width="42" height="{bh:.1f}" fill="{col}"/>')
        parts.append(f'<text x="{bx+21}" y="{yb + 12}" text-anchor="middle" class="a">{lbl}</text>')
        parts.append(f'<text x="{bx+21}" y="{yb - bh - 4:.1f}" text-anchor="middle" class="v">{val:.2f}G</text>')

    # Footer note
    m12_sem = sum(ms_by[(12, "chained_s3_true")]) / 3.0
    m12_top = sum(ms_by[(12, "null_topology_matched")]) / 3.0
    m12_blk = sum(ms_by[(12, "null_block_matched")]) / 3.0
    parts.append(
        f'<text x="460" y="294" text-anchor="middle" class="s">'
        f'Calibration: generic null max |deficit| = {summary["generic_null_max_abs_deficit"]} | '
        f'Positive control min z = {summary["pos_control_min_z"]:.1f} sigma | '
        f'n=12 msolve F4 max_deg: sem={m12_sem:.2f}, topo={m12_top:.2f}, block={m12_blk:.2f} [pcc:unverified]</text>'
    )
    parts.append(
        '<text x="460" y="309" text-anchor="middle" class="s">'
        'C1 (n=15, D=6): 546,855 rows x 690,690 active cols (density 0.00597%), 32 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )
    parts.append("</svg>\n")
    SVG_PATH.write_text("\n".join(parts))


def inline_md(text: str) -> str:
    text = html.escape(text.strip())
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font face='Courier'>\1</font>", text)
    return text


def build_pdf() -> None:
    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="Helvetica", fontSize=8.0, leading=10.6, spaceAfter=3.5, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontName="Helvetica-Bold", fontSize=13.5, leading=16.5, spaceBefore=2, spaceAfter=5, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontName="Helvetica-Bold", fontSize=10.5, leading=13.0, spaceBefore=6, spaceAfter=3.5, textColor=colors.HexColor("#123d68"))
    h3 = ParagraphStyle("H3", parent=base, fontName="Helvetica-Bold", fontSize=9.0, leading=11.5, spaceBefore=4, spaceAfter=2.5, textColor=colors.HexColor("#155e75"))
    cell_st = ParagraphStyle("Cell", parent=base, fontSize=6.4, leading=7.8, spaceAfter=0)

    page_w, page_h = A4
    margin = 12 * mm
    content_w = page_w - 2 * margin
    doc = BaseDocTemplate(str(PDF_PATH), pagesize=A4, leftMargin=margin, rightMargin=margin, topMargin=margin, bottomMargin=margin)
    doc.addPageTemplates([PageTemplate(id="main", frames=[Frame(margin, margin, content_w, page_h - 2 * margin, id="f")])])

    story = []
    lines = (ROOT / "REPORT.md").read_text().splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if not ln:
            i += 1
            continue
        if ln.startswith("![") and "REPORT.svg" in ln:
            drw = svg2rlg(str(SVG_PATH))
            if drw is not None:
                scale = content_w / drw.width
                drw.width *= scale
                drw.height *= scale
                drw.scale(scale, scale)
                story.append(Spacer(1, 3))
                story.append(drw)
                story.append(Spacer(1, 4))
            i += 1
            continue
        if ln.startswith("# "):
            story.append(Paragraph(inline_md(ln[2:]), h1))
            i += 1
            continue
        if ln.startswith("## "):
            story.append(Paragraph(inline_md(ln[3:]), h2))
            i += 1
            continue
        if ln.startswith("### "):
            story.append(Paragraph(inline_md(ln[4:]), h3))
            i += 1
            continue
        if ln.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            rows_data = []
            for r_idx, tl in enumerate(tbl_lines):
                if r_idx == 1 and set(tl.replace("|", "").replace("-", "").replace(":", "").strip()) == set():
                    continue
                cols = [Paragraph(inline_md(c), cell_st) for c in tl.strip("|").split("|")]
                rows_data.append(cols)
            if rows_data:
                ncols = len(rows_data[0])
                t = Table(rows_data, colWidths=[content_w / ncols] * ncols, repeatRows=1)
                t.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
                    ("TOPPADDING", (0, 0), (-1, -1), 2),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
                ]))
                story.append(Spacer(1, 2))
                story.append(t)
                story.append(Spacer(1, 4))
            continue
        # Regular paragraph / bullet
        if ln.startswith("- ") or re.match(r"^\d+\.\s", ln):
            story.append(Paragraph(inline_md(ln), base))
        else:
            para = [ln]
            while i + 1 < len(lines):
                nxt = lines[i + 1].strip()
                if not nxt or nxt.startswith(("#", "|", "- ", "![")) or re.match(r"^\d+\.\s", nxt):
                    break
                para.append(nxt)
                i += 1
            story.append(Paragraph(inline_md(" ".join(para)), base))
        i += 1

    doc.build(story)


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(f"REPORT.svg: {SVG_PATH.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_PATH.stat().st_size} bytes")
