#!/usr/bin/env python3
"""Render REPORT.md and REPORT.svg into REPORT.pdf (< 64 KiB).

Adapted from wt-xedni-ff-deg2-20261220/render_report.py.
Document-generation glue only: performs zero curve arithmetic, research
measurement, or claim validation. Requires reportlab and svglib.
"""
from __future__ import annotations

import html
import re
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
    PageBreak,
    PageTemplate,
    Paragraph,
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "REPORT.pdf"
PAGE_W, PAGE_H = A4
MARGIN = 12 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base",
    parent=styles["BodyText"],
    fontName="DejaVu",
    fontSize=7.8,
    leading=10.6,
    spaceAfter=3.8,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1",
    parent=BASE,
    fontName="DejaVu",
    fontSize=14.6,
    leading=18.2,
    spaceBefore=3,
    spaceAfter=6,
    keepWithNext=True,
    textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2",
    parent=BASE,
    fontName="DejaVu",
    fontSize=11.0,
    leading=13.8,
    spaceBefore=7,
    spaceAfter=4,
    keepWithNext=True,
    textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3",
    parent=BASE,
    fontName="DejaVu",
    fontSize=9.4,
    leading=12.0,
    spaceBefore=5,
    spaceAfter=3,
    keepWithNext=True,
    textColor=colors.HexColor("#155e75"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.1, leading=7.8, spaceAfter=1.5)
CAPTION = ParagraphStyle(
    "Caption",
    parent=SMALL,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#475569"),
    spaceBefore=5,
    spaceAfter=5,
)
CODE = ParagraphStyle(
    "Code",
    parent=BASE,
    fontName="DejaVu",
    fontSize=6.6,
    leading=8.2,
    backColor=colors.HexColor("#f1f5f9"),
    leftIndent=4,
    rightIndent=4,
    borderPadding=4,
)
QUOTE = ParagraphStyle(
    "Quote",
    parent=BASE,
    leftIndent=10,
    borderColor=colors.HexColor("#94a3b8"),
    borderWidth=0.8,
    borderPadding=5,
    backColor=colors.HexColor("#f8fafc"),
)


def inline(text: str) -> str:
    text = text.strip()
    replacements = {
        r"\mathbf": "",
        r"\operatorname": "",
        r"\stackrel{?}{=}": "=?",
        r"\xleftarrow{\$}": "<-$",
        r"\lceil": "ceil(",
        r"\rceil": ")",
        r"\lfloor": "floor(",
        r"\rfloor": ")",
        r"\bigl": "",
        r"\bigr": "",
        r"\approx": "≈",
        r"\equiv": "≡",
        r"\iff": "⇔",
        r"\implies": "⇒",
        r"\to": "→",
        r"\mapsto": "↦",
        r"\geq": "≥",
        r"\leq": "≤",
        r"^*": "∗",
        r"\stackrel{?}{=}": "=?",
        r"\text{perm}": "perm",
        r"\text{GS}": "GS",
        r"\text{alg}": "alg",
        r"\text{null}": "null",
        r"\hat{k}": "k̂",
        r"\lceil": "⌈",
        r"\rceil": "⌉",
        r"\implies": "⇒",
        r"\iff": "⇔",
        r"\equiv": "≡",
        r"\log": "log",
        r"\deg": "deg",
        r"\ge": "≥",
        r"\le": "≤",
        r"\ne": "≠",
        r"\neq": "≠",
        r"\ll": "<<",
        r"\gg": ">>",
        r"\in": "∈",
        r"\notin": "∉",
        r"\subset": "⊂",
        r"\land": "∧",
        r"\times": "×",
        r"\cdot": "·",
        r"\pm": "±",
        r"\Omega": "Ω",
        r"\Theta": "Θ",
        r"\Delta": "Δ",
        r"\Gamma": "Γ",
        r"\sigma": "σ",
        r"\alpha": "α",
        r"\sqrt": "√",
        r"\mathbb{F}": "F",
        r"\mathbb{Z}": "Z",
        r"\bmod": "mod",
        r"\pmod": "mod ",
        r"$$": "",
        r"$": "",
        r"\{": "{",
        r"\}": "}",
        r"\,": " ",
    }
    for src, tgt in replacements.items():
        text = text.replace(src, tgt)
    escaped = html.escape(text, quote=False)
    code_spans: list[str] = []

    def _stash_code(match: re.Match[str]) -> str:
        idx = len(code_spans)
        code_spans.append(f'<font name="DejaVu" color="#7c2d12">{match.group(1)}</font>')
        return f"\x00CODE{idx}\x00"

    escaped = re.sub(r"`([^`]+)`", _stash_code, escaped)
    escaped = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", escaped)
    escaped = re.sub(r"(?<!\*)\*(?!\s)([^*]+?)(?<!\s)\*(?!\*)", r"<i>\1</i>", escaped)
    escaped = re.sub(
        r"\[([^\]]+)\]\(([^)]+)\)", r'<link href="\2" color="#1d4ed8">\1</link>', escaped
    )
    for idx, span in enumerate(code_spans):
        escaped = escaped.replace(f"\x00CODE{idx}\x00", span)
    return escaped


def table_flow(rows: list[list[str]]) -> Table:
    ncols = len(rows[0])
    widths = [CONTENT_W / ncols] * ncols
    data = []
    for ridx, row in enumerate(rows):
        style = ParagraphStyle(
            f"Cell{ridx}",
            parent=SMALL,
            fontName="DejaVu",
            textColor=colors.white if ridx == 0 else colors.HexColor("#172033"),
        )
        data.append([Paragraph(inline(cell), style) for cell in row])
    tbl = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                ("TOPPADDING", (0, 0), (-1, -1), 2.0),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
                (
                    "ROWBACKGROUNDS",
                    (0, 1),
                    (-1, -1),
                    [colors.white, colors.HexColor("#f1f5f9")],
                ),
            ]
        )
    )
    return tbl


def markdown_flow(path: Path) -> list:
    lines = path.read_text(encoding="utf-8").splitlines()
    flow: list = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith("```"):
            i += 1
            code = []
            while i < len(lines) and not lines[i].startswith("```"):
                code.append(lines[i])
                i += 1
            i += 1
            flow.append(Preformatted("\n".join(code), CODE))
            flow.append(Spacer(1, 4))
            continue
        if line.startswith("|"):
            raw = []
            while i < len(lines) and lines[i].startswith("|"):
                raw.append(lines[i])
                i += 1
            rows = []
            for ridx, item in enumerate(raw):
                cells = [c.strip() for c in item.strip().strip("|").split("|")]
                if ridx == 1 and all(
                    re.fullmatch(r":?-{3,}:?", c or "---") for c in cells
                ):
                    continue
                rows.append(cells)
            if rows and all(len(r) == len(rows[0]) for r in rows):
                flow.append(table_flow(rows))
                flow.append(Spacer(1, 4))
            else:
                flow.append(Preformatted("\n".join(raw), CODE))
            continue
        heading = re.match(r"^(#{1,3})\s+(.*)", line)
        if heading:
            lvl = len(heading.group(1))
            flow.append(Paragraph(inline(heading.group(2)), {1: H1, 2: H2, 3: H3}[lvl]))
            i += 1
            continue
        if line.startswith(">"):
            quote = []
            while i < len(lines) and lines[i].startswith(">"):
                quote.append(lines[i].lstrip("> "))
                i += 1
            flow.append(Paragraph(inline(" ".join(quote)), QUOTE))
            continue
        item = re.match(r"^\s*(?:[-*]|\d+\.)\s+(.*)", line)
        if item:
            bullet = (
                "•"
                if not re.match(r"^\s*\d+\.", line)
                else line.strip().split()[0]
            )
            flow.append(Paragraph(inline(item.group(1)), BASE, bulletText=bullet))
            i += 1
            continue
        para = [line.strip()]
        i += 1
        while i < len(lines):
            nxt = lines[i]
            if (
                not nxt.strip()
                or nxt.startswith(("#", "|", "```", ">"))
                or re.match(r"^\s*(?:[-*]|\d+\.)\s+", nxt)
            ):
                break
            para.append(nxt.strip())
            i += 1
        flow.append(Paragraph(inline(" ".join(para)), BASE))
    return flow


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("DejaVu", 6.6)
    canvas.setFillColor(colors.HexColor("#64748b"))
    canvas.drawString(
        MARGIN,
        7 * mm,
        "INVERTIBLE-HINT-MAX-AGREEMENT-20261222 · LEAD-EXO-invertible-hint-subset · 2026-12-22 [pcc:unverified]",
    )
    canvas.drawRightString(PAGE_W - MARGIN, 7 * mm, f"page {doc.page}")
    canvas.restoreState()


def _unify_drawing_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_drawing_fonts(child)


def build() -> None:
    doc = BaseDocTemplate(
        str(OUT),
        pagesize=A4,
        pageCompression=1,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=11 * mm,
        bottomMargin=12 * mm,
        title="INVERTIBLE-HINT-MAX-AGREEMENT-20261222",
        author="Isogeny Labs cryptanalysis research",
        subject="Exact and Guruswami-Sudan list-decoding maximal subset agreement census closing LEAD-EXO-invertible-hint-subset",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(ROOT / "REPORT.md")
    story.append(PageBreak())
    story.append(
        Paragraph("Visual Summary: Maximal Subset Agreement & Planted Sub-sqrt(n) Control", H1)
    )
    drawing = svg2rlg(str(ROOT / "REPORT.svg"))
    _unify_drawing_fonts(drawing)
    scale = min(doc.width / drawing.width, 225 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(
        Paragraph(
            "Measured exact A(1), A_x(1..4), A_alg(1..2, 1..2), small-x window biases, and planted alpha=0.65 positive control across p in {101..2053} [pcc:unverified].",
            CAPTION,
        )
    )
    doc.build(story)


if __name__ == "__main__":
    build()
    print(f"{OUT} ({OUT.stat().st_size} bytes)")
