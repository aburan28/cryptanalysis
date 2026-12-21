#!/usr/bin/env python3
"""Render REPORT.pdf from REPORT.md + lead-map.png (no pandoc on this box).

Minimal markdown subset: #/##/### headings, paragraphs, - bullets, **bold**,
`code`, tables skipped (rendered as paragraphs). Run with the python that has
reportlab (miniconda); the PNG figure is produced by lead-map.py under
/usr/bin/python3 (matplotlib).
"""
import re
import sys
from pathlib import Path

from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import mm
from reportlab.lib import colors
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Image,
                                PageBreak)

HERE = Path(__file__).resolve().parent
md = (HERE / "REPORT.md").read_text()

styles = getSampleStyleSheet()
h1 = ParagraphStyle("h1", parent=styles["Heading1"], fontSize=15, spaceAfter=6)
h2 = ParagraphStyle("h2", parent=styles["Heading2"], fontSize=12, spaceBefore=10,
                    spaceAfter=4)
h3 = ParagraphStyle("h3", parent=styles["Heading3"], fontSize=10.5, spaceBefore=8,
                    spaceAfter=3)
body = ParagraphStyle("body", parent=styles["BodyText"], fontSize=8.6, leading=11.6,
                      spaceAfter=4)
bullet = ParagraphStyle("bullet", parent=body, leftIndent=10, bulletIndent=2)

story = []


def inline(s):
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"`(.+?)`", r'<font face="Courier">\\1</font>', s)
    s = re.sub(r"\*(.+?)\*", r"<i>\1</i>", s)
    return s


lines = md.splitlines()
i = 0
while i < len(lines):
    ln = lines[i]
    if ln.startswith("### "):
        story.append(Paragraph(inline(ln[4:]), h3))
    elif ln.startswith("## "):
        story.append(Paragraph(inline(ln[3:]), h2))
    elif ln.startswith("# "):
        story.append(Paragraph(inline(ln[2:]), h1))
    elif ln.startswith("- "):
        story.append(Paragraph(inline(ln[2:]), bullet, bulletText="\u2022"))
    elif ln.strip().startswith("|") and "---" in (lines[i + 1] if i + 1 < len(lines) else ""):
        # markdown table: collect and render as monospace block
        rows = []
        j = i
        while j < len(lines) and lines[j].strip().startswith("|"):
            if "---" not in lines[j]:
                rows.append(lines[j].strip())
            j += 1
        text = "<br/>".join(inline(r.replace("|", " · ")) for r in rows[:40])
        story.append(Paragraph(f'<font face="Courier" size="7">{text}</font>', body))
        i = j - 1
    elif ln.strip():
        story.append(Paragraph(inline(ln.strip()), body))
    i += 1

fig = HERE / "lead-map.png"
if fig.exists():
    story.append(PageBreak())
    story.append(Paragraph("Lead map (editorial; no measurements)", h2))
    from reportlab.lib.utils import ImageReader
    iw, ih = ImageReader(str(fig)).getSize()
    img = Image(str(fig))
    scale = min((landscape(A4)[0] - 20 * mm) / iw, (landscape(A4)[1] - 30 * mm) / ih)
    img.drawWidth, img.drawHeight = iw * scale, ih * scale
    story.append(img)

doc = SimpleDocTemplate(str(HERE / "REPORT.pdf"), pagesize=landscape(A4),
                        leftMargin=12 * mm, rightMargin=12 * mm,
                        topMargin=12 * mm, bottomMargin=12 * mm,
                        title="Cross-math ECDLP lead batch 2026-12-20")
doc.build(story)
print("wrote", HERE / "REPORT.pdf")