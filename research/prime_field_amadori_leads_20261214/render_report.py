#!/usr/bin/env python3
"""Render REPORT.md + LEAD_MAP.png to REPORT.pdf (document-generation glue only)."""
from __future__ import annotations
import html
import re
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (BaseDocTemplate, Frame, PageTemplate, Paragraph,
                                Preformatted, Spacer, Table, TableStyle, PageBreak, NextPageTemplate, Flowable)
from reportlab.pdfgen import canvas
import make_visuals as mv

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "REPORT.pdf"
PAGE_W, PAGE_H = A4
MARGIN = 14 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

styles = getSampleStyleSheet()
BASE = ParagraphStyle("Base", parent=styles["BodyText"], fontName="Helvetica",
                      fontSize=8.5, leading=11.5, spaceAfter=4,
                      textColor=colors.HexColor("#172033"))
H1 = ParagraphStyle("H1", parent=BASE, fontName="Helvetica-Bold", fontSize=17, leading=21,
                    spaceBefore=4, spaceAfter=9, keepWithNext=True)
H2 = ParagraphStyle("H2", parent=BASE, fontName="Helvetica-Bold", fontSize=12.5, leading=15,
                    spaceBefore=9, spaceAfter=5, keepWithNext=True, textColor=colors.HexColor("#123d68"))
H3 = ParagraphStyle("H3", parent=BASE, fontName="Helvetica-Bold", fontSize=10.2, leading=13,
                    spaceBefore=7, spaceAfter=4, keepWithNext=True, textColor=colors.HexColor("#155e75"))
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=7.1, leading=9, spaceAfter=1)
CAPTION = ParagraphStyle("Caption", parent=SMALL, alignment=1, textColor=colors.HexColor("#475569"))
CODE = ParagraphStyle("Code", parent=BASE, fontName="Courier", fontSize=7.2, leading=9,
                      backColor=colors.HexColor("#f1f5f9"), leftIndent=4, rightIndent=4, borderPadding=4)

def inline(text: str) -> str:
    text = text.strip()
    repl = {r"\Theta": "Θ", r"\Omega": "Ω", r"\ge": "≥", r"\le": "≤", r"\ne": "≠",
            r"\in": "∈", r"\times": "×", r"\sum": "∑", r"\sqrt": "√", r"\approx": "≈",
            r"\rightarrow": "→", r"\to": "→", r"\subset": "⊂", r"\cup": "∪",
            r"\(": "", r"\)": "", r"\[": "", r"\]": "", r"\, ": " "}
    for a,b in repl.items(): text = text.replace(a,b)
    e = html.escape(text, quote=False)
    e = re.sub(r"`([^`]+)`", r'<font name="Courier" color="#7c2d12">\1</font>', e)
    e = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", e)
    e = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", e)
    e = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<link href="\2" color="#1d4ed8">\1</link>', e)
    return e

def table_flow(rows):
    ncols = len(rows[0])
    widths = [CONTENT_W / ncols] * ncols
    data = []
    for ridx, row in enumerate(rows):
        st = ParagraphStyle(f"Cell{ridx}", parent=SMALL, fontName="Helvetica-Bold" if ridx==0 else "Helvetica",
                            textColor=colors.white if ridx==0 else colors.HexColor("#172033"))
        data.append([Paragraph(inline(c), st) for c in row])
    t = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#1e496f")),
        ("GRID", (0,0), (-1,-1), 0.35, colors.HexColor("#94a3b8")),
        ("VALIGN", (0,0), (-1,-1), "TOP"),
        ("LEFTPADDING", (0,0), (-1,-1), 3), ("RIGHTPADDING", (0,0), (-1,-1), 3),
        ("TOPPADDING", (0,0), (-1,-1), 2), ("BOTTOMPADDING", (0,0), (-1,-1), 2),
        ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.white, colors.HexColor("#f1f5f9")]),
    ]))
    return t

def markdown_flow(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    flow, i = [], 0
    para = []
    def flush():
        nonlocal para
        if para:
            flow.append(Paragraph(inline(" ".join(para)), BASE))
            para = []
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            flush(); i += 1; continue
        if line.startswith("```"):
            flush(); i += 1; code=[]
            while i < len(lines) and not lines[i].startswith("```"):
                code.append(lines[i]); i += 1
            i += 1; flow.append(Preformatted("\n".join(code), CODE)); continue
        if line.startswith("# "):
            flush(); flow.append(Paragraph(inline(line[2:]), H1)); i += 1; continue
        if line.startswith("## "):
            flush(); flow.append(Paragraph(inline(line[3:]), H2)); i += 1; continue
        if line.startswith("### "):
            flush(); flow.append(Paragraph(inline(line[4:]), H3)); i += 1; continue
        if line.startswith("|"):
            flush(); rows=[]
            while i < len(lines) and lines[i].startswith("|"):
                cells=[c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(set(c) <= set("-: ") for c in cells):
                    rows.append(cells)
                i += 1
            if rows: flow.append(table_flow(rows)); flow.append(Spacer(1, 4))
            continue
        if line.startswith("- **") or line.startswith("**"):
            flush()
            flow.append(Paragraph(inline(line), BASE)); i += 1; continue
        if line.lstrip().startswith("- ") or line.lstrip().startswith("* "):
            # keep simple list paragraphs compact
            para.append(line.strip()[2:] if line.strip().startswith(("- ","* ")) else line)
            i += 1; continue
        para.append(line.strip()); i += 1
    flush()
    return flow

class LeadMapFlowable(Flowable):
    def __init__(self):
        Flowable.__init__(self)
        self.width = 0
        self.height = 0
    def wrap(self, aw, ah):
        self.scale = min(aw / mv.W, ah / mv.H)
        self.width = mv.W * self.scale
        self.height = mv.H * self.scale
        return self.width, self.height
    def draw(self):
        c = self.canv
        c.saveState()
        c.scale(self.scale, self.scale)
        def box(x, y, w, h, fill, stroke, title, lines, ts=14, bs=10.7):
            c.setFillColor(colors.HexColor(fill)); c.setStrokeColor(colors.HexColor(stroke))
            c.setLineWidth(2); c.roundRect(x, mv.H - y - h, w, h, 10, stroke=1, fill=1)
            c.setFillColor(colors.HexColor('#111827')); c.setFont('Helvetica-Bold', ts)
            c.drawCentredString(x + w/2, mv.H - y - 24, title[:200])
            c.setFillColor(colors.HexColor('#1f2937')); c.setFont('Helvetica', bs)
            for i, line in enumerate(lines):
                c.drawString(x + 12, mv.H - y - 45 - i*16, line)
        box(mv.HUB['x'],mv.HUB['y'],mv.HUB['w'],mv.HUB['h'],mv.HUB['fill'],mv.HUB['stroke'],mv.HUB['title'],mv.HUB['lines'],mv.HUB['title_size'],mv.HUB['body_size'])
        for x,y,text,col in mv.HEADINGS:
            c.setFillColor(colors.HexColor(col)); c.setFont('Helvetica-Bold', 17)
            c.drawString(x, mv.H - y, text)
        for tb in mv.LEADS_BOXES:
            box(*tb)
        for x1,y1,x2,y2,col in mv.ARROWS:
            c.setStrokeColor(colors.HexColor(col)); c.setLineWidth(2)
            c.line(x1, mv.H-y1, x2, mv.H-y2)
        c.setFillColor(colors.HexColor('#0f172a')); c.setFont('Helvetica-Bold', 25)
        c.drawCentredString(mv.W/2, mv.H-42, "New prime-field ECDLP leads: Amadori-esque and adjacent mechanisms (2026-12-14)")
        c.setFillColor(colors.HexColor('#475569')); c.setFont('Helvetica', 14)
        c.drawCentredString(mv.W/2, mv.H-68, "Desk assessment only — no measurements, speedups or PCC claims; every box is an unverified proposal [pcc:unverified]. Prior-art atlas snapshot 7c4f0fd480.")
        c.restoreState()

def main():
    flow = markdown_flow(ROOT / "REPORT.md")
    flow.append(NextPageTemplate('landscape'))
    flow.append(PageBreak())
    flow.append(LeadMapFlowable())
    doc = BaseDocTemplate(str(OUT), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN,
                          topMargin=12*mm, bottomMargin=12*mm,
                          title="New prime-field ECDLP leads: Amadori-esque and adjacent mechanisms")
    frame_p = Frame(MARGIN, 12*mm, CONTENT_W, PAGE_H-24*mm, id="portrait")
    LW, LH = PAGE_H, PAGE_W
    frame_l = Frame(10*mm, 10*mm, LW-20*mm, LH-20*mm, id="landscape")
    def footer(c, doc):
        c.saveState(); c.setFont("Helvetica", 7); c.setFillColor(colors.HexColor("#64748b"))
        c.drawString(10*mm, 5*mm, "Desk lead assessment 2026-12-14 — all statements [pcc:unverified]; no measurements or speed claims")
        c.drawRightString(PAGE_W-10*mm, 5*mm, f"{doc.page}")
        c.restoreState()
    doc.addPageTemplates([
        PageTemplate(id='portrait', frames=[frame_p], pagesize=(PAGE_W, PAGE_H), onPage=footer),
        PageTemplate(id='landscape', frames=[frame_l], pagesize=(LW, LH), onPage=footer),
    ])
    doc.build(flow)

if __name__ == "__main__":
    main()
