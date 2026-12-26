#!/usr/bin/env python3
"""Build REPORT.pdf from REPORT.md for the stage-b study.

The lab convention (research-visuals) is pandoc -> typst (see
../constant-map/build_pdf.sh); pandoc is not installed on this host, so
this reportlab fallback renders the same markdown. Layout only - no number
is computed here. Deps: markdown-it-py, reportlab (both std-in the repo's
Python env). Usage: python3 build_pdf.py
"""
import io
import re
import sys

from markdown_it import MarkdownIt
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (
    ListFlowable,
    ListItem,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

SRC = sys.argv[1] if len(sys.argv) > 1 else "REPORT.md"
OUT = sys.argv[2] if len(sys.argv) > 2 else "REPORT.pdf"

styles = getSampleStyleSheet()
H1 = ParagraphStyle("h1", parent=styles["Heading1"], fontSize=15, spaceAfter=10)
H2 = ParagraphStyle("h2", parent=styles["Heading2"], fontSize=12, spaceAfter=8)
H3 = ParagraphStyle("h3", parent=styles["Heading3"], fontSize=10.5, spaceAfter=6)
BODY = ParagraphStyle("body", parent=styles["BodyText"], fontSize=9, leading=12.5)
MONO = ParagraphStyle("mono", parent=BODY, fontName="Courier", fontSize=8)
TABLE = ParagraphStyle("table", parent=BODY, fontSize=7.5, leading=10)


def inline_html(text: str) -> str:
    # escape first, then insert the trusted tags around already-escaped content
    text = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    text = re.sub(r"`([^`]*)`", lambda m: f'<font face="Courier">{m.group(1)}</font>', text)
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text)
    return text


def render(md: str):
    tokens = MarkdownIt("commonmark").enable("table").parse(md)
    story = []
    i = 0
    n = len(tokens)
    while i < n:
        t = tokens[i]
        if t.type == "heading_open":
            level = int(t.tag[1])
            style = {1: H1, 2: H2, 3: H3}.get(level, H3)
            text = tokens[i + 1].content if i + 1 < n else ""
            story.append(Paragraph(inline_html(text), style))
            i += 3
            continue
        if t.type == "paragraph_open":
            text = tokens[i + 1].content if i + 1 < n else ""
            story.append(Paragraph(inline_html(text), BODY))
            i += 3
            continue
        if t.type == "fence":
            story.append(Preformatted(t.content, MONO))
            story.append(Spacer(1, 6))
            i += 1
            continue
        if t.type == "bullet_list_open" or t.type == "ordered_list_open":
            items = []
            i += 1
            while i < n and tokens[i].type not in ("bullet_list_close", "ordered_list_close"):
                if tokens[i].type == "list_item_open":
                    # gather the item's inline text
                    j = i + 1
                    text = ""
                    while j < n and tokens[j].type != "list_item_close":
                        if tokens[j].type in ("paragraph_open", "inline"):
                            text += tokens[j].content
                        j += 1
                    items.append(ListItem(Paragraph(inline_html(text), BODY), leftIndent=12))
                    i = j + 1
                else:
                    i += 1
            i += 1
            story.append(ListFlowable(items, bulletType="bullet", leftIndent=14))
            story.append(Spacer(1, 6))
            continue
        if t.type == "table_open":
            rows = []
            i += 1
            while i < n and tokens[i].type != "table_close":
                if tokens[i].type == "tr_open":
                    cells = []
                    i += 1
                    while i < n and tokens[i].type != "tr_close":
                        if tokens[i].type in ("td_open", "th_open"):
                            j = i + 1
                            cell = ""
                            while j < n and tokens[j].type not in ("td_close", "th_close"):
                                cell += tokens[j].content
                                j += 1
                            cells.append(Paragraph(inline_html(cell.strip()), TABLE))
                            i = j + 1
                        else:
                            i += 1
                    rows.append(cells)
                    i += 1
                else:
                    i += 1
            i += 1
            if rows:
                story.append(Table(rows, style=TableStyle([
                    ("GRID", (0, 0), (-1, -1), 0.4, colors.grey),
                    ("BACKGROUND", (0, 0), (-1, 0), colors.Color(0.92, 0.92, 0.92)),
                    ("VALIGN", (0, 0), (-1, -1), "TOP"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                ])))
                story.append(Spacer(1, 8))
            continue
        i += 1
    return story


def main():
    md = io.open(SRC, encoding="utf-8").read()
    doc = SimpleDocTemplate(
        OUT, pagesize=A4,
        leftMargin=1.6 * cm, rightMargin=1.6 * cm,
        topMargin=1.9 * cm, bottomMargin=1.9 * cm,
        title="Zhang L[1/2] sphere-sum ECDLP: Stage B table denominators",
    )
    doc.build(render(md))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()