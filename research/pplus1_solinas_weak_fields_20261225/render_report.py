#!/usr/bin/env python3
"""Render REPORT.md as an ASCII SVG diagram and a full ASCII-text PDF.

This is presentation glue only: it performs no mathematical experiment.
"""
from __future__ import annotations

import html
import re
import textwrap
import unicodedata
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.pdfgen import canvas
from reportlab.platypus import (
    Flowable,
    PageBreak,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
)

ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "REPORT.md"
SVG = ROOT / "BOUNDS.svg"
PDF = ROOT / "REPORT.pdf"


def ascii_text(value: str) -> str:
    replacements = {
        "–": "-",
        "—": "-",
        "→": "->",
        "≤": "<=",
        "≥": ">=",
        "≠": "!=",
        "∏": "prod",
        "ℓ": "ell",
        "χ": "chi",
        "σ": "sigma",
        "μ": "mu",
        "Φ": "Phi",
        "ρ": "rho",
        "²": "^2",
        "³": "^3",
        "⁻": "-",
    }
    for old, new in replacements.items():
        value = value.replace(old, new)
    return unicodedata.normalize("NFKD", value).encode("ascii", "ignore").decode("ascii")


def build_svg() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="760" viewBox="0 0 1200 760">
<rect width="1200" height="760" fill="#f8fafc"/>
<style>
.title{font:700 30px sans-serif;fill:#0f172a}.h{font:700 20px sans-serif;fill:#0f172a}.t{font:16px sans-serif;fill:#1e293b}.s{font:14px sans-serif;fill:#475569}.box{fill:#fff;stroke:#334155;stroke-width:2}.good{fill:#ecfdf5;stroke:#059669;stroke-width:2}.bad{fill:#fff7ed;stroke:#ea580c;stroke-width:2}.arrow{stroke:#475569;stroke-width:3;fill:none;marker-end:url(#a)}
</style>
<defs><marker id="a" markerWidth="10" markerHeight="10" refX="8" refY="3" orient="auto"><path d="M0,0 L0,6 L9,3 z" fill="#475569"/></marker></defs>
<text x="50" y="55" class="title">Sparse p+1: certified weak-field construction and its boundary</text>
<text x="50" y="85" class="s">Source: REPORT.md and suite/examples/pplus1_solinas.rs (producer-run, pcc:unverified)</text>
<rect x="50" y="125" width="245" height="110" rx="12" class="box"/><text x="75" y="160" class="h">1. Factor g(x)</text><text x="75" y="190" class="t">g = x^s prod g_i^e_i</text><text x="75" y="215" class="s">low-degree components</text>
<rect x="355" y="125" width="245" height="110" rx="12" class="box"/><text x="380" y="160" class="h">2. Test p</text><text x="380" y="190" class="t">p = g(2^w) - 1</text><text x="380" y="215" class="s">retain prime hits</text>
<rect x="660" y="125" width="245" height="110" rx="12" class="box"/><text x="685" y="160" class="h">3. Choose curve</text><text x="685" y="190" class="t">inert CM, trace zero</text><text x="685" y="215" class="s">#E(F_p) = p+1</text>
<rect x="965" y="125" width="185" height="110" rx="12" class="good"/><text x="990" y="160" class="h">4. PH</text><text x="990" y="190" class="t">bound 2^(b/2)</text><text x="990" y="215" class="s">b = max bits(g_i)</text>
<path d="M295 180 H355" class="arrow"/><path d="M600 180 H660" class="arrow"/><path d="M905 180 H965" class="arrow"/>
<rect x="50" y="285" width="520" height="145" rx="12" class="good"/><text x="75" y="322" class="h">Validated positive controls</text><text x="75" y="352" class="t">256-bit: 4/4 secrets, 97,014 EC operations</text><text x="75" y="380" class="t">actual largest prime: 25 bits (about 2^12.2)</text><text x="75" y="408" class="t">512-bit: five primes, same certified component bound</text>
<rect x="630" y="285" width="520" height="145" rx="12" class="bad"/><text x="655" y="322" class="h">Arbitrary-curve boundary</text><text x="655" y="352" class="t">[p+1]P = [t]P; nonzero trace gives no projection</text><text x="655" y="380" class="t">60 nonzero-trace curves: no orbit/elimination gain</text><text x="655" y="408" class="t">j=1728 compatibility blocked by parity</text>
<text x="50" y="490" class="h">Certified bound versus actual dominant cost (log2 work)</text>
<line x1="170" y1="680" x2="1070" y2="680" stroke="#334155" stroke-width="2"/>
<line x1="170" y1="520" x2="170" y2="680" stroke="#334155" stroke-width="2"/>
<text x="115" y="685" class="s">0</text><text x="100" y="525" class="s">20</text>
<rect x="310" y="596" width="170" height="84" fill="#94a3b8"/><rect x="500" y="618" width="170" height="62" fill="#059669"/>
<rect x="790" y="596" width="170" height="84" fill="#94a3b8"/><rect x="980" y="618" width="90" height="62" fill="#059669"/>
<text x="330" y="585" class="t">256-bit bound 16.5</text><text x="520" y="607" class="t">actual 12.2</text>
<text x="810" y="585" class="t">512-bit bound 16.5</text><text x="970" y="607" class="t">actual 12.2</text>
<text x="50" y="730" class="s">Interpretation is limited to synthetic trace-zero weak curves; no standard-curve or IC-speedup claim.</text>
</svg>"""
    SVG.write_text(svg, encoding="ascii")


class Diagram(Flowable):
    def __init__(self) -> None:
        super().__init__()
        self.width = 7.1 * inch
        self.height = 4.25 * inch

    def draw(self) -> None:
        c = self.canv
        c.setTitle("Sparse p+1 construction and boundary")
        c.setFont("Helvetica-Bold", 16)
        c.drawString(0, self.height - 20, "Sparse p+1: construction and boundary")
        c.setFont("Helvetica", 8)
        c.drawString(0, self.height - 35, "Source: REPORT.md; producer-run [pcc:unverified]")
        labels = [
            (0, "Factor g(x)", "small components"),
            (1.85 * inch, "p=g(2^w)-1", "retain prime hits"),
            (3.70 * inch, "Inert CM", "trace zero"),
            (5.55 * inch, "PH", "work < 2^(b/2)"),
        ]
        y = self.height - 115
        for x, title, subtitle in labels:
            c.setFillColor(colors.white)
            c.roundRect(x, y, 1.45 * inch, 48, 5, fill=1, stroke=1)
            c.setFillColor(colors.black)
            c.setFont("Helvetica-Bold", 9)
            c.drawString(x + 7, y + 29, title)
            c.setFont("Helvetica", 7.5)
            c.drawString(x + 7, y + 13, subtitle)
        for x in [1.47 * inch, 3.32 * inch, 5.17 * inch]:
            c.line(x, y + 24, x + 0.34 * inch, y + 24)
        c.setFont("Helvetica-Bold", 10)
        c.drawString(0, y - 32, "Positive: 256-bit 4/4 recovery; five 512-bit prime constructions")
        c.drawString(0, y - 55, "Boundary: [p+1]P=[t]P; no arbitrary nonzero-trace transfer")
        c.drawString(0, y - 85, "Certified bound 16.5 bits; actual dominant PH cost 12.2 bits")
        base = y - 115
        c.setFillColor(colors.lightgrey)
        c.rect(1.0 * inch, base - 70, 1.4 * inch, 70, fill=1, stroke=0)
        c.setFillColor(colors.darkgreen)
        c.rect(3.0 * inch, base - 52, 1.4 * inch, 52, fill=1, stroke=0)
        c.setFillColor(colors.black)
        c.setFont("Helvetica", 8)
        c.drawString(1.0 * inch, base - 82, "certified 16.5")
        c.drawString(3.0 * inch, base - 82, "actual 12.2")


def markdown_story(text: str) -> list:
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle(name="SmallBody", parent=styles["BodyText"], fontName="Helvetica", fontSize=8.5, leading=11, alignment=TA_LEFT, spaceAfter=5))
    styles.add(ParagraphStyle(name="SmallHead", parent=styles["Heading2"], fontName="Helvetica-Bold", fontSize=11, leading=14, spaceBefore=8, spaceAfter=5))
    styles.add(ParagraphStyle(name="TinyCode", parent=styles["Code"], fontName="Courier", fontSize=6.8, leading=8.4, leftIndent=10, spaceAfter=5))
    story: list = []
    in_code = False
    code_lines: list[str] = []
    for raw in text.splitlines():
        line = ascii_text(raw.rstrip())
        if line.startswith("```"):
            if in_code:
                wrapped = []
                for item in code_lines:
                    wrapped.extend(textwrap.wrap(item, 105, replace_whitespace=False) or [""])
                story.append(Preformatted("\n".join(wrapped), styles["TinyCode"]))
                code_lines = []
            in_code = not in_code
            continue
        if in_code:
            code_lines.append(line)
            continue
        if not line:
            story.append(Spacer(1, 3))
            continue
        if line.startswith("#"):
            level = len(line) - len(line.lstrip("#"))
            content = html.escape(line[level:].strip())
            story.append(Paragraph(content, styles["Title"] if level == 1 else styles["SmallHead"]))
            continue
        # Markdown markup is rendered as readable plain text, not interpreted as math.
        clean = re.sub(r"[`*_]", "", line)
        clean = html.escape(clean)
        story.append(Paragraph(clean, styles["SmallBody"]))
    return story


def footer(c: canvas.Canvas, doc) -> None:
    c.saveState()
    c.setFont("Helvetica", 7)
    c.drawString(0.65 * inch, 0.38 * inch, "Base-field p+1 weak fields | producer-run [pcc:unverified]")
    c.drawRightString(7.85 * inch, 0.38 * inch, f"page {doc.page}")
    c.restoreState()


def build_pdf() -> None:
    text = REPORT.read_text(encoding="utf-8")
    doc = SimpleDocTemplate(
        str(PDF),
        pagesize=letter,
        rightMargin=0.55 * inch,
        leftMargin=0.55 * inch,
        topMargin=0.55 * inch,
        bottomMargin=0.55 * inch,
        title="Base-field p+1 weak Solinas and pseudo-Mersenne fields",
        author="research producer",
    )
    story = [Diagram(), PageBreak()]
    story.extend(markdown_story(text))
    story.append(Spacer(1, 12))
    story.append(Paragraph("Visual source: BOUNDS.svg. Full Markdown source: REPORT.md.", getSampleStyleSheet()["BodyText"]))

    def make_canvas(*args, **kwargs):
        kwargs["pageCompression"] = 0
        kwargs["invariant"] = 1
        return canvas.Canvas(*args, **kwargs)

    doc.build(story, onFirstPage=footer, onLaterPages=footer, canvasmaker=make_canvas)
    data = PDF.read_bytes()
    # ReportLab's optional binary marker is not part of the xref structure.
    # Replace only high-bit bytes in the first 32 bytes, preserving offsets.
    prefix = bytearray(data[:32])
    for index, value in enumerate(prefix):
        if value >= 128:
            prefix[index] = ord(" ")
    data = bytes(prefix) + data[32:]
    bad = [(i, b) for i, b in enumerate(data) if b >= 128 or (b < 9 and b not in (0,))]
    if bad:
        raise RuntimeError(f"non-ASCII PDF byte at {bad[0][0]}: {bad[0][1]}")
    PDF.write_bytes(data)
    data.decode("ascii")


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(f"wrote {SVG.name} and {PDF.name}")
