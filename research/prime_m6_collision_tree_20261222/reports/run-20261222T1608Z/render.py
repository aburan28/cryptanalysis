#!/usr/bin/env python3
"""Render frozen development and holdout rows; no curve arithmetic."""

import json
from pathlib import Path

from reportlab.graphics import renderSVG
from reportlab.graphics.shapes import Drawing, Line, Polygon, Rect, String
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

HERE = Path(__file__).parent
ROWS = (json.loads((HERE / "../../screen-development.json").read_text())["rows"]
        + json.loads((HERE / "../../screen-holdout.json").read_text())["rows"])
NAVY = colors.HexColor("#16324f")
BLUE = colors.HexColor("#4d89b7")
PALE = colors.HexColor("#e9f1f7")
GREEN = colors.HexColor("#548f73")
RED = colors.HexColor("#9f4b4b")


def diagram():
    d = Drawing(520, 115)
    boxes = [
        ("N curve points", 0),
        ("K signed triples", 107),
        ("U sum buckets", 214),
        ("T - S lookup", 321),
        ("full-point replay", 428),
    ]
    for label, x in boxes:
        d.add(Rect(x + 2, 50, 96, 40, rx=5, ry=5, fillColor=PALE,
                   strokeColor=NAVY, strokeWidth=1))
        d.add(String(x + 50, 70, label, fontName="Helvetica", fontSize=8,
                     textAnchor="middle", fillColor=NAVY))
    for x in (100, 207, 314, 421):
        d.add(Line(x, 70, x + 8, 70, strokeColor=NAVY, strokeWidth=1.2))
        d.add(Polygon([x + 8, 70, x + 3, 73, x + 3, 67],
                      fillColor=NAVY, strokeColor=NAVY))
    d.add(String(260, 24, "Every bucket retains all K witness edges for disjoint-label checks",
                 fontName="Helvetica-Oblique", fontSize=9, textAnchor="middle",
                 fillColor=RED))
    return d


def graph():
    d = Drawing(520, 225)
    d.add(String(10, 207, "Canonical triple witnesses K and distinct full-point sums U",
                 fontName="Helvetica-Bold", fontSize=10, fillColor=NAVY))
    d.add(String(10, 191, "Count (full-point tuples); three development curves and untouched holdout",
                 fontName="Helvetica", fontSize=8, fillColor=NAVY))
    max_k = max(r["canonical_triples"] for r in ROWS)
    for j, row in enumerate(ROWS):
        x = 38 + j * 117
        for offset, key, fill in ((0, "canonical_triples", BLUE),
                                  (43, "distinct_full_sums", GREEN)):
            value = row[key]
            h = 128 * value / max_k
            d.add(Rect(x + offset, 37, 30, h, fillColor=fill, strokeColor=None))
            d.add(String(x + offset + 15, 42 + h, str(value), fontName="Helvetica-Bold",
                         fontSize=8, textAnchor="middle", fillColor=NAVY))
        d.add(String(x + 36, 22, f"r={row['r']}", fontName="Helvetica",
                     fontSize=8, textAnchor="middle", fillColor=NAVY))
    d.add(Rect(365, 196, 10, 10, fillColor=BLUE, strokeColor=None))
    d.add(String(379, 198, "K", fontName="Helvetica", fontSize=8, fillColor=NAVY))
    d.add(Rect(403, 196, 10, 10, fillColor=GREEN, strokeColor=None))
    d.add(String(417, 198, "U", fontName="Helvetica", fontSize=8, fillColor=NAVY))
    d.add(Line(37, 37, 504, 37, strokeColor=NAVY, strokeWidth=0.7))
    return d


styles = getSampleStyleSheet()
styles.add(ParagraphStyle(name="TitleX", parent=styles["Title"], fontName="Helvetica-Bold",
                          fontSize=15, leading=18, spaceAfter=8))
styles.add(ParagraphStyle(name="BodyX", parent=styles["BodyText"], fontSize=8.5,
                          leading=11.5, spaceAfter=6))
styles.add(ParagraphStyle(name="SmallX", parent=styles["BodyText"], fontSize=7.5,
                          leading=10, spaceAfter=5))
styles.add(ParagraphStyle(name="HeadX", parent=styles["Heading2"], fontSize=10,
                          leading=12, spaceBefore=6, spaceAfter=4))


def para(text, style="BodyX"):
    return Paragraph(text, styles[style])


flow = [
    para("Signed three-sum collision tree: untouched holdout", "TitleX"),
    para("Four fresh ordinary prime-field toy curves with coordinate-only Q and eight public source shifts each. The fourth candidate output was committed before exact support enumeration and same-Q cold rho. All 32 source-hit booleans agreed; rho recovered all four Q logs. [pcc:unverified]"),
    diagram(),
    Spacer(1, 5),
    graph(),
    para("Exact component costs", "HeadX"),
]

table_rows = [["r", "N", "K", "U", "exact p_rel", "N-row Fp", "rho Fp", "ratio"]]
for row in ROWS:
    table_rows.append([
        f"{row['r']:,}", str(row["n"]), f"{row['canonical_triples']:,}",
        f"{row['distinct_full_sums']:,}",
        f"{row['support_num']}/{row['support_den']}",
        f"{row['optimistic_n_row_fops']:,.0f}", f"{row['rho_fops']:,}",
        f"{row['optimistic_over_rho']:.1f}x",
    ])
table = Table(table_rows, colWidths=[46, 27, 40, 40, 79, 76, 64, 46])
table.setStyle(TableStyle([
    ("BACKGROUND", (0, 0), (-1, 0), NAVY),
    ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
    ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
    ("FONTSIZE", (0, 0), (-1, -1), 7),
    ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
    ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, PALE]),
    ("TOPPADDING", (0, 0), (-1, -1), 4),
    ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
]))
flow += [
    table,
    Spacer(1, 7),
    para("Fp counts M+S+A, including inversion exponentiation once, base lift/rejection work, table construction, source shifts and witness replay. The N-row value is setup + N times the eight-query mean divided by exact p_rel; independent rank is granted but not verified. Holdout peak RSS was 2.82 MB. [pcc:unverified]", "SmallX"),
    para("The explicit representation keeps and scans K=8*C(N,3) witnesses even when buckets share a sum. Thus its memory is Omega(N^3) and N-row relation scans are Omega(N^4/p_rel); at N proportional to r^(1/6), even p_rel=1 leaves an r^(2/3) scan term. This is scoped to the stored-witness architecture. No end-to-end ECDLP or security claim follows. [pcc:unverified]", "SmallX"),
    para("The untouched p=64007 holdout had r=63773, exact support 53319/63771, 2288 retained witness edges, and 2242 distinct sum buckets. Its optimistic N-row field work was 1,437,593 versus 30,712 for same-Q cold rho (46.81x). All claims are toy-only. [pcc:unverified]", "SmallX"),
    para("Frozen evidence: PROTOCOL.md, source-freeze.json, selection.json, development-freeze.json, holdout-freeze.json, candidate-*.json, audit-*.json, screen-development.json, screen-holdout.json and NEGATIVE_RESULTS.md in the study directory. Prior art: <link href='https://pure.tue.nl/ws/files/91158650/609.pdf'>Amadori et al.</link>; <link href='https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf'>Petit et al.</link>.", "SmallX"),
]


def footer(canvas, doc):
    canvas.setFont("Helvetica", 7)
    canvas.setFillColor(colors.HexColor("#777777"))
    canvas.drawString(42, 35, "Collision-tree holdout | toy-only scoped component negative")
    canvas.drawRightString(letter[0] - 42, 35, str(doc.page))


renderSVG.drawToFile(diagram(), str(HERE / "diagram.svg"))
renderSVG.drawToFile(graph(), str(HERE / "graph.svg"))
SimpleDocTemplate(str(HERE / "REPORT.pdf"), pagesize=letter,
                  rightMargin=42, leftMargin=42, topMargin=36,
                  bottomMargin=45).build(flow, onFirstPage=footer,
                                         onLaterPages=footer)
print(HERE / "REPORT.pdf")
