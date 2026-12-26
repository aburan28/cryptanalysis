#!/usr/bin/env python3
"""Render the frozen operation census as a one-page PDF receipt."""
import json
import math
from pathlib import Path
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
ROWS = [json.loads(x) for x in (HERE / "results.jsonl").read_text().splitlines()]
OUT = HERE / "REPORT.pdf"

c = Canvas(str(OUT), pagesize=(612, 792))
c.setTitle("Affine Semaev substitution: six-summand component screen")
navy = HexColor("#172A46")
teal = HexColor("#0D766F")
gray = HexColor("#516173")
light = HexColor("#E8F1F0")

c.setFillColor(navy)
c.rect(0, 740, 612, 52, fill=1, stroke=0)
c.setFillColor(HexColor("#FFFFFF"))
c.setFont("Helvetica-Bold", 18)
c.drawString(40, 758, "Affine Semaev substitution")
c.setFont("Helvetica", 10)
c.setFillColor(gray)
c.drawString(40, 719, "Six-summand prime-field component screen | 22 Dec 2026")

c.setFillColor(teal)
c.setFont("Helvetica-Bold", 13)
c.drawString(40, 684, "Decision: scoped negative for the full-grid evaluator")
c.setFillColor(navy)
c.setFont("Helvetica", 10)
c.drawString(40, 666, "The affine-expanded sparse S3 circuit uses 95 Fp operations per cell;")
c.drawString(40, 652, "the direct formula uses 17. All four optimistic relation gates fail.")

headers = ["r", "N", "grid cells", "p_rel", "direct Fp", "affine Fp", "gate / sqrt(r)"]
xs = [43, 102, 139, 219, 294, 383, 472]
c.setFillColor(light)
c.rect(38, 610, 536, 25, fill=1, stroke=0)
c.setFillColor(navy)
c.setFont("Helvetica-Bold", 8)
for x, label in zip(xs, headers):
    c.drawString(x, 619, label)
c.setFont("Helvetica", 8)
for i, row in enumerate(ROWS):
    y = 592 - 27*i
    values = [f"{row['r']:,}", str(row['n']), f"{row['grid_triples']:,}",
              f"{100*row['p_rel']:.3f}%", f"{row['direct_full_grid_fp']:,}",
              f"{row['affine_full_grid_fp']:,}",
              f"{row['optimistic_n_success_over_sqrt_r']/1e6:.2f}m"]
    for x, value in zip(xs, values):
        c.drawString(x, y, value)
    c.setStrokeColor(HexColor("#D9E1E7"))
    c.line(38, y-9, 574, y-9)

c.setFillColor(navy)
c.setFont("Helvetica-Bold", 11)
c.drawString(40, 466, "Optimistic gate ratio (log scale)")
maxlog = math.log10(max(x["optimistic_n_success_over_sqrt_r"] for x in ROWS))
for i, row in enumerate(ROWS):
    y = 436 - 35*i
    value = row["optimistic_n_success_over_sqrt_r"]
    width = 300 * math.log10(value) / maxlog
    c.setFillColor(teal)
    c.roundRect(92, y, width, 13, 3, fill=1, stroke=0)
    c.setFillColor(gray)
    c.setFont("Helvetica", 9)
    c.drawString(40, y+2, f"r={row['r']:,}")
    c.drawString(405, y+2, f"{value/1e6:.2f} million x")

c.setFillColor(navy)
c.setFont("Helvetica-Bold", 11)
c.drawString(40, 276, "Algebra and cost boundary")
c.setFont("Helvetica", 9)
lines = [
    "Nonzero affine slopes preserve individual polynomial degree. S3 remains",
    "multidegree (2,2,2); its support grows from 13 to 23 monomials here.",
    "The six-variable S7 degree remains 32 in each base variable.",
    "The explicit full grid has m^2*t = Theta(N^6) cells when m,t=Theta(N^2).",
    "Collecting N relations costs Theta(N^7 / p_rel) in this architecture.",
    "Pair/root storage is Theta(N^2); recovery, LA and descent are granted free",
    "in this optimistic gate. The result is toy-only and not an ECDLP solve.",
]
for i, line in enumerate(lines):
    c.drawString(40, 256-15*i, line)

c.setStrokeColor(HexColor("#D9E1E7"))
c.line(40, 90, 572, 90)
c.setFillColor(gray)
c.setFont("Helvetica", 8)
c.drawString(40, 75, "Frozen source: 02bee50bed91 | Independent Sage: first two rungs")
c.drawString(40, 62, "Raw SHA-256: 4bb6a880e9f6f880... | Status: component negative [pcc:unverified]")
c.drawRightString(572, 42, "1 / 1")
c.showPage()
c.save()
print(OUT)
