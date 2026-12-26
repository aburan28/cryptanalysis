#!/usr/bin/env python3
"""Render one-page row-root output/yield gate from frozen raw rows."""
import json
from pathlib import Path
from reportlab.lib import colors
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
ROWS = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
OUT = HERE / "REPORT.pdf"
c = canvas.Canvas(str(OUT), pagesize=(612, 792))
c.setTitle("Target-dependent row-resultant root reporter - component gate")


def label(x, y, value, size=10, bold=False, color=colors.HexColor("#142b3d")):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    c.drawString(x, y, value)


c.setFillColor(colors.HexColor("#edf4f6"))
c.rect(0, 681, 612, 111, stroke=0, fill=1)
label(44, 749, "Row-resultant root reporter", 19, True)
label(44, 726, "Prime-field six-summand component gate", 11)
label(44, 706, "Target-dependent polynomial; exact natural source law", 9)

label(44, 652, "Frozen mechanism", 12, True)
label(44, 633, "M distinct full pair sums; translate by coordinate-only Q.", 9)
label(44, 617, "Factor one resultant per row, output all rational x roots, hash against pairs.", 9)
label(44, 601, "Eligible p_rel = distinct six-sum support / (r - 1 - N).", 9)

headers = ["r", "N", "M", "D6", "row roots", "floor / sqrt(r)"]
xs = [48, 135, 183, 231, 306, 421]
c.setFillColor(colors.HexColor("#153b52"))
c.roundRect(44, 547, 524, 30, 6, stroke=0, fill=1)
for x, h in zip(xs, headers):
    label(x, 558, h, 9, True, colors.white)
for i, row in enumerate(ROWS):
    y = 524 - 32*i
    if i % 2 == 0:
        c.setFillColor(colors.HexColor("#f1f6f7"))
        c.rect(44, y - 9, 524, 29, stroke=0, fill=1)
    vals = [f"{row['r']:,}", str(row["n"]), str(row["pair_distinct_full"]),
            f"{row['six_support']:,}", f"{row['root_outputs']:,}",
            f"{row['optimistic_over_sqrt_r']:,.1f}x"]
    for x, value in zip(xs, vals):
        label(x, y, value, 10)

label(44, 374, "Output-versus-coverage obstruction", 12, True)
for j, line in enumerate([
    "Per target, each row exposes at least ceil((M - 2)/2) finite rational roots.",
    "All rows output L >= (M - 1)ceil((M - 2)/2) roots; p_rel <= M^3/(r - 1 - N).",
    "At N = Theta(r^(1/6)), M <= N^2, the optimistic N-row work is",
    "Omega(r^(5/6)) even with free resultant construction and factorization.",
]):
    label(44, 350 - 17*j, line, 9)

label(44, 265, "Validation and scope", 12, True)
for j, line in enumerate([
    "Separate Sage group arithmetic matches all four supports and root counts.",
    "An actual first-rung resultant has degree 56 and exactly the predicted",
    "55 distinct rational roots. Full-point sign and disjoint labels are checked.",
    "This rejects full row-root output, not compressed cross-row algebra.",
    "No cold DLP recovery, matched rho or end-to-end performance claim.",
]):
    label(44, 242 - 17*j, line, 9)

c.setStrokeColor(colors.HexColor("#bed2d8"))
c.line(44, 116, 568, 116)
label(44, 98, "Protocol, raw rows, algebraic audit and negative ledger: PR #3284", 8)
label(44, 83, "Toy-only component gate | pcc:unverified | 2026-12-22 UTC", 8)
c.showPage()
c.save()
