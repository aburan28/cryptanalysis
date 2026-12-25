#!/usr/bin/env python3
"""Render the exact sampled-tree component gate as a one-page PDF."""
import json
import math
from pathlib import Path
from reportlab.lib import colors
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
ROWS = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
OUT = HERE / "REPORT.pdf"
c = canvas.Canvas(str(OUT), pagesize=(612, 792))
c.setTitle("Memory-bounded 3+3 relation tree - exact component gate")

def label(x, y, s, size=10, bold=False, color=colors.HexColor("#13293d")):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    c.drawString(x, y, s)

c.setFillColor(colors.HexColor("#edf4f6"))
c.rect(0, 682, 612, 110, stroke=0, fill=1)
label(44, 751, "Memory-bounded 3+3 collision tree", 18, True)
label(44, 728, "Prime-field six-summand component gate", 11)
label(44, 707, "Exact full-group eligible-source coverage; four ordinary toy curves", 9)

label(44, 650, "Frozen mechanism", 12, True)
label(44, 633, "K = floor(r^(1/3)) sampled triples on each side; full-point hash lookup.", 9)
label(44, 618, "D distinct eligible six-sums, p_rel = D/(r - 1 - N).", 9)
label(44, 603, "Optimistic cost = N(1 - p_rel)K/p_rel; setup and verification granted free.", 9)

headers = ["r", "N", "K", "D", "p_rel", "cost / sqrt(r)"]
xs = [48, 135, 184, 230, 315, 425]
c.setFillColor(colors.HexColor("#153b52"))
c.roundRect(44, 549, 524, 31, 6, stroke=0, fill=1)
for x, h in zip(xs, headers):
    label(x, 561, h, 9, True, colors.white)
for i, row in enumerate(ROWS):
    y = 525 - 32 * i
    if i % 2 == 0:
        c.setFillColor(colors.HexColor("#f1f6f7"))
        c.rect(44, y - 9, 524, 29, stroke=0, fill=1)
    vals = [f"{row['r']:,}", str(row["n"]), str(row["k"]),
            f"{row['distinct_support']:,}", f"{row['p_rel']:.4f}",
            f"{row['optimistic_over_sqrt_r']:.1f}x"]
    for x, v in zip(xs, vals):
        label(x, y, v, 10, False)

label(44, 377, "Why this tree misses the cold cube-root target", 12, True)
for j, line in enumerate([
    "D <= K^2, so p_rel <= K^2/(r - 1 - N). Every failed query scans K triples.",
    "For N = Theta(r^(1/6)) and K = Theta(r^(1/3)), optimistic N-row work",
    "is Omega(r^(5/6)), even before construction, rank, descent or verification.",
    "The four observed cost ratios are 138.5x to 374.1x the square-root scale.",
]):
    label(44, 352 - 17*j, line, 9)

label(44, 267, "Validation and scope", 12, True)
for j, line in enumerate([
    "Separate Sage group-law replay agrees on 4/4 curve orders and exact supports.",
    "Full-point signs and disjoint labels are enforced. Fixed coordinate Q fails",
    "on all four rungs; counted query scans cost 345 to 3,600 Fp M+S+A.",
    "This rejects only an oblivious sampled 3+3 table scan. It does not bound",
    "Q-adaptive implicit algebraic circuits or establish ECDLP performance.",
]):
    label(44, 243 - 17*j, line, 9)

c.setStrokeColor(colors.HexColor("#bed2d8"))
c.line(44, 117, 568, 117)
label(44, 99, "Protocol, raw rows, source, and negative ledger: PR #3279", 8)
label(44, 84, "Toy-only component gate | pcc:unverified | 2026-12-22 UTC", 8)
c.showPage()
c.save()
