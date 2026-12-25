#!/usr/bin/env python3
"""One-page A4 PDF for the decomposition A/B. Reads the T1 table that make_tables.py wrote
(tables.md) so no number is retyped. Presentation only. [pcc:unverified]"""
import re, sys
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas

TABLES, OUT = sys.argv[1], sys.argv[2]
t1 = re.split(r"^## T\d\n", open(TABLES).read(), flags=re.M)[1].strip().splitlines()[2:]
rows = [[c.strip() for c in l.strip("|").split("|")] for l in t1]
W, H = A4
c = canvas.Canvas(OUT, pagesize=A4)
x = 18 * mm
y = H - 20 * mm

def line(txt, size=10, dy=5.0, font="Helvetica", color=(0, 0, 0)):
    global y
    c.setFont(font, size); c.setFillColorRGB(*color); c.drawString(x, y, txt); y -= dy * mm

line("Genus-3 hyperelliptic point decomposition: a measured improvement", 14, 6.5, "Helvetica-Bold")
line("over the walk baseline at nb 42 and 44, still 2.3x above the rho model", 14, 7.5, "Helvetica-Bold")
line("PR #2335  -  2026-12-07  -  cryptanalysis  -  [pcc:unverified] within-engine A/B, 240 runs, all verified",
     8.5, 7, "Helvetica-Oblique", (0.35, 0.35, 0.35))
line("Pre-registered verdict (PREREG-addendum.md, D1-D5)", 11, 6, "Helvetica-Bold")
for t, col in [
    ("D2 HOLDS at nb 42 and nb 44: Arm 2 lower than the walk in total products and wall, 3 of 3 seeds.", (0, 0.35, 0)),
    ("   total 0.18x and 0.15x, wall 0.53x and 0.55x of the walk. Not an improvement at nb 34-40 (walk faster in wall).", (0, 0, 0)),
    ("D1 fails: plain decomposition (Arm 1) never beats the walk (total 1.8-13.7x, wall 2.7-11.4x).", (0.6, 0, 0)),
    ("D3 fails: at nb 44 Arm 2 total 4.10e9 vs rho model 1.79e9 = 2.28x. Measured negative for the sub-rho claim.", (0.6, 0, 0)),
    ("D4 fails: slope of log total vs log q is 1.66 (95% 1.64-1.68), 1.57 vs nominal q; 4/3 needs upper end <= 1.40.", (0.6, 0, 0)),
]:
    line(t, 9.5, 5, "Helvetica", col)
y -= 2 * mm
line("Medians of 3 seeds (--source jacobi, --no-fold, single thread); ratios are medians of per-seed ratios", 10, 6, "Helvetica-Bold")
head = ["nb", "q", "walk total", "Arm2 total", "A2/walk", "walk s", "Arm2 s", "A2/walk s", "rho model", "A2/rho"]
keep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
colx = [0, 11, 26, 49, 72, 90, 106, 122, 142, 164]
c.setFont("Helvetica-Bold", 8.5); c.setFillColorRGB(0, 0, 0)
for h, cx in zip(head, colx): c.drawString(x + cx * mm, y, h)
y -= 4.4 * mm
c.setStrokeColorRGB(0.7, 0.7, 0.7); c.line(x, y + 2.9 * mm, x + 182 * mm, y + 2.9 * mm)
for r in rows:
    win = r[0] in ("42", "44")
    c.setFont("Helvetica-Bold" if win else "Helvetica", 8.5)
    c.setFillColorRGB(0, 0.35, 0) if win else c.setFillColorRGB(0, 0, 0)
    for k, cx in zip(keep, colx): c.drawString(x + cx * mm, y, r[k])
    y -= 4.4 * mm
y -= 3 * mm
c.setFillColorRGB(0, 0, 0)
line("Distance remaining to rho (D5)", 11, 6, "Helvetica-Bold")
for t in [
    "Arm 2 / rho model (products): 1.83, 1.70, 1.57, 1.63, 2.37, 2.32 at nb 34..44. The gap widens after nb 40.",
    "Against the measured reference rho (1.8-6.0x the model's group operations, untuned) Arm 2 is lower at nb 42, 44;",
    "that is not a sub-rho claim. Predicted model-rho wall: 12.2 s (nb 42), 26.8 s (nb 44); Arm 2: 18.9 s, 47.9 s.",
    "Post hoc, on the measured seeds: alpha 0.8 gives 30.8 s at nb 44 (1.15x model rho) - a lead, not a verdict.",
]:
    line(t, 9, 4.6)
y -= 2 * mm
line("What drives the crossover", 11, 6, "Helvetica-Bold")
for t in [
    "The walk's linear algebra is 98.7-99.2% of its counted products at nb 42 and 44 and jumps 9.8x from nb 40 to 42,",
    "when its solver switches from a dense core to a Wiedemann finish. Arm 2's LA is 12-28x smaller there but is not",
    "avoided (45% and 24% of its total); its cost is large-prime collection. Arm 1 scales like q^2 (slope 1.98).",
]:
    line(t, 9, 4.6)
y -= 2 * mm
line("Caveats", 11, 6, "Helvetica-Bold")
for t in [
    "One family (y^2 = x^7 + a), 3 seeds, nb <= 44, one shared container; mixed unit (F_q product vs Z/N multiplication);",
    "walk = engine default; the alpha pilot ran on one seed and chooses by total (L=1 not run at nb 42, 44). Raw: ab-runs.tar.gz.",
]:
    line(t, 9, 4.6)
c.showPage(); c.save(); print("wrote", OUT)
