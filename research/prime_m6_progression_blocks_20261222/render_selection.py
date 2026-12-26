#!/usr/bin/env python3
"""Render the frozen selection receipt; it contains no probe outcomes."""
import json
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE = Path(__file__).parent
rows = json.loads((HERE / 'selection.json').read_text())['selection']
out = HERE / 'selection-receipt.pdf'
c = canvas.Canvas(str(out), pagesize=(612, 792))
c.setTitle('Frozen progression-block selection receipt')
navy, teal, muted = HexColor('#18304a'), HexColor('#087e8b'), HexColor('#5b6876')
c.setFillColor(navy); c.rect(0, 750, 612, 42, fill=1, stroke=0)
c.setFillColor(HexColor('#ffffff')); c.setFont('Helvetica-Bold', 16)
c.drawString(42, 765, 'PROGRESSION BLOCKS  /  FROZEN SELECTION')
c.setFillColor(navy); c.setFont('Helvetica-Bold', 18)
c.drawString(42, 712, 'Four fresh ordinary toy curves')
c.setFillColor(muted); c.setFont('Helvetica', 10)
c.drawString(42, 692, 'Committed before candidate probes. Development rungs 1-3; final holdout rung 4.')
c.drawString(42, 677, 'Protocol: research/prime_m6_progression_blocks_20261222/PROTOCOL.md')
headers = [('role',42),('p',105),('A',170),('B',205),('r',245),('L',320),('N',355),('candidates',390),('FactorDB',490)]
c.setFillColor(teal); c.rect(42, 625, 528, 28, fill=1, stroke=0)
c.setFillColor(HexColor('#ffffff')); c.setFont('Helvetica-Bold', 9)
for name,x in headers: c.drawString(x, 635, name)
for idx,row in enumerate(rows):
    y=597-39*idx
    if idx%2==0: c.setFillColor(HexColor('#eef6f7')); c.rect(42,y-10,528,36,fill=1,stroke=0)
    c.setFillColor(navy); c.setFont('Helvetica', 10)
    vals=['holdout' if idx==3 else 'dev '+str(idx+1),str(row['p']),str(row['a']),str(row['b']),str(row['r']),str(row['L']),str(row['N']),str(len(row['curve_trail'])),'P / P']
    for (_,x),v in zip(headers,vals): c.drawString(x,y+2,v)
c.setFillColor(navy); c.setFont('Helvetica-Bold', 11)
c.drawString(42, 404, 'Custody and interpretation')
c.setFillColor(muted); c.setFont('Helvetica', 10)
for i,line in enumerate([
    'Each group order was queried in FactorDB before accepting primality.',
    'Four targets per curve came from coordinate-only SHA x/sign streams.',
    'Each target has 256 frozen public masks shared by both candidate arms.',
    'No target scalar, candidate hit, or performance result appears in this receipt.',
    'Every selected curve has full prime order r, r != p, and r != p + 1.'
]): c.drawString(42,382-19*i,line)
c.setStrokeColor(teal); c.line(42,77,570,77)
c.setFillColor(muted); c.setFont('Helvetica',8)
c.drawString(42,61,'[pcc:unverified]  |  selection-only evidence  |  2026-12-22')
c.drawRightString(570,61,'1 / 1')
c.save()
print(out)
