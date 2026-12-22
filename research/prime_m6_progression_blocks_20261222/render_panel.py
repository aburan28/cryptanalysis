#!/usr/bin/env python3
"""Render the cost/yield panel for one frozen phase."""
import argparse
import json
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE = Path(__file__).parent
parser = argparse.ArgumentParser()
parser.add_argument('--phase', choices=('dev', 'holdout'), required=True)
phase = parser.parse_args().phase
rows = json.loads((HERE / f'candidate-{phase}.json').read_text())['curves']
out = HERE / f'candidate-{phase}.pdf'
c = canvas.Canvas(str(out), pagesize=(612,792))
c.setTitle(f'Progression-block {phase} cost/yield screen')
navy, teal, light, muted = (HexColor(x) for x in ('#18304a','#087e8b','#eef6f7','#5b6876'))
c.setFillColor(navy); c.rect(0,750,612,42,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff')); c.setFont('Helvetica-Bold',16)
c.drawString(42,765, f'PROGRESSION BLOCKS  /  {phase.upper()} SCREEN')
c.setFillColor(navy); c.setFont('Helvetica-Bold',18)
c.drawString(42,710,'Triple keys versus six-sum coverage')
c.setFillColor(muted); c.setFont('Helvetica',10)
c.drawString(42,690,'Exact support S, relation probability S/r, and full-Fp-operation one-hit proxy.')
heads=[('r / L',42),('arm',125),('T',210),('S',257),('S/r',320),('hits / 1024',390),('one hit Fp',478)]
c.setFillColor(teal); c.rect(42,634,528,28,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff')); c.setFont('Helvetica-Bold',9)
for name,x in heads:c.drawString(x,644,name)
for idx,row in enumerate(rows):
 for j,arm in enumerate(('blocks','paired')):
  y=603-72*idx-30*j
  if idx%2==0:c.setFillColor(light);c.rect(42,y-8,528,28,fill=1,stroke=0)
  z=row['arms'][arm]
  vals=[f"{row['r']} / {row['L']}" if j==0 else '',arm,str(z['T']),str(z['S']),f"{z['p_rel']:.5f}",str(z['hits']),f"{z['optimistic_one_hit_fp_ops']:,.0f}"]
  c.setFillColor(navy);c.setFont('Helvetica',9)
  for (_,x),v in zip(heads,vals):c.drawString(x,y,v)
low=603-72*len(rows)-33
c.setFillColor(navy);c.setFont('Helvetica-Bold',11);c.drawString(42,low,'Interpretation')
c.setFillColor(muted);c.setFont('Helvetica',10)
lines=[
 'Three blocks of L consecutive known scalars use at most 10(3L-2) triple keys.',
 'Their six-sum support is at most 28(6L-5); misses remain charged.',
 'Even free membership has a one-hit source-probe floor r/S = Omega(r/L).',
 'At L = Theta(r^(1/6)), that floor is Omega(r^(5/6)).',
 'This is a toy component screen, not a candidate end-to-end solver.'
]
for i,line in enumerate(lines):c.drawString(42,low-24-18*i,line)
c.setStrokeColor(teal);c.line(42,77,570,77)
c.setFillColor(muted);c.setFont('Helvetica',8)
c.drawString(42,61,'[pcc:unverified]  |  frozen protocol; coordinate-only natural targets')
c.drawRightString(570,61,'1 / 1')
c.save()
print(out)
