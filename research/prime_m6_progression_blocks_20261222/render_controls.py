#!/usr/bin/env python3
"""Render cold same-target BSGS/rho control receipts."""
import json
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE=Path(__file__).parent
rows=json.loads((HERE/'controls.json').read_text())
out=HERE/'controls-receipt.pdf'
c=canvas.Canvas(str(out),pagesize=(612,792))
c.setTitle('Cold natural-target control receipts')
navy,teal,light,muted=(HexColor(x) for x in ('#18304a','#087e8b','#eef6f7','#5b6876'))
c.setFillColor(navy);c.rect(0,750,612,42,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',16)
c.drawString(42,765,'PROGRESSION BLOCKS  /  COLD CONTROLS')
c.setFillColor(navy);c.setFont('Helvetica-Bold',18)
c.drawString(42,710,'All 16 natural logs recovered')
c.setFillColor(muted);c.setFont('Helvetica',10)
c.drawString(42,690,'Independent cold BSGS and 32-jump negation-aware rho on each same Q.')
heads=[('p',42),('Q',105),('log',160),('BSGS Fp ops',245),('rho Fp ops',355),('rho retry',480)]
c.setFillColor(teal);c.rect(42,646,528,26,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',9)
for name,x in heads:c.drawString(x,655,name)
for i,row in enumerate(rows):
 y=625-27*i
 if i%2==0:c.setFillColor(light);c.rect(42,y-6,528,25,fill=1,stroke=0)
 c.setFillColor(navy);c.setFont('Helvetica',9)
 vals=[str(row['p']),str(row['target_index']),str(row['bsgs']['log']),
       f"{sum(row['bsgs']['fp_ops'].values()):,}",f"{sum(row['rho32']['fp_ops'].values()):,}",str(row['rho32']['retry'])]
 for (_,x),v in zip(heads,vals):c.drawString(x,y+3,v)
c.setFillColor(muted);c.setFont('Helvetica',8)
c.drawString(42,137,'Both controls include setup, retries, inversions and final [log]G = Q verification.')
c.drawString(42,123,'BSGS is the stronger toy control in this panel; no candidate speed claim follows.')
c.setStrokeColor(teal);c.line(42,77,570,77)
c.drawString(42,61,'[pcc:unverified]  |  coordinate-only Q; cold per target')
c.drawRightString(570,61,'1 / 1')
c.save();print(out)
