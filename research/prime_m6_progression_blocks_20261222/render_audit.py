#!/usr/bin/env python3
"""Render independent replay and directed exception receipt."""
import json
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE=Path(__file__).parent
rows=json.loads((HERE/'audit.json').read_text())['curves']
exc=json.loads((HERE/'exceptions.json').read_text())
out=HERE/'audit-receipt.pdf'
c=canvas.Canvas(str(out),pagesize=(612,792));c.setTitle('Independent progression-block audit')
navy,teal,light,muted=(HexColor(x) for x in ('#18304a','#087e8b','#eef6f7','#5b6876'))
c.setFillColor(navy);c.rect(0,750,612,42,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',16)
c.drawString(42,765,'PROGRESSION BLOCKS  /  INDEPENDENT AUDIT')
c.setFillColor(navy);c.setFont('Helvetica-Bold',18)
c.drawString(42,710,'All 4,096 sources replayed')
c.setFillColor(muted);c.setFont('Helvetica',10)
c.drawString(42,690,'Separate affine arithmetic recomputed exact supports and target hit truth.')
heads=[('p',42),('r',112),('T block/pair',185),('S block/pair',288),('hits block/pair',397),('wrong rejects',492)]
c.setFillColor(teal);c.rect(42,632,528,28,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',8)
for name,x in heads:c.drawString(x,642,name)
for i,row in enumerate(rows):
 y=600-42*i
 if i%2==0:c.setFillColor(light);c.rect(42,y-8,528,36,fill=1,stroke=0)
 c.setFillColor(navy);c.setFont('Helvetica',9)
 vals=[str(row['p']),str(row['r']),f"{row['T']['blocks']}/{row['T']['paired']}",
       f"{row['S']['blocks']}/{row['S']['paired']}",f"{row['hits']['blocks']}/{row['hits']['paired']}",
       str(row['wrong_scalar_rejects'])]
 for (_,x),v in zip(heads,vals):c.drawString(x,y+2,v)
c.setFillColor(navy);c.setFont('Helvetica-Bold',11);c.drawString(42,390,'Checks completed')
c.setFillColor(muted);c.setFont('Helvetica',10)
lines=[
 'Four full curve orders, generator orders, bases, SHA draws and 16 control logs.',
 '4,096 common masked source points and both arms\' exact full-point hit flags.',
 f"{sum(x['wrong_scalar_rejects'] for x in rows)} deliberately wrong scalar certificates rejected.",
 f"{exc['count']} directed exception controls passed on an auxiliary toy curve.",
 'Peak memory and producer Fp cost receipts remain distinct from this audit.',
 'Toy-only scoped negative; no candidate end-to-end solve or speed claim.'
]
for i,line in enumerate(lines):c.drawString(42,365-23*i,line)
c.setStrokeColor(teal);c.line(42,77,570,77)
c.setFont('Helvetica',8);c.drawString(42,61,'[pcc:unverified]  |  independent producer-code-free replay')
c.drawRightString(570,61,'1 / 1')
c.save();print(out)
