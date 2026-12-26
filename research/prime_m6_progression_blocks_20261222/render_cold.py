#!/usr/bin/env python3
"""Render 32 cold candidate correctness recoveries with same-Q controls."""
import json
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE=Path(__file__).parent
raw=json.loads((HERE/'cold-candidate-controls.json').read_text())
ctrl=json.loads((HERE/'controls.json').read_text())
lookup={(x['p'],x['target_index'],x['arm']):x for x in raw}
out=HERE/'cold-candidate-receipt.pdf'
c=canvas.Canvas(str(out),pagesize=(612,792));c.setTitle('Cold natural-target candidate recoveries')
navy,teal,light,muted=(HexColor(x) for x in ('#18304a','#087e8b','#eef6f7','#5b6876'))
c.setFillColor(navy);c.rect(0,750,612,42,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',16)
c.drawString(42,765,'PROGRESSION BLOCKS  /  COLD RECOVERY')
c.setFillColor(navy);c.setFont('Helvetica-Bold',18)
c.drawString(42,710,'Both arms recovered 16 natural logs')
c.setFillColor(muted);c.setFont('Helvetica',10)
c.drawString(42,690,'Fresh base/table for every target; first-hit continuation is correctness-only.')
heads=[('p',42),('Q',100),('block probes',138),('block Fp',218),('pair probes',310),('pair Fp',389),('BSGS Fp',476)]
c.setFillColor(teal);c.rect(42,646,528,26,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',8)
for name,x in heads:c.drawString(x,655,name)
for i,z in enumerate(ctrl):
 p,q=z['p'],z['target_index'];b=lookup[p,q,'blocks'];v=lookup[p,q,'paired']
 y=625-27*i
 if i%2==0:c.setFillColor(light);c.rect(42,y-6,528,25,fill=1,stroke=0)
 c.setFillColor(navy);c.setFont('Helvetica',8)
 vals=[str(p),str(q),str(b['probes']),f"{b['total_fp_ops']:,}",str(v['probes']),
       f"{v['total_fp_ops']:,}",f"{sum(z['bsgs']['fp_ops'].values()):,}"]
 for (_,x),text in zip(heads,vals):c.drawString(x,y+3,text)
c.setFillColor(muted);c.setFont('Helvetica',8)
c.drawString(42,137,'Same-Q rho is recorded in controls.json; BSGS is the stronger toy baseline.')
c.drawString(42,123,'Full first-hit/miss-prefix replay is separate from this producer receipt.')
c.setStrokeColor(teal);c.line(42,77,570,77)
c.drawString(42,61,'[pcc:unverified]  |  after primary output freeze; no speed claim')
c.drawRightString(570,61,'1 / 1')
c.save();print(out)
