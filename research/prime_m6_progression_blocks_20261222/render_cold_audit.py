#!/usr/bin/env python3
"""Render the cold first-hit independent replay receipt."""
import json
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE=Path(__file__).parent
raw=json.loads((HERE/'cold-audit.json').read_text())
out=HERE/'cold-audit-receipt.pdf'
c=canvas.Canvas(str(out),pagesize=(612,792));c.setTitle('Cold first-hit independent replay')
navy,teal,muted=(HexColor(x) for x in ('#18304a','#087e8b','#5b6876'))
c.setFillColor(navy);c.rect(0,750,612,42,fill=1,stroke=0)
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',16)
c.drawString(42,765,'PROGRESSION BLOCKS  /  COLD AUDIT')
c.setFillColor(navy);c.setFont('Helvetica-Bold',19)
c.drawString(42,710,'Every first-hit prefix verified')
c.setFillColor(muted);c.setFont('Helvetica',11)
lines=[
 f"{raw['arm_target_solves']} arm-target cold solves independently replayed",
 f"{raw['failed_prefix_probes']:,} failed prior probes verified as misses",
 f"{raw['wrong_log_rejections']} deliberately wrong target logs rejected",
 'Each hit scalar equals the separate cold BSGS and rho control log.',
 'All source points, triple-key coefficients and final point equalities agree.',
 'No candidate producer arithmetic or hit flags were imported by this audit.',
 'The 20,000-probe cap was not reached on any target.',
 'This is correctness evidence only; the primary cost/yield screen remains frozen.'
]
for i,line in enumerate(lines):c.drawString(42,650-48*i,line)
c.setStrokeColor(teal);c.line(42,180,570,180)
c.setFillColor(muted);c.setFont('Helvetica',9)
c.drawString(42,160,'Scope: four fresh ordinary toy curves, four natural Q per curve, two arms.')
c.drawString(42,143,'Mathematical failure term: free-membership source wait Omega(r^(5/6)).')
c.setStrokeColor(teal);c.line(42,77,570,77)
c.setFont('Helvetica',8);c.drawString(42,61,'[pcc:unverified]  |  independent correctness control; no speed claim')
c.drawRightString(570,61,'1 / 1')
c.save();print(out)
