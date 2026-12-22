#!/usr/bin/env python3
"""One-page quotient-algebra selector and cost gate."""
import json
from pathlib import Path
from reportlab.lib import colors
from reportlab.pdfgen import canvas

HERE=Path(__file__).resolve().parent
ROWS=[json.loads(line) for line in (HERE/'results.jsonl').read_text().splitlines()]
c=canvas.Canvas(str(HERE/'REPORT.pdf'),pagesize=(612,792))
c.setTitle('Quotient-algebra six-summand selector gate')
def label(x,y,s,size=10,bold=False,color=colors.HexColor('#142b3d')):
 c.setFillColor(color);c.setFont('Helvetica-Bold' if bold else 'Helvetica',size);c.drawString(x,y,s)
c.setFillColor(colors.HexColor('#edf4f6'));c.rect(0,681,612,111,stroke=0,fill=1)
label(44,749,'Quotient-algebra null-vector selector',18,True)
label(44,726,'Prime-field six-summand component gate',11)
label(44,706,'Exact natural support and one dense matvec; four ordinary toys',9)
label(44,650,'Mechanism',12,True)
for j,s in enumerate([
 'Multiplication by H_Q in Fp[U,X]/(P_S(U),P_S(X)) has dimension d=m^2.',
 'A zero eigenvalue detects an x-only S3 cell, not a verified six-label relation.',
 'Natural p_rel counts eligible full-point six-distinct-label targets.',
]):label(44,630-17*j,s,9)
xs=[48,119,157,209,281,370,456]
headers=['r','N','d','valid','selected','precision','matvec / sqrt(r)']
c.setFillColor(colors.HexColor('#153b52'));c.roundRect(44,535,524,30,6,stroke=0,fill=1)
for x,h in zip(xs,headers):label(x,546,h,8,True,colors.white)
for i,row in enumerate(ROWS):
 y=512-32*i
 if i%2==0:
  c.setFillColor(colors.HexColor('#f1f6f7'));c.rect(44,y-9,524,29,stroke=0,fill=1)
 s=row['selector'];vals=[f"{row['r']:,}",str(row['n']),f"{row['quotient_dimension']:,}",f"{row['six_support']:,}",f"{s['selected']:,}",f"{100*s['selector_precision']:.2f}%",f"{row['optimistic_matvec_over_sqrt_r']:,.0f}x"]
 for x,v in zip(xs,vals):label(x,y,v,9)
label(44,360,'Observed decision',12,True)
for j,s in enumerate([
 'The selector marks 80.5-88.9% of eligible targets; valid precision is 0.8-4.0%.',
 'All four fixed coordinate-only Q miss true relations but have zero H_Q cells.',
 'One full dense vector needs d field words and d Fp multiplications per Q.',
 'At m=Theta(N^2), N=Theta(r^(1/6)), this route costs Omega(r^(5/6))',
 'for N successes if the observed pair-x scale persists.',
]):label(44,338-18*j,s,9)
label(44,232,'Verification and scope',12,True)
for j,s in enumerate([
 'Sage replay: first two exact supports and six actual resultants.',
 'Cold Fp ledger includes selection, pair sums, P_S, F_Q, grid and matvec.',
 'Toy-only component negative; other compressed circuits remain open.',
 'No cold ECDLP solve or matched-rho performance claim.',
]):label(44,211-18*j,s,9)
label(44,72,'Source: PROTOCOL.md, results.jsonl, sage_audit.jsonl, REPORT.md',8)
label(44,55,'Frozen source ecf769f2a3a2  |  2026-12-22 UTC',8)
c.save()
