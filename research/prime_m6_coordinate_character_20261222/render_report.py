#!/usr/bin/env python3
"""Render the frozen checksum screen as a compact PDF and SVG."""
import csv
from collections import defaultdict
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

HERE=Path(__file__).resolve().parent
rows=list(csv.DictReader((HERE/'summary.csv').open()))
groups=defaultdict(list)
for row in rows:groups[(int(row['p']),int(row['B']))].append(row)

styles=getSampleStyleSheet();story=[]
story.append(Paragraph('Native-field x-character six-sum screen',styles['Title']))
story.append(Paragraph('Scoped negative: an x-only multiplicative character is trivial on an odd-prime-order elliptic group. The nontrivial checksum retained 33 of 383,272 true canonical six-tuples in 64 frozen toy arms; 44 arms retained no useful point. [pcc:unverified]',styles['BodyText']))
story.append(Spacer(1,12))
data=[['field p','B','true tuples','retained','S total','T total','zero T']]
for (p,B),v in sorted(groups.items()):
    data.append([str(p),str(B),f"{sum(int(x['canonical']) for x in v):,}",
                 str(sum(int(x['true_tuple_retained']) for x in v)),
                 f"{sum(int(x['S']) for x in v):,}",
                 str(sum(int(x['T']) for x in v)),
                 f"{sum(x['T']=='0' for x in v)}/8"])
t=Table(data,repeatRows=1,colWidths=[63,36,82,67,68,62,55])
t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#1e3554')),
 ('TEXTCOLOR',(0,0),(-1,0),colors.white),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.whitesmoke,colors.white]),
 ('GRID',(0,0),(-1,-1),0.25,colors.HexColor('#aab8c9')),('FONTSIZE',(0,0),(-1,-1),8.5),
 ('BOTTOMPADDING',(0,0),(-1,-1),5)]))
story.append(t);story.append(Spacer(1,12))
story.append(Paragraph('The holdout is p=91867. All 16 coordinate-only target logs were recovered from cold start by an exact 3+3 control and both same-Q rho implementations. An independent affine-law replay checked all 64 arms and both rho step sequences. Filtered recovery is absent when T=0. [pcc:unverified]',styles['BodyText']))
story.append(Spacer(1,10))
story.append(Paragraph('With T retained full points, uniform shifted-source yield is exactly T/r and expected independent probes are r/T; T=0 gives infinite probes. Explicit six-multiset enumeration costs Theta(B^6)=Theta(r) at B=Theta(r^(1/6)), versus Theta(B^3)=Theta(sqrt(r)) direct 3+3 entries. These architecture bounds do not exclude other coordinate circuits. [pcc:unverified]',styles['BodyText']))
story.append(Spacer(1,10))
story.append(Paragraph('FactorDB recheck 2026-12-22 18:28:07 UTC: each listed p and r had status P, fid equal to the integer. Full Fp M/S/A/I vectors, false positives, peak memory, freezes and limits appear in REPORT.md and raw JSON/CSV. Claims remain [pcc:unverified].',styles['BodyText']))
SimpleDocTemplate(str(HERE/'REPORT.pdf'),pagesize=letter,leftMargin=44,rightMargin=44,topMargin=42,bottomMargin=40).build(story)

W,H=730,360
parts=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" aria-label="Exact six-tuple retention by field and factor-base size">',
 '<rect width="730" height="360" fill="white"/>',
 '<text x="50" y="28" font-family="sans-serif" font-size="17" fill="#1e3554">True six-tuples retained by x checksum</text>',
 '<text x="50" y="48" font-family="sans-serif" font-size="11" fill="#5b6d83">Counts over eight independent bases; each bar is a full frozen arm group.</text>']
for j,((p,B),v) in enumerate(sorted(groups.items())):
    retained=sum(int(x['true_tuple_retained']) for x in v)
    x=55+j*82
    h=220*retained/14
    color='#e28a3a' if p==91867 else '#3e74aa'
    parts.append(f'<rect x="{x}" y="{280-h:.2f}" width="45" height="{h:.2f}" fill="{color}"/>')
    parts.append(f'<text x="{x+22}" y="{270-h:.2f}" text-anchor="middle" font-family="sans-serif" font-size="12">{retained}</text>')
    parts.append(f'<text x="{x+22}" y="299" text-anchor="middle" font-family="sans-serif" font-size="10">{p}</text>')
    parts.append(f'<text x="{x+22}" y="314" text-anchor="middle" font-family="sans-serif" font-size="10">B={B}</text>')
parts.append('<path d="M45 280H715" stroke="#65788e" stroke-width="1"/>')
parts.append('<text x="50" y="343" font-family="sans-serif" font-size="10" fill="#5b6d83">Orange: family-disjoint holdout. Counts are toy-only; zero does not imply a universal zero probability.</text></svg>')
(HERE/'support.svg').write_text('\n'.join(parts)+'\n')
print('Rendered REPORT.pdf and support.svg')
