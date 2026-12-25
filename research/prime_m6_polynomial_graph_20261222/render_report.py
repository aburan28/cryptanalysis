#!/usr/bin/env python3
"""Render the benchmark summary PDF and source-support SVG."""
import csv
import html
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

HERE=Path(__file__).resolve().parent
rows=list(csv.DictReader((HERE/'summary.csv').open()))
primary=[x for x in rows if int(x['B'])=={'1237':4,'5003':5,'20011':6,'80021':7}[x['p']]]
styles=getSampleStyleSheet(); story=[]
story.append(Paragraph('Polynomial graph six-sum ECDLP screen',styles['Title']))
story.append(Paragraph('Scoped negative: an explicit dictionary of S useful points costs at least S entries and r/S independent uniform source probes. Its optimistic total is Omega(S+r/S), at least Omega(sqrt(r)). This does not address implicit membership circuits. [pcc:unverified]',styles['BodyText']))
story.append(Spacer(1,12))
data=[['p','degree','B','S','p_rel','no-scan gate','cold steps']]
for x in primary:
    data.append([x['p'],x['d'],x['B'],x['S'],f"{float(x['p_rel']):.4g}",f"{float(x['gate_without_scan_field_ops']):,.0f}",x['cold_steps']])
t=Table(data,repeatRows=1,colWidths=[54,52,38,54,74,94,70]);t.setStyle(TableStyle([
    ('BACKGROUND',(0,0),(-1,0),colors.HexColor('#22395b')),
    ('TEXTCOLOR',(0,0),(-1,0),colors.white),
    ('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.whitesmoke,colors.white]),
    ('GRID',(0,0),(-1,-1),0.2,colors.HexColor('#aab6c6')),
    ('FONTSIZE',(0,0),(-1,-1),8),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
story.append(t);story.append(Spacer(1,12))
story.append(Paragraph('The holdout is p=80021. All 24 primary and stress arms recovered the coordinate-only target log. The no-scan gate subtracts the charged full-curve enumeration; it is a derived optimistic cost. The implemented enumeration of canonical six-multisets is Theta(B^6)=Theta(r) host work. [pcc:unverified]',styles['BodyText']))
story.append(Spacer(1,9))
story.append(Paragraph('Matched cold rho recovered the same four logs. Negation-aware rho and classical rho both count M/S/A/I, setup and retries; operation vectors and complete raw data are in REPORT.md, audit.json, rho.json and rho-classic.json. The toy panel cannot establish a speedup or growing-size exponent. [pcc:unverified]',styles['BodyText']))
story.append(Spacer(1,9))
story.append(Paragraph('FactorDB recheck: 2026-12-22 18:06:22 UTC. Listed p and r each had status P and fid equal to the integer. All claims are producer assertions [pcc:unverified].',styles['BodyText']))
SimpleDocTemplate(str(HERE/'REPORT.pdf'),pagesize=letter,leftMargin=42,rightMargin=42,topMargin=40,bottomMargin=40).build(story)

W,H=720,350
palette={'1':'#3866af','2':'#df8438','3':'#559d75'}
xs=[int(x['r']) for x in primary]; xmin,xmax=min(xs),max(xs)
ys=[float(x['p_rel']) for x in primary]; ymin,ymax=min(ys),max(ys)
parts=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" aria-label="Exact useful source support rate by prime subgroup order">',
       '<rect width="720" height="350" fill="white"/>',
       '<text x="60" y="29" font-family="sans-serif" font-size="17" fill="#22395b">Exact useful source hit rate S/r</text>',
       '<path d="M70 45V285H680" fill="none" stroke="#65788e" stroke-width="1.5"/>']
for x in primary:
    px=70+610*(int(x['r'])-xmin)/(xmax-xmin)
    py=285-225*(float(x['p_rel'])-ymin)/(ymax-ymin)
    parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5" fill="{palette[x["d"]]}"><title>p={html.escape(x["p"])} d={x["d"]} S={x["S"]} r={x["r"]}</title></circle>')
for d,label in [('1','degree 1'),('2','degree 2'),('3','degree 3')]:
    x=90+(int(d)-1)*130
    parts.append(f'<circle cx="{x}" cy="325" r="5" fill="{palette[d]}"/><text x="{x+10}" y="330" font-family="sans-serif" font-size="12">{label}</text>')
parts.append('<text x="465" y="306" font-family="sans-serif" font-size="12">prime subgroup order r</text></svg>')
(HERE/'support.svg').write_text('\n'.join(parts)+'\n')
print('Rendered REPORT.pdf and support.svg')
