#!/usr/bin/env python3
"""Render the review summary; full argument and raw links live in REPORT.md."""
import json
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas

HERE=Path(__file__).resolve().parent
rows=json.loads((HERE/'raw.json').read_text())
pdf=HERE/'REPORT.pdf'
c=canvas.Canvas(str(pdf),pagesize=letter)
c.setTitle('Target-pinned conic residual: scoped negative')
c.setFillColor(colors.HexColor('#15243B'));c.rect(0,0,612,792,fill=1,stroke=0)
c.setFillColor(colors.HexColor('#8FE3C0'));c.setFont('Helvetica-Bold',11)
c.drawString(42,750,'PRIME-FIELD ECDLP  /  COST GATE')
c.setFillColor(colors.white);c.setFont('Helvetica-Bold',23)
c.drawString(42,714,'Target-pinned conic residual')
c.setFont('Helvetica',12)
c.drawString(42,691,'Scoped negative for a one-residual-per-trial collector')
c.setFillColor(colors.HexColor('#C7D5E6'));c.setFont('Helvetica',11)
lines=[
 'A conic through T and four base points fixes R = -(T + P1 + ... + P4).',
 'For each fixed tuple, exactly B of r source shifts put R in a B-point base.',
 'Potential yield B/r; B relation rows require at least r trials before LA.',
 'Direct group addition computes the same residual with less field work.',
]
for i,line in enumerate(lines):c.drawString(42,646-21*i,line)
c.setStrokeColor(colors.HexColor('#54718A'));c.line(42,550,570,550)
c.setFillColor(colors.HexColor('#8FE3C0'));c.setFont('Helvetica-Bold',12)
c.drawString(42,525,'FROZEN TOY PANEL')
headers=['p / r','B','trials','hits','conic M/A/I per trial','rho M/A/I cold']
xs=[42,145,184,252,310,464]
c.setFont('Helvetica-Bold',8);c.setFillColor(colors.HexColor('#C7D5E6'))
for x,h in zip(xs,headers):c.drawString(x,495,h)
for i,row in enumerate(rows):
    y=469-i*31;ops=row['trial_ops'];t=row['trial_count'];rho=row['rho_ops']
    values=[f"{row['p']} / {row['r']}",str(row['B']),str(t),str(row['successes']),
            f"{ops['M']/t:.0f}/{ops['A']/t:.0f}/{ops['I']/t:.1f}",
            f"{rho['M']}/{rho['A']}/{rho['I']}"]
    c.setFillColor(colors.white);c.setFont('Helvetica',8)
    for x,v in zip(xs,values):c.drawString(x,y,v)
c.setStrokeColor(colors.HexColor('#54718A'));c.line(42,361,570,361)
c.setFillColor(colors.HexColor('#8FE3C0'));c.setFont('Helvetica-Bold',12)
c.drawString(42,336,'EVIDENCE AND LIMIT')
c.setFillColor(colors.HexColor('#C7D5E6'));c.setFont('Helvetica',10)
notes=[
 '35,000 trials; 34,891 accepted residuals independently replayed.',
 'A separate affine law verified all three rho logs: 181, 2014, 5543.',
 'Exceptional branches and a 2-torsion control are recorded in exceptions.json.',
 'The candidate recovered no logarithm; no rank, LA or descent was run.',
 'This toy panel makes no growing-size security or ECDLP speed claim.',
]
for i,line in enumerate(notes):c.drawString(42,306-21*i,line)
c.setFont('Helvetica',8);c.setFillColor(colors.HexColor('#8FA6BD'))
c.drawString(42,67,'Full report, protocol, per-trial ledger and FactorDB trail: research/prime_m6_conic_residual_20261222/')
c.drawString(42,51,'Commit-frozen candidate output; exact failure term: Omega(r * C_trial), plus setup, LA and descent.')
c.showPage();c.save()

svg=HERE/'cost-boundary.svg'
svg.write_text('''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 720 225" role="img" aria-label="Exact asymptotic exponent boundary: rho one half, direct three plus three two thirds, conic residual one">
<rect width="720" height="225" fill="#15243B"/>
<text x="30" y="32" fill="#FFFFFF" font-family="Arial" font-size="18" font-weight="bold">Exact work boundary at B = r^(1/6)</text>
<text x="30" y="58" fill="#C7D5E6" font-family="Arial" font-size="12">Exponents are algebraic terms, not fits to toy measurements</text>
<line x1="185" y1="185" x2="665" y2="185" stroke="#8098AF"/>
<rect x="185" y="75" width="240" height="23" fill="#8FE3C0"/><text x="30" y="91" fill="#FFFFFF" font-family="Arial" font-size="13">cold rho</text><text x="435" y="91" fill="#FFFFFF" font-family="Arial" font-size="12">r^(1/2)</text>
<rect x="185" y="112" width="320" height="23" fill="#6BBDE3"/><text x="30" y="128" fill="#FFFFFF" font-family="Arial" font-size="13">direct 3+3</text><text x="515" y="128" fill="#FFFFFF" font-family="Arial" font-size="12">r^(2/3)</text>
<rect x="185" y="149" width="480" height="23" fill="#FFB36B"/><text x="30" y="165" fill="#FFFFFF" font-family="Arial" font-size="13">conic residual</text><text x="625" y="165" fill="#15243B" font-family="Arial" font-size="12">r^1</text>
<text x="185" y="205" fill="#C7D5E6" font-family="Arial" font-size="11">0</text><text x="655" y="205" fill="#C7D5E6" font-family="Arial" font-size="11">1</text>
</svg>''')
print(pdf,svg)
