#!/usr/bin/env python3
"""Render the scoped bivariate resultant report and its pipeline diagram."""
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.graphics.shapes import Drawing, Rect, String, Line, Polygon
from reportlab.graphics import renderSVG
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, KeepTogether

HERE=Path(__file__).parent
NAVY=colors.HexColor('#183455')
BLUE=colors.HexColor('#DDEBF5')
GREEN=colors.HexColor('#DDEEE6')

def diagram():
    d=Drawing(520,112)
    labels=[('Q + shift, pin P0',0,BLUE),('Fix triple J',105,BLUE),
            ('289 S6 values',210,BLUE),('P(X), gcd roots',315,GREEN),
            ('32 signs + full point',420,GREEN)]
    for label,x,fill in labels:
        d.add(Rect(x+2,49,96,41,rx=5,ry=5,fillColor=fill,strokeColor=NAVY,strokeWidth=1))
        d.add(String(x+50,69,label,fontName='Helvetica',fontSize=8,textAnchor='middle'))
    for x in (100,205,310,415):
        d.add(Line(x,69,x+5,69,strokeColor=NAVY,strokeWidth=1.2))
        d.add(Polygon([x+5,69,x+1,72,x+1,66],fillColor=NAVY,strokeColor=NAVY))
    d.add(String(260,22,'Explicit coefficients and root recovery are charged on every trial',
                 fontName='Helvetica-Oblique',fontSize=9,textAnchor='middle',fillColor=NAVY))
    return d

styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='TitleX',parent=styles['Title'],fontName='Helvetica-Bold',fontSize=15,leading=18,spaceAfter=8))
styles.add(ParagraphStyle(name='BodyX',parent=styles['BodyText'],fontSize=8.5,leading=11.5,spaceAfter=6))
styles.add(ParagraphStyle(name='SmallX',parent=styles['BodyText'],fontSize=7.5,leading=10,spaceAfter=5))
styles.add(ParagraphStyle(name='HeadX',parent=styles['Heading2'],fontSize=10,leading=12,spaceBefore=7,spaceAfter=4))
P=lambda s,sty='BodyX':Paragraph(s,styles[sty])
flow=[P('A fixed-triple bivariate S6 resultant sieve','TitleX'),
      P('Ordinary prime-field ECDLP | scoped toy component negative | 22 December 2026','SmallX'),
      diagram(),P('Algebra and failure term','HeadX'),
      P('Pin P0, fix a target-independent triple J, and set H(X,Y)=S6(X,Y,J,R). The exact split resultant P(X)=ResY(g(Y),H)=product over factor-base y of H(X,y) is explicitly interpolated and expanded. Gcd roots are checked against all 32 signs and the full point. Formal fixed-degree Sylvester determinants preserve the polynomial on leading-degree drops. A zero polynomial or x-only root is never accepted alone. [pcc:unverified]'),
      P('For one fixed triple, p_trial is at most 32 C(N-4,2)/(r-3). At N proportional to r^(1/6), N rows require at least order r^(5/6) trials. On sharp-degree inputs, coefficient output alone costs order r; this schoolbook product costs order r^(7/6) for N rows. These bounds concern the explicit fixed-triple evaluator, not an implicit cross-triple method. [pcc:unverified]'),
      P('Frozen natural-target toy panel','HeadX')]
rows=[['r','N','degree','exact p_trial','hits','cold Fp /\ntrial','N-row Fp','same-Q\nrho Fp'],
      ['4,073','11','159–160','4,982 / 32,560','14/64','174,324','12,532,327','17,398'],
      ['65,831','17','256','19,686 / 526,624','2/64','256,821','116,794,711','83,621'],
      ['131,009','19','288','26,660 / 1,048,048','2/64','284,968','212,848,564','84,249'],
      ['524,497','24','367–368','47,932 / 4,195,952','0/64','355,999','747,936,706','111,783']]
t=Table(rows,colWidths=[.60*inch,.30*inch,.62*inch,1.05*inch,.47*inch,.75*inch,.93*inch,.70*inch],repeatRows=1)
t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),NAVY),('TEXTCOLOR',(0,0),(-1,0),colors.white),
    ('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTSIZE',(0,0),(-1,-1),7),
    ('ALIGN',(1,0),(-1,-1),'RIGHT'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#EFF4F8')]),
    ('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),4)]))
flow += [t,Spacer(1,7),P('Fp is counted M+S+A; inversions and Legendre/square-root exponentiation already contribute to those counts. The 64-trial cold numerator includes base construction, source generation, interpolation, polynomial product, gcd and root work, failed trials and verification. Direct signed 2+3 on the same eight sources cost 53,101 to 1,411,490 Fp across the rungs; it is a relation control, not a DLP solver. Peak measured RSS was 24–31 MB. No rank or descent was attempted. [pcc:unverified]','SmallX'),
         P('Freeze and independent checks','HeadX'),
         P('Candidate SHA-256 d8b5d035b819c1d8bf16c102a2cb1f823272c97e13c46c9e91a610bf837a113f was frozen before scalar audit. Affine/BSGS replay matched all 256 hit booleans and each witness; four same-Q cold rho controls recovered the held-out logs. Sage independently replayed nine exact split resultants, including positive-root and degree-drop cases. The first attempted evaluator failed interpolation before output, and a post-freeze law audit corrected the eligible denominator from r-2 to r-3 without changing inputs or candidate results. [pcc:unverified]','SmallX'),
         P('Full sources, hashes, limitations and negative ledger: REPORT.md, PROTOCOL.md, AMENDMENT.md, INVALID_RUN.md, audit.json, symbolic.json and NEGATIVE_RESULTS.md in this directory. Semaev: eprint.iacr.org/2004/031.','SmallX')]

def footer(c,doc):
    c.setFont('Helvetica',7)
    c.setFillColor(colors.HexColor('#777777'))
    c.drawString(43,35,'Bivariate S6 resultant | scoped component negative')
    c.drawRightString(letter[0]-43,35,str(doc.page))

renderSVG.drawToFile(diagram(),str(HERE/'diagram.svg'))
SimpleDocTemplate(str(HERE/'REPORT.pdf'),pagesize=letter,rightMargin=42,leftMargin=42,
                  topMargin=38,bottomMargin=48).build(flow,onFirstPage=footer,onLaterPages=footer)
print(HERE/'REPORT.pdf')
