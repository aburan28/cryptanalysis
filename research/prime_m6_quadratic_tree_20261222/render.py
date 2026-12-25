#!/usr/bin/env python3
"""Render the quadratic-tree report and explanatory diagram."""
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.graphics.shapes import Drawing, Rect, String, Line, Polygon
from reportlab.graphics import renderSVG
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

HERE=Path(__file__).parent
NAVY=colors.HexColor('#17365D')
BLUE=colors.HexColor('#DFEDF7')
GREEN=colors.HexColor('#DDEEE6')

def diagram():
    d=Drawing(520,110)
    labels=[('public root t0',0,BLUE),('test every d',105,BLUE),
            ('rational leaves',210,BLUE),('curve lifts',315,GREEN),
            ('signed 3+3 / Q',420,GREEN)]
    for label,x,fill in labels:
        d.add(Rect(x+2,49,96,41,rx=5,ry=5,fillColor=fill,strokeColor=NAVY,strokeWidth=1))
        d.add(String(x+50,69,label,fontName='Helvetica',fontSize=8,textAnchor='middle'))
    for x in (100,205,310,415):
        d.add(Line(x,69,x+5,69,strokeColor=NAVY,strokeWidth=1.2))
        d.add(Polygon([x+5,69,x+1,72,x+1,66],fillColor=NAVY,strokeColor=NAVY))
    d.add(String(260,22,'The final 16-leaf split accepts only 1, 1, or 9 shifts on three rungs',
                 fontName='Helvetica-Oblique',fontSize=9,textAnchor='middle',fillColor=NAVY))
    return d

styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='TitleX',parent=styles['Title'],fontName='Helvetica-Bold',fontSize=15,leading=18,spaceAfter=8))
styles.add(ParagraphStyle(name='BodyX',parent=styles['BodyText'],fontSize=8.5,leading=11.5,spaceAfter=6))
styles.add(ParagraphStyle(name='SmallX',parent=styles['BodyText'],fontSize=7.5,leading=10,spaceAfter=5))
styles.add(ParagraphStyle(name='HeadX',parent=styles['Heading2'],fontSize=10,leading=12,spaceBefore=7,spaceAfter=4))
P=lambda s,sty='BodyX':Paragraph(s,styles[sty])
flow=[P('Quadratic preimage trees for six-summand factor bases','TitleX'),
      P('Ordinary prime-field ECDLP | scoped toy component negative | 22 December 2026','SmallX'),
      diagram(),P('Mechanism and measured gate','HeadX'),
      P('Reverse a public chain of maps f_j(X)=(X-c_j)^2+d_j. Every current target t has two distinct Fp preimages only when t-d_j is a nonzero square. Each rejected shift, Legendre test, accepted square root and final curve lift is charged before a signed 3+3 relation probe. The candidate never receives the hidden target log. [pcc:unverified]'),
      P('For k current leaves T, the exact success density is M(T)/p, where M(T) counts d for which all t-d are nonzero squares. If those characters behaved independently, a final k=Theta(N) split would require about 2^k trials. This is a heuristic failure term, not a theorem for every ordinary curve or adaptive composition. The implemented 3+3 table independently costs Theta(N^3) setup and space. [pcc:unverified]'),
      P('Frozen natural-target toy panel','HeadX')]
rows=[['r','N','last good d / p','last trials','exact p_rel','setup Fp','N-row Fp','same-Q\nrho Fp'],
      ['4,073','13','17 / 4,099','31','4,071 / 4,071','28,445','223,857','14,370'],
      ['65,831','22','1 / 65,519','39,957','65,829 / 65,829','2,441,073','9,319,651','62,544'],
      ['131,009','23','1 / 131,071','32,681','131,007 / 131,007','2,209,238','9,727,275','90,400'],
      ['524,497','22','9 / 524,287','26,732','524,435 / 524,495','2,051,152','9,366,771','73,932']]
t=Table(rows,colWidths=[.58*inch,.27*inch,.97*inch,.65*inch,1.05*inch,.73*inch,.75*inch,.68*inch],repeatRows=1)
t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),NAVY),('TEXTCOLOR',(0,0),(-1,0),colors.white),
    ('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTSIZE',(0,0),(-1,-1),7),
    ('ALIGN',(1,0),(-1,-1),'RIGHT'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#EFF4F8')]),
    ('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),4)]))
flow += [t,Spacer(1,8),P('Fp is counted M+S+A, including inversion exponentiation, Legendre and square-root work. The N-row projection uses fully charged eight-source cold cost and exact six-distinct-label support, granting independent row rank. All eight natural sources hit on every rung; the tree setup and direct 3+3 query remained far above cold rho. No algebraic relation solver, sparse LA or descent was built. [pcc:unverified]','SmallX'),
         P('Freeze and independent replay','HeadX'),
         P('Candidate SHA-256 8bebb692bd9cde1ac4559eb190476804f1b0785bccf96c413af6b53e3f2f2e2a was frozen before BSGS support/log recovery. A separate affine audit enumerated every valid shift at every level and matched all 32 observed source hit booleans; same-Q cold rho recovered all four target logs. Sage independently matched each full composed polynomial to its 16 or 32 distinct rational roots and verified curve lifts, squarefreeness and wrong-map rejection. [pcc:unverified]','SmallX'),
         P('Full algebra, source links, limitations, hashes and negative ledger: REPORT.md, PROTOCOL.md, candidate-freeze.json, audit.json, symbolic.json and NEGATIVE_RESULTS.md in this directory. Prior art: Petit et al., 2016, Algebraic Approaches for Prime-field ECDLP.','SmallX')]

def footer(c,doc):
    c.setFont('Helvetica',7)
    c.setFillColor(colors.HexColor('#777777'))
    c.drawString(43,35,'Quadratic preimage tree | scoped component negative')
    c.drawRightString(letter[0]-43,35,str(doc.page))

renderSVG.drawToFile(diagram(),str(HERE/'diagram.svg'))
SimpleDocTemplate(str(HERE/'REPORT.pdf'),pagesize=letter,rightMargin=42,leftMargin=42,
                  topMargin=38,bottomMargin=48).build(flow,onFirstPage=footer,onLaterPages=footer)
print(HERE/'REPORT.pdf')
