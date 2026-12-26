#!/usr/bin/env python3
"""Render the symmetric CRT spectrum screen as an archival PDF."""
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

HERE=Path(__file__).parent
styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='TitleX',parent=styles['Title'],fontName='Helvetica-Bold',fontSize=15,leading=18,spaceAfter=10))
styles.add(ParagraphStyle(name='BodyX',parent=styles['BodyText'],fontSize=8.6,leading=12,spaceAfter=6))
styles.add(ParagraphStyle(name='SmallX',parent=styles['BodyText'],fontSize=7.6,leading=10,spaceAfter=5))
styles.add(ParagraphStyle(name='HeadX',parent=styles['Heading2'],fontSize=10,leading=12,spaceBefore=7,spaceAfter=4))
styles.add(ParagraphStyle(name='FootX',parent=styles['BodyText'],fontSize=7,leading=9,textColor=colors.HexColor('#555555')))

def p(text,kind='BodyX'):
 return Paragraph(text,styles[kind])

story=[p('Symmetric factor-base CRT spectrum for six-summand roots','TitleX'),
       p('Ordinary prime-field ECDLP component screen | 22 Dec 2026','SmallX'),
       p('Result and exact scope','HeadX'),
       p('After one pinned base point, the squarefree symmetric five-distinct-coordinate quotient has M=C(N-1,5) field coordinates. Multiplication by the specialized Semaev S6 polynomial has minimal-polynomial degree D equal to its number of distinct values on those coordinates. An explicit CRT vector therefore needs Theta(N^5)=Theta(r^(5/6)) field words. At constant source yield and at most one independent row per source, rebuilding it for Theta(N) rows takes Omega(N^6/p_rel)=Omega(r/p_rel) word visits, even with free field arithmetic. This bounds the materialized representation, not compact implicit circuits. [pcc:unverified]'),
       p('Frozen toy panel','HeadX')]
rows=[['r','N','M words','D values','zeros','signed p_rel','spectrum Fp','direct 2+3 Fp'],
      ['4,073','11','252','242','3','3585/4071','81,004','69,429'],
      ['65,831','17','4,368','4,229','0','57533/65829','1,736,096','429,284'],
      ['131,009','19','8,568','8,306','1','118233/131007','3,588,461','649,843'],
      ['524,497','24','33,649','32,575','1','445493/524495','15,008,628','1,481,975']]
t=Table(rows,colWidths=[.56*inch,.29*inch,.65*inch,.64*inch,.38*inch,1.04*inch,1.04*inch,1.05*inch],repeatRows=1)
t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#17365D')),('TEXTCOLOR',(0,0),(-1,0),colors.white),('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTNAME',(0,1),(-1,-1),'Helvetica'),('FONTSIZE',(0,0),(-1,-1),7),('LEADING',(0,0),(-1,-1),9),('ALIGN',(1,0),(-1,-1),'RIGHT'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#EEF3F7')]),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
story += [t,Spacer(1,7),p('The spectrum columns are one measured source per rung; the signed direct 2+3 cold costs cover the same 16-source panel, with 59/64 full-point hits. Exact p_rel comes from distinct eligible signed source support. The D/M ratios are 0.9603-0.9694: no short recurrence appears in these toys. The explicit resultants cost 321-446 counted Fp M+S+A per five-tuple after cached S4 construction. [pcc:unverified]','SmallX'),p('Independent checks and limits','HeadX'),p('Protocol/harness were pushed before outcomes at 64f2750456. Candidate output SHA-256 (uncompressed): 714e56a1ef8188c158deab34465c8087c4b4e9c6f9fe99171fdaa3c8f3fd298b. Sage independently reproduced every S6 value, including five zero tuples and one degree drop. A separate affine/BSGS audit checked all signed support, witnesses and same-Q cold plain-rho log recovery. The candidate did not recover a target log; no common rank, linear algebra, descent, growing-size holdout or end-to-end speed claim is made. [pcc:unverified]','SmallX'),p('Sources: Semaev, eprint.iacr.org/2004/031. Full proof, operation ledger, raw hashes and receipts are in REPORT.md and the same research directory.','FootX')]

def footer(c,d):
 c.setFont('Helvetica',7)
 c.setFillColor(colors.HexColor('#777777'))
 c.drawString(48,35,'Symmetric CRT spectrum | scoped component negative')
 c.drawRightString(letter[0]-48,35,str(d.page))

out=HERE/'REPORT.pdf'
SimpleDocTemplate(str(out),pagesize=letter,rightMargin=45,leftMargin=45,topMargin=42,bottomMargin=50).build(story,onFirstPage=footer,onLaterPages=footer)
print(out)
