#!/usr/bin/env python3
"""Render the one-pin norm screen as a compact archival PDF."""
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, KeepTogether

HERE=Path(__file__).parent
out=HERE/'REPORT.pdf'
styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='TitleX',parent=styles['Title'],fontName='Helvetica-Bold',fontSize=15,leading=18,spaceAfter=9))
styles.add(ParagraphStyle(name='BodyX',parent=styles['BodyText'],fontSize=8.6,leading=12,spaceAfter=6))
styles.add(ParagraphStyle(name='SmallX',parent=styles['BodyText'],fontSize=7.5,leading=10,spaceAfter=4))
styles.add(ParagraphStyle(name='HeadX',parent=styles['Heading2'],fontSize=10,leading=12,spaceBefore=7,spaceAfter=4))
styles.add(ParagraphStyle(name='FootX',parent=styles['BodyText'],fontSize=7,leading=9,textColor=colors.HexColor('#555555')))

def p(s,kind='BodyX'):
    return Paragraph(s,styles[kind])

story=[p('One-pin modular-power lattice: a norm-certificate obstruction','TitleX'),
       p('Ordinary prime-field ECDLP six-summand component screen | 22 Dec 2026','SmallX'),
       p('Result','HeadX'),
       p('For the specialized six-summand polynomial f with degree d=16 in one free abscissa and integer root bound X, every nonzero h in (p,f)^m has scaled coefficient norm at least p^m whenever X^d &gt;= p. The standard Howgrave-Graham sufficient bound requires strictly less than p^m/sqrt(D). At X=Theta(r^(1/6)) and p=Theta(r), the failure ratio X^16/p is Theta(r^(5/3)). This rejects this single-equation modular-power lattice certificate, not other root algorithms. [pcc:unverified]'),
       p('Proof sketch','HeadX'),
       p('Let j be the smallest p-adic coefficient valuation of h, capped at m. The colon identity ((p,f)^k:p)=(p,f)^(k-1) gives h/p^j in (p,f)^(m-j). Its nonzero reduction mod p is divisible by f^(m-j), so a coefficient at x-degree at least d(m-j) has absolute value at least p^j. After scaling, the norm is at least p^j X^(d(m-j)) &gt;= p^m. [pcc:unverified]'),
       p('Frozen toy screen','HeadX')]
data=[['r','N','X','X^16/p','hits/16','five-sum cold Fp','direct 3+3 Fp'],
      ['4,073','11','20','1.60e17','1','53,267','72,360'],
      ['65,831','17','36','1.21e20','3','965,605','411,298'],
      ['131,009','19','36','6.07e19','1','1,936,433','712,255'],
      ['524,497','24','51','4.00e21','4','7,686,667','1,387,882']]
t=Table(data,colWidths=[.72*inch,.37*inch,.4*inch,.72*inch,.6*inch,1.34*inch,1.27*inch],repeatRows=1)
t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#17365D')),('TEXTCOLOR',(0,0),(-1,0),colors.white),('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTNAME',(0,1),(-1,-1),'Helvetica'),('FONTSIZE',(0,0),(-1,-1),7.4),('LEADING',(0,0),(-1,-1),9),('ALIGN',(1,0),(-1,-1),'RIGHT'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#EEF3F7')]),('BOTTOMPADDING',(0,0),(-1,-1),5),('TOPPADDING',(0,0),(-1,-1),5),('LINEBELOW',(0,0),(-1,0),.5,colors.HexColor('#17365D'))]))
story.extend([t,Spacer(1,7),p('The explicit five-sum table is a calibration fallback, not a lattice solver. Its cold setup and space are Theta(N^5)=Theta(r^(5/6)); the matched 3+3 control uses the same 64 sources. Exact full-point support gives 9/64 sampled hits. The independent audit checked every witness, wrong signs, exceptional group-law branches and cold same-Q plain-rho correctness. No candidate target logarithm, matrix rank, target descent or end-to-end speedup was obtained. [pcc:unverified]','SmallX'),p('Evidence and limits','HeadX'),p('Protocol/harness commit d8f58d723e; frozen candidate SHA-256 6ecce082b6bc42cf87daa5d8f0decab8a7193eef152907849696f171bc7b32d5. Exact Sage resultants found degree 16 on all 64 natural residuals and a separate degree-15 exceptional specialization. These are toy checks of the stated algebraic mechanism; the general cube-root goal remains open. [pcc:unverified]','SmallX'),p('Sources: Semaev, eprint.iacr.org/2004/031; Jochemsz-May, cits.ruhr-uni-bochum.de/imperia/md/content/may/paper/jochemszmay.pdf. Full proof, raw counts, cost boundary and receipts are in REPORT.md and the same research directory.','FootX')])

def footer(c,d):
    c.setFont('Helvetica',7)
    c.setFillColor(colors.HexColor('#777777'))
    c.drawString(50,38,'One-pin modular-power lattice | scoped component negative')
    c.drawRightString(letter[0]-50,38,str(d.page))

SimpleDocTemplate(str(out),pagesize=letter,rightMargin=48,leftMargin=48,topMargin=42,bottomMargin=55).build(story,onFirstPage=footer,onLaterPages=footer)
print(out)
