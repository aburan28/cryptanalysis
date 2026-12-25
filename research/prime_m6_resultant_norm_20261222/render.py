#!/usr/bin/env python3
"""Render the audited symmetric-power norm screen as a one-page PDF."""
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

HERE=Path(__file__).parent
styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='TitleX',parent=styles['Title'],fontName='Helvetica-Bold',fontSize=15,leading=18,spaceAfter=9))
styles.add(ParagraphStyle(name='BodyX',parent=styles['BodyText'],fontSize=8.5,leading=11.5,spaceAfter=6))
styles.add(ParagraphStyle(name='SmallX',parent=styles['BodyText'],fontSize=7.4,leading=10,spaceAfter=5))
styles.add(ParagraphStyle(name='HeadX',parent=styles['Heading2'],fontSize=10,leading=12,spaceBefore=8,spaceAfter=4))
styles.add(ParagraphStyle(name='FootX',parent=styles['BodyText'],fontSize=7,leading=9,textColor=colors.HexColor('#555555')))
def p(t,k='BodyX'): return Paragraph(t,styles[k])
story=[p('Resultant norm for six-summand roots','TitleX'),
       p('Ordinary prime-field ECDLP component screen | 22 Dec 2026','SmallX'),
       p('Exact scope','HeadX'),
       p('Pin one base point and form the ordered iterated resultant of S6 against the factor-base vanishing polynomial in five variables. Its zero event equals the product over M=C(N+3,5) symmetric five-multisets. The tested specialize-and-multiply evaluator visits all M=Theta(N^5) factors per source. For N/p_rel successful-source trials, its conditional cold floor is Omega(N^6/p_rel) factor visits; at N=Theta(r^(1/6)), distinct pinned support yields p_rel=O(r^(-1/6)), so the optimistic floor is Omega(r^(7/6)). This bounds this explicit evaluator, not a compact symbolic norm or witness extractor. [pcc:unverified]'),
       p('Frozen toy panel','HeadX')]
rows=[['r','N','M factors','zeros\n(distinct)','distinct p_rel','raw p','norm Fp\n1 source','direct 2+3 Fp\n16 sources'],
      ['4,073','11','2,002','8 (1)','3644/4071','4069/4071','422,439','65,375'],
      ['65,831','17','15,504','1 (1)','57551/65829','65074/65829','4,988,728','403,111'],
      ['131,009','19','26,334','1 (1)','110911/131007','125637/131007','9,154,730','658,933'],
      ['524,497','24','80,730','5 (4)','452225/524495','506565/524495','31,217,345','1,509,926']]
t=Table(rows,colWidths=[.52*inch,.28*inch,.61*inch,.60*inch,.98*inch,.95*inch,.95*inch,1.05*inch],repeatRows=1)
t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#17365D')),('TEXTCOLOR',(0,0),(-1,0),colors.white),('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTNAME',(0,1),(-1,-1),'Helvetica'),('FONTSIZE',(0,0),(-1,-1),6.8),('LEADING',(0,0),(-1,-1),8.5),('ALIGN',(1,0),(-1,-1),'RIGHT'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#EEF3F7')]),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
story += [t,Spacer(1,8),p('Distinct support hit 60 of 64 same-law natural sources; the raw norm hit all 64, including four duplicate-only events. A scalar zero still needs sign and full-point recovery, and repeated labels require coefficient/rank bookkeeping. The norm cost includes all factors, source generation and base construction. The direct 2+3 costs include setup and all 16 queries. These toy measurements are not an exponent fit or a DLP speed claim. [pcc:unverified]','SmallX'),
          p('Correction and independent replay','HeadX'),
          p('The first frozen run misapplied a quadratic resultant formula when repeated abscissae made S3 linear. The dated amendment preserves it as invalid. Corrected v2 output was frozen before audit (SHA-256 4d3058625f4b1425ee423acfe0dd0bc832ca3bf7ea36f0d04471ac6d56a7af86). Sage independently matched all 124,570 factors and 46,591 degree drops. Separate affine/BSGS replay matched support and every witness; four same-Q plain cold rho controls recovered the target logs. The norm candidate solved no DLP. [pcc:unverified]','SmallX'),
          p('Full algebra, cost boundary, raw hashes and limitations: REPORT.md and NEGATIVE_RESULTS.md in this directory. Semaev: eprint.iacr.org/2004/031.','FootX')]
def footer(c,d):
 c.setFont('Helvetica',7)
 c.setFillColor(colors.HexColor('#777777'))
 c.drawString(48,35,'Symmetric-power norm | scoped component negative')
 c.drawRightString(letter[0]-48,35,str(d.page))
SimpleDocTemplate(str(HERE/'REPORT.pdf'),pagesize=letter,rightMargin=43,leftMargin=43,topMargin=42,bottomMargin=50).build(story,onFirstPage=footer,onLaterPages=footer)
print(HERE/'REPORT.pdf')
