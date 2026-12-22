"""Lay out the recorded rank/support panel and source-linked PDF."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader

HERE = Path(__file__).parent
ROWS = [json.loads(s) for s in (HERE/'results.jsonl').read_text().splitlines()]
RUN = HERE/'reports'/'run-20261222T0517Z'
RUN.mkdir(parents=True, exist_ok=True)
ns = [r['n'] for r in ROWS]
rank_fractions = [r['rank']/r['n'] for r in ROWS]
support_fractions = [r['support']/r['r'] for r in ROWS]
fig, ax = plt.subplots(figsize=(8.2, 4.6), layout='constrained')
ax.plot(ns, rank_fractions, 'o-', color='#9e2c39', linewidth=2, label='finite rank / N')
ax.plot(ns, support_fractions, 's--', color='#164a78', linewidth=2, label='six-sum source support / r')
ax.set_ylim(0.55,1.06); ax.set_xticks(ns)
ax.set_xlabel('factor-base labels N'); ax.set_ylabel('exact fraction')
ax.set_title('Translated x-kernel: full finite rank on every toy rung\nRun 20261222T0517Z')
ax.grid(True,alpha=.25);ax.legend(loc='lower left',fontsize=8)
for x,y in zip(ns,rank_fractions): ax.annotate(f'{x}/{x}',(x,y),xytext=(2,5),textcoords='offset points',fontsize=8)
fig.savefig(HERE/'rank_support.svg');fig.savefig(HERE/'rank_support.png',dpi=150)
fig.savefig(RUN/'rank_support.svg');plt.close(fig)
boxes=[]
for i,(top,bottom) in enumerate([('translated x-function','pole only at -Qj'),('distinct poles','functional rank N'),('dense contraction','2Nd M plus additions'),('cold gate','no rank saving')]):
 x=18+i*220
 boxes.append(f'<rect x="{x}" y="20" width="194" height="76" rx="9" fill="#edf4fa" stroke="#164a78" stroke-width="2"/>')
 boxes.append(f'<text x="{x+97}" y="51" text-anchor="middle" font-family="Arial" font-size="13">{top}</text>')
 boxes.append(f'<text x="{x+97}" y="72" text-anchor="middle" font-family="Arial" font-size="12">{bottom}</text>')
 if i<3: boxes.append(f'<path d="M{x+195} 58 L{x+218} 58" stroke="#164a78" stroke-width="2" marker-end="url(#arrow)"/>')
svg='<svg xmlns="http://www.w3.org/2000/svg" width="900" height="135" viewBox="0 0 900 135"><defs><marker id="arrow" markerWidth="7" markerHeight="7" refX="6" refY="3.5" orient="auto"><path d="M0 0 L7 3.5 L0 7" fill="#164a78"/></marker></defs>'+''.join(boxes)+'<text x="450" y="122" text-anchor="middle" font-family="Arial" font-size="12" fill="#9e2c39">Full-point relations and downstream lookup remain separate</text></svg>'
(HERE/'diagram.svg').write_text(svg)

def pdf(path):
 c=canvas.Canvas(str(path),pagesize=(612,792));c.setTitle('Translated elliptic x-kernel rank gate')
 c.setFillColor(HexColor('#164a78'));c.setFont('Helvetica-Bold',17);c.drawString(42,750,'Translated elliptic x-kernel rank gate')
 c.setFillColor(HexColor('#333333'));c.setFont('Helvetica',10)
 c.drawString(42,728,'Run 20261222T0517Z  |  frozen 2026-12-22T05:14:28Z  |  toy-only component')
 c.drawString(42,711,'Outcome: all four finite matrices have rank N; a plain separable expansion has no saving.')
 c.setFont('Helvetica-Bold',11);c.drawString(42,682,'Exact pole argument')
 c.setFont('Helvetica',9)
 c.drawString(42,665,'x(P+Qj) has one double pole at -Qj. Distinct Qj give distinct poles and independent functions.')
 c.drawString(42,651,'The rational-function separable rank is exactly N; this does not bound implicit locators.')
 for i,label in enumerate(['translated x','distinct pole','rank N','stop contraction']):
  x=42+i*142;c.setStrokeColor(HexColor('#164a78'));c.roundRect(x,597,128,35,5,stroke=1,fill=0);c.drawCentredString(x+64,610,label)
  if i<3:c.line(x+128,614,x+142,614)
 c.setFont('Helvetica-Bold',9)
 for x,lab in [(42,'r'),(112,'N / rank'),(210,'support / r'),(350,'M-only diagnostic')]: c.drawString(x,570,lab)
 c.setFont('Helvetica',9)
 for i,row in enumerate(ROWS):
  y=553-19*i;r,n,k,s=row['r'],row['n'],row['rank'],row['support'];v=round(2*n*n*k*r/s)
  for x,lab in [(42,f'{r:,}'),(112,f'{n} / {k}'),(210,f'{s:,} / {r:,}'),(350,f'{v:,}')]:c.drawString(x,y,lab)
 c.drawImage(ImageReader(str(HERE/'rank_support.png')),42,240,width=528,height=230,preserveAspectRatio=True)
 c.setFont('Helvetica-Bold',10);c.drawString(42,220,'Cost boundary and decision')
 c.setFont('Helvetica',9)
 for i,line in enumerate([
  'Frozen diagnostic counts 2Nd multiplications per dense contraction; additions are extra.',
  'At N=Theta(r^1/3), N successful rows cost Theta(N^3)=Theta(r) in this architecture.',
  'Measured setup: base roots/rejections, N^2 point additions, Gaussian Fp M/S/A/I.',
  'Largest matrix 900 entries; full diagnostic process peak RSS 28,573,696 bytes.',
  'No target log, matched rho result, end-to-end index calculus, or security claim.'
 ]):c.drawString(42,203-i*14,line)
 c.setFillColor(HexColor('#164a78'));c.drawString(42,100,'Evidence: frozen protocol, dated amendment, Rust census, Sage audit and negative ledger')
 c.linkURL('https://github.com/isogeny-labs/cryptanalysis/pull/3260',(42,94,570,112),relative=0)
 c.drawString(42,84,'Theory: Stanford elliptic-divisor notes (pole of x at infinity)')
 c.linkURL('https://crypto.stanford.edu/pbc/notes/elliptic/divisor.html',(42,78,570,96),relative=0)
 c.setFillColor(HexColor('#777777'));c.drawString(42,53,'[pcc:unverified]  Source: visual.py + results.jsonl  Generated 2026-12-22 UTC')
 c.showPage();c.save()

pdf(HERE/'REPORT.pdf');pdf(RUN/'RUN.pdf')
