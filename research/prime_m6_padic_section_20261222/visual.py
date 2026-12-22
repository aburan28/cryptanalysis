"""Render the recorded support census, diagram, and source-linked PDF."""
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
RUN = HERE/'reports'/'run-20261222T0452Z'
RUN.mkdir(parents=True, exist_ok=True)
rs = [r['r'] for r in ROWS]
modp = [r['support'] for r in ROWS]
lower = [r['accepted'] for r in ROWS]
upper = [r['upper'] for r in ROWS]
fig, ax = plt.subplots(figsize=(8.4, 4.8), layout='constrained')
ax.plot(rs, modp, 'o-', color='#164a78', label='mod-p source support')
ax.plot(rs, upper, 's--', color='#a85c22', label='p² upper (censored granted)')
ax.plot(rs, lower, 'o-', color='#9e2c39', label='p² certified lower')
ax.set_yscale('log'); ax.set_xscale('log')
ax.set_xlabel('prime subgroup order r (log scale)')
ax.set_ylabel('distinct full-point sources (log scale)')
ax.set_title('Canonical p-adic section: exact toy support census\nRun 20261222T0452Z')
ax.grid(True, which='both', alpha=.25)
ax.legend(loc='upper left', fontsize=8)
for r,y in zip(rs,lower): ax.annotate(str(y),(r,y),xytext=(3,4),textcoords='offset points',fontsize=8)
fig.savefig(HERE/'support.svg')
fig.savefig(HERE/'support.png',dpi=150)
fig.savefig(RUN/'support.svg')
plt.close(fig)

def esc(s): return s.replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
labels=['six distinct full-point labels\non E(Fp)','coordinate Hensel lift\nto E(Z/p²Z)','add six lifted points\n(nonunit: censor)','compare to canonical\nlift of mod-p source']
boxes=[]
for i,label in enumerate(labels):
    x=20+i*220
    boxes.append(f'<rect x="{x}" y="25" width="190" height="84" rx="10" fill="#edf4fa" stroke="#164a78" stroke-width="2"/>')
    lines=label.split('\n')
    boxes.append(f'<text x="{x+95}" y="60" text-anchor="middle" font-family="Arial" font-size="13" fill="#19344c">{esc(lines[0])}</text>')
    boxes.append(f'<text x="{x+95}" y="81" text-anchor="middle" font-family="Arial" font-size="13" fill="#19344c">{esc(lines[1])}</text>')
    if i<3: boxes.append(f'<path d="M{x+192} 67 L{x+218} 67" stroke="#164a78" stroke-width="2" marker-end="url(#a)"/>')
svg='<svg xmlns="http://www.w3.org/2000/svg" width="900" height="155" viewBox="0 0 900 155"><defs><marker id="a" markerWidth="7" markerHeight="7" refX="6" refY="3.5" orient="auto"><path d="M0 0 L7 3.5 L0 7" fill="#164a78"/></marker></defs>'+''.join(boxes)+'<text x="450" y="140" text-anchor="middle" font-family="Arial" font-size="12" fill="#9e2c39">accepted relation • rejected true relation • censored nonunit branch</text></svg>'
(HERE/'diagram.svg').write_text(svg)

def pdf(path):
    c=canvas.Canvas(str(path),pagesize=(612,792)); c.setTitle('Canonical p-adic section six-summand relation gate')
    c.setFillColor(HexColor('#164a78'));c.setFont('Helvetica-Bold',17);c.drawString(42,750,'Canonical p-adic section relation gate')
    c.setFillColor(HexColor('#333333'));c.setFont('Helvetica',10)
    c.drawString(42,728,'Run 20261222T0452Z  |  frozen protocol 2026-12-22T04:48:03Z  |  toy-only component')
    c.drawString(42,710,'Outcome: the extra p² bucket loses most natural six-sum sources; explicit 3+3 lookup fails.')
    c.setFont('Helvetica-Bold',11);c.drawString(42,680,'Mechanism')
    c.setFont('Helvetica',10)
    c.drawString(42,663,'Six full-point labels  ->  coordinate Hensel lifts  ->  ring sum  ->  compare with source lift.')
    c.drawString(42,648,'Nonunit affine denominators remain censored in the generous upper support.')
    c.setStrokeColor(HexColor('#164a78'))
    for i,label in enumerate(['six point word','Hensel p² lift','ring addition','bucket compare']):
        x=43+i*142;c.roundRect(x,595,128,34,5,stroke=1,fill=0);c.drawCentredString(x+64,608,label)
        if i<3:c.line(x+128,612,x+142,612)
    c.setFont('Helvetica-Bold',10);c.drawString(42,566,'r');c.drawString(113,566,'N');c.drawString(145,566,'mod-p support');c.drawString(275,566,'p² lower-upper');c.drawString(415,566,'triple entries')
    c.setFont('Helvetica',10)
    for i,row in enumerate(ROWS):
        y=548-i*20;c.drawString(42,y,f"{row['r']:,}");c.drawString(113,y,str(row['n']));c.drawString(145,y,f"{row['support']:,}");c.drawString(275,y,f"{row['accepted']}-{row['upper']}");
        from math import comb
        c.drawString(415,y,f"{comb(row['n'],3):,}")
    c.drawImage(ImageReader(str(HERE/'support.png')),42,225,width=528,height=245,preserveAspectRatio=True)
    c.setFont('Helvetica-Bold',10);c.drawString(42,205,'Cost boundary and decision')
    c.setFont('Helvetica',9)
    lines=[
      'Measured: all six words, base rejection/root recovery, Fp and ring M/S/A/I, censored branches.',
      'Largest rung: 2 certified source points; at most 4 after granting both censored words success.',
      'Explicit 3+3 table: C(N,3) = Theta(N^3) entries and scans; N = Theta(r^1/3) gives Theta(r).',
      'Peak process RSS: 81,346,560 bytes. Rank, descent and verification remain unmeasured.',
      'No held-out target log or attack performance claim. Full cube-root objective remains open.'
    ]
    for i,line in enumerate(lines):c.drawString(42,188-i*14,line)
    c.setFillColor(HexColor('#164a78'));c.setFont('Helvetica',9)
    c.drawString(42,100,'Evidence: frozen protocol, Rust raw census, independent Sage audit, negative ledger')
    c.linkURL('https://github.com/isogeny-labs/cryptanalysis/pull/3255',(42,94,570,112),relative=0)
    c.drawString(42,84,'Theory: Silverman, Arithmetic of Elliptic Curves, Chapter VII (good reduction)')
    c.linkURL('https://www.pdmi.ras.ru/~lowdimma/BSD/Silverman-Arithmetic_of_EC.pdf#page=210',(42,78,570,96),relative=0)
    c.setFillColor(HexColor('#777777'));c.drawString(42,53,'[pcc:unverified]   Source: visual.py + results.jsonl   Generated 2026-12-22 UTC')
    c.showPage();c.save()

pdf(HERE/'REPORT.pdf');pdf(RUN/'RUN.pdf')
