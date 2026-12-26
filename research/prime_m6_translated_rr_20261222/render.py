"""Render the recorded component gate as a graph and one-page report."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parent
rows = list(csv.DictReader((ROOT / 'raw.csv').open()))
labels = [row['r'] for row in rows]
h = [int(row['h']) for row in rows]
cost = [int(row['word_fp']) for row in rows]
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6), gridspec_kw={'width_ratios':[1,1]})
fig.patch.set_facecolor('#f8fafc')
for ax in axes:
    ax.set_facecolor('#f8fafc')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',color='#d9e1e8',linewidth=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel('Prime subgroup order r')
axes[0].bar(labels,h,color='#174ea6',width=.58)
axes[0].axhline(9,color='#c6532d',linestyle='--',linewidth=2,label='maximum possible matches = 9')
axes[0].set_ylim(0,14)
axes[0].set_ylabel('Required matches for standard radius')
axes[0].legend(loc='upper left',fontsize=8,frameon=False)
for i,v in enumerate(h):
    axes[0].text(i,v+.22,str(v),ha='center',fontweight='bold',fontsize=10)
axes[1].bar(labels,cost,color='#218f82',width=.58)
axes[1].set_ylim(0,1050)
axes[1].set_ylabel('Counted Fp M + S + A per translated word')
for i,v in enumerate(cost):
    axes[1].text(i,v+18,str(v),ha='center',fontweight='bold',fontsize=10)
fig.suptitle('Target-translated x(P-R): exact decoding threshold and word cost',fontweight='bold',fontsize=14)
fig.text(.5,.015,'Source: frozen raw.csv; divisor bound is exact. Toy sizes are implementation controls, not an exponent fit.',ha='center',fontsize=8,color='#425466')
fig.tight_layout(rect=(0,.04,1,.93))
fig.savefig(ROOT/'translated_gate.svg')
svg=ROOT/'translated_gate.svg'
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
fig.savefig(ROOT/'translated_gate.png',dpi=160)
plt.close(fig)

pdf=canvas.Canvas(str(ROOT/'REPORT.pdf'),pagesize=(792,612))
navy=HexColor('#153457')
pdf.setFillColor(navy)
pdf.setFont('Helvetica-Bold',18)
pdf.drawString(35,572,'Target-translated RR words for six-point relations')
pdf.setFont('Helvetica',10)
pdf.drawString(35,555,'Scoped component negative on four public ordinary prime-field toys. No cold ECDLP claim. [pcc:unverified]')
pdf.drawImage(str(ROOT/'translated_gate.png'),38,227,width=715,height=300,preserveAspectRatio=True,anchor='c')
pdf.setFont('Helvetica-Bold',11)
pdf.drawString(35,208,'Exact gate')
pdf.setFont('Helvetica',9)
for i,line in enumerate([
    'For f in L(7O), x(P-R)-f has poles bounded by 7[O]+2[R] and can match in at most nine positions.',
    'Standard-radius decoding requires ceil(sqrt(7(N+1))) matches: 9, 11, 11, 12 on the frozen panel.',
    'The first rung checks all 84 generic six-subset witnesses: maximum one match, zero captures.',
    'At N = Theta(r^(1/6)), the required matches grow as Theta(r^(1/12)); capture is zero for this fixed-degree word.'
]):
    pdf.drawString(35,191-14*i,line)
pdf.setFont('Helvetica-Bold',10)
pdf.drawString(35,115,'Evidence and boundary')
pdf.setFont('Helvetica',8)
for i,line in enumerate([
    'Frozen protocol/panel: research/prime_m6_translated_rr_20261222/PROTOCOL.md, PANEL.json, SEEDS.json',
    'Raw and independent replay: raw.csv, audit.py, audit.json; Rust: suite/examples/prime_m6_translated_rr_gate.rs',
    'Guruswami-Sudan radius: https://www.site.uottawa.ca/~zhcheng/list_dec.pdf; FactorDB P checked 2026-12-22 UTC.',
    'Word costs include inversion exponentiation once. No decoder, matched rho, target descent or end-to-end gain.'
]):
    pdf.drawString(35,101-12*i,line)
pdf.setFont('Helvetica',8)
pdf.drawRightString(755,26,'1 / 1')
pdf.showPage()
pdf.save()
