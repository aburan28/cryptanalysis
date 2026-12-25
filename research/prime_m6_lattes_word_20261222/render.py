"""Render the frozen multiplication-pullback component gate."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

ROOT=Path(__file__).resolve().parent
rows=list(csv.DictReader((ROOT/'raw.csv').open()))
paired=[rows[i:i+2] for i in range(0,len(rows),2)]
labels=[pair[0]['r'] for pair in paired]
threshold=[int(pair[0]['h']) for pair in paired]
match2=[int(pair[0]['max_witness_matches']) for pair in paired]
match3=[int(pair[1]['max_witness_matches']) for pair in paired]
cost2=[int(pair[0]['word_fp']) for pair in paired]
cost3=[int(pair[1]['word_fp']) for pair in paired]
x=list(range(len(labels)))
fig,axes=plt.subplots(1,2,figsize=(11.8,4.7),gridspec_kw={'width_ratios':[1,1]})
fig.patch.set_facecolor('#f8fafc')
for ax in axes:
    ax.set_facecolor('#f8fafc')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',color='#d9e1e8',linewidth=.7)
    ax.set_axisbelow(True)
    ax.set_xticks(x,labels)
    ax.set_xlabel('Prime subgroup order r')
axes[0].bar([i-.18 for i in x],match2,width=.35,color='#1d5bb6',label='m=2 observed maximum')
axes[0].bar([i+.18 for i in x],match3,width=.35,color='#31a092',label='m=3 observed maximum')
axes[0].plot(x,threshold,color='#c6532d',marker='o',linewidth=2,label='required matches h')
axes[0].set_ylim(0,14)
axes[0].set_ylabel('Matches with a relation codeword')
axes[0].legend(loc='upper left',fontsize=7,frameon=False)
for i,v in enumerate(threshold): axes[0].text(i,v+.25,str(v),ha='center',fontweight='bold',fontsize=9)
axes[1].bar([i-.18 for i in x],cost2,width=.35,color='#1d5bb6',label='m=2')
axes[1].bar([i+.18 for i in x],cost3,width=.35,color='#31a092',label='m=3')
axes[1].set_ylim(0,1100)
axes[1].set_ylabel('Counted Fp M + S + A per query word')
axes[1].legend(loc='upper left',fontsize=8,frameon=False)
for i,(a,b) in enumerate(zip(cost2,cost3)):
    axes[1].text(i-.18,a+18,str(a),ha='center',fontsize=8)
    axes[1].text(i+.18,b+45,str(b),ha='center',fontsize=8)
fig.suptitle('Multiplication-pullback words: exact toy capture gate',fontweight='bold',fontsize=14)
fig.text(.5,.015,'Source: frozen raw.csv, all 35,224 six-subset witnesses per arm. Toy no-hits do not prove adaptive scaling.',ha='center',fontsize=8,color='#425466')
fig.tight_layout(rect=(0,.04,1,.93))
svg=ROOT/'pullback_gate.svg'
fig.savefig(svg)
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
fig.savefig(ROOT/'pullback_gate.png',dpi=160)
plt.close(fig)

pdf=canvas.Canvas(str(ROOT/'REPORT.pdf'),pagesize=(792,612))
navy=HexColor('#153457')
pdf.setFillColor(navy)
pdf.setFont('Helvetica-Bold',18)
pdf.drawString(35,572,'Multiplication-pullback words for six-point relations')
pdf.setFont('Helvetica',10)
pdf.drawString(35,555,'Complete toy component census; adaptive scaling remains inconclusive. [pcc:unverified]')
pdf.drawImage(str(ROOT/'pullback_gate.png'),38,226,width=715,height=300,preserveAspectRatio=True,anchor='c')
pdf.setFont('Helvetica-Bold',11)
pdf.drawString(35,207,'Exact findings')
pdf.setFont('Helvetica',9)
for i,line in enumerate([
    'All 35,224 six-subset witnesses per arm were checked; zero generic sources were captured in eight cells.',
    'For fixed m, x([m]P-R)-f has at most 7+2m^2 zeros; h grows as Theta(r^(1/12)), so fixed m fails.',
    'The registered adaptive rule has m0=Theta(r^(1/24)); these toy no-hits do not close that rule.',
    'Per-word Fp M/S/A and separate [m]F setup are recorded. No decoder or cold target DLP is built.'
]): pdf.drawString(35,190-14*i,line)
pdf.setFont('Helvetica-Bold',10)
pdf.drawString(35,113,'Evidence and scope')
pdf.setFont('Helvetica',8)
for i,line in enumerate([
    'Protocol/panel: research/prime_m6_lattes_word_20261222/PROTOCOL.md, PANEL.json, SEEDS.json',
    'Raw/replay: raw.csv, audit.py, audit.json; Rust: suite/examples/prime_m6_lattes_word_gate.rs',
    'Radius: https://www.site.uottawa.ca/~zhcheng/list_dec.pdf; multiplication degree: Elkies M223.24.',
    'FactorDB P checked 2026-12-22 UTC. No held-out logs, matched rho, or end-to-end gain.'
]): pdf.drawString(35,99-12*i,line)
pdf.setFont('Helvetica',8)
pdf.drawRightString(755,26,'1 / 1')
pdf.showPage(); pdf.save()
