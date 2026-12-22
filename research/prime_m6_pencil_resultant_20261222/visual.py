#!/usr/bin/env python3
"""Render a source-linked PDF and SVG from exact frozen resultant rows."""
import json
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
rows = [json.loads(line) for line in (HERE/'results.jsonl').read_text().splitlines()]
ratios = [d['selector_per_fifth']/d['direct_per_fifth'] for d in rows]

bars=[]
for i,(d,ratio) in enumerate(zip(rows,ratios)):
    x=95+190*i
    h=ratio*8
    bars.append(f'<rect x="{x}" y="{300-h:.1f}" width="105" height="{h:.1f}" rx="5" fill="#b65f4e"/>')
    bars.append(f'<text x="{x+52}" y="{287-h:.1f}" text-anchor="middle" font-size="17" fill="#713a31">{ratio:.2f}x</text>')
    bars.append(f'<text x="{x+52}" y="330" text-anchor="middle" font-size="15" fill="#233b59">r={d["r"]:,}</text>')
svg=f'''<svg xmlns="http://www.w3.org/2000/svg" width="880" height="400" viewBox="0 0 880 400">
<rect width="880" height="400" fill="#fbfcff"/>
<text x="44" y="42" font-family="Helvetica" font-size="23" font-weight="bold" fill="#172b48">Factor-base resultant versus direct completion</text>
<text x="44" y="70" font-family="Helvetica" font-size="15" fill="#455d78">Fp M+S+A per distinguished fifth-point test; paired four-pin inputs</text>
<line x1="60" y1="300" x2="832" y2="300" stroke="#9bacbf" stroke-width="2"/>
<g font-family="Helvetica">{''.join(bars)}</g>
<text x="44" y="380" font-family="Helvetica" font-size="13" fill="#627890">128 fixed pencils per toy rung; exact natural hit law is (N-5)/r. [pcc:unverified]</text>
</svg>'''
(HERE/'cost_gap.svg').write_text(svg)

pdf=canvas.Canvas(str(HERE/'REPORT.pdf'),pagesize=letter)
pdf.setTitle('Factor-base resultant selection on six-summand pencils')
def write(x,y,s,size=10,bold=False):
    pdf.setFillColor(colors.HexColor('#203650'))
    pdf.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    pdf.drawString(x,y,s)
write(42,750,'Factor-base resultant pencil selector',18,True)
write(42,727,'Cold six-summand component test | 2026-12-22 | [pcc:unverified]',10)
write(42,692,'Decision: scoped negative for this explicit selector.',12,True)
write(42,670,'The resultant factors into 2(N-4) signed linear forms.',10)
write(42,653,'It replaces a p-parameter scan with fifth-point incidences.',10)
write(42,625,'Exact natural law and exponent',13,True)
write(42,603,'p_rel = (N-5)/r for a distinguished fifth point and uniform Q.',10)
write(42,586,'At N=Theta(r^(1/6)), Theta(N) relations need Omega(N^6)=Omega(r)',10)
write(42,569,'cold candidate work even at one Fp operation per trial.',10)
write(42,538,'Paired fixed-target component measurements',12,True)
for x,t in [(42,'r'),(142,'fifth tests'),(246,'selector Fp'),(355,'direct Fp'),(467,'selector/direct')]:
    write(x,516,t,9,True)
for i,(d,ratio) in enumerate(zip(rows,ratios)):
    y=493-24*i
    for x,t in [(42,f'{d["r"]:,}'),(142,f'{d["fifth_tests"]:,}'),
                (246,f'{d["selector_per_fifth"]:.2f}'),
                (355,f'{d["direct_per_fifth"]:.2f}'),(467,f'{ratio:.2f}x')]:
        write(x,y,t,9)
write(42,378,'All 11,008 fixed-target fifth tests had zero hits; these are censored.',9)
write(42,360,'Sage replay checked 128 pencils, 4,083 projective candidates, collisions,',9)
write(42,345,'infinity, degree drop, and a planted correctness control.',9)
write(42,319,'Relative field-operation cost on the matched input',12,True)
for i,(d,ratio) in enumerate(zip(rows,ratios)):
    x=77+135*i
    h=ratio*7
    pdf.setFillColor(colors.HexColor('#b65f4e'))
    pdf.rect(x,102,74,h,fill=1,stroke=0)
    write(x,88,f'{d["r"]:,}',8)
    write(x,108+h,f'{ratio:.1f}x',8)
write(42,59,'No cold held-out log, full rank solve, or security claim is made.',9)
write(42,42,'Sources: workspace PR #354; crypto PR #7886; cryptanalysis PR #3297.',8)
pdf.linkURL('https://github.com/isogeny-labs/workspace/pull/354',(42,36,570,50))
pdf.showPage()
write(42,750,'Accounting and open requirement',17,True)
lines=[
 'The factorized resultant gives both P and -P linear-form roots.',
 'Full-point sign recovery and proportional-root deduplication are charged.',
 'The direct completion control uses the same Q, base, and four-pin sets.',
 'Exponentiation M/S is charged once; I, Legendre and sqrt are event counts.',
 'Python process peak RSS was 18.35-19.02 MB; streaming field storage is O(N).',
 'Sparse linear algebra, target descent and verification add nonnegative cost.',
 '',
 'The missing step is a nonuniform joint two-root selector over all pencils',
 'that avoids Theta(N^5) fifth-point incidences at fully charged cold cost.',
 'The four toy sizes do not justify growing-size attack or security claims.',
 'Research-kb and local lead atlas were unavailable in this checkout.',
 '',
 'Reproduce: python3 research/prime_m6_pencil_resultant_20261222/harness.py',
 'Replay: sage research/prime_m6_pencil_resultant_20261222/independent_sage.sage',
 'Evidence: PROTOCOL.md, results.jsonl, sage_audit.json, NEGATIVE_RESULTS.md.',
]
for i,line in enumerate(lines):
    write(42,714-28*i,line,9)
write(42,55,'[pcc:unverified] Producer calculations await independent review.',9)
pdf.save()
