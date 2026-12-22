#!/usr/bin/env python3
"""Render a compact chart and source-linked PDF from frozen gcd rows."""
import json
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas

HERE=Path(__file__).resolve().parent
rows=[json.loads(s) for s in (HERE/'results.jsonl').read_text().splitlines()]
ratios=[d['mean_pin_fp']/d['mean_direct_fp'] for d in rows]
bars=[]
for i,(d,z) in enumerate(zip(rows,ratios)):
    x=95+i*190;h=8*z
    bars += [f'<rect x="{x}" y="{310-h:.1f}" width="105" height="{h:.1f}" rx="5" fill="#8a689e"/>',
             f'<text x="{x+52}" y="{297-h:.1f}" text-anchor="middle" font-size="17" fill="#553567">{z:.2f}x</text>',
             f'<text x="{x+52}" y="340" text-anchor="middle" font-size="15" fill="#233b59">r={d["r"]:,}</text>']
svg=f'''<svg xmlns="http://www.w3.org/2000/svg" width="880" height="400" viewBox="0 0 880 400">
<rect width="880" height="400" fill="#fbfcff"/>
<text x="44" y="42" font-family="Helvetica" font-size="23" font-weight="bold" fill="#172b48">Joint-root gcd versus direct completion</text>
<text x="44" y="70" font-family="Helvetica" font-size="15" fill="#455d78">Fp M+S+A per four-pin pencil; same coordinate target and base</text>
<line x1="60" y1="310" x2="832" y2="310" stroke="#9bacbf" stroke-width="2"/>
<g font-family="Helvetica">{''.join(bars)}</g>
<text x="44" y="381" font-family="Helvetica" font-size="13" fill="#627890">Natural pinset hit probability at most C(N-4,2)/r. [pcc:unverified]</text>
</svg>'''
(HERE/'cost_gap.svg').write_text(svg)

pdf=canvas.Canvas(str(HERE/'REPORT.pdf'),pagesize=letter)
pdf.setTitle('Root-free joint two-root pencil gcd')
def put(x,y,s,size=10,bold=False):
    pdf.setFillColor(colors.HexColor('#203650'))
    pdf.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    pdf.drawString(x,y,s)
put(42,750,'Root-free joint two-root pencil gcd',18,True)
put(42,727,'Cold six-summand component screen | 2026-12-22 | [pcc:unverified]',10)
put(42,693,'Decision: scoped negative for target-independent four-pin selection.',11,True)
put(42,670,'Fraction-free quotient-Horner computes two remainder polynomials.',10)
put(42,652,'Their gcd tests both residual x roots without fifth-point enumeration.',10)
put(42,622,'Exact density floor',13,True)
put(42,601,'E[pairs per pinset] = C(N-4,2)/r; event probability is no greater.',10)
put(42,584,'At N=Theta(r^(1/6)), Theta(N) relations cost Omega(r^(5/6))',10)
put(42,567,'even if each pinset test uses one field operation.',10)
put(42,536,'Matched fixed-target component panel',12,True)
for x,s in [(42,'r'),(123,'exact mean p_rel'),(275,'gcd Fp/pin'),(389,'direct Fp/pin'),(499,'x-only/full')]:put(x,515,s,9,True)
for i,d in enumerate(rows):
    y=492-24*i
    values=[(42,f'{d["r"]:,}'),(123,f'{d["exact_mean_event_probability"]:.6g}'),
            (275,f'{d["mean_pin_fp"]:.2f}'),(389,f'{d["mean_direct_fp"]:.0f}'),
            (499,f'{sum(z["x_only_rejections"] for z in d["rows"])}/{d["total_hits"]}')]
    for x,s in values:put(x,y,s,9)
put(42,374,'Zeros on the fixed targets are censored; natural support was enumerated.',9)
put(42,357,'Sage independently replayed 32 first-rung quotient identities and gcds.',9)
put(42,332,'Counted gcd/direct field-operation ratio on paired inputs',12,True)
for i,(d,z) in enumerate(zip(rows,ratios)):
    x=77+135*i;h=z*6
    pdf.setFillColor(colors.HexColor('#8a689e'))
    pdf.rect(x,105,75,h,stroke=0,fill=1)
    put(x,91,f'{d["r"]:,}',8)
    put(x,111+h,f'{z:.1f}x',8)
put(42,59,'No cold log recovery, rank solve, matched rho, or security claim.',9)
put(42,41,'Sources: workspace PR #354; crypto PR #7886; cryptanalysis PRs #3297/#3298.',8)
pdf.linkURL('https://github.com/isogeny-labs/workspace/pull/354',(42,34,570,48))
pdf.showPage()
put(42,750,'Accounting and unresolved selector',17,True)
lines=[
 'M/S/A/I counts include section kernels, polynomial construction, quotient',
 'Horner, Euclidean gcd, leading-factor stripping, root/sign recovery and',
 'rejected x-only candidates. Inversion exponentiation is charged once.',
 'The direct arm uses the same Q, base and four-pin subsets.',
 'Peak recorded field storage was 227 elements; process RSS below 20 MB.',
 'Sparse linear algebra, target descent and verification add cost.',
 '',
 'The missing step is an adaptive coordinate-only four-pin selector that',
 'finds relation-bearing pinsets in O(N^(2+o(1))) total cold work.',
 'This panel cannot establish a growing-size ECDLP result.',
 '',
 'Reproduce: python3 research/prime_m6_pencil_gcd_20261222/harness.py',
 'Replay: sage research/prime_m6_pencil_gcd_20261222/independent_sage.sage',
 'Evidence: PROTOCOL.md, results.jsonl, sage_audit.json, NEGATIVE_RESULTS.md.',
]
for i,s in enumerate(lines):put(42,716-29*i,s,9)
put(42,55,'[pcc:unverified] Producer calculations await independent review.',9)
pdf.save()
