#!/usr/bin/env python3
"""Render an SVG cost-gap chart and a compact source-linked PDF report."""
import json
import math
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
rows = [json.loads(line) for line in (HERE/'results.jsonl').read_text().splitlines()]
ratios = []
for d in rows:
    num, den = d['word_incidence']
    ratios.append(d['n']*d['mean_trial_fp']*den/num/math.sqrt(d['r']))

W, H = 880, 430
bars = []
for i, (d, ratio) in enumerate(zip(rows, ratios)):
    x = 95+i*190
    h = 27*math.log10(ratio)
    bars.append(f'<rect x="{x}" y="{330-h:.1f}" width="105" height="{h:.1f}" rx="5" fill="#4973ba"/>')
    bars.append(f'<text x="{x+52}" y="{317-h:.1f}" text-anchor="middle" font-size="16" fill="#19365c">{ratio:.2e}</text>')
    bars.append(f'<text x="{x+52}" y="360" text-anchor="middle" font-size="15" fill="#233b59">r={d["r"]:,}</text>')
svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
<rect width="{W}" height="{H}" fill="#fbfcff"/>
<text x="44" y="42" font-family="Helvetica" font-size="23" font-weight="bold" fill="#172b48">Uniform four-pin pencils: cost gap to rho</text>
<text x="44" y="71" font-family="Helvetica" font-size="15" fill="#455d78">Diagnostic N × measured Fp ops / exact p_rel / sqrt(r); not an end-to-end solver</text>
<line x1="60" y1="330" x2="832" y2="330" stroke="#9bacbf" stroke-width="2"/>
<g font-family="Helvetica">{''.join(bars)}</g>
<text x="44" y="410" font-family="Helvetica" font-size="13" fill="#627890">Natural uniform target law; four ordinary prime-order toy curves. [pcc:unverified]</text>
</svg>'''
(HERE/'cost_gap.svg').write_text(svg)

pdf = canvas.Canvas(str(HERE/'REPORT.pdf'), pagesize=letter)
pdf.setTitle('Four-pin section pencils: natural yield and cost')
def label(x, y, value, size=10, bold=False, color=colors.HexColor('#223854')):
    pdf.setFillColor(color)
    pdf.setFont('Helvetica-Bold' if bold else 'Helvetica', size)
    pdf.drawString(x, y, value)

label(45, 750, 'Four-pin Semaev section pencils', 19, True)
label(45, 727, 'Exact natural yield and field-cost screen | 2026-12-22', 11)
label(45, 696, 'Decision: scoped negative for uniform pencil sampling. [pcc:unverified]', 11, True)
label(45, 674, 'The PR #354 six-summand decomposition oracle remains uninstantiated.', 10)
pdf.linkURL('https://github.com/isogeny-labs/workspace/pull/354', (45, 667, 490, 681))
label(45, 638, 'Exact law', 13, True)
label(45, 620, 'p_rel = C(N-4,2) / [r(p+1)] for uniform Q, four pins, projective parameter.', 10)
label(45, 602, 'At N = Theta(r^(1/6)), p = Theta(r): p_rel = Theta(r^(-5/3)).', 10)
label(45, 584, 'For Theta(N) relations, even one Fp operation/trial gives Omega(r^(11/6)).', 10)
label(45, 551, 'Actual section evaluator, 129 deterministic parameters per rung', 12, True)
label(45, 528, 'r', 10, True)
label(150, 528, 'exact p_rel', 10, True)
label(290, 528, 'mean Fp ops', 10, True)
label(420, 528, 'hits', 10, True)
label(490, 528, 'ratio / sqrt(r)', 10, True)
for i, (d, ratio) in enumerate(zip(rows, ratios)):
    y = 506-25*i
    num, den = d['word_incidence']
    label(45, y, f'{d["r"]:,}')
    label(150, y, f'{num/den:.3e}')
    label(290, y, f'{d["mean_trial_fp"]:.2f}')
    label(420, y, f'{d["observed_hits"]}/129')
    label(490, y, f'{ratio:.3e}')
label(45, 387, 'Counts include setup separately, failed trials, quadratic roots, sign recovery,', 9)
label(45, 372, 'M/S/A and inversion/square-root exponentiation. Zero hits are censored.', 9)
label(45, 347, 'Independent Sage: 516 sections, four planted correctness controls, all matched.', 9)
label(45, 332, 'No cold held-out log, sparse rank certificate, or general solver is claimed.', 9)
label(45, 301, 'Cost gap (logarithmic bar height)', 12, True)
for i, (d, ratio) in enumerate(zip(rows, ratios)):
    x = 70+i*135
    height = 15*math.log10(ratio)
    pdf.setFillColor(colors.HexColor('#4973ba'))
    pdf.rect(x, 80, 75, height, stroke=0, fill=1)
    label(x, 67, f'{d["r"]:,}', 8)
    label(x, 86+height, f'{ratio:.1e}', 8)
label(45, 39, 'Sources: crypto PR #7886; cryptanalysis PR #3255; frozen protocol and raw rows in this PR.', 8)
pdf.linkURL('https://github.com/isogeny-labs/crypto/pull/7886', (45, 32, 560, 48))
pdf.showPage()
label(45, 750, 'Scope, controls and open requirement', 17, True)
lines = [
    'The exact count uses full points and unordered six-distinct base words.',
    'Each word determines Q, 15 four-pin sets, and one section of its pencil.',
    'A projective parameter includes the leading-degree-drop/infinity branch.',
    'Uniform section sampling is defeated by density before linear algebra.',
    'Direct five-point completion and 3+3 meet-in-the-middle are stronger',
    'controls. Best existing IC and matched automorphism-aware rho remain',
    'necessary for any end-to-end positive performance claim.',
    '',
    'A nonuniform, coordinate-only selector for factor-base-rich pencils is',
    'still an open route. It must pay cold construction, failed selections,',
    'root work, memory, rank solving, target descent and verification.',
    '',
    'This four-rung toy panel does not support growing-size security claims.',
    'Research-kb and the local lead atlas were unavailable in this checkout.',
    'FactorDB status and exact run checks are in the committed session log.',
]
for i, line in enumerate(lines):
    label(45, 714-25*i, line, 10)
label(45, 258, 'Reproduce', 12, True)
label(45, 237, 'python3 research/prime_m6_pencil_sampling_20261222/harness.py', 9)
label(45, 220, 'sage research/prime_m6_pencil_sampling_20261222/independent_sage.sage', 9)
label(45, 186, 'Evidence: PROTOCOL.md, results.jsonl, sage_audit.jsonl, NEGATIVE_RESULTS.md.', 9)
label(45, 57, '[pcc:unverified] All producer measurements and derivations await independent review.', 9)
pdf.save()
