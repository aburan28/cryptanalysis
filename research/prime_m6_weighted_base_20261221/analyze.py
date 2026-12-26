#!/usr/bin/env python3
"""Render the frozen component diagnostic from raw Rust counters; no fit or claim."""
import csv
import math
from pathlib import Path
p=Path(__file__).parent
rows=list(csv.DictReader((p/'raw.csv').open()))
summary=[]
for x in rows:
    n=int(x['n']); pr=float(x['p_rel']); hit=int(x['hits'])
    setup=int(x['setup_fp']); source=int(x['source_fp'])/128
    probe=int(x['probe_fp'])/128; verify=int(x['verify_fp'])/max(hit,1)
    # Optimistic: assumes every success adds an independent row and ignores LA.
    gate=setup+(n+1)*(source+probe)/pr+(n+1)*verify
    summary.append(dict(rung=x['rung'],arm=x['arm'],r=x['r'],n=x['n'],support=x['support'],p_rel=x['p_rel'],hits=x['hits'],rank=x['rank'],mean_probe_fp=f'{probe:.1f}',optimistic_fp=f'{gate:.1f}',sqrt_r=f'{math.sqrt(int(x["r"])):.1f}',ratio=f'{gate/math.sqrt(int(x["r"])):.1f}'))
with (p/'analysis.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=summary[0]);w.writeheader();w.writerows(summary)
# Minimal vector figure in units of log10(Fp ops); source values are in analysis.csv.
width=930;height=370
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
'<rect width="930" height="370" fill="#fffdf8"/>','<text x="44" y="32" font-family="Arial" font-size="20" fill="#172a40">Optimistic cold relation cost exceeds sqrt(r)</text>',
'<text x="44" y="55" font-family="Arial" font-size="12" fill="#576574">Includes source generation and setup; omits elimination and descent</text>']
for j in range(4):
    rr=summary[2*j:2*j+2]; y=88+j*67
    svg.append(f'<text x="44" y="{y+19}" font-family="Arial" font-size="14" fill="#172a40">r={rr[0]["r"]}</text>')
    for k,z in enumerate(rr):
        v=float(z['optimistic_fp']); x=185;bar=600*math.log10(v)/8
        color='#acb8c5' if k==0 else '#3e78a8';yy=y+k*25
        svg.append(f'<rect x="{x}" y="{yy}" width="{bar:.1f}" height="17" rx="3" fill="{color}"/>')
        svg.append(f'<text x="{x+bar+8:.1f}" y="{yy+13}" font-family="Arial" font-size="12" fill="#172a40">{z["arm"]}: {int(v):,}</text>')
svg.append('<text x="44" y="360" font-family="Arial" font-size="11" fill="#576574">Toy diagnostic only. Weighted support gains do not change the exponent.</text></svg>')
(p/'cost.svg').write_text('\n'.join(svg))
