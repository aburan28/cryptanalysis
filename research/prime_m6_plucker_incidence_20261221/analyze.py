#!/usr/bin/env python3
"""Render exact frozen component counters; no exponent fit or rho comparison."""
import csv
import math
from pathlib import Path
p=Path(__file__).parent
raw=list(csv.DictReader((p/'raw.csv').open()))
assert len(raw)==8
rows=[]
for x in raw:
    n=int(x['n']); r=int(x['r']); hits=int(x['hits']); support=int(x['support'])
    prob=support/r; source=int(x['source_fp'])/128; query=int(x['query_fp'])/128
    verify=int(x['verify_fp'])/hits if hits else math.inf
    optimistic=int(x['setup_fp'])+(n+1)*(source+query)/prob+(n+1)*verify
    rows.append(dict(rung=x['rung'],arm=x['arm'],p=x['p'],r=x['r'],n=x['n'],subsets=x['six_subsets'],support=x['support'],p_rel=f'{prob:.9f}',hits=x['hits'],rank=x['native_rank'],common_rank=x['common_rank'],mean_query_fp=f'{query:.1f}',mean_fp_per_test=f'{int(x["query_fp"])/int(x["tests"]):.2f}',optimistic_cold_fp=f'{optimistic:.1f}',sqrt_r=f'{math.sqrt(r):.1f}',peak_entries=x['feature_entries']))
with (p/'analysis.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
# Two matched arms on each curve; bar lengths are log10(query Fp count) to retain labels.
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="950" height="410" viewBox="0 0 950 410">',
'<rect width="950" height="410" fill="#fffdf8"/>',
'<text x="42" y="31" font-family="Arial" font-size="20" fill="#172a40">Matched relation query cost on fresh toy curves</text>',
'<text x="42" y="54" font-family="Arial" font-size="12" fill="#58697a">Logarithmic bar length; exact counts at right. Identical sources and factor bases</text>']
for j in range(4):
    pair=rows[2*j:2*j+2];y=88+j*76
    svg.append(f'<text x="42" y="{y+20}" font-family="Arial" font-size="14" fill="#172a40">r={pair[0]["r"]}</text>')
    svg.append(f'<text x="42" y="{y+39}" font-family="Arial" font-size="11" fill="#58697a">p_rel={pair[0]["p_rel"]}</text>')
    for k,z in enumerate(pair):
        value=float(z['mean_query_fp']);length=590*math.log10(value)/7;yy=y+k*25
        color='#d76d52' if z['arm']=='plucker' else '#3d79a7'
        svg.append(f'<rect x="180" y="{yy}" width="{length:.1f}" height="17" rx="3" fill="{color}"/>')
        svg.append(f'<text x="{187+length:.1f}" y="{yy+13}" font-family="Arial" font-size="12" fill="#172a40">{z["arm"]}: {value:,.0f} Fp ops/source</text>')
svg.append('<text x="42" y="398" font-family="Arial" font-size="11" fill="#58697a">Component diagnostic only; no cold log recovery or rho speed claim.</text></svg>')
(p/'cost.svg').write_text('\n'.join(svg))
# Exact modular-r rank elimination on the retained first-hit rows, separate
# from Fp operation counts because these are different prime fields.
source_rows=list(csv.DictReader((p/'raw_rows.csv').open()))
rank_cost=[]
for cell in rows:
    rr=int(cell['r']);data=[[int(t) for t in q['row'].split(':')]
        for q in source_rows if q['rung']==cell['rung'] and q['arm']==cell['arm'] and q['hit']=='1']
    assert len(data)==int(cell['hits'])
    ops={'mul':0,'square':0,'add':0,'inverse':0}
    def multiply(a,b):ops['mul']+=1;return a*b%rr
    def power(a,e):
        z=1
        while e:
            if e&1:z=multiply(z,a)
            e>>=1
            if e:ops['square']+=1;a=a*a%rr
        return z
    piv=0;cols=int(cell['n'])+1
    for j in range(cols):
        if piv==len(data):break
        t=next((k for k in range(piv,len(data)) if data[k][j]),None)
        if t is None:continue
        data[piv],data[t]=data[t],data[piv]
        ops['inverse']+=1;inv=power(data[piv][j],rr-2)
        for k in range(j,cols):data[piv][k]=multiply(data[piv][k],inv)
        for i in range(len(data)):
            if i==piv:continue
            factor=data[i][j]
            for k in range(j,cols):
                prod=multiply(factor,data[piv][k]);ops['add']+=1
                data[i][k]=(data[i][k]+rr-prod)%rr
        piv+=1
    assert piv==int(cell['rank'])
    rank_cost.append(dict(rung=cell['rung'],arm=cell['arm'],r=rr,n=cell['n'],rows=len(data),rank=piv,modr_mul=ops['mul'],modr_square=ops['square'],modr_add=ops['add'],modr_inverse=ops['inverse']))
with (p/'rank_cost.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rank_cost[0]);w.writeheader();w.writerows(rank_cost)
