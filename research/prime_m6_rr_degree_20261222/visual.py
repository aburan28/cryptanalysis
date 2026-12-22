#!/usr/bin/env python3
"""Source-linked chart for degree-elevated RR yield gate."""
import json,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent
rows=[json.loads(x) for x in (H/'results.jsonl').read_text().splitlines()]
fig,(a,b)=plt.subplots(1,2,figsize=(11,5.7))
for d,sty in ((7,'--'),(8,'-'),(9,':')):
    v=[]
    for p in sorted({x['p'] for x in rows}):
        row=next(x for x in rows if x['p']==p and x['d']==8 and x['k']==5)
        if d==7:
            T=1;prob=row['eligible_words']*6/(row['r']*math.comb(row['n'],5))
        else:
            prob=next(x['p_rel_upper'] for x in rows if x['p']==p and x['d']==d and x['k']==5)
        v.append((row['r'],prob))
    a.plot([x for x,y in v],[y for x,y in v],sty,marker='o',label=f'd={d}'+(' upper bound' if d==9 else ' exact'))
a.set_xscale('log');a.set_yscale('log');a.set_xlabel('subgroup order r');a.set_ylabel('natural-source relation probability')
a.set_title('k=5: degree elevation dilutes witnesses');a.legend(fontsize=8);a.grid(True,which='both',alpha=.25)
for p in sorted({x['p'] for x in rows}):
    v=[x for x in rows if x['p']==p and x['d']==8]
    b.plot([x['k'] for x in v],[x['optimistic_over_sqrt_r_floor'] for x in v],marker='o',label=f"r={v[0]['r']:,}")
b.axhline(1,color='black',ls='--',lw=1)
b.set_yscale('log');b.set_xticks(range(1,6));b.set_xlabel('pinned base points k')
b.set_ylabel('optimistic N/p_rel divided by sqrt(r)')
b.set_title('d=8 exact one-Fp-op trial floor');b.legend(fontsize=8);b.grid(True,which='both',alpha=.25)
fig.text(.06,.02,'Toy component gate; d=9 probability is a union upper bound. No cold logarithm solve or exponent fit.',fontsize=8)
fig.tight_layout(rect=[0,.05,1,1]);fig.savefig(H/'yield_gate.svg');fig.savefig(H/'REPORT.pdf')
