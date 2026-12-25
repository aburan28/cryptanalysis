#!/usr/bin/env python3
"""Render the frozen RR-zero screen from recorded trial/control JSON."""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent


def main():
    curves=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    alltrials=[];bounds={}
    for panel in ('dev','holdout'):
        blob=json.loads((HERE/f'candidate-{panel}.json').read_text())
        alltrials+=blob['trials']
        bounds.update({z['p']:z for z in blob['bounds']})
    controls=json.loads((HERE/'controls.json').read_text())
    out=[]
    for row in curves:
        p,r,B=row['p'],row['r'],row['B']
        z=[t for t in alltrials if t['p']==p]
        c=[v for v in controls if v['p']==p]
        assert len(z)==256 and len(c)==4
        avg={name:sum(t['root_ops'].get(name,0) for t in z)/256 for name in ('M','S','A','I')}
        cost=sum(avg.values())
        rho=sum(sum(v['rho32']['ops'].values()) for v in c)/4
        bsgs=sum(sum(v['bsgs']['ops'].values()) for v in c)/4
        out.append(dict(p=p,r=r,B=B,degree=row['d'],trials=256,
                        accepted=sum(t['accepted'] for t in z),
                        mean_zeros=sum(t['zero_count'] for t in z)/256,
                        mean_M=avg['M'],mean_S=avg['S'],mean_A=avg['A'],mean_I=avg['I'],
                        mean_root_fp_ops=cost,p_base_upper=bounds[p]['upper_float'],
                        cost_per_base_lower=cost/bounds[p]['upper_float'],
                        sqrt_r=math.sqrt(r),mean_bsgs_fp_ops=bsgs,
                        mean_rho32_fp_ops=rho,ratio_to_bsgs_lower=cost/bounds[p]['upper_float']/bsgs,
                        ratio_to_rho_lower=cost/bounds[p]['upper_float']/rho,
                        peak_rss_bytes=max(t['peak_rss_bytes'] for t in z),
                        split_attempts=sum(t['split_attempts'] for t in z),
                        repeated_norm=sum(t['repeated_norm_degree']>0 for t in z),
                        double_branch=sum(t['double_branch'] for t in z),
                        leading_degree_drops=sum(t['leading_degree_drop']>0 for t in z)))
    with (HERE/'summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)

    plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans'})
    fig,ax=plt.subplots(figsize=(9,5.4))
    ps=[str(z['p']) for z in out]
    xs=list(range(4))
    ax.plot(xs,[z['cost_per_base_lower'] for z in out],marker='o',lw=2.4,label='RR zero-base cost floor')
    ax.plot(xs,[z['mean_bsgs_fp_ops'] for z in out],marker='s',lw=1.6,label='Cold BSGS, same Q (mean)')
    ax.plot(xs,[z['mean_rho32_fp_ops'] for z in out],marker='^',lw=1.6,label='Cold negation-aware rho, same Q (mean)')
    ax.plot(xs,[z['sqrt_r'] for z in out],ls=':',color='gray',label='sqrt(r) scale')
    ax.set_yscale('log');ax.set_xticks(xs,ps);ax.set_xlabel('Field prime p (last rung is untouched holdout)')
    ax.set_ylabel('Counted Fp primitive ops; optimistic cost floor')
    ax.set_title('Uniform RR zero-divisor factor bases: factorial rejection cost')
    ax.grid(axis='y',alpha=.25);ax.legend(loc='upper left',fontsize=8)
    fig.text(.08,.03,'256 function draws and 4 natural targets per curve. Candidate line excludes setup, relations, LA and descent.',fontsize=8)
    fig.tight_layout(rect=(0,.055,1,1))
    fig.savefig(HERE/'cost-comparison.svg')
    fig.savefig(HERE/'cost-comparison.pdf')
    plt.close(fig)
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
