#!/usr/bin/env python3
"""Render structured-base screen from frozen JSON, without rerunning trials."""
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
    blobs=[json.loads((HERE/f'candidate-{x}.json').read_text()) for x in ('dev','holdout')]
    summaries={m['p']:m for b in blobs for m in b['summaries']}
    probes=[x for b in blobs for x in b['probes']]
    audit={x['p']:x for x in json.loads((HERE/'audit.json').read_text())}
    controls=json.loads((HERE/'controls.json').read_text())
    out=[]
    for row in curves:
        p,r,N=row['p'],row['r'],row['N'];m=summaries[p]
        v=[x for x in probes if x['p']==p];c=[x for x in controls if x['p']==p]
        assert len(v)==1024 and len(c)==4
        q=sum(sum(x['query_ops'].values()) for x in v)/1024
        src=sum(sum(x['source_ops'].values()) for x in v)/1024
        setup=sum(m['base_setup_ops'].values())+sum(m['triple_ops'].values())
        bsgs=sum(sum(x['bsgs']['ops'].values()) for x in c)/4
        rho=sum(sum(x['rho32']['ops'].values()) for x in c)/4
        curve_candidates=sum(t['p']==p for t in json.loads((HERE/'curve-selection.json').read_text())['trail'])
        out.append(dict(p=p,r=r,N=N,curve_candidates=curve_candidates,
                        curve_order_x_tests=curve_candidates*p,root_table_squares=p,
                        base_setup_fp_ops=sum(m['base_setup_ops'].values()),triple_setup_fp_ops=sum(m['triple_ops'].values()),
                        complement_setup_fp_ops=sum(m['complement_ops'].values()),triple_keys=m['triple_keys'],
                        canonical_six=m['canonical_six'],S=m['S'],S_distinct=m['S_distinct'],
                        p_rel=m['p_rel'],p_rel_distinct=m['p_rel_distinct'],probes=1024,
                        hits=sum(x['hit'] for x in v),distinct_hits=sum(x['distinct_hit'] for x in v),
                        mean_source_fp_ops=src,mean_query_fp_ops=q,
                        favorable_one_relation_fp_ops=setup+q/m['p_rel'],
                        recorded_one_relation_fp_proxy=p+setup+(src+q)/m['p_rel'],sqrt_r=math.sqrt(r),
                        mean_cold_bsgs_fp_ops=bsgs,mean_cold_rho_fp_ops=rho,
                        known_divisor_rank=audit[p]['known_divisor_rank'],
                        observed_augmented_rank=audit[p]['observed_augmented_rank'],
                        columns=audit[p]['columns'],peak_rss_bytes=m['peak_rss_bytes']))
    with (HERE/'summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)

    plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans'})
    fig,ax=plt.subplots(figsize=(9,5.4))
    xx=list(range(4));labels=[str(x['p']) for x in out]
    ax.plot(xx,[x['favorable_one_relation_fp_ops'] for x in out],lw=2.3,marker='o',label='Structured-base favorable one-row floor')
    ax.plot(xx,[x['mean_cold_bsgs_fp_ops'] for x in out],lw=1.6,marker='s',label='Cold BSGS, same Q (mean)')
    ax.plot(xx,[x['mean_cold_rho_fp_ops'] for x in out],lw=1.6,marker='^',label='Cold negation-aware rho, same Q (mean)')
    ax.plot(xx,[x['sqrt_r'] for x in out],lw=1,ls=':',color='gray',label='sqrt(r) scale')
    ax.set_yscale('log');ax.set_xticks(xx,labels)
    ax.set_xlabel('Field prime p (last rung is untouched holdout)')
    ax.set_ylabel('Counted Fp primitive operations')
    ax.set_title('Prescribed-zero divisor: rank one and no cold lookup gain')
    ax.grid(axis='y',alpha=.25);ax.legend(loc='upper left',fontsize=8)
    fig.text(.08,.03,'Each rung: 1 constructed base, 1,024 masked probes, 4 natural targets. Floor excludes source, LA and descent.',fontsize=8)
    fig.tight_layout(rect=(0,.055,1,1))
    fig.savefig(HERE/'cost-comparison.svg');fig.savefig(HERE/'cost-comparison.pdf')
    plt.close(fig)
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
