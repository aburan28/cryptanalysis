#!/usr/bin/env python3
"""Build summary CSV and shareable cost chart from frozen raw outputs."""
import csv
import json
import statistics
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).parent
candidate={x['p']:x for phase in ('dev','holdout')
           for x in json.loads((HERE/f'candidate-{phase}.json').read_text())['curves']}
controls=json.loads((HERE/'controls.json').read_text())
selection=json.loads((HERE/'selection.json').read_text())['selection']
rows=[]
for item in selection:
    p=item['p'];c=candidate[p];d=[x for x in controls if x['p']==p]
    row={'p':p,'r':item['r'],'L':item['L'],'N':item['N'],
         'bsgs_mean_fp_ops':statistics.mean(sum(x['bsgs']['fp_ops'].values()) for x in d),
         'rho_mean_fp_ops':statistics.mean(sum(x['rho32']['fp_ops'].values()) for x in d),
         'candidate_peak_rss_bytes':c['peak_rss_bytes']}
    for arm in ('blocks','paired'):
        z=c['arms'][arm]
        row.update({f'{arm}_T':z['T'],f'{arm}_S':z['S'],f'{arm}_hits_per_1024':z['hits'],
                    f'{arm}_base_fp_ops':sum(z['base_ops'].values()),
                    f'{arm}_table_fp_ops':sum(z['table_ops'].values()),
                    f'{arm}_source_mean_fp_ops':z['mean_source_fp_ops'],
                    f'{arm}_query_mean_fp_ops':z['mean_query_fp_ops'],
                    f'{arm}_mean_lookups':z['mean_lookups'],
                    f'{arm}_one_hit_uniform_reference_fp_ops':z['optimistic_one_hit_fp_ops'],
                    f'{arm}_N_hit_uniform_reference_fp_ops':z['optimistic_N_hit_fp_ops'],
                    f'{arm}_uniform_implemented_upper_p':z['S']/(item['r']-1),
                    f'{arm}_free_membership_lower_probes':(item['r']-1)/z['S']})
    rows.append(row)
with (HERE/'summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'figure.facecolor':'#ffffff'})
fig,ax=plt.subplots(figsize=(9.2,5.7))
fig.subplots_adjust(left=.11,right=.98,top=.89,bottom=.25)
xs=[x['r'] for x in rows]
series=[('blocks','Progression blocks','#db5a45','o'),
        ('paired','Paired random base','#087e8b','s')]
for key,name,color,mark in series:
    ys=[x[f'{key}_one_hit_uniform_reference_fp_ops'] for x in rows]
    ax.plot(xs,ys,marker=mark,linewidth=2.6,markersize=7,label=name,color=color)
ax.plot(xs,[x['bsgs_mean_fp_ops'] for x in rows],marker='^',linewidth=2.2,
        markersize=7,label='Cold BSGS',color='#334a77')
ax.plot(xs,[x['rho_mean_fp_ops'] for x in rows],marker='d',linewidth=2.2,
        markersize=7,label='Cold negation-aware rho',color='#85808e')
ax.set(xscale='log',yscale='log',xlabel='Prime subgroup order r (toy curves)',
       ylabel='Counted Fp primitives (M + S + A + I)',
       title='Compact triple sums lose six-sum coverage')
ax.set_xticks(xs,[f'{x:,}' for x in xs])
ax.grid(True,axis='y',alpha=.2)
ax.legend(loc='upper left',frameon=False,ncol=2)
for x in rows:
    ax.annotate(f"S={x['blocks_S']:,}",
                (x['r'],x['blocks_one_hit_uniform_reference_fp_ops']),
                xytext=(4,7),textcoords='offset points',fontsize=8,color='#a94332')
fig.text(.5,.045,'One-hit lines use S/r as an ideal uniform-group reference; the frozen mask-law correction is in AMENDMENT.md. Toy-only, [pcc:unverified].',
         ha='center',fontsize=8,color='#5b6876')
fig.savefig(HERE/'cost-comparison.pdf')
fig.savefig(HERE/'cost-comparison.svg')
svg=HERE/'cost-comparison.svg'
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
print('summary.csv cost-comparison.pdf cost-comparison.svg')
