import json,collections,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
D=json.load(open('benchmarks/20261221-prime-m6-group-algebra/cold-control.json'))['curves']
fig,ax=plt.subplots(figsize=(7.2,3.4))
for i,marker in enumerate(('o','s')):
 r=[];a=[];b=[]
 for row in D:
  t=row['targets'][i];idx=collections.Counter(t['index_cost']);idx.update(t['index_verify_cost'])
  rho=collections.Counter(t['rho_precomp_cost'])
  for z in t['rho_restarts']:
   for key in ('start_cost','walk_cost','verify_cost'):rho.update(z[key])
  total=lambda c:sum(c[k] for k in ('M','S','A','inv_M','inv_S'))
  r.append(row['r']);a.append(total(idx));b.append(total(rho))
 ax.loglog(r,a,marker+'-',color='#2474a6',label='Cold index' if i==0 else None)
 ax.loglog(r,b,marker+'--',color='#d06739',label='Matched negation rho' if i==0 else None)
ax.set_xlabel('Prime subgroup order r (public toy panel)')
ax.set_ylabel('Underlying Fp M/S/A including inversion expansion')
ax.set_title('Eight fresh coordinate-only cold logs')
ax.grid(True,which='both',alpha=.25);ax.legend(fontsize=8);fig.tight_layout()
out=Path(__file__).parent;fig.savefig(out/'cold-control.svg');fig.savefig(out/'cold-control.png',dpi=160)
