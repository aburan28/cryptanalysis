import json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
D=json.load(open('benchmarks/20261221-prime-m6-group-algebra/raw.json'))['curves']
r=[d['r'] for d in D];n=[d['N'] for d in D]
fig,ax=plt.subplots(figsize=(7.2,3.25))
ax.loglog(r,r,'o-',lw=2,label='Cold cyclic index: r group steps')
ax.loglog(r,[5*x**3 for x in n],'s--',lw=1.8,label='Direct 3+3: 4N³ setup + N³ probes for one Q')
ax.loglog(r,[x**(1/3) for x in r],'^:',lw=1.8,label='Requested cube-root total work')
ax.set_xlabel('Prime subgroup order r (public toy panel)');ax.set_ylabel('Group steps / reference units')
ax.set_title('Dense cyclicization dominates the cold boundary')
ax.grid(True,which='both',alpha=.24);ax.legend(fontsize=8);fig.tight_layout()
out=Path(__file__).parent;fig.savefig(out/'cost-bound.svg');fig.savefig(out/'cost-bound.png',dpi=160)
