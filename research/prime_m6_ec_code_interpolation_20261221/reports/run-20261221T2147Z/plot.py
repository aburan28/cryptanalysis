import json,math,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
D=json.load(open('benchmarks/20261221-prime-m6-ec-code/raw.json'))['curves']
r=[d['r'] for d in D]
n=[d['N'] for d in D]
fig,ax=plt.subplots(figsize=(7.2,3.4))
ax.loglog(r,[6*nn*rr for rr,nn in zip(r,n)],'o-',lw=2,label='Explicit tuple tests for 6N hits (optimistic)')
ax.loglog(r,[math.sqrt(rr) for rr in r],'s--',lw=1.8,label='Square-root work reference')
ax.loglog(r,[rr**(1/3) for rr in r],'^:',lw=1.8,label='Goal: cube-root total cold work')
ax.set_xlabel('Prime subgroup order r (public toy panel)')
ax.set_ylabel('Tests / reference units')
ax.set_title('No root-forcing window: explicit tuple fallback')
ax.grid(True,which='both',alpha=.25)
ax.legend(fontsize=8)
fig.tight_layout()
out=Path(__file__).parent
fig.savefig(out/'cost-bound.svg');fig.savefig(out/'cost-bound.png',dpi=160)
