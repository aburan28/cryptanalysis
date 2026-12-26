#!/usr/bin/env python3
"""Render the exact natural-source component gate from results.jsonl."""
import json, math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent
rows=[json.loads(x) for x in (H/'results.jsonl').read_text().splitlines()]
fig,ax=plt.subplots(figsize=(9,5.7))
for p in sorted({x['p'] for x in rows}):
    rs=[x for x in rows if x['p']==p]
    ax.plot([x['k'] for x in rs],[x['optimistic_over_sqrt_r'] for x in rs],marker='o',label=f"r={rs[0]['r']:,}")
ax.axhline(1,color='black',ls='--',lw=1,label='rho-scale gate')
ax.set_yscale('log'); ax.set_xticks(range(1,6))
ax.set_xlabel('Pinned base points k')
ax.set_ylabel('Optimistic N / p_rel divided by sqrt(r)')
ax.set_title('Partial RR pinning: exact full-group yield, one Fp op per trial')
ax.grid(True,which='both',alpha=.25); ax.legend(fontsize=9)
fig.text(.08,.02,'Exact p_rel includes exceptional-source failures. Toy component gate only; no ECDLP solve or exponent fit.',fontsize=8)
fig.tight_layout(rect=[0,.05,1,1]); fig.savefig(H/'yield_gate.svg'); fig.savefig(H/'REPORT.pdf')
