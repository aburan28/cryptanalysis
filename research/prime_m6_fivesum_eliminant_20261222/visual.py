#!/usr/bin/env python3
"""Render five-sum materialization and exact one-pin yield from raw rows."""
import json,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent
rows=[json.loads(x) for x in (H/'results.jsonl').read_text().splitlines()]
r=[x['r'] for x in rows]
fig,(a,b)=plt.subplots(1,2,figsize=(10.8,5.5))
a.plot(r,[x['distinct_x'] for x in rows],marker='o',label='distinct five-sum x keys')
a.plot(r,[math.sqrt(x) for x in r],ls='--',label='sqrt(r) scale')
a.plot(r,[x**(1/3) for x in r],ls=':',label='r^(1/3) scale')
a.set_xscale('log');a.set_yscale('log');a.set_xlabel('subgroup order r')
a.set_ylabel('field elements / scale (separate units)')
a.set_title('Materialized eliminant degree');a.grid(True,which='both',alpha=.25);a.legend(fontsize=8)
b.plot(r,[x['p_rel'] for x in rows],marker='o',label='exact one-pin relation yield')
b.plot(r,[x['sign_false_points']/x['r'] for x in rows],marker='s',label='x-only wrong-sign probability')
b.set_xscale('log');b.set_yscale('log');b.set_xlabel('subgroup order r');b.set_ylabel('full-group probability')
b.set_title('Natural yield and sign filter');b.grid(True,which='both',alpha=.25);b.legend(fontsize=8)
fig.text(.06,.02,'Toy component screen; no exponent fit. The output-size bound applies only to materialized univariate eliminants.',fontsize=8)
fig.tight_layout(rect=[0,.05,1,1]);fig.savefig(H/'support_gate.svg');fig.savefig(H/'REPORT.pdf')
