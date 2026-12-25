#!/usr/bin/env python3
"""Materialize the frozen arm-level cost/yield boundary without fitting exponents."""
import csv
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
out=[]
for panel in ('dev','holdout'):
    for x in json.loads((HERE/f'candidate-{panel}.json').read_text()):
        primitive=lambda v:sum(v.get(k,0) for k in ('M','S','A','I'))
        setup=primitive(x['setup_ops'])
        trial=primitive(x['source_query_ops'])/x['source_tests']
        T=x['T'];r=x['r']
        out.append(dict(panel=panel,p=x['p'],r=r,rep=x['rep'],B=x['B'],
            canonical=x['canonical'],S=x['S'],T=T,
            p_rel=x['S']/r,p_retained=T/r,
            true_tuple_retained=x['true_tuple_retained'],
            false_point_pairs=x['checksum_false_point_pairs'],
            setup_primitive_sum=setup,mean_trial_primitive_sum=trial,
            filtered_gate_primitive_sum=setup+trial*r/T if T else 'infinity',
            enumeration_plus_probe_floor=x['canonical']+r/T if T else 'infinity',
            peak_rss_bytes=x['peak_rss_bytes']))
with (HERE/'summary.csv').open('w',newline='') as fh:
    writer=csv.DictWriter(fh,fieldnames=list(out[0]),lineterminator='\n')
    writer.writeheader();writer.writerows(out)
print('summarized',len(out),'arms')
