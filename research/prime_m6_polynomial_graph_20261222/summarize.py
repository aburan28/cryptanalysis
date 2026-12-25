#!/usr/bin/env python3
"""Compute the frozen screen's exact population yield and cost columns."""
import csv
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
rows=[]
for panel in ('dev','holdout'):
    for row in json.loads((HERE/f'candidate-{panel}.json').read_text()):
        r,S=row['r'],row['useful_support']
        scalar=lambda v:sum(v.get(z,0) for z in ('M','S','A','I'))
        setup=scalar(row['table_setup_ops'])
        scan=scalar(row['curve_setup_ops'])
        q=scalar(row['source_query_ops'])/row['source_tests']
        rows.append(dict(panel=panel,p=row['p'],r=r,d=row['d'],B=row['B'],
            canonical_multisets=row['canonical_multisets'],coefficient_pairs=row['coefficient_pairs'],
            S=S,p_rel=S/r,mean_query_field_ops=q,setup_field_ops=setup,
            setup_without_scan_field_ops=setup-scan,
            gate_field_ops=setup+q*r/S if S else float('inf'),
            gate_without_scan_field_ops=setup-scan+q*r/S if S else float('inf'),
            cold_field_ops=scalar(row['cold_total_ops']),
            cold_without_scan_field_ops=scalar(row['cold_total_ops'])-scan,
            cold_steps=row['cold_steps'],peak_rss_bytes=row['peak_rss_bytes']))
with (HERE/'summary.csv').open('w',newline='') as fh:
    writer=csv.DictWriter(fh,fieldnames=list(rows[0]))
    writer.writeheader();writer.writerows(rows)
print(f'Wrote {len(rows)} rows')
