"""Compare rank checks using one cached graph value per survivor."""
import csv
import lzma
from math import comb

def read(path):
    with lzma.open(path, 'rt') as f:
        return list(csv.DictReader(f))

prior = read('../s4_menu_20261213/results.csv.xz')
rows = read('results.csv.xz')
def key(row):
    return row['mask'], row['t']

lookup = {key(row):row for row in rows}
assert len(lookup) == len(rows) == 891 and len(prior) == 1782
for row in prior:
    ref = lookup[key(row)]
    assert ref['n'] == row['n'] and ref['opt'] == row['opt']
    n, d = int(row['n']), int(row['cutoff'])
    # Each old square substitution multiplied by an extra base factor
    # for every z in every column. Cache the square once per survivor.
    row['mul'] = int(row['mul']) + n*(1-comb(d+4,5))
    row['add'] = int(row['sub']) + n
    if row['opt'] == row['cutoff']:
        assert (ref['cols'],ref['quotient']) == (row['cols'],row['quotient'])
for row in rows:
    profile = list(map(int,row['profile'].split(':')))
    assert sum(profile) == int(row['n']) and profile.index(0) == int(row['opt'])
v, r = prior[::2], prior[1::2]
checks = [('Universal',rows)]
for a,b,label in [(v,r,'v'),(r,v,'r')]:
    winners = [x if x['opt']==x['cutoff'] else y for x,y in zip(a,b)]
    probes = [x for x in a if x['opt']!=x['cutoff']]
    checks.extend([(label+' ties',winners),(label+' first',winners+probes)])
checks.append(('Both squares',prior))
for label,group in checks:
    print(label,len(group),*(sum(int(x[k]) for x in group)
          for k in ('cols','quotient','mul','add','inv')))
