"""Independent exact replay of the translated-word component gate."""
import csv
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
panel = json.loads((ROOT / 'PANEL.json').read_text())
raw = list(csv.DictReader((ROOT / 'raw.csv').open()))

def neg(q, p):
    return None if q is None else (q[0], -q[1] % p)

def add(q, t, p, a):
    if q is None:
        return t
    if t is None:
        return q
    x, y = q
    u, v = t
    if x == u and (y + v) % p == 0:
        return None
    if x == u:
        m = (3*x*x + a) * pow(2*y, -1, p) % p
    else:
        m = (v-y) * pow(u-x, -1, p) % p
    z = (m*m-x-u) % p
    return (z, (m*(x-z)-y) % p)

def point_at_x(x, p, a, b):
    rhs = (x*x*x+a*x+b) % p
    if rhs and pow(rhs, (p-1)//2, p) != 1:
        return None
    y = pow(rhs, (p+1)//4, p)
    if y % 2:
        y = p-y
    assert y*y % p == rhs
    return (x, y)

def row(q, p):
    x, y = q
    return [1,x,y,x*x%p,x*y%p,x*x*x%p,x*x*y%p]

def kernel(rows, p):
    a = [r[:] for r in rows]
    pivots = []
    rank = 0
    for j in range(7):
        pivot = next((i for i in range(rank,len(a)) if a[i][j] % p), None)
        if pivot is None:
            continue
        a[rank],a[pivot] = a[pivot],a[rank]
        v = pow(a[rank][j], -1, p)
        a[rank] = [(x*v)%p for x in a[rank]]
        for i in range(len(a)):
            if i != rank:
                s = a[i][j]
                a[i] = [(x-s*y)%p for x,y in zip(a[i],a[rank])]
        pivots.append(j)
        rank += 1
    assert rank == 6
    free = next(j for j in range(7) if j not in pivots)
    out = [0]*7
    out[free] = 1
    for i,j in enumerate(pivots):
        out[j] = -a[i][free] % p
    return out

out = []
for i,c in enumerate(panel['curves']):
    p,a,b,r,n = (c[k] for k in ('p','a','b','r','n_base'))
    first = next(point for x in range(p) if (point := point_at_x(x,p,a,b)) is not None)
    base = []
    for x in range(p//3):
        q = point_at_x(x,p,a,b)
        if q is not None and q != first:
            base.append(q)
        if len(base) == n:
            break
    assert len(base) == n
    exceptional = {None,*base,*(neg(q,p) for q in base)}
    sources = set()
    captured = set()
    max_matches = 0
    generic_witnesses = 0
    for six in itertools.combinations(base,6):
        target = None
        for q in six:
            target = add(target,q,p,a)
        sources.add(target)
        if i != 0 or target in exceptional:
            continue
        generic_witnesses += 1
        zeros = list(six)+[neg(target,p)]
        coeff = kernel([row(q,p) for q in zeros],p)
        ratios = Counter()
        common_zero = 0
        for q in base+[neg(target,p)]:
            shifted = add(q,neg(target,p),p,a)
            assert shifted is not None
            received = shifted[0]
            value = sum(x*y for x,y in zip(row(q,p),coeff)) % p
            if value == 0 and received == 0:
                common_zero += 1
            elif value and received:
                ratios[received*pow(value,-1,p)%p] += 1
        matches = common_zero + max(ratios.values(),default=0)
        max_matches = max(max_matches,matches)
        if matches >= 9:
            captured.add(target)
    generic_support = len(sources-exceptional)
    assert len(sources) == c['distinct_six_support'] == int(raw[i]['support'])
    assert generic_support == int(raw[i]['generic_support'])
    if i == 0:
        assert generic_witnesses == int(raw[i]['first_rung_generic_witnesses'])
        assert max_matches == int(raw[i]['max_witness_matches'])
        assert len(captured) == int(raw[i]['first_rung_captured_sources'])
    threshold = math.isqrt(7*(n+1)-1)+1
    assert (threshold > 9) == (i != 0)
    out.append({'p':p,'r':r,'support':len(sources),'generic_support':generic_support,
                'generic_witnesses_checked':generic_witnesses,
                'max_witness_matches':max_matches if i == 0 else None,
                'captured_sources':len(captured) if i == 0 else None,
                'theorem_excluded':threshold > 9})
result = {'schema':'prime-m6-translated-rr-audit/v1',
          'raw_sha256':hashlib.sha256((ROOT/'raw.csv').read_bytes()).hexdigest(),
          'independent_rows':out,'status':'PASS'}
(ROOT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
