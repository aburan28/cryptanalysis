#!/usr/bin/env sage -python
"""Independent Sage replay of selector support and exact resultants."""
import hashlib
import itertools
import json
from pathlib import Path
from sage.all import EllipticCurve, GF, PolynomialRing

HERE=Path(__file__).resolve().parent
PANEL=json.loads((HERE/'INPUTS.json').read_text())['panel']
ROWS=[json.loads(line) for line in (HERE/'results.jsonl').read_text().splitlines()]


def point_at(E,p,a,b,x):
    f=E.base_ring();xx=f(x);v=xx**3+f(a)*xx+f(b)
    if not v.is_square(): return None
    y=int(v.sqrt())
    if y&1: y=p-y
    return E(xx,f(y))


def coord(pt):
    return None if pt.is_zero() else (int(pt[0]),int(pt[1]))


def digest(points):
    data=json.dumps(sorted([list(coord(pt)) for pt in points]),separators=(',',':')).encode()
    return hashlib.sha256(data).hexdigest()


def run(panel,row):
    p,a,b,r,n=panel;f=GF(p);E=EllipticCurve(f,[a,b]);O=E(0)
    assert int(E.cardinality())==r and not E.is_supersingular()
    found=[]
    for x in range(p//3):
        if len(found)==n+1: break
        pt=point_at(E,p,a,b,x)
        if pt is not None: found.append(pt)
    g=found[0];base=found[1:]
    q=next(pt for x in range(p//2,p) if (pt:=point_at(E,p,a,b,x)) is not None)
    assert coord(q)==tuple(row['q'])
    S={base[i]+base[j] for i,j in itertools.combinations(range(n),2)}
    assert len(S)==row['pair_full']
    valid={sum((base[j] for j in ids),O) for ids in itertools.combinations(range(n),6)}-{O,*base}
    assert len(valid)==row['six_support'] and digest(valid)==row['six_support_sha256']
    mapping={};pt=O
    for k in range(r):
        assert pt not in mapping
        mapping[pt]=k;pt+=g
    assert pt==O
    sk={mapping[s] for s in S}
    signed={(u*a0+v*b0)%r for a0 in sk if a0 for b0 in sk if b0
            for u in (1,-1) for v in (1,-1) if (u*a0+v*b0)%r}
    excluded={0,*[mapping[x] for x in base]}
    selected={(c+t)%r for c in sk for t in signed}-excluded
    vs={mapping[x] for x in valid}
    assert len(selected)==row['selector']['selected']
    assert len(selected&vs)==row['selector']['tp']
    assert len(selected-vs)==row['selector']['fp']
    assert len(vs-selected)==row['selector']['fn']
    nodes=sorted({int(s[0]) for s in S if not s.is_zero()})
    roots=sorted({int((q-s)[0]) for s in S if not (q-s).is_zero()})
    RX=PolynomialRing(f,'Z');Z=RX.gen();F=RX.one()
    for z in roots: F*=Z-f(z)
    zeros=ones=0;distinct=set();samples=[]
    for u in nodes:
        U=f(u)
        for v in nodes:
            V=f(v);value=f.one()
            for z in roots:
                W=f(z)
                value*=((U-V)**2*W**2-2*((U+V)*(U*V+a)+2*b)*W+(U*V-a)**2-4*b*(U+V))
            zeros+=value==0;ones+=value==1;distinct.add(value)
            if len(samples)<3:
                S3=(U-V)**2*Z**2-2*((U+V)*(U*V+a)+2*b)*Z+(U*V-a)**2-4*b*(U+V)
                res=F.resultant(S3)
                assert res==value
                samples.append(int(res))
    assert zeros==row['q_zero_cells'] and ones==row['q_one_cells']
    assert len(distinct)==row['q_distinct_eigenvalues']
    assert bool(zeros)==(mapping[q] in selected)
    return dict(p=p,r=r,ordinary=True,selector_size=len(selected),tp=len(selected&vs),
                fp=len(selected-vs),fn=len(vs-selected),fixed_q_zero_cells=zeros,
                distinct_eigenvalues=len(distinct),actual_resultants=samples,
                exact_support_and_resultant_equality=True)


if __name__=='__main__':
    for panel,row in zip(PANEL[:2],ROWS[:2]):
        print(json.dumps(run(panel,row),sort_keys=True),flush=True)
