#!/usr/bin/env sage -python
"""Independent exact Sage composition, root, and curve-lift replay."""
import hashlib
import json
from pathlib import Path
from sage.all import GF, PolynomialRing

HERE=Path(__file__).parent


def main():
    raw=(HERE/'candidate.json').read_bytes()
    freeze=json.loads((HERE/'candidate-freeze.json').read_text())
    assert hashlib.sha256(raw).hexdigest()==freeze['candidate_sha256']
    out={'schema':'prime-m6-quadratic-tree-sage/1',
         'candidate_sha256':freeze['candidate_sha256'],'rows':[]}
    for row in json.loads(raw)['curves']:
        p,a,b,r=row['p'],row['a'],row['b'],row['r']
        K=GF(p)
        R=PolynomialRing(K,'X')
        X=R.gen()
        maps=row['tree']['maps']
        composed=X
        for c,d in reversed(maps):
            composed=(composed-K(c))**2+K(d)
        L=composed-K(row['tree']['root'])
        leaves=[K(x) for x in row['tree']['leaves']]
        product=R(1)
        for x in leaves:product*=X-x
        assert L==product
        assert L.degree()==2**len(maps)
        assert len(leaves)==len(set(leaves))
        assert all(int(L(x))==0 for x in leaves)
        assert L.gcd(L.derivative()).degree()==0
        if maps:
            wrong=list(maps)
            c,d=wrong[-1]
            wrong[-1]=(c,(d+1)%p)
            W=X
            for cc,dd in reversed(wrong):W=(W-K(cc))**2+K(dd)
            W-=K(row['tree']['root'])
            assert any(W(x)!=0 for x in leaves)
        chosen={P[0]:P[1] for P in row['tree']['base']}
        for x in leaves:
            xx=int(x)
            rhs=(xx**3+a*xx+b)%p
            if xx in chosen:
                y=chosen[xx]
                assert y*y%p==rhs and y%2==0
            elif xx!=row['G'][0]:
                assert rhs==0 or pow(rhs,(p-1)//2,p)!=1
        out['rows'].append({'r':r,'degree':int(L.degree()),
                            'rational_distinct_roots':len(leaves),
                            'curve_lifts':len(chosen),
                            'squarefree':True})
        print(r,int(L.degree()),len(leaves),len(chosen),flush=True)
    (HERE/'symbolic.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':main()
