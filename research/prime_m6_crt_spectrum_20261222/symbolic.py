#!/usr/bin/env sage -python
"""Independent full-spectrum Sage resultant replay after output freeze."""
import gzip
import hashlib
import itertools
import json
import time
from pathlib import Path
from sage.all import GF, PolynomialRing

HERE=Path(__file__).parent


def section_algebra(p,a,b):
    K=GF(p)
    Y=PolynomialRing(K,'Y')
    Z=PolynomialRing(Y,'Z')
    y=Y.gen()
    z=Z.gen()
    def s3(u,v):
        u,v=Y(u),Y(v)
        return (u-v)**2*z**2-2*((u+v)*(u*v+a)+2*b)*z + (u*v-a)**2-4*b*(u+v)
    def s4(u,v,w):
        return s3(u,v).resultant(s3(w,y))
    return K,s4


def main():
    began=time.perf_counter()
    raw=gzip.decompress((HERE/'candidate.json.gz').read_bytes())
    data=json.loads(raw)
    out={'schema':'prime-m6-crt-spectrum-symbolic/1',
         'candidate_sha256':hashlib.sha256(raw).hexdigest(),'rows':[]}
    for row in data['curves']:
        p,a,b=row['p'],row['a'],row['b']
        K,s4=section_algebra(p,a,b)
        base=row['base']
        source=row['sources'][row['spectrum_source_index']]
        R=source['R']
        assert R is not None
        triple_cache={}
        pair_cache={}
        vals=[]
        degree_drops=0
        perm_checked=0
        for ids in itertools.combinations(range(1,row['N']),5):
            tkey,pkey=ids[:3],ids[3:]
            if tkey not in triple_cache:
                triple_cache[tkey]=s4(*[base[i][0] for i in tkey])
            if pkey not in pair_cache:
                pair_cache[pkey]=s4(base[pkey[0]][0],base[pkey[1]][0],R[0])
            A,B=triple_cache[tkey],pair_cache[pkey]
            degree_drops+=(A.degree()!=4 or B.degree()!=4)
            v=int(A.resultant(B))
            vals.append(v)
            if perm_checked<4:
                rev=tuple(reversed(ids))
                Ar=s4(*[base[i][0] for i in rev[:3]])
                Br=s4(base[rev[3]][0],base[rev[4]][0],R[0])
                assert int(Ar.resultant(Br))==v
                perm_checked+=1
        cand=row['spectrum']['values']
        assert vals==cand,('value mismatch',row['r'])
        D=len(set(vals))
        zero=sum(v==0 for v in vals)
        assert D==row['spectrum']['D']
        assert zero==len(row['spectrum']['zero_tuples'])
        assert degree_drops==row['spectrum']['degree_drop_evaluations']
        out['rows'].append({'r':row['r'],'M':len(vals),'D':D,'zeros':zero,
                            'degree_drops':degree_drops,'permutation_checks':perm_checked,
                            'values_sha256':hashlib.sha256(json.dumps(vals,separators=(',',':')).encode()).hexdigest(),
                            'triple_cache':len(triple_cache),'pair_cache':len(pair_cache)})
        print(row['r'],len(vals),D,zero,'Sage exact',flush=True)
    out['wall_s']=time.perf_counter()-began
    (HERE/'symbolic.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('full symbolic replay passed')


if __name__=='__main__':
    main()
