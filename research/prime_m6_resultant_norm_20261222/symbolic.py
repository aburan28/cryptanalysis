#!/usr/bin/env sage -python
"""Independent all-factor Sage norm replay after output freeze."""
import hashlib
import itertools
import json
import time
from pathlib import Path
from sage.all import GF, PolynomialRing
import harness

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
    raw=(HERE/'candidate-v2.json').read_bytes()
    data=json.loads(raw)
    out={'schema':'prime-m6-resultant-norm-symbolic/1',
         'candidate_sha256':hashlib.sha256(raw).hexdigest(),'rows':[]}
    for row in data['curves']:
        p,a,b=row['p'],row['a'],row['b']
        K,s4=section_algebra(p,a,b)
        base=row['base']
        source=row['sources'][row['norm_source_index']]
        R=source['R']
        assert R is not None
        triple_cache={}
        pair_cache={}
        htriple={}
        hpair={}
        F=harness.Field(p)
        values=[]
        product=K(1)
        zeros=[]
        factor_count=0
        degree_drops=0
        perm_checked=0
        for ids in itertools.combinations_with_replacement(range(1,row['N']),5):
            tkey,pkey=ids[:3],ids[3:]
            if tkey not in triple_cache:
                triple_cache[tkey]=s4(*[base[i][0] for i in tkey])
            if pkey not in pair_cache:
                pair_cache[pkey]=s4(base[pkey[0]][0],base[pkey[1]][0],R[0])
            A,B=triple_cache[tkey],pair_cache[pkey]
            degree_drops+=(A.degree()!=4 or B.degree()!=4)
            v=int(A.resultant(B))
            if tkey not in htriple:
                htriple[tkey]=harness.s4(F,*[base[i][0] for i in tkey],a,b)
            if pkey not in hpair:
                hpair[pkey]=harness.s4(F,base[pkey[0]][0],base[pkey[1]][0],R[0],a,b)
            assert harness.resultant(F,htriple[tkey],hpair[pkey])==v,('factor mismatch',row['r'],ids)
            values.append(v)
            product*=K(v)
            factor_count+=1
            if v==0: zeros.append(list(ids))
            if perm_checked<4:
                rev=tuple(reversed(ids))
                Ar=s4(*[base[i][0] for i in rev[:3]])
                Br=s4(base[rev[3]][0],base[rev[4]][0],R[0])
                assert int(Ar.resultant(Br))==v
                perm_checked+=1
        cand=row['norm']
        assert factor_count==cand['multiset_factors']
        assert int(product)==cand['norm_value'],('norm mismatch',row['r'])
        assert zeros==[z['ids'] for z in cand['zero_tuples']]
        assert degree_drops==cand['degree_drop_evaluations']
        out['rows'].append({'r':row['r'],'factors':factor_count,
                            'zeros':len(zeros),'degree_drops':degree_drops,
                            'permutation_checks':perm_checked,
                            'norm_value':int(product),
                            'values_sha256':hashlib.sha256(json.dumps(values,separators=(',',':')).encode()).hexdigest(),
                            'triple_cache':len(triple_cache),'pair_cache':len(pair_cache)})
        print(row['r'],factor_count,len(zeros),'Sage exact',flush=True)
    out['wall_s']=time.perf_counter()-began
    (HERE/'symbolic.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('full symbolic norm replay passed')


if __name__=='__main__':
    main()
