#!/usr/bin/env sage -python
"""Independent Sage polynomial resultant and factor-base root replay."""
import hashlib
import json
from pathlib import Path
from sage.all import GF, PolynomialRing

HERE=Path(__file__).parent


def section(p,a,b):
    K=GF(p)
    RX=PolynomialRing(K,'X')
    SY=PolynomialRing(RX,'Y')
    TZ=PolynomialRing(SY,'Z')
    X,Y,Z=RX.gen(),SY.gen(),TZ.gen()
    def s3(u,v):
        u,v=SY(u),SY(v)
        return (u-v)**2*Z**2-2*((u+v)*(u*v+a)+2*b)*Z+(u*v-a)**2-4*b*(u+v)
    def s4(u,v,w):
        return s3(u,v).resultant(s3(w,Y))
    return RX,SY,X,s4


def main():
    raw=(HERE/'candidate.json').read_bytes()
    freeze=json.loads((HERE/'candidate-freeze.json').read_text())
    assert hashlib.sha256(raw).hexdigest()==freeze['candidate_sha256']
    data=json.loads(raw)
    out={'schema':'prime-m6-bivar-resultant-sage/1',
         'candidate_sha256':freeze['candidate_sha256'],'rows':[]}
    for curve in data['curves']:
        r,p,a,b=curve['r'],curve['p'],curve['a'],curve['b']
        RX,SY,X,s4=section(p,a,b)
        xs=[P[0] for P in curve['base']]
        choices=[curve['trials'][0]]
        drop=next((t for t in curve['trials'] if t['degree']<16*(curve['N']-1)),None)
        if drop is not None and drop is not choices[0]: choices.append(drop)
        hit=next((t for t in curve['trials'] if t['pair_candidates']),None)
        if hit is not None and hit not in choices:choices.append(hit)
        for t in choices:
            j,k,l=t['triple']
            R=curve['sources'][t['source_index']]['R'][0]
            B=s4(xs[k],xs[l],R)
            factors=[]
            for y in xs[1:]:
                A=s4(X,y,xs[j])
                # Sage performs exact polynomial arithmetic, independent of
                # numeric interpolation and the custom determinant code.
                factors.append(A.resultant(B))
            P=RX(1)
            for f in factors:P*=f
            assert P.degree()==t['degree'],(r,t['source_index'],t['triple'],P.degree(),t['degree'])
            g=RX(1)
            for x in xs[1:]:g*=X-x
            roots=[i for i in range(1,len(xs)) if P.gcd(g)(xs[i])==0]
            assert len(roots)==t['roots_x']
            pairs=set()
            for i in roots:
                if i in (j,k,l):continue
                for q in range(1,len(xs)):
                    if q in (i,j,k,l):continue
                    if factors[q-1](xs[i])==0:
                        pairs.add(tuple(sorted((i,q))))
            assert len(pairs)==t['pair_candidates']
            out['rows'].append({'r':r,'source_index':t['source_index'],
                                'triple':t['triple'],'degree':int(P.degree()),
                                'roots_x':roots,'pair_candidates':len(pairs),
                                'outer_B_degree':int(B.degree())})
            print(r,t['source_index'],t['triple'],P.degree(),len(roots),flush=True)
    # The rational 2-torsion x=1 on the p=101 control forces an S3
    # leading-degree drop. Specialize the generic formal S4 after its
    # resultant and compare with the actual-degree specialized resultant.
    RX,SY,X,s4=section(101,2,98)
    generic=s4(X,1,1)
    formal=SY([coefficient(1) for coefficient in generic.list()])
    actual=s4(1,1,1)
    assert formal!=actual
    assert generic.degree()==4
    out['exceptional_algebra_controls']={'p':101,'fid':101,
        'all_equal_triple':True,'leading_degree_drop':True,
        'projective_specialization_differs':True,
        'repeated_abscissa':True}
    (HERE/'symbolic.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':main()
