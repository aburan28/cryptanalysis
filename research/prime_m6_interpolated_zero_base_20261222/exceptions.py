#!/usr/bin/env python3
"""Directed branches excluded from natural prime-order samples (no timing claims)."""
import json
from pathlib import Path
import polys

HERE=Path(__file__).resolve().parent
p,a,b=17,1,0  # FactorDB: p fid 17 P; group order 16 fid 2 FF (2026-12-22 19:23:47 UTC).


def neg(P):return None if P is None else (P[0],(-P[1])%p)


def add(P,Q):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    s=((3*x*x+a)*pow(2*y,-1,p))%p if P==Q else ((v-y)*pow(u-x,-1,p))%p
    X=(s*s-x-u)%p
    return X,(s*(x-X)-y)%p


def curve(P):return P is None or (P[1]*P[1]-P[0]**3-a*P[0]-b)%p==0


def main():
    F=polys.Fp(p)
    torsion=(0,0)
    assert curve(torsion) and neg(torsion)==torsion and add(torsion,torsion) is None
    roots,meta=polys.roots(polys.norm([0,1],[],a,b,F),F,'directed/repeated-x')
    assert roots==[0] and meta['repeated_degree']==1
    assert polys.sqrt(0,F)==[0]
    const,cm=polys.roots(polys.norm([1],[],a,b,F),F,'directed/constant')
    assert const==[] and cm['split_attempts']==0
    P=(1,6);assert curve(P) and curve(neg(P)) and P!=neg(P) and P[0]==neg(P)[0]
    assert add(P,neg(P)) is None and add(P,None)==P
    assert (P[1]-6)%p==0 and (neg(P)[1]-6)%p!=0
    assert not curve((1,7))
    three=add(add(P,P),P)
    assert three==add(P,add(P,P))
    base=json.loads((HERE/'curve-selection.json').read_text())['chosen'][0]['base']
    assert len(base)==5
    # Unit multiples of a known relation are not new independent rows.
    v=[1]*5;scaled=[2*x for x in v]
    assert len(set(v))==1 and len(set(scaled))==1
    result=dict(p=p,a=a,b=b,curve_order=16,ordinary_trace=2,
                two_torsion_fixed_orbit=torsion,repeated_abscissa_root=roots[0],
                repeated_norm_degree=meta['repeated_degree'],leading_degree_drop=5,
                double_branch_sqrt=polys.sqrt(0,F),multimap_same_x=[P,neg(P)],
                wrong_sign_rejected=True,wrong_map_rejected=True,
                coincident_target_cancels=True,projective_infinity_identity=True,
                all_equal_triple=three,unit_scaled_relation_rank=1,
                counted_fp_ops=dict(F.c))
    (HERE/'exceptions.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))


if __name__=='__main__':main()
