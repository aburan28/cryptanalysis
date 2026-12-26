#!/usr/bin/env python3
"""Directed exceptional conic branches and independent wrong-sign controls."""
import json
from pathlib import Path
import audit
import probe

HERE=Path(__file__).resolve().parent


def curve_points(p,a,b):
    roots=probe.roots_table(p)
    pts=probe.points(p,a,b,roots)
    return roots,pts


def main():
    p,a,b,r=1019,1,20,1033
    roots,pts=curve_points(p,a,b)
    base=[]; seen=set()
    for P in pts:
        if P[0] not in seen:base.append(P);seen.add(P[0])
        if len(base)==5:break
    T=base[0]
    pair=(T[0],(-T[1])%p)
    cases={
        'projective_infinity':[None]+base[:4],
        'all_equal':[T]*5,
        'coincident_target':[T,T]+base[1:4],
        'repeated_abscissa':[T,pair]+base[1:4],
        'double_match':[T,T]+base[1:4],
        'proportional_opposite':[T,pair]+base[1:4],
    }
    results={}
    for label,fixed in cases.items():
        _,status=probe.conic_residual(fixed,a,b,probe.Field(p),roots)
        results[label]=status
    assert results==dict(projective_infinity='infinity',all_equal='coincident',
                         coincident_target='coincident',repeated_abscissa='repeated_x',
                         double_match='coincident',proportional_opposite='repeated_x')
    R,status=probe.conic_residual(base,a,b,probe.Field(p),roots)
    assert status=='ok'
    S=None
    for P in base+[R]:S=audit.sum_points(S,P,a,p)
    assert S is None
    wrong_sign=audit.negate(R,p)
    W=None
    for P in base+[wrong_sign]:W=audit.sum_points(W,P,a,p)
    assert W is not None
    wrong_map=(R[1]*R[1]-R[0]**3-a*R[0]-(b+1))%p
    assert wrong_map!=0
    results['wrong_sign_rejected']=True
    results['wrong_map_rejected']=True
    results['valid_residual']=R

    # Three collinear curve points force the unique five-point conic to split
    # into their line and the line through the remaining two pinned points.
    line_third=audit.negate(audit.sum_points(base[0],base[1],a,p),p)
    assert line_third is not None
    fixed=[base[0],base[1],line_third]
    for P in pts:
        if P[0] not in {x for x,_ in fixed}:
            fixed.append(P)
        if len(fixed)==5:break
    singular_R,singular_status=probe.conic_residual(fixed,a,b,probe.Field(p),roots)
    if singular_status=='ok':
        S=None
        for P in fixed+[singular_R]:S=audit.sum_points(S,P,a,p)
        assert S is None
    results['reducible_conic']={'status':singular_status,'residual':singular_R}

    # Force a residual that coincides with a pinned point (double intersection).
    repeated_residual=None
    for cand in pts[:100]:
        fixed=base[:4]
        S=fixed[0]
        for P in fixed:S=audit.sum_points(S,P,a,p)
        fifth=audit.negate(S,p)
        if fifth is not None and fifth[0] not in {x for x,_ in fixed}:
            fixed.append(fifth)
            got,st=probe.conic_residual(fixed,a,b,probe.Field(p),roots)
            if st=='ok':assert got==fixed[0]
            repeated_residual={'status':st,'expected':fixed[0],'residual':got}
            break
        base=[cand]+base[1:]
    assert repeated_residual is not None
    results['residual_fixed_point_collision']=repeated_residual

    # A composite-order ordinary correctness control with a rational 2-torsion point.
    p2,a2,b2=1019,1,1
    roots2,pts2=curve_points(p2,a2,b2)
    torsion=next((x,0) for x in range(p2) if (x*x*x+a2*x+b2)%p2==0)
    rest=[];seen={torsion[0]}
    for P in pts2:
        if P[0] not in seen:rest.append(P);seen.add(P[0])
        if len(rest)==4:break
    R2,status2=probe.conic_residual([torsion]+rest,a2,b2,probe.Field(p2),roots2)
    assert status2=='ok'
    S=None
    for P in [torsion]+rest+[R2]:S=audit.sum_points(S,P,a2,p2)
    assert S is None
    results['two_torsion']={'point':torsion,'status':status2,'residual':R2,'fixed_under_negation':audit.negate(torsion,p2)==torsion}
    results['identity_fixed_under_negation']=audit.negate(None,p2) is None
    results['natural_degree_drops']=sum(row['outcomes'].get('degree_drop',0) for row in json.loads((HERE/'raw.json').read_text()))
    results['natural_sign_ambiguous']=sum(row['outcomes'].get('sign_ambiguous',0) for row in json.loads((HERE/'raw.json').read_text()))
    (HERE/'exceptions.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results))


if __name__=='__main__':main()
