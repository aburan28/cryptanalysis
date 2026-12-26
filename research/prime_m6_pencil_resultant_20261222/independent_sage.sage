#!/usr/bin/env sage
"""Independent Sage replay of the first complete resultant-selector rung."""
import itertools
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def coeff_row(P, K):
    x, y = K(P[0]), K(P[1])
    return vector(K, [1, x, x*x, x*x*x, y, x*y, x*x*y])


def signed(P, sign, p):
    return P if sign == 1 else [P[0], (-P[1]) % p]


def point_list(E, p, a, b, n):
    K = E.base_field()
    found = []
    for xi in range(p//3):
        z = K(xi)**3+K(a)*K(xi)+K(b)
        if z.is_square():
            y = z.sqrt()
            found.append([xi, min(int(y), p-int(y))])
            if len(found) == n+1:
                break
    q = None
    for xi in range(p//2,p):
        z = K(xi)**3+K(a)*K(xi)+K(b)
        if z.is_square():
            y = z.sqrt()
            q = [xi, min(int(y), p-int(y))]
            break
    return found[1:], q


def residual(v, q, pins, K, a, b, x):
    A = sum(K(v[i])*x**i for i in range(4))
    B = sum(K(v[i+4])*x**i for i in range(3))
    N = A*A-(x**3+K(a)*x+K(b))*B*B
    for root in [q[0], *[P[0] for P in pins]]:
        N, rem = N.quo_rem(x-K(root))
        assert rem == 0
    assert N.degree() <= 2
    return A, B, N


def recover(A, B, N, K, a, b):
    points = set()
    for xx, mult in N.roots():
        if B(xx):
            yy = -A(xx)/B(xx)
            assert yy*yy == xx**3+K(a)*xx+K(b)
            points.add((int(xx),int(yy)))
        elif A(xx) == 0:
            z = xx**3+K(a)*xx+K(b)
            assert z.is_square()
            yy = z.sqrt()
            points.add((int(xx),int(yy)))
            points.add((int(xx),int(-yy)))
    return points


def audit(d):
    p,a,b,r,n = [d[k] for k in ('p','a','b','r','n')]
    K = GF(p)
    E = EllipticCurve(K,[a,b])
    assert E.cardinality() == r and (p+1-r) % p != 0
    base,q = point_list(E,p,a,b,n)
    assert q == d['q']
    R = PolynomialRing(K,'x')
    x = R.gen()
    all_base = set(map(tuple,base))
    total_candidates=total_hits=total_duplicates=total_infinity=total_drops=0
    for s in d['first_128_pins']:
        ids=s['ids']; pins=[base[i] for i in ids]
        mat=matrix(K,[coeff_row(signed(q,-1,p),K),
                      *[coeff_row(P,K) for P in pins]])
        V=matrix(K,s['basis'])
        assert mat.rank()==5 and V.rank()==2 and mat*V.transpose()==0
        candidates={}
        for j in range(n):
            if j in ids:
                continue
            for sign in (1,-1):
                rr=coeff_row(signed(base[j],sign,p),K)
                l0,l1=rr.dot_product(V.row(0)),rr.dot_product(V.row(1))
                assert l0 or l1
                t=None if not l1 else int(-l0/l1)
                candidates.setdefault(t,[]).append((j,sign))
        assert len(candidates)==s['unique_params']
        assert 2*(n-4)-len(candidates)==s['duplicate_forms']
        assert (None in candidates)==s['projective_infinity']
        hits=drops=0
        for t in candidates:
            v=V.row(1) if t is None else V.row(0)+K(t)*V.row(1)
            A,B,N=residual(v,q,pins,K,a,b,x)
            for j,sign in candidates[t]:
                assert N(K(base[j][0]))==0
                yy=K(base[j][1]) if sign==1 else -K(base[j][1])
                assert A(K(base[j][0]))+yy*B(K(base[j][0]))==0
            drops += N.degree()<2
            roots=recover(A,B,N,K,a,b)
            hits += len(roots & (all_base-set(map(tuple,pins))))>=2
        assert hits==s['hit_params'] and drops==s['degree_drops']
        Q=E(q)
        psum=sum((E(P) for P in pins),E(0))
        direct=0
        for j in range(n):
            if j not in ids:
                P6=Q-psum-E(base[j])
                if not P6.is_zero():
                    pair=(int(P6[0]),int(P6[1]))
                    direct += pair in all_base and pair!=tuple(base[j]) and pair not in set(map(tuple,pins))
        assert direct==s['direct_hits']==2*hits
        total_candidates+=len(candidates)
        total_hits+=hits
        total_duplicates+=s['duplicate_forms']
        total_infinity+=None in candidates
        total_drops+=drops
    # Planted correctness control is kept separate from the natural panel.
    target=sum((E(P) for P in base[:6]),E(0))
    assert not target.is_zero()
    target_pair=[int(target[0]),int(target[1])]
    M=matrix(K,[coeff_row(signed(target_pair,-1,p),K),
                *[coeff_row(P,K) for P in base[:6]]])
    assert M.right_kernel().dimension()==1
    A,B,N=residual(M.right_kernel().basis()[0],target_pair,base[:4],K,a,b,x)
    assert N(K(base[4][0]))==0 and N(K(base[5][0]))==0
    return dict(p=int(p), pins=int(128), candidate_parameters=int(total_candidates),
                full_hits=int(total_hits), duplicate_forms=int(total_duplicates),
                infinity_pencils=int(total_infinity), degree_drops=int(total_drops),
                planted_control=True)


first=json.loads((HERE/'results.jsonl').read_text().splitlines()[0])
result=audit(first)
(HERE/'sage_audit.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
print(result)
