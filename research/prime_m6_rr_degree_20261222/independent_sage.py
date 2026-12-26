"""Independent Sage replay of degree-elevated RR incidence and nullity."""
import json
from itertools import combinations
from pathlib import Path
from sage.all import GF, EllipticCurve, matrix, binomial

HERE = Path(__file__).resolve().parent
panel = {"curves": [
    dict(p=4099,a=3368,b=1303,r=4073,n=20),
    dict(p=65519,a=35217,b=65113,r=65831,n=24),
    dict(p=131071,a=35095,b=108302,r=131009,n=28),
    dict(p=524287,a=45093,b=323012,r=524497,n=30),
]}

def phi(P,d):
    x, y = P[0], P[1]
    row = [1,x,y,x*x,x*y,x*x*x,x*x*y,x**4]
    if d==9:row.append(x**3*y)
    return row

for cfg in panel["curves"]:
    p, a, b, r, n = (cfg[k] for k in ("p", "a", "b", "r", "n"))
    F = GF(p)
    E = EllipticCurve(F, [a, b])
    assert E.cardinality() == r
    chosen = []
    for xx in range(p // 3):
        v = F(xx)**3 + F(a)*F(xx) + F(b)
        if not v.is_square():
            continue
        yy = v.sqrt()
        if int(yy) % 2:
            yy = -yy
        chosen.append(E(F(xx), yy))
        if len(chosen) == n + 1:
            break
    g, base = chosen[0], chosen[1:]
    assert len(base) == n and r*g == E(0)
    q = None
    for xx in range(p // 2, p):
        v = F(xx)**3 + F(a)*F(xx) + F(b)
        if not v.is_square():
            continue
        yy = v.sqrt()
        if int(yy) % 2:
            yy = -yy
        q = E(F(xx), yy)
        break
    assert q is not None and q not in base and -q not in base
    sources = set()
    eligible = set()
    excluded = {E(0)} | {-v for v in base}
    assert len(excluded) == n + 1
    eligible_words = 0
    words = wq = 0
    witness = nonwitness = None
    for ids in combinations(range(n), 6):
        s = sum((base[i] for i in ids), E(0))
        sources.add(s)
        if s not in excluded:
            eligible.add(s)
            eligible_words += 1
        words += 1
        if s == q:
            wq += 1
            if witness is None:
                witness = ids
        elif nonwitness is None:
            nonwitness = ids
    assert witness is not None and nonwitness is not None
    for d in (8,9):
        witness_rows=[phi(-q,d)]+[phi(base[i],d) for i in witness]
        nonwitness_rows=[phi(-q,d)]+[phi(base[i],d) for i in nonwitness]
        KW=matrix(F,witness_rows).right_kernel()
        KN=matrix(F,nonwitness_rows).right_kernel()
        assert KW.dimension()==d-7 and KN.dimension()==d-7
        outside=next(i for i in range(n) if i not in witness)
        extra=matrix(F,witness_rows+[phi(base[outside],d)])
        if d==8:
            assert int(KW.basis()[0][-1])==0  # witness is in L(7O)
            assert int(KN.basis()[0][-1])!=0  # nonwitness needs degree 8
            assert extra.right_kernel().dimension()==0
        else:
            assert extra.right_kernel().dimension()==1
            assert len({int(P[0]) for P in base})==n
        for k in range(1,6):
            for pins in combinations(witness,k):
                A=matrix(F,[phi(-q,d)]+[phi(base[i],d) for i in pins])
                assert A.rank()==k+1 and A.right_kernel().dimension()==d-k-1
            T=sum(p**j for j in range(d-k-1))
            U=sum(p**j for j in range(d-7))
            assert U*p**(6-k)<T
            inside_pairs=int(binomial(6,k))*U
            outside_one_pairs=(int(binomial(6,k-1))*(n-6) if d==9 else 0)
            out=dict(p=p,r=r,n=n,d=d,k=k,eligible_words=eligible_words,w_q=wq,
                     inside_witness_pairs=inside_pairs,outside_one_pairs=outside_one_pairs,
                     yield_upper_num=eligible_words*(inside_pairs+outside_one_pairs),
                     yield_upper_den=r*int(binomial(n,k))*T,
                     is_exact=True,pin_nullity=d-k-1,witness_nullity=d-7,
                     nonwitness_nullity=d-7)
            print(json.dumps(out,sort_keys=True))
