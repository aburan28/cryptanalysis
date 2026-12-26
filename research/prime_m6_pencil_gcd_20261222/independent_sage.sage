#!/usr/bin/env sage
"""Independent Sage quotient, gcd, roots and full-point replay (first rung)."""
import json
from pathlib import Path
import itertools

HERE=Path(__file__).resolve().parent


def point_row(P,K):
    x,y=K(P[0]),K(P[1])
    return vector(K,[1,x,x*x,x*x*x,y,x*y,x*x*y])


def select(E,p,a,b,n):
    K=E.base_field()
    selected=[]
    for xi in range(p//3):
        z=K(xi)**3+K(a)*K(xi)+K(b)
        if z.is_square():
            y=z.sqrt();selected.append([xi,min(int(y),p-int(y))])
            if len(selected)==n+1:break
    q=None
    for xi in range(p//2,p):
        z=K(xi)**3+K(a)*K(xi)+K(b)
        if z.is_square():
            y=z.sqrt();q=[xi,min(int(y),p-int(y))];break
    return selected[1:],q


def section_polynomial(v,q,pins,K,a,b,x):
    A=sum(K(v[i])*x**i for i in range(4))
    B=sum(K(v[i+4])*x**i for i in range(3))
    N=A*A-(x**3+K(a)*x+K(b))*B*B
    for root in [q[0],*[P[0] for P in pins]]:
        N,rem=N.quo_rem(x-K(root));assert rem==0
    return A,B,N


def full_roots(A,B,N,K,a,b):
    out=set()
    for xx,mult in N.roots():
        if B(xx):
            yy=-A(xx)/B(xx)
            assert yy*yy==xx**3+K(a)*xx+K(b)
            out.add((int(xx),int(yy)))
        elif A(xx)==0:
            z=xx**3+K(a)*xx+K(b)
            assert z.is_square()
            yy=z.sqrt()
            out.add((int(xx),int(yy)))
            out.add((int(xx),int(-yy)))
    return out


def audit_row(d,entry,base,E,K,T,X):
    p,a,b=d['p'],d['a'],d['b']
    q=entry['q'];ids=entry['ids'];pins=[base[i] for i in ids]
    V=matrix(K,entry['section_basis'])
    mat=matrix(K,[point_row([q[0],(-q[1])%p],K),
                  *[point_row(P,K) for P in pins]])
    assert mat.rank()==5 and V.rank()==2 and mat*V.transpose()==0
    t=T.gen();x=X.gen()
    A=sum((K(V[0,i])+t*K(V[1,i]))*x**i for i in range(4))
    B=sum((K(V[0,i+4])+t*K(V[1,i+4]))*x**i for i in range(3))
    R=A*A-(x**3+K(a)*x+K(b))*B*B
    for root in [q[0],*[P[0] for P in pins]]:
        R,rem=R.quo_rem(x-K(root));assert rem==0
    assert R.degree()<=2
    for i,name in enumerate(('residual_c','residual_b','residual_a')):
        assert T(R[i])==T(entry[name])
    others=[base[i] for i in range(len(base)) if i not in ids]
    M=X(1)
    for P in others:M*=x-K(P[0])
    FK=T.fraction_field();XF=PolynomialRing(FK,'z')
    Rf=XF([FK(z) for z in R.list()])
    Mf=XF([FK(z) for z in M.list()])
    if Rf.degree()==2:
        rem=Mf%Rf
        U,Vnum,D=map(T,[entry['numerator_u'],entry['numerator_v'],entry['denominator']])
        assert rem==XF([FK(Vnum)/FK(D),FK(U)/FK(D)])
        assert D==T(R[2])**len(others)
    U,Vnum=map(T,[entry['numerator_u'],entry['numerator_v']])
    raw=U.gcd(Vnum).monic()
    assert raw==T(entry['gcd_raw'])
    clean=raw
    while clean.degree()>0:
        shared=clean.gcd(T(R[2]))
        if shared.degree()==0:break
        clean=clean//shared
    assert clean==T(entry['gcd_clean'])
    finite=sorted(int(z) for z,mult in clean.roots())
    drops=sorted(int(z) for z,mult in T(R[2]).roots())
    assert finite==sorted(entry['gcd_roots'])
    assert drops==sorted(entry['leading_drop_roots'])
    assert not entry['censored']
    base_set=set(map(tuple,others))
    hit=0
    for param in set([*finite,*drops,None]):
        vec=V.row(1) if param is None else V.row(0)+K(param)*V.row(1)
        RX=PolynomialRing(K,'x');xx=RX.gen()
        secA,secB,secN=section_polynomial(vec,q,pins,K,a,b,xx)
        hit += len(full_roots(secA,secB,secN,K,a,b)&base_set)>=2
    assert hit==entry['full_hits']
    Q=E(q); psum=sum((E(P) for P in pins),E(0))
    direct=0
    for P in others:
        Rpoint=Q-psum-E(P)
        if not Rpoint.is_zero():
            pair=(int(Rpoint[0]),int(Rpoint[1]))
            direct += pair in base_set and pair!=tuple(P)
    assert direct==entry['direct_hits']==2*hit
    support=set()
    for P,Q2 in itertools.combinations(others,2):
        support.add(psum+E(P)+E(Q2))
    assert len(support)==entry['natural_support_size']
    return dict(gcd_degree=int(clean.degree()),hit=int(hit),
                support=int(len(support)),stripped=int(raw.degree()-clean.degree()))


d=json.loads((HERE/'results.jsonl').read_text().splitlines()[0])
p,a,b,r,n=[d[k] for k in ('p','a','b','r','n')]
K=GF(p);E=EllipticCurve(K,[a,b])
assert E.cardinality()==r and (p+1-r)%p!=0
base,q=select(E,p,a,b,n)
assert q==d['q']
T=PolynomialRing(K,'t');X=PolynomialRing(T,'x')
checked=[audit_row(d,row,base,E,K,T,X) for row in d['rows']]
plant=audit_row(d,d['planted_control'],base,E,K,T,X)
assert plant['hit']>=1
result=dict(p=int(p),pins=int(len(checked)),
            finite_gcd_roots=int(sum(z['gcd_degree']>0 for z in checked)),
            natural_support_sum=int(sum(z['support'] for z in checked)),
            stripped_degree_total=int(sum(z['stripped'] for z in checked)),
            planted_gcd_degree=int(plant['gcd_degree']),planted_hit=True)
(HERE/'sage_audit.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
print(result)
