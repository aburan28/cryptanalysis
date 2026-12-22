#!/usr/bin/env python3
"""Fraction-free joint-root gcd for a target-conditioned four-pin pencil."""
import itertools
import json
import math
import resource
from pathlib import Path

from section_core import F, PANEL, basis, div_linear, evaluate, pmul, row, select, roots

HERE = Path(__file__).resolve().parent


def neg(P, f):
    return None if P is None else (P[0], f.s(0, P[1]))


def ec_add(P, Q, a, f):
    if P is None:
        return Q
    if Q is None:
        return P
    x,y=P; u,v=Q
    if x==u:
        if f.a(y,v)==0:
            return None
        lam=f.m(f.a(f.m(3,f.sq(x)),a),f.inv(f.m(2,y)))
    else:
        lam=f.m(f.s(v,y),f.inv(f.s(u,x)))
    X=f.s(f.s(f.sq(lam),x),u)
    return X,f.s(f.m(lam,f.s(x,X)),y)


def trim(z):
    while len(z)>1 and z[-1]==0:
        z.pop()
    return z


def add(u,v,f):
    return trim([f.a(u[i] if i<len(u) else 0,
                     v[i] if i<len(v) else 0) for i in range(max(len(u),len(v)))])


def sub(u,v,f):
    return trim([f.s(u[i] if i<len(u) else 0,
                     v[i] if i<len(v) else 0) for i in range(max(len(u),len(v)))])


def mul(u,v,f):
    out=[0]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            out[i+j]=f.a(out[i+j],f.m(x,y))
    return trim(out)


def scale(u,c,f):
    return trim([f.m(x,c) for x in u])


def evalpoly(u,t,f):
    z=0
    for c in reversed(u):
        z=f.a(f.m(z,t),c)
    return z


def divmodpoly(u,v,f):
    assert v!=[0]
    rem=u[:]
    out=[0]*max(1,len(u)-len(v)+1)
    z=f.inv(v[-1])
    while rem!=[0] and len(rem)>=len(v):
        k=len(rem)-len(v)
        c=f.m(rem[-1],z)
        out[k]=c
        for i,x in enumerate(v):
            rem[i+k]=f.s(rem[i+k],f.m(c,x))
        trim(rem)
    return trim(out),rem


def gcdpoly(u,v,f):
    u,v=trim(u[:]),trim(v[:])
    while v!=[0]:
        _,rem=divmodpoly(u,v,f)
        u,v=v,rem
    if u==[0]:
        return u
    return scale(u,f.inv(u[-1]),f)


def residual(v,q,pins,a,b,f):
    A,B=v[:4],v[4:]
    norm=pmul(A,A,f)
    other=pmul([b,a,0,1],pmul(B,B,f),f)
    norm += [0]*(len(other)-len(norm))
    norm=[f.s(x,y) for x,y in zip(norm,other)]
    out=div_linear(norm,q[0],f)
    for P in pins:
        out=div_linear(out,P[0],f)
    assert len(out)==3
    return out


def quadratic_coefficients(vecs,q,pins,a,b,f):
    v0,v1=vecs
    r0=residual(v0,q,pins,a,b,f)
    r1=residual([f.a(x,y) for x,y in zip(v0,v1)],q,pins,a,b,f)
    rm=residual([f.s(x,y) for x,y in zip(v0,v1)],q,pins,a,b,f)
    inv2=(f.p+1)//2
    polys=[]
    for z,o,m in zip(r0,r1,rm):
        linear=f.m(f.s(o,m),inv2)
        quad=f.m(f.s(f.a(o,m),f.m(2,z)),inv2)
        polys.append(trim([z,linear,quad]))
    return polys  # c(t), b(t), a(t)


def base_polynomial(points,f):
    M=[1]
    for x,_ in points:
        next_m=[0]*(len(M)+1)
        for i,c in enumerate(M):
            next_m[i]=f.s(next_m[i],f.m(x,c))
            next_m[i+1]=f.a(next_m[i+1],c)
        M=next_m
    return M


def quotient_horner(M,c,b,a,f):
    U,V,D=[0],[M[-1]],[1]
    for m in reversed(M[:-1]):
        new_u=sub(mul(a,V,f),mul(b,U,f),f)
        new_v=add(sub([0],mul(c,U,f),f),scale(mul(a,D,f),m,f),f)
        U,V,D=new_u,new_v,mul(a,D,f)
    return U,V,D


def small_roots(g,f):
    if g==[0]:
        return None
    if len(g)>3:
        return None
    return roots(g+[0]*(3-len(g)),f)


def vector_at(vecs,t,f):
    return vecs[1] if t is None else [f.a(x,f.m(t,y)) for x,y in zip(*vecs)]


def diff(after,before):
    return {k:after[k]-before[k] for k in before}


def fp(c):
    return c['M']+c['S']+c['A']


def pin_scan(q,base,ids,a,p):
    f=F(p); direct=F(p); audit=F(p)
    pins=[base[i] for i in ids]
    others=[base[i] for i in range(len(base)) if i not in ids]
    K=basis([row(P,f) for P in [neg(q,f),*pins]],f)
    c,b,aa=quadratic_coefficients(K,q,pins,a,curve_b[p],f)
    M=base_polynomial(others,f)
    U,V,D=quotient_horner(M,c,b,aa,f)
    raw_g=gcdpoly(U,V,f)
    G=raw_g
    stripped_degree=0
    while len(G)>1:
        shared=gcdpoly(G,aa,f)
        if len(shared)==1:
            break
        quotient,rem=divmodpoly(G,shared,f)
        assert rem==[0]
        stripped_degree += len(shared)-1
        G=quotient
    algebra=f.snapshot()
    main=small_roots(G,f)
    drops=small_roots(aa,f)
    censored=(main is None or drops is None)
    candidates=set([] if main is None else main)
    candidates.update([] if drops is None else drops)
    candidates.add(None)  # projective infinity
    hit_params=[]; x_only=0; exceptional=0
    for t in candidates:
        v=vector_at(K,t,f)
        hit,recovered,R=evaluate(v,q,pins,set(others),a,curve_b[p],f)
        exceptional += t is None or (t is not None and evalpoly(aa,t,f)==0)
        x_only += t in (main or []) and not hit
        if hit:
            hit_params.append(t)
    direct_start=direct.snapshot()
    psum=None
    for P in pins:
        psum=ec_add(psum,P,a,direct)
    remainder=ec_add(q,neg(psum,direct),a,direct)
    direct_hits=0
    base_set=set(base)
    for P in others:
        R=ec_add(remainder,neg(P,direct),a,direct)
        direct_hits += R in base_set and R!=P and R not in pins
    if not censored:
        assert direct_hits==2*len(hit_params),(p,ids,direct_hits,hit_params)
    support=set()
    psum_a=None
    for P in pins:
        psum_a=ec_add(psum_a,P,a,audit)
    for P,Q in itertools.combinations(others,2):
        support.add(ec_add(ec_add(psum_a,P,a,audit),Q,a,audit))
    assert len(support)<=math.comb(len(others),2)
    return dict(ids=ids, q=q, section_basis=K,
                residual_c=c,residual_b=b,residual_a=aa,
                numerator_u=U,numerator_v=V,denominator=D,
                gcd_raw=raw_g,gcd_clean=G,
                deg_u=len(U)-1,deg_v=len(V)-1,
                deg_d=len(D)-1,deg_gcd_raw=len(raw_g)-1,
                deg_gcd=len(G)-1,stripped_leading_degree=stripped_degree,
                gcd_roots=[] if main is None else main,
                leading_drop_roots=[] if drops is None else drops,
                censored=censored, tested_parameters=len(candidates),
                x_only_rejections=x_only, exceptional_tests=exceptional,
                full_hits=len(hit_params),direct_hits=direct_hits,
                natural_support_size=len(support),
                algebra_cost=algebra, recovery_cost=diff(f.snapshot(),algebra),
                direct_cost=diff(direct.snapshot(),direct_start),
                support_audit_cost=audit.snapshot(),
                peak_field_elements=len(U)+len(V)+len(D)+len(M)+len(aa)+len(b)+len(c)+len(base)+len(candidates))


curve_b={p:b for p,a,b,r,n in PANEL}


def run(case):
    p,a,b,r,n=case
    field=F(p)
    base,q=select(field,a,b,n)
    rows=[pin_scan(q,base,ids,a,p) for ids in itertools.islice(itertools.combinations(range(n),4),32)]
    plant_field=F(p)
    planted_q=None
    for P in base[:6]:
        planted_q=ec_add(planted_q,P,a,plant_field)
    assert planted_q is not None
    planted=pin_scan(planted_q,base,(0,1,2,3),a,p)
    assert planted['full_hits']>=1 and planted['direct_hits']>=2
    total_fp=sum(fp(x['algebra_cost'])+fp(x['recovery_cost']) for x in rows)
    total_direct=sum(fp(x['direct_cost']) for x in rows)
    mean_fp=total_fp/len(rows)
    p_upper=math.comb(n-4,2)/r
    exact_mean_support=sum(x['natural_support_size'] for x in rows)/(len(rows)*r)
    return dict(p=p,a=a,b=b,r=r,n=n,q=q,base_setup=field.snapshot(),
                rows=rows,planted_control=planted,
                natural_pair_mean=[math.comb(n-4,2),r],
                exact_mean_event_probability=exact_mean_support,
                mean_pin_fp=mean_fp,mean_direct_fp=total_direct/len(rows),
                optimistic_nrelations_over_sqrt_r=mean_fp*n/p_upper/math.sqrt(r),
                one_op_nrelations_over_sqrt_r=n/p_upper/math.sqrt(r),
                total_hits=sum(x['full_hits'] for x in rows),
                censored_pins=sum(x['censored'] for x in rows),
                peak_field_elements=max(x['peak_field_elements'] for x in rows),
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=='__main__':
    with (HERE/'results.jsonl').open('w') as out:
        for case in PANEL:
            d=run(case)
            out.write(json.dumps(d,sort_keys=True)+'\n')
            print(d['p'],d['total_hits'],d['censored_pins'],
                  d['mean_pin_fp'],d['exact_mean_event_probability'])
