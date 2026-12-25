#!/usr/bin/env python3
"""Counted prescribed-zero base construction and six-sum membership screen."""
import hashlib
import itertools
import json
import math
import resource
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import polys

HERE=Path(__file__).resolve().parent
FIELDS=(8009,32003,128021,512009)


def H(label):return int.from_bytes(hashlib.sha256(label.encode()).digest(),'big')


def unbiased(label,p):
    limit=(1<<256)//p*p
    for j in range(1000):
        x=H(f'{label}/{j}')
        if x<limit:return x%p,j
    raise RuntimeError('SHA rejection exhausted')


def fdb(n):
    for attempt in range(4):
        try:
            return json.loads(subprocess.check_output(['curl','-fsS','--max-time','25',
                              f'https://factordb.com/api?query={n}']))
        except (subprocess.CalledProcessError,subprocess.TimeoutExpired):
            if attempt==3:raise
            time.sleep(1+attempt)


def rhs(x,a,b,p):return (x*x*x+a*x+b)%p


def roots_table(p):
    roots=[[] for _ in range(p)]
    for y in range(p):roots[y*y%p].append(y)
    return roots


def neg(P,F):return None if P is None else (P[0],F.sub(0,P[1]))


def ec_add(P,Q,a,F):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%F.p==0:return None
    if P==Q:
        m=F.div(F.add(F.mul(3,F.sq(x)),a),F.mul(2,y))
    else:m=F.div(F.sub(v,y),F.sub(u,x))
    X=F.sub(F.sub(F.sq(m),x),u)
    return X,F.sub(F.mul(m,F.sub(x,X)),y)


def ec_mul(n,P,a,F):
    R=None
    while n:
        if n&1:R=ec_add(R,P,a,F)
        P=ec_add(P,P,a,F);n>>=1
    return R


def sum_points(points,a,F):
    R=None
    for P in points:R=ec_add(R,P,a,F)
    return R


def point_stream(p,a,b,roots,label,n,forbidden=()):
    out=[];rejections=[];used=set(forbidden);j=0
    while len(out)<n:
        x,rej=unbiased(f'{label}/x/{j}',p)
        ys=roots[rhs(x,a,b,p)]
        if not ys:rejections.append(dict(index=j,reason='nonresidue',hash_rejections=rej))
        else:
            k,rj=unbiased(f'{label}/sign/{j}',len(ys))
            Q=(x,ys[k])
            if Q in used:rejections.append(dict(index=j,reason='duplicate',hash_rejections=rej+rj))
            else:out.append(Q);used.add(Q)
        j+=1
    return out,rejections,j


def eval_row(P,d,F):
    x,y=P;nx=d//2+1;out=[];z=1
    for _ in range(nx):out.append(z);z=F.mul(z,x)
    z=1
    for _ in range(d-nx):out.append(F.mul(z,y));z=F.mul(z,x)
    assert len(out)==d
    return out


def nullvector(rows,d,F):
    A=[list(z) for z in rows];piv=[];k=0
    for col in range(d):
        q=next((i for i in range(k,len(A)) if A[i][col]),None)
        if q is None:continue
        A[k],A[q]=A[q],A[k]
        t=F.inv(A[k][col])
        A[k]=[F.mul(x,t) for x in A[k]]
        for i in range(len(A)):
            if i==k:continue
            t=A[i][col]
            if t:A[i]=[F.sub(x,F.mul(t,y)) for x,y in zip(A[i],A[k])]
        piv.append(col);k+=1
        if k==len(A):break
    assert k==d-1,(k,d)
    free=next(j for j in range(d) if j not in piv)
    v=[0]*d;v[free]=1
    for i,col in enumerate(piv):v[col]=F.sub(0,A[i][free])
    for row in rows:
        check=0
        for x,y in zip(row,v):check=F.add(check,F.mul(x,y))
        assert check==0
    return v,piv


def zero_points(coeff,d,a,b,F,label):
    nx=d//2+1;A,B=coeff[:nx],coeff[nx:]
    h=polys.norm(A,B,a,b,F)
    xs,meta=polys.roots(h,F,label)
    pts=[];double=0;two_torsion=0
    for x in xs:
        ax=polys.evalp(A,x,F);bx=polys.evalp(B,x,F)
        gx=F.add(F.add(F.mul(x,F.sq(x)),F.mul(a,x)),b)
        if bx:ys=[F.div(F.sub(0,ax),bx)]
        else:
            assert ax==0
            double+=1;ys=polys.sqrt(gx,F)
        for y in ys:
            assert F.add(ax,F.mul(bx,y))==0 and F.sq(y)==gx
            pts.append((x,y));two_torsion+=y==0
    assert len(set(pts))==len(pts)
    return sorted(pts),dict(norm_degree=len(h)-1,repeated_norm_degree=meta['repeated_degree'],
                            split_attempts=meta['split_attempts'],double_branch=double,
                            two_torsion=two_torsion)


def make_base(p,a,b,r,N,roots):
    rejected=[]
    for nonce in range(1000):
        seeds,draw_rej,draws=point_stream(p,a,b,roots,f'base/{p}/{nonce}',N-1)
        F=polys.Fp(p)
        R=neg(sum_points(seeds,a,F),F)
        if R is None or R in seeds:
            rejected.append(dict(nonce=nonce,reason='infinity' if R is None else 'duplicate_residual',
                                 point_rejections=draw_rej,point_draws=draws,ops=dict(F.c)))
            continue
        rows=[eval_row(P,N,F) for P in seeds]
        coeff,piv=nullvector(rows,N,F)
        zeros,meta=zero_points(coeff,N,a,b,F,f'base-roots/{p}/{nonce}')
        base=sorted(seeds+[R])
        assert zeros==base and len(base)==N
        assert sum_points(base,a,F) is None
        return dict(base=base,seeds=seeds,residual=R,coefficients=coeff,pivots=piv,
                    point_rejections=draw_rej,point_draws=draws,base_nonce=nonce,
                    rejected_bases=rejected,root_meta=meta,setup_ops=dict(F.c),
                    peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    raise RuntimeError('base construction rejected 1000 draws')


def select():
    chosen=[];trail=[]
    for p in FIELDS:
        pf=fdb(p);assert pf['status']=='P'
        roots=roots_table(p);found=None
        for a,b in itertools.product(range(3,11),range(1,41)):
            if (4*a*a*a+27*b*b)%p==0:continue
            r=1+sum(len(roots[rhs(x,a,b,p)]) for x in range(p))
            ans=fdb(r)
            trail.append(dict(p=p,a=a,b=b,r=r,fid=ans['id'],status=ans['status']))
            if ans['status']=='P' and r not in (p,p+1):
                G=next((x,ys[0]) for x in range(p) if (ys:=roots[rhs(x,a,b,p)]))
                N=next(n for n in range(1,r) if n**6>=r)
                assert N>=5
                base=make_base(p,a,b,r,N,roots)
                targets,rejections,draws=point_stream(p,a,b,roots,f'target/{p}',4,base['base'])
                found=dict(p=p,a=a,b=b,r=r,N=N,G=G,p_fid=pf['id'],r_fid=ans['id'],
                           curve_order_x_tests=p,root_table_squares=p,
                           targets=targets,target_rejections=rejections,target_draws=draws,**base)
                break
        assert found is not None,p
        chosen.append(found)
        print(json.dumps({k:found[k] for k in ('p','a','b','r','N','G','base','targets','base_nonce')}),flush=True)
    (HERE/'curve-selection.json').write_text(json.dumps(dict(chosen=chosen,trail=trail),indent=2)+'\n')


def tuples_and_tables(row):
    p,a,N=row['p'],row['a'],row['N'];base=list(map(tuple,row['base']))
    F=polys.Fp(p);triple={}
    for tup in itertools.combinations_with_replacement(range(N),3):
        P=sum_points((base[i] for i in tup),a,F)
        triple.setdefault(P,[]).append(tup)
    triple_ops=dict(F.c)
    support={};collisions=0;cancel=0;all_equal=0;distinct=0
    for tup in itertools.combinations_with_replacement(range(N),6):
        P=sum_points((base[i] for i in tup),a,F)
        collisions+=P in support
        support.setdefault(P,[]).append(tup)
        all_equal+=len(set(tup))==1
        distinct+=len(set(tup))==6
        cancel+=P is None
    census_ops=dict(F.c-Counter(triple_ops))
    distinct_support={}
    for tup in itertools.combinations(range(N),6):
        P=sum_points((base[i] for i in tup),a,F)
        distinct_support.setdefault(P,[]).append(tup)
    distinct_ops=dict(F.c-Counter(triple_ops)-Counter(census_ops))
    comp_ops={};comp={}
    F2=polys.Fp(p)
    if N>=6:
        for tup in itertools.combinations(range(N),N-6):
            P=neg(sum_points((base[i] for i in tup),a,F2),F2)
            comp.setdefault(P,[]).append(tup)
        assert set(comp)==set(distinct_support)
    comp_ops=dict(F2.c)
    return triple,support,distinct_support,comp,dict(triple_ops=triple_ops,census_ops=census_ops,
        distinct_ops=distinct_ops,complement_ops=comp_ops,triple_keys=len(triple),
        triple_entries=sum(map(len,triple.values())),canonical_six=sum(map(len,support.values())),
        S=len(support),S_distinct=len(distinct_support),complement_entries=sum(map(len,comp.values())),
        collisions=collisions,all_equal=all_equal,six_distinct=distinct,
        infinity=cancel,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def probe(row,tid,Q,trial,triple,support,distinct_support,comp):
    p,a,r=row['p'],row['a'],row['r'];G=tuple(row['G'])
    u,hash_rej=unbiased(f'mask/{p}/{tid}/{trial}',r)
    F=polys.Fp(p)
    source=ec_add(Q,ec_mul(u,G,a,F),a,F)
    source_ops=dict(F.c)
    result=None;scans=0
    for T,tuples in triple.items():
        scans+=1
        need=ec_add(source,neg(T,F),a,F)
        if need in triple:
            result=(tuples[0],triple[need][0])
            break
    query_ops=dict(F.c-Counter(source_ops))
    assert (result is not None)==(source in support)
    if result:
        tup=tuple(sorted(result[0]+result[1]))
        assert tup in support[source]
        coeff=[tup.count(i) for i in range(row['N'])]
    else:coeff=None
    return dict(p=p,r=r,target_index=tid,trial=trial,u=u,hash_rejections=hash_rej,
                source=source,hit=result is not None,distinct_hit=source in distinct_support,
                complement_hit=source in comp,canonical_coefficients=coeff,
                triple_scan_keys=scans,source_ops=source_ops,query_ops=query_ops)


def run(panel):
    rows=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    rows=rows[:3] if panel=='dev' else rows[3:]
    out=[];summaries=[]
    for row in rows:
        triple,support,distinct,comp,meta=tuples_and_tables(row)
        assert meta['S']<=row['r']
        meta.update(p=row['p'],r=row['r'],N=row['N'],p_rel=meta['S']/row['r'],
                    p_rel_distinct=meta['S_distinct']/row['r'],
                    base_setup_ops=row['setup_ops'])
        summaries.append(meta)
        for ti,Q in enumerate(row['targets']):
            for trial in range(256):
                out.append(probe(row,ti,tuple(Q),trial,triple,support,distinct,comp))
            print(json.dumps(dict(p=row['p'],target=ti,
                hits=sum(x['hit'] for x in out if x['p']==row['p'] and x['target_index']==ti),
                distinct_hits=sum(x['distinct_hit'] for x in out if x['p']==row['p'] and x['target_index']==ti))),flush=True)
    (HERE/f'candidate-{panel}.json').write_text(json.dumps(dict(summaries=summaries,probes=out),indent=2)+'\n')


if __name__=='__main__':
    {'select':select,'dev':lambda:run('dev'),'holdout':lambda:run('holdout')}[sys.argv[1]]()
