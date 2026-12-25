#!/usr/bin/env python3
"""Frozen random L((B+1)O) zero-base yield/cold-cost screen."""
import hashlib
import itertools
import json
import math
import resource
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
import polys

HERE=Path(__file__).resolve().parent
FIELDS=(1601,6421,25621,102461)

def H(label):return int.from_bytes(hashlib.sha256(label.encode()).digest(),'big')

def fdb(n):
    return json.loads(subprocess.check_output(['curl','-fsS','--max-time','30',
                        f'https://factordb.com/api?query={n}']))

def rhs(x,a,b,p):return (x*x*x+a*x+b)%p

def roots_table(p):
    roots=[[] for _ in range(p)]
    for y in range(p):roots[y*y%p].append(y)
    return roots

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

def select():
    chosen=[];trail=[]
    for p in FIELDS:
        pf=fdb(p);assert pf['status']=='P'
        roots=roots_table(p)
        found=None
        for a,b in itertools.product(range(3,11),range(1,41)):
            if (4*a*a*a+27*b*b)%p==0:continue
            r=1+sum(len(roots[rhs(x,a,b,p)]) for x in range(p))
            ans=fdb(r)
            trail.append(dict(p=p,a=a,b=b,r=r,fid=ans['id'],status=ans['status']))
            if ans['status']=='P' and r not in (p,p+1):
                G=next((x,ys[0]) for x in range(p) if (ys:=roots[rhs(x,a,b,p)]))
                B=next(n for n in range(1,r) if n**6>=r)
                targets=[];j=0;rejected=[];used=set()
                while len(targets)<4:
                    x=H(f'target/{p}/{j}')%p
                    ys=roots[rhs(x,a,b,p)]
                    if not ys:rejected.append(dict(index=j,reason='nonresidue'))
                    else:
                        Q=(x,ys[H(f'target/sign/{p}/{j}')%len(ys)])
                        if Q in used:rejected.append(dict(index=j,reason='duplicate'))
                        else:
                            targets.append(dict(index=j,point=Q));used.add(Q)
                    j+=1
                found=dict(p=p,a=a,b=b,r=r,B=B,d=B+1,G=G,targets=targets,
                           target_rejected=rejected,target_draws=j,
                           p_fid=pf['id'],r_fid=ans['id'],
                           curve_order_x_tests=p,root_table_squares=p)
                break
        assert found is not None,p
        chosen.append(found)
        print(json.dumps({k:found[k] for k in ('p','a','b','r','B','d','G','targets')}),flush=True)
    (HERE/'curve-selection.json').write_text(json.dumps(dict(chosen=chosen,trail=trail),indent=2)+'\n')

def unbiased(label,p):
    limit=(1<<256)//p*p
    for j in range(1000):
        v=H(f'{label}/{j}')
        if v<limit:return v%p,j
    raise RuntimeError('hash rejection exhausted')

def sample(p,trial,d):
    nonce=0;hash_rejected=0
    while True:
        c=[]
        for i in range(d):
            z,n=unbiased(f'rr/{p}/{trial}/{nonce}/{i}',p)
            c.append(z);hash_rejected+=n
        if any(c):return c,nonce,hash_rejected
        nonce+=1

def function_parts(c,d):
    nx=d//2+1
    A=c[:nx];B=c[nx:]
    assert len(A)+len(B)==d
    return A,B

def zero_points(row,trial):
    p,a,b,d=row['p'],row['a'],row['b'],row['d']
    coeff,zero_resamples,hash_rejected=sample(p,trial,d)
    A,B=function_parts(coeff,d)
    F=polys.Fp(p)
    Hpoly=polys.norm(A,B,a,b,F)
    xs,meta=polys.roots(Hpoly,F,f'roots/{p}/{trial}')
    pts=[];double_branch=0;root_candidates=0;two_torsion=0
    for x in xs:
        ax=polys.evalp(A,x,F);bx=polys.evalp(B,x,F)
        gx=F.add(F.add(F.mul(x,F.sq(x)),F.mul(a,x)),b)
        if bx:
            y=F.div(F.sub(0,ax),bx)
            ys=[y]
        else:
            assert ax==0
            double_branch+=1
            ys=polys.sqrt(gx,F)
        for y in ys:
            root_candidates+=1
            assert F.add(ax,F.mul(bx,y))==0
            assert F.sq(y)==gx
            pts.append((x,y))
            two_torsion+=y==0
    assert len(set(pts))==len(pts) and len(pts)<=d
    root_ops=dict(F.c)
    support=None;support_ops={}
    if len(pts)>=row['B']:
        base=sorted(pts)[:row['B']]
        counts=Counter();table=set()
        def visit(start,depth,P,path):
            if depth==6:
                counts['canonical']+=1
                m=math.factorial(6)
                for n in Counter(path).values():m//=math.factorial(n)
                counts['ordered']+=m
                counts['six_distinct']+=len(set(path))==6
                counts['infinity']+=P is None
                counts['cancellation']+=any(Pt in [None if Pt2 is None else (Pt2[0],(-Pt2[1])%p) for Pt2 in (base[j] for j in path[:i])] for i,Pt in enumerate(base[j] for j in path))
                table.add(P)
                return
            for i in range(start,len(base)):
                visit(i,depth+1,ec_add(P,base[i],a,F),path+(i,))
        visit(0,0,None,())
        assert counts['ordered']==row['B']**6
        support=dict(S=len(table),p_rel=len(table)/row['r'],**counts)
        support_ops=dict(F.c-Counter(root_ops))
    return dict(p=p,r=row['r'],trial=trial,B=row['B'],d=d,coefficients=coeff,
        nonzero_vector_resamples=zero_resamples,hash_rejections=hash_rejected,
        norm_degree=len(Hpoly)-1,leading_degree_drop=max(0,d-(len(Hpoly)-1)),
        repeated_norm_degree=meta['repeated_degree'],split_attempts=meta['split_attempts'],
        norm_roots=len(xs),double_branch=double_branch,root_candidates=root_candidates,
        two_torsion=two_torsion,zero_count=len(pts),zeros=pts,
        accepted=len(pts)>=row['B'],support=support,root_ops=root_ops,
        support_ops=support_ops,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)

def bound(row):
    p,r,B=row['p'],row['r'],row['B']
    return Fraction(math.comb(r-1,B)*(p-1),p**(B+1)-1)

def run(panel):
    rows=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    chosen=rows[:3] if panel=='dev' else rows[3:]
    out=[];bounds=[]
    for row in chosen:
        u=bound(row)
        bounds.append(dict(p=row['p'],r=row['r'],B=row['B'],
                           numerator=u.numerator,denominator=u.denominator,
                           upper_float=float(u),one_op_trial_floor=float(1/u)))
        for trial in range(256):
            x=zero_points(row,trial);out.append(x)
            if trial%32==31:
                print(json.dumps(dict(p=row['p'],done=trial+1,
                    successes=sum(y['accepted'] for y in out if y['p']==row['p']),
                    mean_zero=sum(y['zero_count'] for y in out if y['p']==row['p'])/(trial+1))),flush=True)
    (HERE/f'candidate-{panel}.json').write_text(json.dumps(dict(bounds=bounds,trials=out),indent=2)+'\n')

if __name__=='__main__':
    {'select':select,'dev':lambda:run('dev'),'holdout':lambda:run('holdout')}[sys.argv[1]]()
