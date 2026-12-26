#!/usr/bin/env python3
"""Cold polynomial-graph factor-base support and candidate-log screen."""
import hashlib
import itertools
import json
import math
import resource
import subprocess
import sys
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
FIELDS=(1237,5003,20011,80021)


def H(label,mod):
    return int.from_bytes(hashlib.sha256(label.encode()).digest(),'big')%mod


def fdb(n):
    return json.loads(subprocess.check_output(['curl','-fsS','--max-time','30',
                         'https://factordb.com/api?query='+str(n)]))


class Fp:
    def __init__(self,p):
        self.p=p;self.c=Counter()
    def add(self,x,y):
        self.c['A']+=1;return (x+y)%self.p
    def sub(self,x,y):
        self.c['A']+=1;return (x-y)%self.p
    def mul(self,x,y):
        self.c['M']+=1;return x*y%self.p
    def sq(self,x):
        self.c['S']+=1;return x*x%self.p
    def inv(self,x):
        self.c['I']+=1
        if x%self.p==0:raise ZeroDivisionError
        return pow(x,-1,self.p)
    def div(self,x,y):return self.mul(x,self.inv(y))


def add(P,Q,a,F):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%F.p==0:return None
    if P==Q:
        m=F.div(F.add(F.mul(3,F.sq(x)),a),F.mul(2,y))
    else:
        m=F.div(F.sub(v,y),F.sub(u,x))
    X=F.sub(F.sub(F.sq(m),x),u)
    return X,F.sub(F.mul(m,F.sub(x,X)),y)


def mul(k,P,a,F):
    R=None
    while k:
        if k&1:R=add(R,P,a,F)
        P=add(P,P,a,F);k>>=1
    return R


def roots_table(p,F=None):
    roots=[[] for _ in range(p)]
    for y in range(p):roots[(F.sq(y) if F else y*y%p)].append(y)
    return roots


def points(p,a,b,roots,F=None):
    def value(x):
        return F.add(F.add(F.mul(x,F.sq(x)),F.mul(a,x)),b) if F else (x*x*x+a*x+b)%p
    return [(x,y) for x in range(p) for y in roots[value(x)]]


def base_points(G,Q,a,r,B,d,F):
    result=[]
    for i in range(1,B+1):
        result.append(add(mul(i,G,a,F),mul(pow(i,d,r),Q,a,F),a,F))
    return result


def select():
    chosen=[];trail=[]
    for p in FIELDS:
        pf=fdb(p);assert pf['status']=='P'
        roots=roots_table(p)
        found=None
        for a,b in itertools.product(range(1,41),repeat=2):
            if (4*a*a*a+27*b*b)%p==0:continue
            r=1+sum(len(roots[(x*x*x+a*x+b)%p]) for x in range(p))
            ans=fdb(r)
            trail.append(dict(p=p,a=a,b=b,r=r,fid=ans['id'],status=ans['status']))
            if ans['status']=='P' and r not in (p,p+1):
                found=dict(p=p,a=a,b=b,r=r,p_fid=pf['id'],r_fid=ans['id'])
                break
        assert found,p
        a,b,r=(found[k] for k in ('a','b','r'))
        pts=points(p,a,b,roots);G=pts[0]
        N=next(n for n in range(1,r) if n**6>=r)
        rejected=[]
        for j in range(1000):
            x=H(f'target/{p}/{j}',p)
            ys=roots[(x*x*x+a*x+b)%p]
            if not ys:
                rejected.append(dict(index=j,reason='nonresidue'))
                continue
            Q=(x,ys[H(f'target/sign/{p}/{j}',len(ys))])
            if Q==G:
                rejected.append(dict(index=j,reason='generator'))
                continue
            if any(Q in base_points(G,Q,a,r,2*N,d,Fp(p)) for d in (1,2,3)):
                rejected.append(dict(index=j,reason='in_base'))
                continue
            found.update(generator=G,target=Q,target_index=j,target_rejected=rejected,N=N)
            break
        else:raise RuntimeError('target selection exhausted')
        chosen.append(found)
    (HERE/'curve-selection.json').write_text(json.dumps(dict(chosen=chosen,trail=trail),indent=2)+'\n')
    print(json.dumps([{k:v for k,v in row.items() if k in ('p','a','b','r','N','target_index')} for row in chosen]))


def coeff_pairs(B,d,r):
    counts=Counter(); distinct=0; ordered=0
    for tup in itertools.combinations_with_replacement(range(1,B+1),6):
        A=sum(tup)%r;C=sum(i**d for i in tup)%r
        counts[A,C]+=1
        if len(set(tup))==6:distinct+=1
        mult=math.factorial(6)
        for v in Counter(tup).values():mult//=math.factorial(v)
        ordered+=mult
    return counts,distinct,ordered


def arm(row,B,d):
    p,a,b,r=(row[k] for k in ('p','a','b','r'))
    G=tuple(row['generator']);Q=tuple(row['target'])
    F=Fp(p);roots=roots_table(p,F);pts=points(p,a,b,roots,F)
    assert len(pts)+1==r
    setup_curve=Counter(F.c)
    base=base_points(G,Q,a,r,B,d,F)
    base_duplicates=B-len(set(base))
    base_infinity=sum(P is None for P in base)
    pairs,distinct,ordered=coeff_pairs(B,d,r)
    Amax=max(A for A,C in pairs)
    Ag=[None]
    for _ in range(Amax):Ag.append(add(Ag[-1],G,a,F))
    table={};collisions=0;informative=0;first_collision_log=None
    cpoint=None;prevC=0
    for A,C in sorted(pairs,key=lambda x:(x[1],x[0])):
        while prevC<C:
            cpoint=add(cpoint,Q,a,F);prevC+=1
        P=add(Ag[A],cpoint,a,F)
        if P in table:
            collisions+=1
            A0,C0=table[P]
            if C!=C0:
                informative+=1
                if first_collision_log is None:
                    k=(-(A-A0)*pow((C-C0)%r,-1,r))%r
                    assert mul(k,G,a,F)==Q
                    first_collision_log=k
            if C0==0 and C!=0:table[P]=(A,C)
        else:table[P]=(A,C)
        if P is None and C!=0 and first_collision_log is None:
            k=(-A*pow(C,-1,r))%r
            assert mul(k,G,a,F)==Q
            first_collision_log=k
    table_setup=Counter(F.c)
    useful=sum(C!=0 for A,C in table.values())
    query_ops=Counter();source_hits=0
    for j in range(16):
        before=Counter(F.c)
        u=H(f'source/{p}/{d}/{B}/{j}',r)
        P=mul(u,G,a,F)
        if P in table and table[P][1]!=0:
            A,C=table[P];k=(u-A)*pow(C,-1,r)%r
            assert mul(k,G,a,F)==Q
            source_hits+=1
        query_ops.update(F.c-before)
    # The diagnostic sources above are excluded from the actual cold solve.
    F.c=Counter(table_setup)
    cold_steps=0;solution=first_collision_log
    if solution is None:
        u=H(f'walk/start/{p}/{d}/{B}',r)
        P=mul(u,G,a,F)
        for step in range(r):
            cold_steps=step+1
            if P in table and table[P][1]!=0:
                A,C=table[P];k=(u-A)*pow(C,-1,r)%r
                assert mul(k,G,a,F)==Q
                solution=k;break
            P=add(P,G,a,F);u=(u+1)%r
    assert solution is not None
    return dict(p=p,a=a,b=b,r=r,d=d,B=B,N=row['N'],target=Q,generator=G,
                target_rejected=len(row['target_rejected']),base_duplicates=base_duplicates,
                base_infinity=base_infinity,canonical_multisets=sum(pairs.values()),
                ordered_tuples=ordered,six_distinct_multisets=distinct,
                coefficient_pairs=len(pairs),point_support=len(table),useful_support=useful,
                pair_collisions=collisions,informative_collisions=informative,
                first_collision_log=first_collision_log,source_hits=source_hits,
                source_tests=16,cold_steps=cold_steps,candidate_log=solution,
                curve_setup_ops=dict(setup_curve),table_setup_ops=dict(table_setup),
                source_query_ops=dict(query_ops),cold_total_ops=dict(F.c),
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def run(panel):
    rows=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    chosen=rows[:3] if panel=='dev' else rows[3:]
    results=[]
    for row in chosen:
        for d in (1,2,3):
            for B in (row['N'],2*row['N']):
                result=arm(row,B,d)
                results.append(result)
                print(json.dumps({k:result[k] for k in ('p','r','d','B','coefficient_pairs','point_support','useful_support','candidate_log','cold_steps')}),flush=True)
    (HERE/f'candidate-{panel}.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':
    {'select':select,'dev':lambda:run('dev'),'holdout':lambda:run('holdout')}[sys.argv[1]]()
