#!/usr/bin/env python3
"""Independent affine-law support replay and same-Q cold rho control."""
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path
import screen

HERE=Path(__file__).resolve().parent


def plus(P,Q,a,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    if x==u:m=(3*x*x+a)*pow(2*y,-1,p)%p
    else:m=(v-y)*pow(u-x,-1,p)%p
    X=(m*m-x-u)%p
    return X,(m*(x-X)-y)%p


def times(k,P,a,p):
    R=None
    while k:
        if k&1:R=plus(R,P,a,p)
        P=plus(P,P,a,p);k>>=1
    return R


def neg(P,p):return None if P is None else (P[0],-P[1]%p)


def cold_rho(G,Q,a,r,p):
    F=screen.Fp(p)
    def canon(st):
        P,u,v=st
        if P is not None and P[1]>p//2:return neg(P,p),-u%r,-v%r
        return st
    jumps=[]
    def step(st):
        P,u,v=st;J,du,dv=jumps[(P[0] if P else 0)%len(jumps)]
        return canon((screen.add(P,J,a,F),(u+du)%r,(v+dv)%r))
    total_steps=0
    for retry in range(64):
        jumps.clear()
        for j in range(32):
            du=screen.H(f'audit/rho/a/{p}/{retry}/{j}',r)
            dv=screen.H(f'audit/rho/b/{p}/{retry}/{j}',r)
            J=screen.add(screen.mul(du,G,a,F),screen.mul(dv,Q,a,F),a,F)
            jumps.append((J,du,dv))
        u=screen.H(f'audit/rho/start/a/{p}/{retry}',r)
        v=screen.H(f'audit/rho/start/b/{p}/{retry}',r)
        start=canon((screen.add(screen.mul(u,G,a,F),screen.mul(v,Q,a,F),a,F),u,v))
        tort=step(start);hare=step(step(start));total_steps+=3
        for _ in range(60*math.isqrt(r)+100):
            if tort[0]==hare[0]:
                den=(tort[2]-hare[2])%r
                if den:
                    k=(hare[1]-tort[1])*pow(den,-1,r)%r
                    if times(k,G,a,p)==Q:
                        assert screen.mul(k,G,a,F)==Q
                        return dict(p=p,r=r,log=k,retry=retry,walk_step_calls=total_steps,ops=dict(F.c))
                break
            tort=step(tort);hare=step(step(hare));total_steps+=3
    raise RuntimeError(f'rho failed p={p}')


def replay(row,source):
    p,a,b,r,B,d=(row[k] for k in ('p','a','b','r','B','d'))
    G=tuple(row['generator']);Q=tuple(row['target'])
    assert times(row['candidate_log'],G,a,p)==Q
    assert (Q[1]*Q[1]-Q[0]**3-a*Q[0]-b)%p==0
    base=[plus(times(i,G,a,p),times(pow(i,d,r),Q,a,p),a,p) for i in range(1,B+1)]
    assert B-len(set(base))==row['base_duplicates']
    assert sum(P is None for P in base)==row['base_infinity']
    coeff=Counter()
    six_distinct=0;ordered=0
    for tup in itertools.combinations_with_replacement(range(1,B+1),6):
        coeff[(sum(tup)%r,sum(i**d for i in tup)%r)]+=1
        six_distinct+=len(set(tup))==6
        m=math.factorial(6)
        for ct in Counter(tup).values():m//=math.factorial(ct)
        ordered+=m
    assert len(coeff)==row['coefficient_pairs']
    assert sum(coeff.values())==row['canonical_multisets']
    assert ordered==row['ordered_tuples']
    assert six_distinct==row['six_distinct_multisets']
    table={};informative=0;collisions=0;zero_C=0;infinity=0
    for A,C in sorted(coeff,key=lambda z:(z[1],z[0])):
        P=plus(times(A,G,a,p),times(C,Q,a,p),a,p)
        if C==0:zero_C+=1
        if P is None:infinity+=1
        if P in table:
            collisions+=1
            A0,C0=table[P]
            if C!=C0:
                informative+=1
                k=(-(A-A0)*pow((C-C0)%r,-1,r))%r
                assert times(k,G,a,p)==Q
            if C0==0 and C!=0:table[P]=(A,C)
        else:table[P]=(A,C)
    assert len(table)==row['point_support']
    assert sum(C!=0 for A,C in table.values())==row['useful_support']
    assert collisions==row['pair_collisions']
    assert informative==row['informative_collisions']
    source_hits=0
    for j in range(row['source_tests']):
        u=screen.H(f'source/{p}/{d}/{B}/{j}',r)
        P=times(u,G,a,p)
        if P in table and table[P][1]!=0:
            A,C=table[P]
            k=(u-A)*pow(C,-1,r)%r
            assert times(k,G,a,p)==Q
            source_hits+=1
    assert source_hits==row['source_hits']
    if row['first_collision_log'] is None:
        u=screen.H(f'walk/start/{p}/{d}/{B}',r)
        P=times(u,G,a,p)
        for steps in range(1,r+1):
            if P in table and table[P][1]!=0:
                A,C=table[P];k=(u-A)*pow(C,-1,r)%r
                assert k==row['candidate_log'] and steps==row['cold_steps']
                break
            P=plus(P,G,a,p);u=(u+1)%r
        else:raise AssertionError('cold walk did not hit')
    else:
        assert row['cold_steps']==0
    return dict(p=p,r=r,d=d,B=B,source=source,point_support=len(table),useful_support=row['useful_support'],informative_collisions=informative,zero_C_pairs=zero_C,infinity_pairs=infinity,source_hits=source_hits,candidate_log_verified=row['candidate_log'])


def main():
    for label in ('dev','holdout'):
        data=(HERE/f'candidate-{label}.json').read_bytes()
        freeze=json.loads((HERE/f'candidate-{label}-freeze.json').read_text())
        assert hashlib.sha256(data).hexdigest()==freeze['output_sha256']
    rows=[]
    for label in ('dev','holdout'):
        rows.extend((label,row) for row in json.loads((HERE/f'candidate-{label}.json').read_text()))
    audit=[replay(row,label) for label,row in rows]
    rho=[]
    for p in sorted({row['p'] for _,row in rows}):
        row=next(row for _,row in rows if row['p']==p)
        rho.append(cold_rho(tuple(row['generator']),tuple(row['target']),row['a'],row['r'],p))
    byp={x['p']:x['log'] for x in rho}
    assert all(row['candidate_log']==byp[row['p']] for _,row in rows)
    (HERE/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    (HERE/'rho.json').write_text(json.dumps(rho,indent=2)+'\n')
    print(json.dumps(dict(arms=len(audit),rho=rho)))


if __name__=='__main__':main()
