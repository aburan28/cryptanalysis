#!/usr/bin/env python3
"""Independent rational-height, target-law, and affine-group replay."""
import argparse
import hashlib
import itertools
import json
import math
import random
from collections import defaultdict

DEV=((4421,-13,4,4297),(8713,-12,25,8779),(10009,14,1,10093))
FINAL=((20011,42,55,19979),(40009,51,71,40111))


def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    m=((3*x*x+a)*pow(2*y,-1,p) if x==u else (v-y)*pow(u-x,-1,p))%p
    z=(m*m-x-u)%p
    return z,(m*(x-z)-y)%p


def mul(P,k,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R


def root4(p):
    d=0
    while (d+1)**4<=p:d+=1
    return d


def base_support(p,a,b,r):
    D=root4(p);U=2*D*D;W=4*D**3
    found=[]
    for v in range(1,D+1):
        inv=pow(v,-1,p)
        for u in range(-U,U+1):
            if math.gcd(u,v)!=1:continue
            z=u**3+a*u*v**4+b*v**6
            if z<0:continue
            w=math.isqrt(z)
            if w*w!=z or w>W:continue
            P=(u*inv*inv%p,w*inv**3%p)
            found.append((0 if v>1 else 1,v,abs(u),u,w,P))
    found.sort(key=lambda t:t[:5])
    base=[];used=set()
    n=math.ceil(2.1*r**(1/6))
    for _,v,_,u,w,P in found:
        if P in used or (P[0],(-P[1])%p) in used:continue
        used.add(P)
        if len(base)<n:base.append(P)
    support=defaultdict(list)
    for I in itertools.combinations(range(len(base)),6):
        R=None
        for j in I:R=add(R,base[j],p,a)
        support[R].append(I)
    return base,support,D,U,W


def lift(p,a,b,Q,D,U,W):
    x,y=Q
    for v in range(1,D+1):
        u=(x*v*v)%p;w=(y*v**3)%p
        if u>p//2:u-=p
        if w>p//2:w-=p
        if abs(u)>U or abs(w)>W or math.gcd(u,v)!=1:continue
        if w*w==u**3+a*u*v**4+b*v**6:return (u,v,w)
    return None


def seed(label):
    return int.from_bytes(hashlib.sha256(
        f'prime-rational-height-lift-v1|20261224|{label}'.encode()).digest(),'big')


def targets(p,a,b,base):
    roots=defaultdict(list)
    for y in range(p):roots[y*y%p].append(y)
    forbidden=set(base)|{(x,(-y)%p) for x,y in base}
    rng=random.Random(seed(f'target:{p}'))
    out=[]
    while len(out)<32:
        x=rng.randrange(p)
        ys=roots[(x*x*x+a*x+b)%p]
        if not ys:continue
        y=min(ys)
        if rng.getrandbits(1):y=(-y)%p
        Q=x,y
        if Q not in forbidden and Q not in out:out.append(Q)
    return out


def verify(args):
    dev=[json.loads(s) for s in open(args.dev_rows)]
    fin=[json.loads(s) for s in open(args.final_rows)]
    frozen=[json.loads(s) for s in open(args.freeze)]
    result={'development_rows':0,'final_rows':0,'verified_logs':0,'verified_witnesses':0}
    for p,a,b,r in DEV:
        base,support,D,U,W=base_support(p,a,b,r)
        rows=[v for v in dev if v['p']==p]
        assert len(rows)==r-1-2*len(base)
        assert len({tuple(v['Q']) for v in rows})==len(rows)
        for row in rows:
            Q=tuple(row['Q'])
            assert (Q[1]**2-Q[0]**3-a*Q[0]-b)%p==0
            assert (tuple(row['lift']) if row['lift'] else None)==lift(p,a,b,Q,D,U,W)
            assert row['flag']==(row['lift'] is not None)
            assert row['truth']==(Q in support)
            result['development_rows']+=1
    for p,a,b,r in FINAL:
        base,support,D,U,W=base_support(p,a,b,r)
        rows=[v for v in fin if v['p']==p]
        freeze=next(v['frozen'] for v in frozen if v['p']==p)
        expected=targets(p,a,b,base)
        assert len(rows)==len(freeze)==len(expected)==32
        G=None
        for x in range(p):
            ys=[y for y in range(p) if y*y%p==(x*x*x+a*x+b)%p]
            if ys:G=x,min(ys);break
        assert G is not None
        for i,row in enumerate(rows):
            Q=tuple(row['Q'])
            assert row['index']==i and Q==expected[i]==tuple(freeze[i]['Q'])
            assert (tuple(row['lift']) if row['lift'] else None)==lift(p,a,b,Q,D,U,W)
            assert row['flag']==(row['lift'] is not None)
            assert row['truth']==(Q in support)
            assert row['base_size']==len(base)
            witness=row['witness']
            assert bool(witness)==(row['truth'] and row['flag'])
            if witness:
                assert len(witness)==len(set(witness))==6
                R=None
                for j in witness:R=add(R,base[j],p,a)
                assert R==Q
                result['verified_witnesses']+=1
            for arm in ('plain_rho','neg_rho'):
                assert mul(G,row[arm]['log'],p,a)==Q
                result['verified_logs']+=1
            assert row['plain_rho']['log']==row['neg_rho']['log']
            result['final_rows']+=1
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--dev-rows',required=True)
    parser.add_argument('--final-rows',required=True)
    parser.add_argument('--freeze',required=True)
    print(json.dumps(verify(parser.parse_args()),sort_keys=True))
