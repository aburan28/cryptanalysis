#!/usr/bin/env python3
"""Independent affine-group replay of pair-collision evidence."""
import argparse, hashlib, itertools, json, math, random
from collections import defaultdict
PANEL=((5003,3,343,5011),(10009,5,478,10093),(20011,7,387,19979),(40009,9,740,40111))
LABEL='pair-collision-v1|20261224|'

def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    slope=((3*x*x+a)*pow(2*y,-1,p) if x==u else (v-y)*pow(u-x,-1,p))%p
    z=(slope*slope-x-u)%p
    return z,(slope*(x-z)-y)%p

def mul(P,k,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R

def neg(P,p):return None if P is None else (P[0],-P[1]%p)

def seed(label):return int(hashlib.sha256((LABEL+label).encode()).hexdigest(),16)

def roots(p):
    d={}
    for y in range(p):d.setdefault(y*y%p,[]).append(y)
    return d

def base_and_support(p,a,b,r,root):
    B=6
    while B**7<3**7*r:B+=1
    base=[]
    for x in range(p):
        ys=root.get((x*x*x+a*x+b)%p,())
        if not ys:continue
        y=min(ys)
        if y==0:continue
        if seed(f'base|{p}|{x}')&1:y=-y%p
        base.append((x,y))
        if len(base)==B:break
    assert len(base)==B
    support=defaultdict(list)
    for I in itertools.combinations(range(B),6):
        Q=None
        for i in I:Q=add(Q,base[i],p,a)
        support[Q].append(I)
    pairs={(i,j):add(base[i],base[j],p,a) for i,j in itertools.combinations(range(B),2)}
    four=defaultdict(list)
    for I in itertools.combinations(range(B),4):
        four[add(pairs[I[:2]],pairs[I[2:]],p,a)].append(I)
    return base,support,pairs,four

def targets(p,a,b,base,root,n):
    rng=random.Random(seed(f'target:{p}'))
    forbidden=set(base)|{neg(P,p) for P in base};out=[]
    while len(out)<n:
        x=rng.randrange(p);ys=root.get((x*x*x+a*x+b)%p,())
        if not ys or min(ys)==0:continue
        y=min(ys)
        if rng.getrandbits(1):y=-y%p
        Q=x,y
        if Q in forbidden or Q in out:continue
        out.append(Q)
    return out

def audit_row(row,p,a,base,support,pairs,four,Q):
    assert tuple(row['Q'])==Q
    good=support.get(Q,())
    expect=list(min(good)) if good else None
    assert row['witness4']==expect and row['witness3']==expect
    assert row['truth']==bool(good)
    for key in ('query4','query3'):
        assert row[f'{key}_fp_ops']==sum(row[f'{key}_counts'].get(k,0) for k in ('A','M','S'))
        if expect:
            R=None
            for i in expect:R=add(R,base[i],p,a)
            assert R==Q and len(set(expect))==6
    match=overlap=0
    for I,S in pairs.items():
        needed=add(Q,neg(S,p),p,a)
        for J in four.get(needed,()):
            match+=1
            if set(I)&set(J):overlap+=1
    assert row['query4_matches']==match and row['query4_overlaps']==overlap

def main(args):
    dev=json.load(open(args.dev_summary))['curves'];prep=json.load(open(args.prep_summary))['curves']
    rows=[json.loads(s) for s in open(args.dev_rows)]
    freeze=[json.loads(s) for s in open(args.freeze)]
    final=[json.loads(s) for s in open(args.final_rows)]
    assert len(rows)==512 and len(freeze)==len(final)==64
    verified=0;witnesses=0
    for p,a,b,r in PANEL:
        root=roots(p)
        assert 1+sum(len(root.get((x*x*x+a*x+b)%p,())) for x in range(p))==r
        base,support,pairs,four=base_and_support(p,a,b,r,root)
        eligible=r-1-2*len(base);useful=set(support)-set(base)-{neg(P,p) for P in base}-{None}
        rec=next(c for c in (dev if p in (5003,10009) else prep) if c['p']==p)
        assert [list(P) for P in base]==rec['base']
        assert rec['B']==len(base) and rec['support_size']==len(useful) and rec['eligible']==eligible
        if p in (5003,10009):assert rec['p_rel']==len(useful)/eligible
        n=256 if p in (5003,10009) else 32
        qs=targets(p,a,b,base,root,n)
        block=[x for x in (rows if n==256 else freeze) if x['p']==p]
        assert len(block)==n and [x['index'] for x in block]==list(range(n))
        for row,Q in zip(block,qs):audit_row(row,p,a,base,support,pairs,four,Q)
        if n==32:
            fblock=[x for x in final if x['p']==p]
            assert len(fblock)==32
            G=next((x,min(ys)) for x in range(p) if (ys:=root.get((x*x*x+a*x+b)%p,())) and min(ys)!=0)
            for f,record in zip(block,fblock):
                for k,v in f.items():assert record[k]==v
                Q=tuple(f['Q']);witnesses+=f['witness4'] is not None
                for arm in ('plain_rho','neg_rho'):
                    d=record[arm]['log'];assert 0<=d<r and mul(G,d,p,a)==Q
                    assert record[arm]['fp_ops']==sum(record[arm]['counts'].get(k,0) for k in ('A','M','S'))
                    verified+=1
                assert record['candidate_cold_fp_ops']==record['base_fp_ops']+record['four_table_fp_ops']+record['query4_fp_ops']+record['plain_rho']['fp_ops']
    print(json.dumps({'development_rows':len(rows),'frozen_rows':len(freeze),'final_rows':len(final),'verified_logs':verified,'verified_witnesses':witnesses},sort_keys=True))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('dev-rows','dev-summary','freeze','prep-summary','final-rows'):ap.add_argument('--'+name,required=True)
    main(ap.parse_args())
