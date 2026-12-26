#!/usr/bin/env python3
"""Independent affine replay of second displacement and six-sum witnesses."""
import argparse,hashlib,itertools,json,random
from collections import defaultdict
PANEL=((5003,15,9,5011),(10009,16,237,10093),(20011,17,137,19979),(40009,18,501,40111))
PREFIX='displacement-pair-v1|20261225|'

def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    u,v=P;x,y=Q
    if u==x and (v+y)%p==0:return None
    m=((3*u*u+a)*pow(2*v,-1,p) if u==x else (y-v)*pow(x-u,-1,p))%p
    z=(m*m-u-x)%p
    return z,(m*(u-z)-v)%p

def mul(P,k,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R

def neg(P,p):return None if P is None else (P[0],-P[1]%p)
def seed(label):return int(hashlib.sha256((PREFIX+label).encode()).hexdigest(),16)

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
        if not ys or min(ys)==0:continue
        y=min(ys)
        if seed(f'base|{p}|{x}')&1:y=-y%p
        base.append((x,y))
        if len(base)==B:break
    assert len(base)==B
    pair=[(I,add(base[I[0]],base[I[1]],p,a)) for I in itertools.combinations(range(B),2)]
    support=defaultdict(list)
    for I in itertools.combinations(range(B),6):
        Q=None
        for j in I:Q=add(Q,base[j],p,a)
        support[Q].append(I)
    return base,pair,support

def targets(p,a,b,base,root,n):
    rng=random.Random(seed(f'target:{p}'))
    forbidden=set(base)|{neg(P,p) for P in base};out=[]
    while len(out)<n:
        x=rng.randrange(p);ys=root.get((x*x*x+a*x+b)%p,())
        if not ys or min(ys)==0:continue
        y=min(ys)
        if rng.getrandbits(1):y=-y%p
        Q=(x,y)
        if Q in forbidden or Q in out:continue
        out.append(Q)
    return out

def rank(M,p):
    A=[row[:] for row in M];h=0
    for j in range(len(A[0])):
        k=next((i for i in range(h,len(A)) if A[i][j]),None)
        if k is None:continue
        A[h],A[k]=A[k],A[h];v=pow(A[h][j],-1,p)
        for t in range(j,len(A[0])):A[h][t]=A[h][t]*v%p
        for i in range(h+1,len(A)):
            v=A[i][j]
            if v:
                for t in range(j,len(A[0])):A[i][t]=(A[i][t]-v*A[h][t])%p
        h+=1
        if h==len(A):break
    return h

def check_matrix(p,a,b,Q,pair):
    shift=[add(Q,neg(S,p),p,a) for _,S in pair]
    generic=exception=0
    for i,(_,S) in enumerate(pair):
        A=neg(S,p)
        for j in range(i+1,len(pair)):
            C=shift[j]
            if A is None or C is None or A[0]==C[0]:exception+=1;continue
            u,v=A;x,y=C;K=add(A,C,p,a)
            assert K is not None
            F=(u*u*x+u*(x*x+a)-2*v*y+a*x+2*b)%p
            assert ((u-x)**2*K[0]-F)%p==0
            generic+=1
    m=12;rows=[neg(S,p) for _,S in pair[:m]];cols=shift[:m]
    if any(P is None for P in rows+cols):return generic,exception,None
    F=[[(u*u*x+u*(x*x+a)-2*v*y+a*x+2*b)%p for x,y in cols]
       for u,v in rows]
    return generic,exception,rank(F,p)

def check_row(row,Q,p,a,b,base,pair,support):
    assert tuple(row['Q'])==Q
    expected=list(min(support[Q])) if support.get(Q) else None
    assert row['witness']==expected and row['direct_witness']==expected
    assert row['truth']==(expected is not None)
    for key in ('candidate','direct'):
        assert row[f'{key}_fp_ops']==sum(row[f'{key}_counts'].get(k,0) for k in ('A','M','S'))
    g,e,displacement_rank=check_matrix(p,a,b,Q,pair)
    if row['index']==0:assert displacement_rank==4
    assert row['candidate_meta']['generic']==g and row['candidate_meta']['exception']==e
    if expected:
        R=None
        for i in expected:R=add(R,base[i],p,a)
        assert R==Q and len(set(expected))==6

def verify(args):
    dev=json.load(open(args.dev_summary))['curves'];prep=json.load(open(args.prep_summary))['curves']
    dr=[json.loads(s) for s in open(args.dev_rows)]
    fr=[json.loads(s) for s in open(args.freeze)]
    solved=[json.loads(s) for s in open(args.final_rows)]
    assert len(dr)==256 and len(fr)==len(solved)==64
    logs=hits=checked=0
    for p,a,b,r in PANEL:
        root=roots(p)
        assert 1+sum(len(root.get((x*x*x+a*x+b)%p,())) for x in range(p))==r
        base,pair,support=base_and_support(p,a,b,r,root)
        rec=next(c for c in (dev if p<20000 else prep) if c['p']==p)
        allowed=set(support)-set(base)-{neg(P,p) for P in base}-{None}
        assert [list(P) for P in base]==rec['base']
        assert rec['support_size']==len(allowed) and rec['eligible']==r-1-2*len(base)
        assert rec['rank_diagnostic']['rank']==4
        n=128 if p<20000 else 32
        qs=targets(p,a,b,base,root,n)
        rows=[x for x in (dr if n==128 else fr) if x['p']==p]
        assert len(rows)==n and [x['index'] for x in rows]==list(range(n))
        for row,Q in zip(rows,qs):
            check_row(row,Q,p,a,b,base,pair,support)
            checked+=1;hits+=row['truth'] if n==32 else 0
        if n==32:
            final=[x for x in solved if x['p']==p]
            assert len(final)==32
            G=next((x,min(ys)) for x in range(p) if (ys:=root.get((x*x*x+a*x+b)%p,())) and min(ys)!=0)
            for old,row in zip(rows,final):
                for k,v in old.items():assert row[k]==v
                for arm in ('plain_rho','neg_rho'):
                    d=row[arm]['log'];assert 0<=d<r and mul(G,d,p,a)==tuple(old['Q'])
                    assert row[arm]['fp_ops']==sum(row[arm]['counts'].get(k,0) for k in ('A','M','S'))
                    logs+=1
                assert row['candidate_cold_fp_ops']==row['base_fp_ops']+row['pair_fp_ops']+row['candidate_fp_ops']+row['plain_rho']['fp_ops']
    print(json.dumps({'development_rows':len(dr),'frozen_rows':len(fr),'final_rows':len(solved),
          'matrix_rows_checked':checked,'verified_logs':logs,'final_witnesses':hits},sort_keys=True))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('dev-rows','dev-summary','freeze','prep-summary','final-rows'):ap.add_argument('--'+name,required=True)
    verify(ap.parse_args())
