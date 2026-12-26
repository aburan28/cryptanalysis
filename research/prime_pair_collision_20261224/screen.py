#!/usr/bin/env python3
"""Counted full-point 4+2 collision screen and cold target controls."""
import argparse, hashlib, itertools, json, math, random, sys
from collections import defaultdict

DEV=((5003,3,343,5011),(10009,5,478,10093))
FINAL=((20011,7,387,19979),(40009,9,740,40111))
LABEL='pair-collision-v1|20261224|'

def seed(label):
    return int(hashlib.sha256((LABEL+label).encode()).hexdigest(),16)

def neg(P,p):
    return None if P is None else (P[0],(-P[1])%p)

class Ops:
    def __init__(self,p):
        self.p=p;self.c=defaultdict(int)
    def A(self,x,y):self.c['A']+=1;return (x+y)%self.p
    def D(self,x,y):self.c['A']+=1;return (x-y)%self.p
    def M(self,x,y):self.c['M']+=1;return x*y%self.p
    def S(self,x):self.c['S']+=1;return x*x%self.p
    def P(self,x,e):
        z=1
        while e:
            if e&1:z=self.M(z,x)
            e>>=1
            if e:x=self.S(x)
        return z
    def I(self,x):
        assert x%self.p;self.c['I']+=1
        return self.P(x,self.p-2)
    def sqrt(self,x):
        self.c['root_calls']+=1
        if x==0:return 0
        if self.P(x,(self.p-1)//2)!=1:return None
        if self.p%4==3:
            y=self.P(x,(self.p+1)//4)
        else:
            q=self.p-1;s=0
            while q%2==0:q//=2;s+=1
            z=2
            while self.P(z,(self.p-1)//2)!=self.p-1:z+=1
            c=self.P(z,q);t=self.P(x,q);y=self.P(x,(q+1)//2);m=s
            while t!=1:
                i=1;v=self.S(t)
                while v!=1:v=self.S(v);i+=1
                assert i<m
                b=self.P(c,1<<(m-i-1))
                y=self.M(y,b);c=self.S(b);t=self.M(t,c);m=i
                self.c['root_iterations']+=1
        assert self.S(y)==x
        return y
    def add(self,P,Q,a):
        self.c['point_add_calls']+=1
        if P is None:return Q
        if Q is None:return P
        x,y=P;u,v=Q;self.c['comparisons']+=1
        if x==u:
            self.c['comparisons']+=1
            if self.A(y,v)==0:return None
            lam=self.M(self.A(self.M(3,self.S(x)),a),self.I(self.A(y,y)))
        else:
            lam=self.M(self.D(v,y),self.I(self.D(u,x)))
        z=self.D(self.D(self.S(lam),x),u)
        return z,self.D(self.M(lam,self.D(x,z)),y)
    def scalar(self,P,k,a):
        R=None
        while k:
            if k&1:R=self.add(R,P,a)
            P=self.add(P,P,a);k>>=1
        return R
    def fp(self):return sum(self.c[k] for k in ('A','M','S'))
    def snap(self):return dict(self.c)

def rhs(op,x,a,b):return op.A(op.A(op.M(op.S(x),x),op.M(a,x)),b)

def group_order(p,a,b):
    counts=[0]*p
    for y in range(p):counts[y*y%p]+=1
    return 1+sum(counts[(x*x*x+a*x+b)%p] for x in range(p))

def base_size(r):
    n=6
    while n**7<3**7*r:n+=1
    return n

def base_build(p,a,b,r):
    op=Ops(p);base=[];rejected=0
    for x in range(p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:rejected+=1;continue
        y=min(y,p-y)
        if seed(f'base|{p}|{x}')&1:y=(-y)%p
        base.append((x,y))
        if len(base)==base_size(r):break
    assert len(base)==base_size(r)
    return base,{'fp_ops':op.fp(),'counts':op.snap(),'rejected':rejected,
                 'bytes_base':sys.getsizeof(base)+sum(sys.getsizeof(P) for P in base)}

def tables(p,a,base,include_three=True):
    op4=Ops(p);pairs={};pair_list=[]
    for i,j in itertools.combinations(range(len(base)),2):
        S=op4.add(base[i],base[j],a);pairs[i,j]=S;pair_list.append((i,j,S))
    four=defaultdict(list)
    for I in itertools.combinations(range(len(base)),4):
        S=op4.add(pairs[I[0],I[1]],pairs[I[2],I[3]],a)
        four[S].append(I)
    four_entries=sum(map(len,four.values()))
    op3=Ops(p);three=defaultdict(list)
    if include_three:
        for I in itertools.combinations(range(len(base)),3):
            S=op3.add(op3.add(base[I[0]],base[I[1]],a),base[I[2]],a)
            three[S].append(I)
    three_items=sorted((I,S) for S,items in three.items() for I in items)
    three_entries=len(three_items)
    def size(d):
        return sys.getsizeof(d)+sum(sys.getsizeof(k)+sys.getsizeof(v)+sum(sys.getsizeof(I) for I in v) for k,v in d.items())
    return pair_list,four,three,three_items,{'four_fp_ops':op4.fp(),'four_counts':op4.snap(),
        'four_entries':four_entries,'four_buckets':len(four),'four_duplicate_entries':four_entries-len(four),
        'four_bytes':size(four)+sys.getsizeof(pair_list)+sum(sys.getsizeof(x) for x in pair_list),
        'pair_build_bytes':sys.getsizeof(pairs)+sum(sys.getsizeof(k)+sys.getsizeof(v) for k,v in pairs.items()),
        'three_fp_ops':op3.fp(),'three_counts':op3.snap(),'three_entries':three_entries,
        'three_buckets':len(three),'three_duplicate_entries':three_entries-len(three),
        'three_bytes':size(three)+sys.getsizeof(three_items)+sum(sys.getsizeof(x) for x in three_items)}

def query4(p,a,Q,pairs,four):
    op=Ops(p);witness=None;overlaps=0;matches=0
    for i,j,S in pairs:
        op.c['hash_lookups']+=1
        key=op.add(Q,neg(S,p),a)
        for I in four.get(key,()):
            matches+=1;op.c['comparisons']+=1
            if len(set(I))!=4 or i in I or j in I:overlaps+=1;continue
            J=tuple(sorted((i,j)+I))
            if len(set(J))!=6:overlaps+=1;continue
            op.c['comparisons']+=1
            if op.add(S,key,a)==Q and (witness is None or J<witness):witness=J
    return witness,op.fp(),op.snap(),overlaps,matches

def query3(p,a,Q,three,three_items):
    op=Ops(p);witness=None;overlaps=0;matches=0
    for I,S in three_items:
        op.c['hash_lookups']+=1
        for J in three.get(op.add(Q,neg(S,p),a),()):
            matches+=1;op.c['comparisons']+=1
            if len(set(I))!=3 or len(set(J))!=3 or set(I)&set(J):overlaps+=1;continue
            K=tuple(sorted(I+J));op.c['comparisons']+=1
            if (witness is None or K<witness):witness=K
    return witness,op.fp(),op.snap(),overlaps,matches

def support(p,a,base):
    op=Ops(p);out=defaultdict(list)
    for I in itertools.combinations(range(len(base)),6):
        R=None
        for j in I:R=op.add(R,base[j],a)
        out[R].append(I)
    return out,{'fp_ops':op.fp(),'counts':op.snap(),'entries':sum(map(len,out.values())),
                'buckets':len(out)}

def targets(p,a,b,base,n):
    op=Ops(p);rng=random.Random(seed(f'target:{p}'));forbidden=set(base)|{neg(P,p) for P in base}
    out=[];rejected=0
    while len(out)<n:
        x=rng.randrange(p);y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:rejected+=1;continue
        y=min(y,p-y)
        if rng.getrandbits(1):y=(-y)%p
        Q=x,y
        if Q in forbidden or Q in out:rejected+=1;continue
        out.append(Q)
    return out,{'fp_ops':op.fp(),'counts':op.snap(),'rejected':rejected}

def generator(op,a,b):
    for x in range(op.p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is not None and y!=0:return x,min(y,op.p-y)
    raise AssertionError('no generator')

def rho_plain(op,fr,G,Q,a,r,child):
    rng=random.Random(seed(child))
    def step(state):
        P,u,v=state;bucket=0 if P is None else P[0]%3
        if bucket==0:return op.add(P,G,a),fr.A(u,1),v
        if bucket==1:return op.add(P,Q,a),u,fr.A(v,1)
        return op.add(P,P,a),fr.M(2,u),fr.M(2,v)
    for attempt in range(32):
        u,v=rng.randrange(r),rng.randrange(r)
        start=op.add(op.scalar(G,u,a),op.scalar(Q,v,a),a),u,v
        slow,fast=step(start),step(step(start))
        for _ in range(4*r):
            if slow[0]==fast[0]:
                den=fr.D(fast[2],slow[2])
                if den:
                    k=fr.M(fr.D(slow[1],fast[1]),fr.I(den))
                    if op.scalar(G,k,a)==Q:return k,attempt+1
                break
            slow,fast=step(slow),step(step(fast))
    raise RuntimeError('plain rho restart cap')

def rho_neg(op,fr,G,Q,a,r,child):
    rng=random.Random(seed(child));jumps=[]
    for _ in range(16):
        u,v=rng.randrange(r),rng.randrange(r)
        jumps.append((op.add(op.scalar(G,u,a),op.scalar(Q,v,a),a),u,v))
    def canon(state):
        P,u,v=state
        if P is not None and P[1]>op.p-P[1]:
            return neg(P,op.p),fr.D(0,u),fr.D(0,v)
        return state
    def step(state):
        P,u,v=state;bucket=0 if P is None else (P[0]+3*P[1])%16
        J,ju,jv=jumps[bucket]
        return canon((op.add(P,J,a),fr.A(u,ju),fr.A(v,jv)))
    for attempt in range(32):
        u,v=rng.randrange(r),rng.randrange(r)
        start=canon((op.add(op.scalar(G,u,a),op.scalar(Q,v,a),a),u,v))
        slow,fast=step(start),step(step(start))
        for _ in range(4*r):
            if slow[0]==fast[0]:
                den=fr.D(fast[2],slow[2])
                if den:
                    k=fr.M(fr.D(slow[1],fast[1]),fr.I(den))
                    if op.scalar(G,k,a)==Q:return k,attempt+1
                break
            slow,fast=step(slow),step(step(fast))
    raise RuntimeError('neg rho restart cap')

def cold_rho(method,p,a,b,Q,r,child):
    op,fr=Ops(p),Ops(r);G=generator(op,a,b);root_cost=op.fp()
    assert op.scalar(G,r,a) is None
    for outer in range(32):
        try:
            k,attempts=method(op,fr,G,Q,a,r,f'{child}:outer:{outer}')
            break
        except RuntimeError:
            continue
    else:
        raise RuntimeError('cold rho outer restart cap')
    assert op.scalar(G,k,a)==Q
    return {'log':k,'fp_ops':op.fp(),'fr_ops':fr.fp(),'root_fp_ops':root_cost,
            'counts':op.snap(),'fr_counts':fr.snap(),'attempts':attempts,'outer_attempts':outer+1}

def final_prep(p,a,b,r,out):
    assert (4*a*a*a+27*b*b)%p and r!=p and group_order(p,a,b)==r
    base,bc=base_build(p,a,b,r)
    pairs,four,three,three_items,tc=tables(p,a,base)
    exact,sc=support(p,a,base)
    qs,qc=targets(p,a,b,base,32)
    frozen=[]
    for i,Q in enumerate(qs):
        w,c,counts,overlaps,matches=query4(p,a,Q,pairs,four)
        w3,c3,counts3,overlaps3,matches3=query3(p,a,Q,three,three_items)
        assert (w is not None)==(Q in exact) and (w3 is not None)==(Q in exact)
        row={'p':p,'index':i,'Q':Q,'truth':Q in exact,'witness4':w,'witness3':w3,
             'query4_fp_ops':c,'query4_counts':counts,'query4_overlaps':overlaps,
             'query4_matches':matches,'query3_fp_ops':c3,'query3_counts':counts3,
             'query3_overlaps':overlaps3,'query3_matches':matches3}
        frozen.append(row);out.write(json.dumps(row,sort_keys=True)+'\n')
    return {'p':p,'a':a,'b':b,'r':r,'B':len(base),'base':base,'base_cost':bc,
            'tables':tc,'support':sc,'eligible':r-1-2*len(base),
            'support_size':len(set(exact)-set(base)-{neg(P,p) for P in base}-{None}),
            'target_cost':qc,'frozen_sha256':hashlib.sha256(
                 json.dumps(frozen,sort_keys=True).encode()).hexdigest()}

def final_solve(p,a,b,r,freeze,out):
    for row in freeze:
        Q=tuple(row['Q']);i=row['index']
        base,bc=base_build(p,a,b,r)
        pairs,four,three,three_items,tc=tables(p,a,base,include_three=False)
        w,c,counts,overlaps,matches=query4(p,a,Q,pairs,four)
        assert (list(w) if w else None)==row['witness4']
        assert c==row['query4_fp_ops'] and counts==row['query4_counts']
        plain=cold_rho(rho_plain,p,a,b,Q,r,f'plain:{p}:{i}')
        negative=cold_rho(rho_neg,p,a,b,Q,r,f'neg:{p}:{i}')
        assert plain['log']==negative['log']
        candidate_fp=bc['fp_ops']+tc['four_fp_ops']+c+plain['fp_ops']
        out.write(json.dumps({**row,'base_fp_ops':bc['fp_ops'],
            'four_table_fp_ops':tc['four_fp_ops'],'four_table_bytes':tc['four_bytes'],
            'candidate_cold_fp_ops':candidate_fp,'plain_rho':plain,'neg_rho':negative},
            sort_keys=True)+'\n')

def development(p,a,b,r,out):
    assert (4*a*a*a+27*b*b)%p and r!=p and group_order(p,a,b)==r
    base,bc=base_build(p,a,b,r)
    pairs,four,three,three_items,tc=tables(p,a,base)
    exact,sc=support(p,a,base)
    forbidden=set(base)|{neg(P,p) for P in base}
    useful=set(exact)-forbidden-{None}
    eligible=r-1-len(forbidden)
    qs,qc=targets(p,a,b,base,256)
    costs=[];cost3=[];hits=0
    for i,Q in enumerate(qs):
        w,c,counts,overlaps,matches=query4(p,a,Q,pairs,four)
        w3,c3,counts3,overlaps3,matches3=query3(p,a,Q,three,three_items)
        truth=Q in useful
        assert (w is not None)==truth and (w3 is not None)==truth
        if w is not None:
            hits+=1;assert w in exact[Q] and w3 in exact[Q]
        costs.append(c);cost3.append(c3)
        out.write(json.dumps({'p':p,'index':i,'Q':Q,'truth':truth,'witness4':w,'witness3':w3,
          'query4_fp_ops':c,'query4_counts':counts,'query4_overlaps':overlaps,'query4_matches':matches,
          'query3_fp_ops':c3,'query3_counts':counts3,'query3_overlaps':overlaps3,'query3_matches':matches3},sort_keys=True)+'\n')
    pr=len(useful)/eligible;mean=sum(costs)/len(costs);mean3=sum(cost3)/len(cost3)
    return {'p':p,'a':a,'b':b,'r':r,'B':len(base),'base':base,'base_cost':bc,'tables':tc,
      'support':sc,'eligible':eligible,'support_size':len(useful),'p_rel':pr,
      'target_cost':qc,'sample_hits':hits,'sample_n':len(qs),
      'mean_query4_fp_ops':mean,'mean_query3_fp_ops':mean3,
      'optimistic_4_cold_fp_ops':bc['fp_ops']+tc['four_fp_ops']+len(base)*mean/pr if pr else None,
      'optimistic_3_cold_fp_ops':bc['fp_ops']+tc['three_fp_ops']+len(base)*mean3/pr if pr else None}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage',choices=('development','final-prep','final-solve'),default='development');ap.add_argument('--rows',required=True);ap.add_argument('--summary',required=True);ap.add_argument('--freeze')
    args=ap.parse_args();summaries=[]
    with open(args.rows,'w') as out:
        if args.stage=='development':
            for p,a,b,r in DEV:summaries.append(development(p,a,b,r,out))
        elif args.stage=='final-prep':
            for p,a,b,r in FINAL:summaries.append(final_prep(p,a,b,r,out))
        else:
            assert args.freeze
            frozen=[json.loads(s) for s in open(args.freeze)]
            for p,a,b,r in FINAL:
                q=[row for row in frozen if row['p']==p]
                assert len(q)==32 and [x['index'] for x in q]==list(range(32))
                final_solve(p,a,b,r,q,out)
                summaries.append({'p':p,'a':a,'b':b,'r':r,'targets':len(q)})
    with open(args.summary,'w') as out:
        json.dump({'stage':args.stage,'curves':summaries},out,indent=2,sort_keys=True);out.write('\n')

if __name__=='__main__':main()
