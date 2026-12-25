#!/usr/bin/env python3
"""Counted rank-four elliptic pair-residual matrix, development stage."""
import argparse,hashlib,itertools,json,random,sys
from collections import defaultdict
DEV=((5003,15,9,5011),(10009,16,237,10093))
FINAL=((20011,17,137,19979),(40009,18,501,40111))
PREFIX='displacement-pair-v1|20261225|'

def seed(label):return int(hashlib.sha256((PREFIX+label).encode()).hexdigest(),16)
def neg(P,p):return None if P is None else (P[0],-P[1]%p)

class Ops:
    def __init__(self,p):self.p=p;self.c=defaultdict(int)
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
        if self.p%4==3:y=self.P(x,(self.p+1)//4)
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
                d=self.P(c,1<<(m-i-1))
                y=self.M(y,d);c=self.S(d);t=self.M(t,c);m=i
                self.c['root_iterations']+=1
        assert self.S(y)==x
        return y
    def add(self,P,Q,a):
        self.c['point_add_calls']+=1
        if P is None:return Q
        if Q is None:return P
        u,v=P;x,y=Q;self.c['comparisons']+=1
        if u==x:
            self.c['comparisons']+=1
            if self.A(v,y)==0:return None
            lam=self.M(self.A(self.M(3,self.S(u)),a),self.I(self.A(v,v)))
        else:lam=self.M(self.D(y,v),self.I(self.D(x,u)))
        z=self.D(self.D(self.S(lam),u),x)
        return z,self.D(self.M(lam,self.D(u,z)),v)
    def scalar(self,P,k,a):
        R=None
        while k:
            if k&1:R=self.add(R,P,a)
            P=self.add(P,P,a);k>>=1
        return R
    def fp(self):return sum(self.c[k] for k in ('A','M','S'))
    def snap(self):return dict(self.c)

def rhs(op,x,a,b):return op.A(op.A(op.M(op.S(x),x),op.M(a,x)),b)

def order(p,a,b):
    sq=[0]*p
    for y in range(p):sq[y*y%p]+=1
    return 1+sum(sq[(x*x*x+a*x+b)%p] for x in range(p))

def base_size(r):
    B=6
    while B**7<3**7*r:B+=1
    return B

def base_build(p,a,b,r):
    op=Ops(p);base=[];rejected=0
    for x in range(p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:rejected+=1;continue
        y=min(y,p-y)
        if seed(f'base|{p}|{x}')&1:y=-y%p
        base.append((x,y))
        if len(base)==base_size(r):break
    assert len(base)==base_size(r)
    return base,{'fp_ops':op.fp(),'counts':op.snap(),'rejected_x':rejected}

def pair_build(p,a,base):
    op=Ops(p);pairs=[];by_point=defaultdict(list)
    for I in itertools.combinations(range(len(base)),2):
        S=op.add(base[I[0]],base[I[1]],a);idx=len(pairs)
        pairs.append((I,S));by_point[S].append(idx)
    bytes_=sys.getsizeof(pairs)+sum(sys.getsizeof(x) for x in pairs)+sys.getsizeof(by_point)
    bytes_+=sum(sys.getsizeof(k)+sys.getsizeof(v)+sum(sys.getsizeof(i) for i in v) for k,v in by_point.items())
    return pairs,by_point,{'fp_ops':op.fp(),'counts':op.snap(),'entries':len(pairs),
                           'buckets':len(by_point),'retained_bytes':bytes_}

def batch_inv(op,xs):
    if not xs:return []
    prefix=[1]
    for x in xs:prefix.append(op.M(prefix[-1],x))
    y=op.I(prefix[-1]);out=[0]*len(xs)
    for i in range(len(xs)-1,-1,-1):
        out[i]=op.M(y,prefix[i]);y=op.M(y,xs[i])
    return out

def displacement_F(op,A,C,a,b):
    u,v=A;x,y=C
    return op.A(op.A(op.A(op.M(op.S(u),x),op.M(u,op.A(op.S(x),a))),
                     op.D(0,op.M(op.M(2,v),y))),op.A(op.M(a,x),op.M(2,b)))

def residual_rank4(op,A,C,inv,a,b):
    u,v=A;x,y=C
    F=displacement_F(op,A,C,a,b)
    z=op.M(F,op.S(inv))
    slope=op.M(op.D(y,v),inv)
    return z,op.D(op.M(slope,op.D(u,z)),v)

def query_displacement(p,a,b,Q,base,pairs,by_point):
    op=Ops(p);M=len(pairs);shift=[op.add(Q,neg(S,p),a) for _,S in pairs]
    witness=None;generic=exception=overlap=matches=0;max_row=0
    for i,(I,S) in enumerate(pairs):
        A=neg(S,p);generic_j=[];dx=[];fallback=[]
        for j in range(i+1,M):
            C=shift[j]
            if A is None or C is None or A[0]==C[0]:fallback.append(j)
            else:generic_j.append(j);dx.append(op.D(C[0],A[0]))
        invs=batch_inv(op,dx);op.c['row_batch_inversions']+=bool(dx)
        max_row=max(max_row,len(dx))
        cells=[]
        for j,inv in zip(generic_j,invs):
            T=residual_rank4(op,A,shift[j],inv,a,b)
            generic+=1;cells.append((j,T))
        for j in fallback:
            exception+=1;cells.append((j,op.add(A,shift[j],a)))
        for j,T in cells:
            op.c['hash_lookups']+=1
            J=pairs[j][0]
            for k in by_point.get(T,()):
                matches+=1;K=pairs[k][0];op.c['comparisons']+=1
                indices=I+J+K
                if len(set(indices))!=6:overlap+=1;continue
                W=tuple(sorted(indices));V=None
                for h in W:V=op.add(V,base[h],a)
                op.c['verified_witnesses']+=1
                assert V==Q
                if witness is None or W<witness:witness=W
    return witness,op.fp(),op.snap(),{'generic':generic,'exception':exception,
       'matches':matches,'overlap':overlap,'max_row':max_row,
       'row_scratch_bytes':sys.getsizeof([0]*max_row)*4}

def four_build(p,a,pairs,base):
    op=Ops(p);lookup={I:S for I,S in pairs};four=defaultdict(list)
    for I in itertools.combinations(range(len(base)),4):
        four[op.add(lookup[I[:2]],lookup[I[2:]],a)].append(I)
    mem=sys.getsizeof(four)+sum(sys.getsizeof(k)+sys.getsizeof(v)+sum(sys.getsizeof(I) for I in v) for k,v in four.items())
    return four,{'fp_ops':op.fp(),'counts':op.snap(),'entries':sum(map(len,four.values())),
                 'buckets':len(four),'retained_bytes':mem}

def query_direct(p,a,Q,base,pairs,four):
    op=Ops(p);witness=None;matches=overlap=0
    for I,S in pairs:
        key=op.add(Q,neg(S,p),a);op.c['hash_lookups']+=1
        for J in four.get(key,()):
            matches+=1;W=tuple(sorted(I+J));op.c['comparisons']+=1
            if len(set(W))!=6:overlap+=1;continue
            V=None
            for h in W:V=op.add(V,base[h],a)
            op.c['verified_witnesses']+=1
            assert V==Q
            if witness is None or W<witness:witness=W
    return witness,op.fp(),op.snap(),{'matches':matches,'overlap':overlap}

def support(p,a,base):
    op=Ops(p);s=defaultdict(list)
    for I in itertools.combinations(range(len(base)),6):
        Q=None
        for i in I:Q=op.add(Q,base[i],a)
        s[Q].append(I)
    return s,{'fp_ops':op.fp(),'entries':sum(map(len,s.values())),'keys':len(s)}

def targets(p,a,b,base,n):
    op=Ops(p);rng=random.Random(seed(f'target:{p}'));forbidden=set(base)|{neg(P,p) for P in base}
    out=[];rejected=0
    while len(out)<n:
        x=rng.randrange(p);y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:rejected+=1;continue
        y=min(y,p-y)
        if rng.getrandbits(1):y=-y%p
        Q=(x,y)
        if Q in forbidden or Q in out:rejected+=1;continue
        out.append(Q)
    return out,{'fp_ops':op.fp(),'counts':op.snap(),'rejected':rejected}

def rank_mod(M,p):
    A=[row[:] for row in M];h=0
    for j in range(len(A[0])):
        pivot=next((i for i in range(h,len(A)) if A[i][j]%p),None)
        if pivot is None:continue
        A[h],A[pivot]=A[pivot],A[h]
        inv=pow(A[h][j],-1,p)
        for k in range(j,len(A[0])):A[h][k]=A[h][k]*inv%p
        for i in range(h+1,len(A)):
            c=A[i][j]
            if c:
                for k in range(j,len(A[0])):A[i][k]=(A[i][k]-c*A[h][k])%p
        h+=1
        if h==len(A):break
    return h

def diagnostic_rank(p,a,b,Q,pairs):
    op=Ops(p);m=min(12,len(pairs));rows=[neg(S,p) for _,S in pairs[:m]]
    cols=[op.add(Q,neg(S,p),a) for _,S in pairs[:m]]
    assert all(P is not None for P in rows+cols)
    F=[];checked=0
    for A in rows:
        line=[]
        for C in cols:
            f=displacement_F(op,A,C,a,b);line.append(f)
            if A[0]!=C[0]:
                K=op.add(A,C,a)
                assert K is not None and (A[0]-C[0])**2*K[0]%p==f
                checked+=1
        F.append(line)
    return {'rank':rank_mod(F,p),'rows':m,'cols':m,'generic_checked':checked,
            'diagnostic_fp_ops':op.fp()}

def development(p,a,b,r,out):
    assert (4*a*a*a+27*b*b)%p and r!=p and order(p,a,b)==r
    base,bc=base_build(p,a,b,r);pairs,by_point,pc=pair_build(p,a,base)
    four,fc=four_build(p,a,pairs,base);exact,sc=support(p,a,base)
    allowed=set(exact)-set(base)-{neg(P,p) for P in base}-{None}
    eligible=r-1-2*len(base);pr=len(allowed)/eligible
    qs,qc=targets(p,a,b,base,128);diag=diagnostic_rank(p,a,b,qs[0],pairs)
    csum=dsum=hits=exception=generic=0
    for i,Q in enumerate(qs):
        w,c,counts,meta=query_displacement(p,a,b,Q,base,pairs,by_point)
        wd,d,dcounts,dmeta=query_direct(p,a,Q,base,pairs,four)
        truth=Q in allowed
        assert (w is not None)==truth and (wd is not None)==truth
        if truth:assert w in exact[Q] and wd in exact[Q];hits+=1
        csum+=c;dsum+=d;exception+=meta['exception'];generic+=meta['generic']
        out.write(json.dumps({'p':p,'index':i,'Q':Q,'truth':truth,'witness':w,
           'direct_witness':wd,'candidate_fp_ops':c,'candidate_counts':counts,
           'candidate_meta':meta,'direct_fp_ops':d,'direct_counts':dcounts,
           'direct_meta':dmeta},sort_keys=True)+'\n')
    return {'p':p,'a':a,'b':b,'r':r,'B':len(base),'base':base,'base_cost':bc,
       'pair_cost':pc,'four_cost':fc,'support_cost':sc,'eligible':eligible,
       'support_size':len(allowed),'p_rel':pr,'sample_n':len(qs),'sample_hits':hits,
       'candidate_mean_fp_ops':csum/len(qs),'direct_mean_fp_ops':dsum/len(qs),
       'candidate_floor_fp_ops':bc['fp_ops']+pc['fp_ops']+len(base)*(csum/len(qs))/pr if pr else None,
       'direct_floor_fp_ops':bc['fp_ops']+pc['fp_ops']+fc['fp_ops']+len(base)*(dsum/len(qs))/pr if pr else None,
       'generic_cells':generic,'exception_cells':exception,'target_cost':qc,'rank_diagnostic':diag}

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
        except RuntimeError:continue
    else:raise RuntimeError('cold rho outer restart cap')
    assert op.scalar(G,k,a)==Q
    return {'log':k,'fp_ops':op.fp(),'fr_ops':fr.fp(),'root_fp_ops':root_cost,
            'counts':op.snap(),'fr_counts':fr.snap(),'attempts':attempts,'outer_attempts':outer+1}

def final_prep(p,a,b,r,out):
    assert (4*a*a*a+27*b*b)%p and r!=p and order(p,a,b)==r
    base,bc=base_build(p,a,b,r);pairs,by_point,pc=pair_build(p,a,base)
    four,fc=four_build(p,a,pairs,base);exact,sc=support(p,a,base)
    allowed=set(exact)-set(base)-{neg(P,p) for P in base}-{None}
    qs,qc=targets(p,a,b,base,32);diag=diagnostic_rank(p,a,b,qs[0],pairs)
    frozen=[]
    for i,Q in enumerate(qs):
        w,c,counts,meta=query_displacement(p,a,b,Q,base,pairs,by_point)
        wd,d,dcounts,dmeta=query_direct(p,a,Q,base,pairs,four)
        assert (w is not None)==(Q in allowed) and (wd is not None)==(Q in allowed)
        row={'p':p,'index':i,'Q':Q,'truth':Q in allowed,'witness':w,
           'direct_witness':wd,'candidate_fp_ops':c,'candidate_counts':counts,
           'candidate_meta':meta,'direct_fp_ops':d,'direct_counts':dcounts,
           'direct_meta':dmeta}
        frozen.append(row);out.write(json.dumps(row,sort_keys=True)+'\n')
    return {'p':p,'a':a,'b':b,'r':r,'B':len(base),'base':base,'base_cost':bc,
      'pair_cost':pc,'four_cost':fc,'support_cost':sc,'eligible':r-1-2*len(base),
      'support_size':len(allowed),'target_cost':qc,'rank_diagnostic':diag,
      'frozen_sha256':hashlib.sha256(json.dumps(frozen,sort_keys=True).encode()).hexdigest()}

def final_solve(p,a,b,r,frozen,out):
    for row in frozen:
        Q=tuple(row['Q']);i=row['index']
        base,bc=base_build(p,a,b,r);pairs,by_point,pc=pair_build(p,a,base)
        w,c,counts,meta=query_displacement(p,a,b,Q,base,pairs,by_point)
        assert (list(w) if w else None)==row['witness']
        assert c==row['candidate_fp_ops'] and counts==row['candidate_counts']
        plain=cold_rho(rho_plain,p,a,b,Q,r,f'plain:{p}:{i}')
        negative=cold_rho(rho_neg,p,a,b,Q,r,f'neg:{p}:{i}')
        assert plain['log']==negative['log']
        out.write(json.dumps({**row,'base_fp_ops':bc['fp_ops'],'pair_fp_ops':pc['fp_ops'],
          'candidate_cold_fp_ops':bc['fp_ops']+pc['fp_ops']+c+plain['fp_ops'],
          'direct_cold_fp_ops':bc['fp_ops']+pc['fp_ops']+row['direct_fp_ops']+
                                  four_cost_cached(p,a,base,pairs)+plain['fp_ops'],
          'plain_rho':plain,'neg_rho':negative},sort_keys=True)+'\n')

def four_cost_cached(p,a,base,pairs):
    # The matched direct control builds its own complete four-sum table cold.
    return four_build(p,a,pairs,base)[1]['fp_ops']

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
                rows=[row for row in frozen if row['p']==p]
                assert len(rows)==32 and [x['index'] for x in rows]==list(range(32))
                final_solve(p,a,b,r,rows,out)
                summaries.append({'p':p,'a':a,'b':b,'r':r,'targets':len(rows)})
    with open(args.summary,'w') as out:
        json.dump({'stage':args.stage,'curves':summaries},out,indent=2,sort_keys=True);out.write('\n')
if __name__=='__main__':main()
