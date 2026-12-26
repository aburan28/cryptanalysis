#!/usr/bin/env python3
"""Minimal d=8,9 RR sampler screen; no discrete-log solver."""
import hashlib, json, math, random, resource
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PANEL = [(4099,3368,1303,4073,20,38556,11),
         (65519,35217,65113,65831,24,134546,1),
         (131071,35095,108302,131009,28,376639,1),
         (524287,45093,323012,524497,30,593766,2)]
DRAWS = 1024
SEED_ROOT = b'prime-m6-rr-degree-20261222/v1'

class UnbiasedRandom(random.Random):
    def __init__(self,seed): super().__init__(seed); self.reject=0
    def _randbelow(self,n):
        k=n.bit_length(); r=self.getrandbits(k)
        while r>=n:
            self.reject+=1; r=self.getrandbits(k)
        return r

class Field:
    def __init__(self,p): self.p=p; self.m=self.s=self.a=self.i=self.leg=self.sqrt=0
    def add(self,x,y): self.a+=1; return (x+y)%self.p
    def sub(self,x,y): self.a+=1; return (x-y)%self.p
    def mul(self,x,y): self.m+=1; return x*y%self.p
    def sqr(self,x): self.s+=1; return x*x%self.p
    def pow(self,x,e):
        z=1
        while e:
            if e&1: z=self.mul(z,x)
            e//=2
            if e: x=self.sqr(x)
        return z
    def inv(self,x):
        assert x%self.p
        self.i+=1
        return self.pow(x,self.p-2)
    def record(self): return dict(m=self.m,s=self.s,a=self.a,i=self.i,leg=self.leg,sqrt=self.sqrt)

def point_at_x(p,a,b,x,F):
    x2=F.sqr(x); v=F.add(F.add(F.mul(x2,x),F.mul(a,x)),b)
    if not v: return (x,0)
    F.leg+=1
    if F.pow(v,(p-1)//2)!=1: return None
    F.sqrt+=1
    y=F.pow(v,(p+1)//4)
    assert F.sqr(y)==v
    return (x,y if y%2==0 else p-y)

def phi(P,F,d):
    x,y=P; x2=F.sqr(x); x3=F.mul(x2,x)
    row=[1,x,y,x2,F.mul(x,y),x3,F.mul(x2,y),F.sqr(x2)]
    if d==9: row.append(F.mul(x3,y))
    return tuple(row)

def kernel_vector(rows,F,rng):
    A=[list(row) for row in rows]
    width=len(A[0])
    piv=[]; row=0
    for col in range(width):
        loc=next((j for j in range(row,len(A)) if A[j][col]),None)
        if loc is None: continue
        A[row],A[loc]=A[loc],A[row]
        inverse=F.inv(A[row][col])
        for j in range(col,width): A[row][j]=F.mul(A[row][j],inverse)
        for h in range(len(A)):
            if h==row or A[h][col]==0: continue
            factor=A[h][col]
            for j in range(col,width): A[h][j]=F.sub(A[h][j],F.mul(factor,A[row][j]))
        piv.append(col); row+=1
        if row==len(A): break
    assert row==len(rows), 'RR evaluation constraints lost rank'
    free=[j for j in range(width) if j not in piv]
    redraw=0
    while True:
        c=[0]*width
        for j in free: c[j]=rng.randrange(F.p)
        if any(c): break
        redraw+=1
    for h,col in enumerate(piv):
        z=0
        for j in free: z=F.add(z,F.mul(A[h][j],c[j]))
        c[col]=F.sub(0,z)
    return c,redraw

def evaluate(c,row,F):
    z=0
    for a,b in zip(c,row): z=F.add(z,F.mul(a,b))
    return z

def point_add(P,Q,p,a,F):
    if P is None: return Q
    if Q is None: return P
    x,y=P; u,v=Q
    if x==u and (y+v)%p==0: return None
    if x==u:
        t=F.mul(F.add(F.mul(3,F.sqr(x)),a),F.inv(F.mul(2,y)))
    else:
        t=F.mul(F.sub(v,y),F.inv(F.sub(u,x)))
    X=F.sub(F.sub(F.sqr(t),x),u)
    return X,F.sub(F.mul(t,F.sub(x,X)),y)

def projective_count(p,dimension): return sum(p**j for j in range(dimension))

def valid_six(ids): return len(ids)==6 and len(set(ids))==6

def exceptional_controls():
    F5=Field(5); T=(0,0)
    assert point_add(None,T,5,1,F5)==T
    assert point_add(T,None,5,1,F5)==T
    assert point_add(T,T,5,1,F5) is None  # rational 2-torsion
    F7=Field(7)
    assert point_add((1,3),(1,4),7,1,F7) is None  # valid opposite-sign points
    assert not valid_six((1,1,1,1,1,1))
    return dict(f5=F5.record(),f7=F7.record())


def main():
  controls=exceptional_controls()
  for p,a,b,r,N,M,W in PANEL:
    setup=Field(p); found=[]; rejected=0
    for x in range(p//3):
        if len(found)==N+1: break
        P=point_at_x(p,a,b,x,setup)
        if P is None: rejected+=1
        else: found.append(P)
    assert len(found)==N+1
    base=found[1:]
    target_setup=Field(p); Q=None; target_rejected=0
    for x in range(p//2,p):
        Q=point_at_x(p,a,b,x,target_setup)
        if Q is not None: break
        target_rejected+=1
    R=(Q[0],(-Q[1])%p)
    assert R not in base and Q not in base and Q!=R
    assert len({P[0] for P in base})==N
    for d in (8,9):
      basis_cost=Field(p)
      rows=[phi(R,basis_cost,d)]+[phi(P,basis_cost,d) for P in base]
      for k in range(1,6):
        digest=hashlib.sha256(SEED_ROOT+b'/'+str(p).encode()+b'/'+str(d).encode()+b'/'+str(k).encode()).hexdigest()
        rng=UnbiasedRandom(int(digest,16)); ops=Field(p); verify=Field(p)
        hits=redraws=leading_drop=multiple_witness_draws=0; histogram=[0]*d
        for _ in range(DRAWS):
            subset=tuple(sorted(rng.sample(range(N),k)))
            c,rd=kernel_vector([rows[0]]+[rows[j+1] for j in subset],ops,rng)
            redraws+=rd
            if c[-1]==0: leading_drop+=1
            assert all(evaluate(c,rows[j+1],ops)==0 for j in subset)
            assert evaluate(c,rows[0],ops)==0
            roots=list(subset)
            for j in range(N):
                if j not in subset and evaluate(c,rows[j+1],ops)==0: roots.append(j)
            assert len(roots)<d
            histogram[len(roots)]+=1
            witnesses=0
            if len(roots)>=6:
                for ids in __import__('itertools').combinations(roots,6):
                    assert valid_six(ids)
                    S=None
                    for j in ids: S=point_add(S,base[j],p,a,verify)
                    if S==Q: witnesses+=1
            if witnesses: hits+=1
            if witnesses>1: multiple_witness_draws+=1
        T=projective_count(p,d-k-1)
        U=projective_count(p,d-7)
        inside_pairs=math.comb(6,k)*U
        outside_one_pairs=(math.comb(6,k-1)*(N-6) if d==9 else 0)
        numerator=M*(inside_pairs+outside_one_pairs)
        denominator=r*math.comb(N,k)*T
        prob_upper=numerator/denominator
        assert U*p**(6-k)<T
        out=dict(p=p,r=r,n=N,d=d,k=k,draws=DRAWS,seed_sha256=digest,
                 eligible_words=M,w_q=W,projective_conditioned=str(T),
                 projective_witness=str(U),yield_upper_num=numerator,
                 yield_upper_den=denominator,p_rel_upper=prob_upper,
                 is_exact=True,inside_witness_pairs=inside_pairs,
                 outside_one_pairs=outside_one_pairs,
                 fixed_q_upper=W*(inside_pairs+outside_one_pairs)/(math.comb(N,k)*T),
                 optimistic_n_trials_floor=N/prob_upper,
                 optimistic_over_sqrt_r_floor=N/prob_upper/math.sqrt(r),
                 trial_ops=ops.record(),mean_fp_msa=(ops.m+ops.s+ops.a)/DRAWS,
                 hits=hits,multiple_witness_draws=multiple_witness_draws,
                 root_hist=histogram,leading_drop=leading_drop,
                 zero_redraws=redraws,rng_rejections=rng.reject,
                 verification_ops=verify.record(),setup_ops=setup.record(),
                 base_rejections=rejected,target_ops=target_setup.record(),
                 target_rejections=target_rejected,basis_ops=basis_cost.record(),
                 exceptional_control_ops=controls,
                 peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        print(json.dumps(out,sort_keys=True))

if __name__=='__main__': main()
