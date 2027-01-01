#!/usr/bin/env python3
"""Frozen all-witness grid microbenchmark; no candidate scalar inputs."""
import hashlib
import itertools
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from arith import Curve, field_ops, rho

D = Path(__file__).resolve().parent
SEEDS = json.loads((D/'SEEDS.json').read_text())

def diff(a,b): return {k:a[k]-b[k] for k in a}
def neg(C,P): return None if P is None else (P[0],C.sub(0,P[1]))
def summ(C,ps):
    z=None
    for x in ps: z=C.point_add(z,x)
    return z

def signature(ids,H,L):
    rc=tuple(sum(k//L==i for k in ids) for i in range(H))
    cc=tuple(sum(k%L==j for k in ids) for j in range(L))
    return (rc,cc)

def native_rank(sigs,r):
    rows=[[*(s[0]),*(s[1][:-1]),1] for s in sigs]
    d=0
    for j in range(len(rows[0]) if rows else 0):
        i=next((i for i in range(d,len(rows)) if rows[i][j]%r),None)
        if i is None: continue
        rows[d],rows[i]=rows[i],rows[d]
        v=pow(rows[d][j],-1,r)
        rows[d]=[(x*v)%r for x in rows[d]]
        for k in range(d+1,len(rows)):
            if rows[k][j]:
                f=rows[k][j]
                rows[k]=[(x-f*y)%r for x,y in zip(rows[k],rows[d])]
        d+=1
        if d==len(rows):break
    return d

def degree_witness(rc,cc):
    H,L=len(rc),len(cc)
    def rec(i,left):
        if i==H:return () if not any(left) else None
        for js in itertools.combinations([j for j,z in enumerate(left) if z],rc[i]):
            nxt=list(left)
            for j in js:nxt[j]-=1
            t=rec(i+1,tuple(nxt))
            if t is not None:return tuple(i*L+j for j in js)+t
        return None
    return rec(0,cc)

def multisets(C,points):
    for ids in itertools.combinations_with_replacement(range(len(points)),6):
        yield (tuple(ids.count(i) for i in range(len(points))),summ(C,[points[i] for i in ids]))

def query(C,R,ar,bi,base,stats):
    out={}
    for rc,ap in ar:
        stats['probes']+=1
        residue=C.point_add(R,neg(C,ap))
        for cc,bp in bi.get(residue,()):
            stats['point_matches']+=1
            ids=degree_witness(rc,cc)
            if ids is None:
                stats['graph_rejects']+=1;continue
            sig=(rc,cc)
            if sig in out:
                stats['duplicate_signatures']+=1;continue
            assert len(ids)==len(set(ids))==6
            if summ(C,[base[k] for k in ids])==R:out[sig]=ids
            else:stats['full_point_rejects']+=1
    return out

def run(row):
    p,a,b,r,H,L=row;N=H*L;C=Curve(p,a,b)
    A=[];B=[];rejA=rejB=0
    for x in range(p//4):
        pt=C.point_at_x(x)
        if pt is None:rejA+=1
        else:A.append(pt)
        if len(A)==H:break
    for x in range(p//3,p//2):
        pt=C.point_at_x(x)
        if pt is None:rejB+=1
        else:B.append(pt)
        if len(B)==L:break
    G=A[0];assert C.point_mul(r,G) is None
    base=[C.point_add(A[i],B[j]) for i in range(H) for j in range(L)]
    assert None not in base and len(set(base))==N
    bset=set(base)
    Q=next(pt for x in range(p//2,p) if (pt:=C.point_at_x(x)) is not None and pt not in bset)
    selected=C.c.copy()
    ar=list(multisets(C,A));br=list(multisets(C,B));bi=defaultdict(list)
    for cc,pt in br:bi[pt].append((cc,pt))
    setup=C.c.copy()
    sources=[]
    for i in range(32):
        h=hashlib.sha256(f"{SEEDS['source_domain']}/{p}/{i}".encode()).digest()
        u=int.from_bytes(h,'big')%r
        sources.append((u,C.point_add(Q,C.point_mul(u,G))))
    source_done=C.c.copy()
    stats=dict(probes=0,point_matches=0,graph_rejects=0,duplicate_signatures=0,full_point_rejects=0)
    outputs=[query(C,R,ar,bi,base,stats) for u,R in sources]
    query_done=C.c.copy()
    # Exact population auditor; charged separately and never credited to candidate.
    pop=defaultdict(set)
    for ids in itertools.combinations(range(N),6):
        pop[summ(C,[base[k] for k in ids])].add(signature(ids,H,L))
    eligible={R:sigs for R,sigs in pop.items() if R is not None and R not in bset}
    ranks={R:native_rank(s,r) for R,s in eligible.items()}
    for (u,R),out in zip(sources,outputs):assert set(out)==pop.get(R,set())
    census_done=C.c.copy()
    rh=rho(C,G,Q,r)
    done=C.c.copy()
    pr=len(eligible)/(r-1-N)
    pk=sum(ranks.values())/(r-1-N)
    setup_cost=field_ops(setup)
    source_cost=field_ops(diff(source_done,setup))/32
    query_cost=field_ops(diff(query_done,source_done))/32
    return dict(p=p,a=a,b=b,r=r,H=H,L=L,N=N,G=G,Q=Q,rejected_A=rejA,rejected_B=rejB,
      six_subsets=math.comb(N,6),A_multisets=len(ar),B_multisets=len(br),B_distinct_points=len(bi),
      eligible_support=len(eligible),p_rel=pr,p_rank=pk,multiplicity_hist=sorted(Counter(map(len,eligible.values())).items()),
      rank_hist=sorted(Counter(ranks.values()).items()),rank_sum=sum(ranks.values()),
      samples=[dict(u=u,R=R,signatures=[dict(rows=s[0],cols=s[1],cells=out[s]) for s in sorted(out)]) for (u,R),out in zip(sources,outputs)],
      stats=stats,phase_fp=dict(selection=selected,setup=diff(setup,selected),source=diff(source_done,setup),
        query=diff(query_done,source_done),census=diff(census_done,query_done),rho=diff(done,census_done)),
      mean_source_fp=source_cost,mean_query_fp=query_cost,
      optimistic_projection=setup_cost+(H+L)*(source_cost+query_cost)/pk if pk else None,
      peak_candidate_records=N+len(ar)+len(br)+len(bi),peak_auditor_sources=len(pop),rho=rh)

if __name__=='__main__':print(json.dumps(dict(schema='prime-m6-grid-multirow/results-v1',rows=[run(z) for z in SEEDS['panel']]),indent=2))
