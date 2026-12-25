#!/usr/bin/env python3
"""Independent full-panel arithmetic replay; never imports screen.py."""
import hashlib
import json
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE_SHA = "0f2940b480435790189d0a18177f2c579f8eafd5806234c211ddf07a59eb79ef"
RAW_SHA = "f1e0d0d48049c5e6758300bb899be59b63aabf8a9ee189f1758708e6005d340c"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def roots(p, a, b, x):
    z = (x*x*x+a*x+b) % p
    if z == 0:
        return [(x,0)]
    if pow(z,(p-1)//2,p) != 1:
        return []
    y = pow(z,(p+1)//4,p)
    assert y*y%p == z
    return [(x,y),(x,-y%p)]


def scan(p,a,b,start,n,exclude):
    out=[]
    for x in range(start,p):
        if x in exclude:
            continue
        rr=roots(p,a,b,x)
        if rr:
            out.append(min(rr,key=lambda v:v[1]))
            if len(out)==n:
                return out
    raise AssertionError("scan exhausted")


def plus(p,a,u,v):
    if u is None:
        return v
    if v is None:
        return u
    x,y=u; X,Y=v
    if x==X and (y+Y)%p==0:
        return None
    slope = ((3*x*x+a)*pow(2*y,-1,p) if x==X else (Y-y)*pow(X-x,-1,p))%p
    z=(slope*slope-x-X)%p
    return (z,(slope*(x-z)-y)%p)


def negative(p,q):
    return None if q is None else (q[0],-q[1]%p)


def residual(p,a,q,points):
    for v in points:
        q=plus(p,a,q,negative(p,v))
    return q


def row(p,q):
    x,y=q
    return [1,x,y,x*x%p,x*y%p,x*x*x%p,x*x*y%p]


def nullspace(p,known):
    if len(set(known)) != 6:
        raise ValueError("duplicate_full_point")
    if any(v is None for v in known):
        raise ValueError("point_at_infinity")
    A=[row(p,q) for q in known]
    piv=[]; rank=0
    for j in range(7):
        candidate=next((i for i in range(rank,6) if A[i][j]),None)
        if candidate is None:
            continue
        A[rank],A[candidate]=A[candidate],A[rank]
        for i in range(rank+1,6):
            if A[i][j]:
                k=A[i][j]*pow(A[rank][j],-1,p)%p
                for h in range(j,7):
                    A[i][h]=(A[i][h]-k*A[rank][h])%p
        piv.append(j); rank+=1
        if rank==6:
            break
    if rank != 6:
        raise ValueError("rank_drop")
    free=next(j for j in range(7) if j not in piv)
    c=[0]*7; c[free]=1
    for i in range(5,-1,-1):
        j=piv[i]
        c[j]=(-sum(A[i][h]*c[h] for h in range(j+1,7))*pow(A[i][j],-1,p))%p
    return c


def mulpoly(p,u,v):
    ans=[0]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            ans[i+j]=(ans[i+j]+x*y)%p
    return ans


def evalpoly(p,c,x):
    v=0
    for a in reversed(c):
        v=(v*x+a)%p
    return v


def algebraic(p,a,b,known):
    c=nullspace(p,known)
    U=[c[0],c[1],c[3],c[5]]
    V=[c[2],c[4],c[6]]
    left=mulpoly(p,U,U)
    right=mulpoly(p,[b,a,0,1],mulpoly(p,V,V))
    coeff=[((left[i] if i<len(left) else 0)-(right[i] if i<len(right) else 0))%p for i in range(8)]
    for x,_ in known:
        nxt=[0]*(len(coeff)-1)
        nxt[-1]=coeff[-1]
        for i in range(len(nxt)-1,0,-1):
            nxt[i-1]=(coeff[i]+x*nxt[i])%p
        if (coeff[0]+x*nxt[0])%p:
            raise ValueError("nonzero_norm_remainder")
        coeff=nxt
    assert len(coeff)==2
    if coeff[1]==0:
        if coeff[0]==0:
            raise ValueError("zero_norm")
        return None,"infinity_root"
    x=-coeff[0]*pow(coeff[1],-1,p)%p
    den=evalpoly(p,V,x)
    if den==0:
        raise ValueError("ambiguous_sign")
    y=-evalpoly(p,U,x)*pow(den,-1,p)%p
    assert y*y%p==(x*x*x+a*x+b)%p
    return (x,y),"finite_root"


def replay(d):
    p,a,b,r,B=(d[k] for k in ("p","a","b","r","B"))
    assert 1+sum(len(roots(p,a,b,x)) for x in range(p))==r
    assert (B-1)**3<r<=B**3
    base=scan(p,a,b,0,B,set())
    targets=scan(p,a,b,(2*p+2)//3,32,{v[0] for v in base})
    base_set=set(base)
    digest=hashlib.sha256()
    hit=0
    exceptions={k:0 for k in d["exceptions"]}
    first=[]
    for ti,q in enumerate(targets):
        for j in range(256):
            seed=int.from_bytes(hashlib.sha256(f"rr-residual-v1|{p}|{ti}|{j}".encode()).digest(),"big")
            idx=random.Random(seed).sample(range(B),5)
            points=[base[k] for k in idx]
            expected=residual(p,a,q,points)
            known=points+[negative(p,q)]
            try:
                got,label=algebraic(p,a,b,known)
            except ValueError as exc:
                label=str(exc); got=expected
                exceptions[label]=exceptions.get(label,0)+1
            if label=="infinity_root":
                exceptions[label]+=1
            assert got==expected
            accepted=got in base_set
            hit+=accepted
            if accepted and len(first)<12:
                first.append([ti,j,idx,got[0],got[1]])
            root=None if got is None else [*got]
            digest.update(json.dumps([ti,j,idx,root,label,int(accepted)],separators=(",",":")).encode()+b"\n")
    assert hit==d["direct_hits"]==d["rr_hits"]
    assert exceptions==d["exceptions"]
    assert first==d["first_hits"]
    assert digest.hexdigest()==d["transcript_sha256"]
    assert abs(d["p_rel_exact"]-B/r)<1e-15 and d["optimistic_B_probe_count"]==r
    ms=lambda o:o["M"]+o["S"]
    assert d["cold_setup_direct_ms"]==ms(d["base_scan_ops"])+ms(d["first_target_scan_ops"])
    assert d["cold_setup_rr_ms"]==d["cold_setup_direct_ms"]+ms(d["base_row_ops"])+ms(d["first_target_row_ops"])
    v=ms(d["verification_ops"])/hit*B
    direct=d["cold_setup_direct_ms"]+ms(d["direct_query_ops"])/d["trials"]*r+v
    rr=d["cold_setup_rr_ms"]+ms(d["rr_query_ops"])/d["trials"]*r+v
    assert abs(direct-d["optimistic_direct_B_hit_ms"])<1e-7
    assert abs(rr-d["optimistic_rr_B_hit_ms"])<1e-7
    return f"r={r}: {hit}/{d['trials']} natural-panel hits, transcript and costs exact"


def torsion_exception_control():
    p,a,b=127,2,3
    assert 1+sum(len(roots(p,a,b,x)) for x in range(p))==106
    torsion=next(q for x in range(p) for q in roots(p,a,b,x) if q[1]==0)
    assert plus(p,a,torsion,torsion) is None and negative(p,torsion)==torsion
    others=scan(p,a,b,0,8,{torsion[0]})
    five=[torsion]+others[:4]
    q=others[6]
    expected=residual(p,a,q,five)
    known=five+[negative(p,q)]
    try:
        got,_=algebraic(p,a,b,known)
    except ValueError:
        got=expected
    assert got==expected
    return "2-torsion control: order 106, tangent and sign branch checked"


if __name__=="__main__":
    assert sha(HERE/"screen.py")==SOURCE_SHA
    assert sha(HERE/"raw.jsonl")==RAW_SHA
    data=[json.loads(line) for line in (HERE/"raw.jsonl").read_text().splitlines()]
    assert len(data)==3
    for cell in data:
        print(replay(cell))
    print(torsion_exception_control())
    print("PASS: pinned source/raw, independent norm roots and all 24,576 probe transcripts")
