#!/usr/bin/env python3
"""Independent arithmetic replay; does not import the measured implementation."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE_HASH = "6575a4fd985db72c96b148826e129eb7361e0a51109bba3ac5ba3c843f6d50b7"
RAW_HASH = "8284bb091b119cc7d4626985093db658f2b52c80a9ec97ee97347bea0eb563fc"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def points_at_x(p, a, b, x):
    z = (x*x*x + a*x + b) % p
    if not z:
        return [(x, 0)]
    if pow(z, (p-1)//2, p) != 1:
        return []
    y = pow(z, (p+1)//4, p)
    assert y*y % p == z
    return [(x, y), (x, -y % p)]


def base_and_targets(p, a, b, B):
    def selected(begin, count, exclude):
        out = []
        for x in range(begin, p):
            roots = points_at_x(p, a, b, x)
            if roots:
                q = min(roots, key=lambda z:z[1])
                if q not in exclude:
                    out.append(q)
                    if len(out) == count:
                        return out
        raise AssertionError("short scan")
    base = selected(0, B, set())
    return base, selected((2*p+2)//3, 32, set(base))


def plus(p, a, q, s):
    if q is None:
        return s
    if s is None:
        return q
    x,y=q; u,v=s
    if x==u and (y+v)%p==0:
        return None
    m=((3*x*x+a)*pow(2*y,-1,p) if x==u else (v-y)*pow(u-x,-1,p))%p
    X=(m*m-x-u)%p
    return (X,(m*(x-X)-y)%p)


def h_lift(p, a, b, q):
    if q is None:
        return ("K",0)
    x,y=q; n=p*p
    delta=(x*x*x+a*x+b-y*y)%n
    assert delta%p==0 and y%p
    t=(delta//p)*pow(2*y,-1,p)%p
    Y=y+p*t
    assert (Y*Y-x*x*x-a*x-b)%n==0
    return (x,Y)


def h_add(p, a, q, s):
    n=p*p
    if q[0]=="K" and s[0]=="K":
        return ("K",(q[1]+s[1])%n)
    if q[0]=="K":
        q,s=s,q
    if s[0]=="K":
        x,y=q; t=s[1]
        return ((x+2*y*t)%n,(y+(3*x*x+a)*t)%n)
    x,y=q; u,v=s
    if x%p==u%p:
        if y%p==v%p:
            t=((u-x)*pow(2*y,-1,n))%n
            doubled=h_add(p,a,q,q) if q!=s else h_double(p,a,q)
            return h_add(p,a,doubled,("K",t))
        t=((u-x)*pow(-2*y,-1,n))%n
        return ("K",t)
    m=((v-y)*pow(u-x,-1,n))%n
    X=(m*m-x-u)%n
    return (X,(m*(x-X)-y)%n)


def h_double(p,a,q):
    n=p*p; x,y=q
    m=(3*x*x+a)*pow(2*y,-1,n)%n
    X=(m*m-2*x)%n
    return (X,(m*(x-X)-y)%n)


def h_mul(p,a,k,q):
    out=("K",0)
    while k:
        if k&1:
            out=h_add(p,a,out,q)
        k//=2
        if k:
            q=h_add(p,a,q,q)
    return out


def replay(d):
    p,a,b,r,B=(d[k] for k in ("p","a","b","r","B"))
    assert 1+sum(len(points_at_x(p,a,b,x)) for x in range(p))==r
    assert (B-1)**3<r<=B**3
    fb, qs=base_and_targets(p,a,b,B)
    lf=[h_lift(p,a,b,q) for q in fb]
    lq=[h_lift(p,a,b,q) for q in qs]
    c=p*pow(p,-1,r)
    tf=[h_mul(p,a,c,q) for q in lf]
    tq=[h_mul(p,a,c,q) for q in lq]
    for original,lifted in zip(fb+qs,tf+tq):
        assert (lifted[0]%p,lifted[1]%p)==original
        assert h_mul(p,a,r,lifted)==("K",0)
    sf,sl,st=set(),set(),set()
    rf,rl,rt=set(),set(),set()
    qf,ql,qt=set(qs),set(lq),set(tq)
    for i in range(B):
        for j in range(B):
            pf=plus(p,a,fb[i],fb[j]); pl=h_add(p,a,lf[i],lf[j]); pt=h_add(p,a,tf[i],tf[j])
            for k in range(B):
                vf=plus(p,a,pf,fb[k]); vl=h_add(p,a,pl,lf[k]); vt=h_add(p,a,pt,tf[k])
                sf.add(vf); sl.add(vl); st.add(vt)
                if vf in qf: rf.add((i,j,k,*vf))
                if vl in ql: rl.add((i,j,k,vl[0]%p,vl[1]%p))
                if vt in qt: rt.add((i,j,k,vt[0]%p,vt[1]%p))
    assert rf==rt and rl<=rf
    assert [list(v) for v in sorted(rf)]==d["relation_tuples_direct"]
    assert [list(v) for v in sorted(rl)]==d["relation_tuples_arbitrary"]
    assert (len(sf),len(sl),len(st))==(d["support_direct"],d["support_arbitrary"],d["support_torsion"])
    assert (len(rf),len(rl),len(rt))==(d["direct_hits"],d["arbitrary_hits"],d["torsion_hits"])
    assert d["pair_tests"]==32*B*B and d["optimistic_B_probe_count"]==r
    assert abs(d["exact_p_rel"]-B/r)<1e-15
    o=d["direct_ops"]
    predicted=d["base_target_setup_ops"]["M"]+d["base_target_setup_ops"]["S"]+(o["M"]+o["S"])/d["pair_tests"]*r
    assert abs(predicted-d["optimistic_direct_B_hit_ms"])<1e-8
    t=d["torsion_ops"]; u=d["arbitrary_lift_ops"]; v=d["torsion_setup_ops"]
    predicted=u["M"]+u["S"]+v["M"]+v["S"]+(t["M"]+t["S"])/d["pair_tests"]*r
    assert abs(predicted-d["optimistic_torsion_B_hit_ring_ms"])<1e-8
    return f"p={p} r={r}: direct={len(rf)}, arbitrary={len(rl)}, torsion={len(rt)}"


if __name__=="__main__":
    assert sha(HERE/"screen.py")==SOURCE_HASH
    assert sha(HERE/"raw.jsonl")==RAW_HASH
    lines=[json.loads(s) for s in (HERE/"raw.jsonl").read_text().splitlines()]
    assert len(lines)==4 and lines[0]["kind"]=="units"
    for d in lines[1:]:
        print(replay(d))
    print("PASS: pinned source/raw; independent point counts, lifts, torsion, supports, tuples, proxy formulas")
