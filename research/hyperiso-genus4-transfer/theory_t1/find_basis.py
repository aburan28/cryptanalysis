# Own construction (NOT from a source): a symplectic basis of G_B = even subsets of {1..2g+1} mod complement,
# pairing e2(S,T)=(-1)^{|S & T|}; verified numerically below. Group law = symmetric difference.
from itertools import combinations
def sd(sets):
    r=frozenset()
    for s in sets: r=r^s
    return r
def run(g):
    F=list(range(1,2*g+2))
    even=[frozenset(c) for k in range(0,2*g+2,2) for c in combinations(F,k)]
    P=lambda S,T: (-1)**len(S&T)
    q=[frozenset([2*i-1,2*i]) for i in range(1,g+1)]
    chosen=[]
    def rec(i):
        if i==g: return True
        for cand in sorted(even,key=lambda s:(len(s),sorted(s))):
            if any(P(cand,q[k])!=(-1 if k==i else 1) for k in range(g)): continue
            if any(P(cand,c)!=1 for c in chosen): continue
            chosen.append(cand)
            if rec(i+1): return True
            chosen.pop()
        return False
    rec(0)
    basis=q+chosen
    N=2*g
    masks=range(1<<N)
    def elt(m): return sd([basis[k] for k in range(N) if m>>k&1])
    assert len({elt(m) for m in masks})==1<<N
    for m1 in masks:
        for m2 in masks:
            a=[m1>>k&1 for k in range(g)]; b=[m1>>(g+k)&1 for k in range(g)]
            c=[m2>>k&1 for k in range(g)]; d=[m2>>(g+k)&1 for k in range(g)]
            pred=sum(a[k]*d[k]+b[k]*c[k] for k in range(g))%2
            assert P(elt(m1),elt(m2))==(-1)**pred
    print("g=",g,"q=",[sorted(x) for x in q],"p=",[sorted(x) for x in chosen]," symplectic isomorphism verified")
    if g==4:
        print(" first-kind points (second half = 0), as even subsets of {1..9} (complement taken in B={1..9,inf}):")
        for mask in range(1<<g):
            print("  eps=%s -> S=%s"%(format(mask,'04b'),sorted(elt(mask))))
run(2); run(3); run(4)
