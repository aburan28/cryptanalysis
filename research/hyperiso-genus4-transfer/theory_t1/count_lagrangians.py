# Exact count of maximal isotropic (Lagrangian) subspaces of F_2^{2g} for g=1..4 (brute force, own check).
import itertools
def count(g):
    n=2*g
    # enumerate g-dim subspaces via RREF-free method: all column echelon choices
    subs=set()
    # generate all g-tuples of independent vectors, canonicalize by span (frozenset of all elements)
    def span(vs):
        s={0}
        for v in vs:
            s|= {x^v for x in list(s)}
        return frozenset(s)
    seen=set(); cnt=0
    vecs=[1<<i for i in range(n)]
    # build all subspaces incrementally: set of spans of dim k
    level={frozenset([0])}
    for k in range(1,g+1):
        nxt=set()
        for S in level:
            for v in range(1,1<<n):
                if v not in S:
                    T=frozenset(S|{x^v for x in S})
                    nxt.add(T)
        level=nxt
    def symp(a,b): return bin(a&b).count('1')%2   # needs standard form; use pairing <(x,y),(x',y')> = sum x_i y'_i + y_i x'_i
    def sp(a,b):
        ax=a&((1<<g)-1); ay=a>>g; bx=b&((1<<g)-1); by=b>>g
        return (bin(ax&by).count('1')+bin(ay&bx).count('1'))%2
    lag=0
    for S in level:
        L=[x for x in S if x]
        ok=all(sp(a,b)==0 for a in L for b in L)
        if ok: lag+=1
    return len(level),lag
for g in (1,2,3,4):
    print("g=%d: #max isotropic = %d   (subspaces of dim g: %d)"%((g,)+count(g)[::-1]))
