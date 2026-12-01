# Port of theory_t1/dictionary_g4.py to g=2 (same construction, generic in g)
from itertools import combinations
from functools import reduce
g = 2; N = 2*g
sd = lambda L: reduce(lambda a,b:a^^b, L, frozenset())
q = [frozenset([2*i-1,2*i]) for i in range(1,g+1)]
pp = [frozenset(list(range(1,2*i))+[2*g+1]) for i in range(1,g+1)]
basis = q+pp
elt = lambda m: sd([basis[k] for k in range(N) if m>>k&1])
coord = {elt(m):m for m in range(1<<N)}
xy = lambda m: ([m>>k&1 for k in range(g)],[m>>(g+k)&1 for k in range(g)])
U = set()
for i in range(1,2*g+2):
    x,y = xy(coord[frozenset([j for j in range(1,2*g+2) if j!=i])])
    if sum(a*b for a,b in zip(x,y))%2: U.add(i)
U.add('inf')
print("U_eta =", sorted(U,key=str), "  (g+1 =", g+1, ")")
for mask in range(1<<g):
    S = elt(mask); T = sd([S,U])
    print("  eps=%s  S=%s  T=%s  |T|=%d  finite T=%s" % (format(mask,'02b'), sorted(S), sorted(T,key=str), len(T), sorted(T-{'inf'})))
