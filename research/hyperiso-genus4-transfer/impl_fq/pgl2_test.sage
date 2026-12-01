# Are two 9-point sets on P^1 PGL_2-equivalent?  Invariant: the multiset of cross-ratio j-invariants of all
# 4-subsets (complete invariant for unordered point sets up to PGL_2 when compared as multisets).
from itertools import combinations
def cross_j(S, a, b, c, d):
    # j of the cross ratio of the ordered 4-tuple
    x = (S[a]-S[c])*(S[b]-S[d])/((S[a]-S[d])*(S[b]-S[c]))
    if x == 0 or x == 1: return None
    return (x^2-x+1)^3/(x^2*(x-1)^2)
def inv_set(P):
    P = [QQ(v) for v in P]
    out = []
    for (a,b,c,d) in combinations(range(9), 4):
        for perm in ((a,b,c,d),(a,c,b,d)):
            try:
                j = cross_j(P, *perm)
                if j is not None: out.append(j)
            except (ZeroDivisionError, ValueError): pass
    return sorted(out)
C = {"c1": [-13,-9,-4,-1,2,5,11,14,20], "c2": [-31,-22,-17,-6,3,8,15,26,33], "c3": [-28,-17,-12,-5,1,6,9,15,23]}
I = {k: inv_set(v) for k, v in C.items()}
for k in I: print(k, "invariant multiset size", len(I[k]), "first:", [str(x)[:30] for x in I[k][:3]])
print("c2 == c3:", I["c2"] == I["c3"], "  c1 == c2:", I["c1"] == I["c2"], "  c1 == c3:", I["c1"] == I["c3"])
# direct search for a Moebius map c2 -> c3 (normalise three points of each)
P = [QQ(v) for v in C["c2"]]; Q = [QQ(v) for v in C["c3"]]
found = None
from itertools import permutations, product
for trips in permutations(range(3)):
    a, b, c = [P[i] for i in trips]; M = Matrix(QQ, [[b-c, -a*(b-c)], [b-a, -c*(b-a)]])   # sends a,b,c -> 0,1,infty... use matrix
    Minv = M.inverse()
    for trips2 in permutations(range(3)):
        d, e, f = [Q[i] for i in trips2]; N = Matrix(QQ, [[e-f, -d*(e-f)], [e-d, -f*(e-d)]])
        T = N * Minv
        img = set()
        ok = True
        for p in P:
            v = T * vector(QQ, [p, 1])
            if v[1] == 0: img.add(None)
            else: img.add(v[0]/v[1])
        target = set(Q)
        if None in img:
            # infinity image: find which q is hit 'at infinity' and compare the rest
            if len(img) == 9 and target - {None} == img - {None}: pass
        if img == target: found = T; break
    if found: break
print("Moebius map c2 -> c3:", found)
