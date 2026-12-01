#!/usr/bin/env python3.9
"""theory_t5: independent brute-force count of smooth plane quartics over F_2
up to PGL_3(F_2)-isomorphism (= F_2-isomorphism classes of non-hyperelliptic
genus-3 curves over F_2, via the canonical embedding).

Method: Burnside over GL_3(F_2) (order 168 = PGL_3(F_2), since F_2^* = 1).
Forms = nonzero vectors of the 15-dim F_2-space Sym^4 (F_2^3)^*.
A quartic is smooth iff it has no singular point of degree <= 3 (a plane
quartic has total delta <= 3; non-reduced forms are singular along a curve,
which over F_2 contains a point of degree <= 2), so it suffices to test the
73 points of P^2(F_8).  F_8 = F_2[t]/(t^3+t+1).

Compare: LMFDB sum(jacobian_count)-sum(hyp_count) at (g,q)=(3,2) = 154-76 = 78.
Runtime ~ minutes (identity element dominates: 32767 smoothness tests).
"""
from itertools import product
from collections import Counter, defaultdict

# ---- finite fields F_8 = F_2[t]/(t^3+t+1) and F_16 = F_2[t]/(t^4+t+1) ----
def f8_mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1
        a <<= 1
        if a & 8: a ^= 0b1011   # t^3 = t + 1
    return r

def f16_mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1
        a <<= 1
        if a & 16: a ^= 0b10011  # t^4 = t + 1
    return r

def proj_points(nfield, mul):
    pts = []
    for x, y, z in product(range(nfield), repeat=3):
        if x | y | z:
            first = next(i for i, v in enumerate((x, y, z)) if v)
            if (x, y, z)[first] == 1:
                pts.append((x, y, z))
    return pts

# singular points of a plane quartic can have degree 1..3 (irreducible case:
# delta <= 3) or degree 4 (two conics meeting in a single closed point of
# degree 4), so we must test P^2(F_8) AND P^2(F_16)  (F_8 and F_16 are
# incomparable extensions of F_2).  Nothing of degree > 4 can occur: the
# singular locus of a degree-4 form has degree <= 4.
PTS8 = proj_points(8, f8_mul)
PTS16 = proj_points(16, f16_mul)
assert len(PTS8) == 73 and len(PTS16) == 273

MONS = [(a, b, 4-a-b) for a in range(5) for b in range(5-a)]
assert len(MONS) == 15
MIDX = {m: i for i, m in enumerate(MONS)}

# per point: values of all degree-4 monomials, and of the degree-3 monomials
# appearing in char-2 partial derivatives
MONS3 = [(a, b, 3-a-b) for a in range(4) for b in range(4-a)]
PT4, PT3 = [], []
for pts, mul in ((PTS8, f8_mul), (PTS16, f16_mul)):
    for pt in pts:
        pw = [ [1]*5 for _ in range(3) ]  # pw[v][k] = pt[v]^k, k=0..4
        for v in range(3):
            for k in range(1, 5):
                pw[v][k] = mul(pw[v][k-1], pt[v])
        v4 = []
        for (a, b, c) in MONS:
            v4.append(mul(mul(pw[0][a], pw[1][b]), pw[2][c]))
        PT4.append(v4)
        v3 = {}
        for (a, b, c) in MONS3:
            v3[(a, b, c)] = mul(mul(pw[0][a], pw[1][b]), pw[2][c])
        PT3.append(v3)

def is_smooth(mask):
    for i in range(len(PT4)):
        v4 = PT4[i]
        f = 0
        for j in range(15):
            if mask >> j & 1:
                f ^= v4[j]
        fx = fy = fz = 0
        for j, (a, b, c) in enumerate(MONS):
            if mask >> j & 1:
                if a & 1: fx ^= PT3[i][(a-1, b, c)]
                if b & 1: fy ^= PT3[i][(a, b-1, c)]
                if c & 1: fz ^= PT3[i][(a, b, c-1)]
        if not (fx | fy | fz) and f == 0:
            return False
    return True

# ---- GL_3(F_2) ----
GL3 = []
for rows in product([0, 1], repeat=9):
    A = [list(rows[3*i:3*i+3]) for i in range(3)]
    det = (A[0][0]*(A[1][1]*A[2][2] ^ A[1][2]*A[2][1]) ^
           A[0][1]*(A[1][0]*A[2][2] ^ A[1][2]*A[2][0]) ^
           A[0][2]*(A[1][0]*A[2][1] ^ A[1][1]*A[2][0]))
    if det:
        GL3.append(A)
assert len(GL3) == 168

def inv3(A):
    M = [row[:] + [1 if i == jj else 0 for jj in range(3)] for i, row in enumerate(A)]
    for c in range(3):
        piv = next(r for r in range(c, 3) if M[r][c])
        M[c], M[piv] = M[piv], M[c]
        for r in range(3):
            if r != c and M[r][c]:
                M[r] = [a ^ b for a, b in zip(M[r], M[c])]
    return [row[3:] for row in M]

def monom_image(a, b, c, L0, L1, L2):
    """(L0)^a (L1)^b (L2)^c as a degree-(a+b+c) exponent-vector poly over F_2."""
    acc = defaultdict(int); acc[(0, 0, 0)] = 1
    for (u, expo) in ((L0, a), (L1, b), (L2, c)):
        for _ in range(expo):
            nxt = defaultdict(int)
            for (e0, e1, e2), co in acc.items():
                for t in range(3):
                    if u[t]:
                        nxt[(e0+(t == 0), e1+(t == 1), e2+(t == 2))] ^= co
            acc = nxt
    return acc

def fixed_basis(g):
    """basis of the fixed space of gamma acting on quartic forms."""
    gin = inv3(g)
    L = [tuple(gin[u]) for u in range(3)]  # rows: coordinates of gin*u basis images
    # M[i][j] = coeff of MONS[i] in image of MONS[j]
    M = [[0]*15 for _ in range(15)]
    for j, (a, b, c) in enumerate(MONS):
        acc = monom_image(a, b, c, L[0], L[1], L[2])
        for e, co in acc.items():
            if co and sum(e) == 4:
                M[MIDX[e]][j] ^= 1
    # fixed space of M: kernel of M + I
    n = 15
    A = [[(M[i][j] ^ (1 if i == j else 0)) for j in range(n)] for i in range(n)]
    piv = []; r = 0
    for c in range(n):
        p = next((rr for rr in range(r, n) if A[rr][c]), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        for rr in range(n):
            if rr != r and A[rr][c]:
                A[rr] = [x ^ y for x, y in zip(A[rr], A[r])]
        piv.append(c); r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [0]*n; v[fc] = 1
        for i, pc in enumerate(piv):
            if A[i][fc]: v[pc] = 1
        basis.append(v)
    return basis

total = 0
ident = [ [1 if i == j else 0 for j in range(3)] for i in range(3) ]
for gi, g in enumerate(GL3):
    basis = fixed_basis(g)
    k = len(basis)
    sm = 0
    if k == 0:
        pass
    elif g == ident and k == 15:
        sm = sum(1 for mask in range(1, 1 << 15) if is_smooth(mask))
    else:
        for mask in range(1, 1 << k):
            v = 0
            for bi in range(k):
                if mask >> bi & 1:
                    vv = basis[bi]
                    for j in range(15):
                        if vv[j]: v ^= 1 << j
            if is_smooth(v):
                sm += 1
    total += sm
    if gi % 24 == 0:
        print('gamma %3d: dim fixed %2d, smooth fixed %6d, running sum %8d' % (gi, k, sm, total), flush=True)

print()
print('Burnside total = %d ; /168 = %d remainder %d' % (total, total//168, total % 168))
print('=> # non-hyperelliptic genus-3 curves over F_2 up to iso = %d' % (total//168))
print('LMFDB (3,2): sum jac - sum hyp = 154 - 76 = 78')
