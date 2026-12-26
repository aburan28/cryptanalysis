"""Solve the Richelot correspondence identity
    f_k(x) g_k(x') + c2*(x-x')^2 = nu*( f_i(x) g_i(x') + f_j(x) g_j(x') )
for the codomain quadratics g1,g2,g3, over F_q, by enumerating nu and solving the
linear system (unknowns: 9 g-coefficients + c2; 9 monomial equations).
Then find which solutions give a codomain with matching point counts i=1..4.
Pairings: both diagonal (i,i),(j,j) with k remaining, and mixed.
"""
import random, sys, itertools
sys.path.insert(0, '.')
from richlib import *

def gauss_solve_affine(q, A, b):
    """Solve A u = b over F_q (A: list of rows of len n, b: list).
    Returns (particular solution, nullspace basis) or None if inconsistent."""
    n = len(A[0]) if A else 0
    M = [list(row) + [bb] for row, bb in zip(A, b)]
    rows = len(M)
    piv = []
    r = 0
    for c in range(n):
        # find pivot
        pr = None
        for rr in range(r, rows):
            if M[rr][c] % q: pr = rr; break
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], q - 2, q)
        M[r] = [(v * inv) % q for v in M[r]]
        for rr in range(rows):
            if rr != r and M[rr][c] % q:
                f = M[rr][c]
                M[rr] = [(v - f * w) % q for v, w in zip(M[rr], M[r])]
        piv.append(c); r += 1
        if r == rows: break
    # consistency
    for rr in range(r, rows):
        if all(v % q == 0 for v in M[rr][:n]) and M[rr][n] % q: return None
    free = [c for c in range(n) if c not in piv]
    part = [0] * n
    for idx, c in enumerate(piv):
        part[c] = M[idx][n] % q
    basis = []
    for fc in free:
        v = [0] * n; v[fc] = 1
        for idx, c in enumerate(piv):
            v[c] = (-M[idx][fc]) % q
        basis.append(v)
    return part, basis

KMAT = {(2,0): 1, (0,2): 1, (1,1): -2}   # (x-x')^2 monomial coefficients

def solve_richelot_identity(Fq, fs, pairing, nu):
    """pairing = (i, j, k): identity f_k g_k + c2 (x-x')^2 = nu (f_i g_i + f_j g_j).
    Unknowns: [g1a,g1b,g1c,g2a,g2b,g2c,g3a,g3b,g3c,c2] (10).
    Returns list of solutions (g triples, c2) covering the affine solution space
    (particular + t*basis for t in F_q, plus basis vectors alone)."""
    q = Fq.q
    i, j, k = pairing
    A = []; b = []
    for p in range(3):
        for qq in range(3):
            row = [0] * 10
            fi = fs[i]; fj = fs[j]; fk = fs[k]
            # f_k[p] * g_k[qq]
            row[3 * k + qq] = fk[p] % q
            # -nu * f_i[p] * g_i[qq]
            row[3 * i + qq] = (-nu * fi[p]) % q
            # -nu * f_j[p] * g_j[qq]
            row[3 * j + qq] = (-nu * fj[p]) % q
            # c2 * K_{p,qq}
            c2coef = KMAT.get((p, qq), 0) % q
            row[9] = c2coef
            A.append(row); b.append(0)
    sol = gauss_solve_affine(q, A, b)
    if sol is None: return []
    part, basis = sol
    outs = []
    def emit(u):
        g = [tuple(u[3 * t: 3 * t + 3]) for t in range(3)]
        outs.append((g, u[9] % q))
    emit(part)
    for bv in basis:
        for t in range(1, q):
            emit([(p_ + t * b_) % q for p_, b_ in zip(part, bv)])
        emit(bv)
    return outs

def product_sextic(Fq, g, lam=None):
    K = Fq
    s = [K.one]
    for t in g: s = pmul(K, s, list(t))
    if lam is not None: s = pscale(K, s, lam)
    return s

if __name__ == '__main__':
    rng = random.Random(7)
    for q in (5, 7):
        Fq = PrimeField(q)
        # one sample
        while True:
            fs = [(rng.randrange(q), rng.randrange(q), rng.randrange(q)) for _ in range(3)]
            F = [Fq.one]
            for t in fs: F = pmul(Fq, F, list(t))
            if pdeg(F) == 6 and is_squarefree(Fq, F): break
        target_counts = [count_points(Fq, F, i) for i in (1,2,3,4)]
        print(f"q={q} sample F={F} counts={target_counts}")
        found = []
        for pairing in [(0,1,2),(0,2,1),(1,2,0)]:
            for nu in range(1, q):
                for (g, c2) in solve_richelot_identity(Fq, fs, pairing, nu):
                    G0 = product_sextic(Fq, g)
                    if pdeg(G0) < 5 or not is_squarefree(Fq, G0): continue
                    for muc in [1, 2, Fq.inv(2)]:
                        G = pscale(Fq, G0, muc)
                        if all(count_points(Fq, G, i) == target_counts[i-1] for i in (1,2,3,4)):
                            found.append((pairing, nu, c2, muc, g, G))
        # group by codomain sextic up to square-scaling
        def sqclass_repr(G):
            # normalize by squares: try all square scalings, take min tuple
            best = None
            for s in square_reps(q):
                H = pscale(Fq, G, s)
                v = tuple(H) + (0,)
                if best is None or v < best: best = v
            return tuple(pscale(Fq, G, 1)) if len(square_reps(q)) == 0 else best
        from collections import defaultdict
        groups = defaultdict(list)
        for (pairing, nu, c2, muc, g, G) in found:
            groups[sqclass_repr(G)].append((pairing, nu, c2, muc, tuple(g)))
        print(f"  matching solutions: {len(found)}, distinct codomain square-classes: {len(groups)}")
        for reprv, lst in groups.items():
            pairings = sorted(set(x[0] for x in lst))
            print(f"    class rep {reprv}: {len(lst)} sols, pairings {pairings}, e.g. g={lst[0][4]}")
