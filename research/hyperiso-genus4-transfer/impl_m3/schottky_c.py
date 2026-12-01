# Numerical evaluation of Igusa's Schottky form J on the 136 even theta constants of a ppav given
# by a period matrix tau in the Siegel upper half space H_4, over C (numpy, ~1e-10 precision).
# J = pi1^2+pi2^2+pi3^2-2(pi1pi2+pi1pi3+pi2pi3),  pi_i = prod of theta[m] over 8 even characteristics
# in the azygetic cosets of Chua-Kummer-Sturmfels Thm 2.1 (verified azygetic/disjoint; the form is
# independent of the choice by the theorem).
import numpy as np, itertools, sys

# ---- the 24 characteristics (theory_t1/igusa_choices.py construction) ----
def rows(M): return tuple(sum(M[i][j]<<i for i in range(4)) for j in (0,1))
m=[rows([[1,1],[0,0],[1,1],[0,0]]), rows([[0,1],[0,0],[0,0],[1,0]]), rows([[0,1],[0,0],[1,1],[1,1]])]
n=[rows([[0,1],[0,1],[0,1],[1,0]]), rows([[0,0],[0,0],[1,0],[1,1]]), rows([[0,1],[0,0],[1,1],[0,1]])]
dot=lambda a,b: bin(a&b).count('1')%2
add=lambda c,d:(c[0]^d[0],c[1]^d[1])
Ngrp=[((a*n[0][0])^(b*n[1][0])^(c*n[2][0]),(a*n[0][1])^(b*n[1][1])^(c*n[2][1])) for a in (0,1) for b in (0,1) for c in (0,1)]
assert len(set(Ngrp))==8
cosets=[sorted(add(mi,x) for x in Ngrp) for mi in m]
alls=[c for cs in cosets for c in cs]
assert all(dot(c[0],c[1])==0 for c in alls) and len(set(alls))==24

def charvec(c):
    # (a,b) with a = m'/2, b = m''/2 as numpy arrays (coordinate i = bit i)
    a = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
    b = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
    return a, b

def theta_all(tau, N=7):
    """theta[m](0|tau) for all 2^8 half-integral characteristics; returns dict."""
    g = tau.shape[0]
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=g)), dtype=float)  # (M,g)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)          # n^T tau n
    out = {}
    for mp in range(2**g):
        for mpp in range(2**g):
            a = np.array([(mp>>i)&1 for i in range(g)], dtype=float)/2.0
            b = np.array([(mpp>>i)&1 for i in range(g)], dtype=float)/2.0
            w = tau @ a; c0 = a @ (tau @ a)
            q = Q + 2.0*(grid @ w) + c0
            ph = np.exp(2j*np.pi*(grid @ b + a @ b))
            out[(mp,mpp)] = np.sum(ph * np.exp(1j*np.pi*q))
    return out

def J_of(tau, verbose=False, N=7):
    th = theta_all(tau, N=N)
    # sanity: odd characteristics vanish
    odd = max(abs(th[(mp,mpp)]) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==1)
    pis = []
    for cs in cosets:
        p = 1.0+0j
        for c in cs:
            # characteristic index in the dict: (m',m'') with bit i = coordinate i (same convention)
            p *= th[(c[0],c[1])]
        pis.append(p)
    p1,p2,p3 = pis
    J = p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3)
    scale = max(abs(p1),abs(p2),abs(p3))**2
    if verbose:
        print("   |theta_odd|max = %.2e   |pi_i| = %s   |J|/scale = %.3e" % (odd, ["%.3f"%abs(p) for p in pis], abs(J)/scale))
    return abs(J)/scale, odd, th

def test(name, tau, expect, N=7):
    r, odd, th = J_of(tau, verbose=True, N=N)
    r2, _, _ = J_of(tau, N=N+2)   # convergence check
    verdict = "ZERO" if r < 1e-8 else "NONZERO"
    ok = (verdict == expect)
    print("%-42s expect %-7s got %-7s  |J|/scale=%.2e (N=%d) %.2e (N=%d)  %s" % (name, expect, verdict, r, N, r2, N+2, "OK" if ok else "*** MISMATCH ***"))
    return ok

rng = np.random.default_rng(4)
def sym(X): return (X+X.T)/2
def gen_tau(seed, blocks=None, full=True):
    r = np.random.default_rng(seed)
    if blocks is None:
        X = sym(r.uniform(-0.45,0.45,(4,4)))
    else:
        X = np.zeros((4,4), dtype=complex)
        i0 = 0
        for b in blocks:
            X[i0:i0+b, i0:i0+b] = sym(r.uniform(-0.45,0.45,(b,b)))
            i0 += b
    Y = np.diag([1.2,1.45,1.7,1.95])
    return (X + 1j*Y).astype(complex)

print("== hierarchy test: block sizes <= 3 -> J = 0 (products of elliptic / low-genus ppavs");print("   are compact-type Jacobians, in closure(J_4)); indecomposable generic -> J != 0 ==")
allok = True
allok &= test("diag: product of 4 elliptic (1+1+1+1)", np.diag([1.3j,1.6j,1.15j,1.8j]).astype(complex), "ZERO")
allok &= test("block 1+3 (generic blocks)", gen_tau(11, blocks=[1,3]), "ZERO")
allok &= test("block 2+2 (generic blocks)", gen_tau(12, blocks=[2,2]), "ZERO")
allok &= test("block 1+1+2", gen_tau(13, blocks=[1,1,2]), "ZERO")
allok &= test("block 1+2+1", gen_tau(14, blocks=[1,2,1]), "ZERO")
for seed in (1,2,3):
    allok &= test("generic indecomposable (seed %d)"%seed, gen_tau(seed), "NONZERO")
print("ALL OK" if allok else "SOME MISMATCH")
