"""Theta-series core, genus-parametric (g=1 and g=4). Conventions IDENTICAL to
impl_m3/quartering2.py / isogeny_diag2.py:

  theta[a;b](z|tau) = sum_{n in Z^g} exp(pi i (n+a)^T tau (n+a) + 2 pi i (n+a)^T (z+b))

a = FIRST characteristic (alpha/2, alpha in (Z/2)^g, bit i = coordinate i),
b = SECOND characteristic, LIFTED (entries of b in (1/2)Z^g, NOT reduced mod 1;
    reduction rule used throughout: theta[a; b+k] = exp(2 pi i a.k) theta[a;b], k in Z^g,
    theta[a+k; b] = theta[a;b]).

INDEXING (uniform, bit/digit i = coordinate i, significance 2^i resp 4^i):
  a[eps]        eps in 0..2^g-1, bit i = coord i                    (16 first-kind)
  V[al, bpr]    al, bpr in 0..2^g-1, bit i = coord i                (level-(2,2), mod-2 reps;
                 lifted (Z/4)^g values: V[al, b0+2k] = (-1)^{al.k} V[al, b0])
  Q[j]          j in 0..4^g-1, base-4 digit i = coord i:            level-4 null point of the
                 Q[j] = Theta[0; c/4](0|tau/4), c_i = (j >> 2i) & 3  ppav with period tau
Codomain of the standard-kernel (2,..,2)-isogeny = period halving tau -> tau/2;
its level-(2,2) constants V'[al,bpr] = Theta[al/2;bpr/2](0|tau/2), its level-4 null
Q'[j] = Theta[0;c/4](0|tau/8).
"""
import numpy as np, itertools

def popc(x): return bin(x).count('1')

def grid(g, N):
    return np.array(list(itertools.product(range(-N, N + 1), repeat=g)), float)

def sample_tau(seed, g=4, lo=2.0, hi=3.2, off=0.35):
    r = np.random.default_rng(seed)
    A = r.uniform(-off, off, (g, g)); X = (A + A.T) / 2
    return X + 1j * np.diag(r.uniform(lo, hi, g))

def bits(j, g):
    return np.array([(j >> i) & 1 for i in range(g)], float)

def base4(j, g):
    return np.array([(j >> (2 * i)) & 3 for i in range(g)], float)

def theta_first(tau, g, N=5):
    """a[eps] = Theta[eps/2;0](0|tau), eps in 0..2^g-1 (bit i = coord i)."""
    G = grid(g, N); Q = np.einsum('ni,ij,nj->n', G, tau, G)
    out = np.zeros(1 << g, complex)
    for eps in range(1 << g):
        a = bits(eps, g) / 2
        w = tau @ a; c0 = a @ (tau @ a)
        out[eps] = np.sum(np.exp(1j * np.pi * (Q + 2.0 * (G @ w) + c0)))
    return out

def theta22(tau, g, N=8):
    """V[al, bpr] = Theta[al/2; bpr/2](0|tau), al, bpr in (Z/2)^g ints (bit i = coord i).
    Returns (2^g, 2^g). (Lifted (Z/4)^g values follow by the sign rule above.)"""
    n = 1 << g
    B = np.array([bits(j, g) for j in range(n)], float) / 2   # B[j, i] = coord i
    G = grid(g, N); Q = np.einsum('ni,ij,nj->n', G, tau, G)
    Pb = np.exp(2j * np.pi * (G @ B.T))                       # (P, 2^g)
    out = np.zeros((n, n), complex)
    for al in range(n):
        a = bits(al, g) / 2
        w = tau @ a; c0 = a @ (tau @ a)
        e = np.exp(1j * np.pi * (Q + 2.0 * (G @ w) + c0))     # (P,)
        out[al] = (e @ Pb) * np.exp(2j * np.pi * (a @ B.T))
    return out

def lvl4_null(tau, g, N=12, batch=32):
    """Q[j] = Theta[0; c/4](0|tau/4) for the ppav with period tau; j in 0..4^g-1,
    base-4 digit i = coordinate i (c_i = (j >> 2i) & 3)."""
    t4 = tau / 4.0
    G = grid(g, N); Q = np.einsum('ni,ij,nj->n', G, t4, G)
    e = np.exp(1j * np.pi * Q)
    out = np.empty(4 ** g, complex)
    js = range(4 ** g)
    for i0 in range(0, 4 ** g, batch):
        Cb = np.array([base4(j, g) for j in js[i0:i0 + batch]]) / 4
        out[i0:i0 + batch] = e @ np.exp(2j * np.pi * (G @ Cb.T))
    return out

def code_of(cint, g):
    """quaternary code of a (Z/4)^g vector given as int with base-4 digit i = coord i."""
    return cint

def c_bits(j, g):
    """codomain lift data: j (base-4 code) -> (bpr, k) with c/2 = bpr/2 + k,
    bpr = c mod 2, k = c div 2, both as bit-ints (bit i = coord i)."""
    bpr = k = 0
    for i in range(g):
        d = (j >> (2 * i)) & 3
        bpr |= (d & 1) << i
        k |= (d >> 1) << i
    return bpr, k

def z4_code(cvec):
    """(Z/4)^g coordinate vector -> code int (digit i = coord i)."""
    return sum(int(cvec[i]) << (2 * i) for i in range(len(cvec)))

# ---- THE NEW LAYER (this session) -------------------------------------------
def dup_pred(a, g):
    """Duplication/Landen relation: squared codomain level-(2,2) constants from the
    domain FIRST-KIND block:
       V'[al, bpr]^2 = sum_eps (-1)^{bpr.(al^eps)} a_eps * a_{al^eps}   (exact, coeff 1).
    Returns (2^g, 2^g). Derivation: genus-g duplication formula
       theta[A;B](x|s)^2 = sum_eps theta[A+eps/2; 2B](2x|2s) theta[eps/2;0](0|2s)
    at s = tau/2, x = 0, A = al/2, B = bpr/2, plus theta[a;b+k]=e^{2 pi i a.k}theta[a;b]."""
    n = 1 << g
    P = np.zeros((n, n), complex)
    for al in range(n):
        for bpr in range(n):
            tot = 0j
            for eps in range(n):
                tot += (-1) ** popc(bpr & (al ^ eps)) * a[eps] * a[al ^ eps]
            P[al, bpr] = tot
    return P

def a_from_Q(Q, g):
    """(D1) leg: first-kind constants from the level-4 null point.
    a[al] = V[al, 0] = (1/2^g) sum_be (-1)^{al.be} Q[code of 2*be]."""
    n = 1 << g
    a = np.zeros(n, complex)
    for al in range(n):
        tot = 0j
        for be in range(n):
            c = sum(2 * ((be >> i) & 1) << (2 * i) for i in range(g))  # digits 2*beta_i
            tot += (-1) ** popc(al & be) * Q[c]
        a[al] = tot / n
    return a

def Qp_from_Vp(Vp, g):
    """(D2) leg with lifts: codomain level-4 null from (signed) codomain level-(2,2):
    Q'[j] = sum_al V'[al, c] = sum_al (-1)^{al.k} V'[al, bpr],  c/2 = bpr/2 + k."""
    out = np.zeros(4 ** g, complex)
    for j in range(4 ** g):
        bpr, k = c_bits(j, g)
        tot = 0j
        for al in range(1 << g):
            tot += (-1) ** popc(al & k) * Vp[al, bpr]
        out[j] = tot
    return out

# ---- SAME-ALPHA ADDITION RELATION (within-block products; this session) ------
def V_full_from_Q(Q, g):
    """All 256 domain level-(2,2) constants from the level-4 null point, via (D1) with
    lift b4 = bits of bpr:  V[al, bpr] = (1/2^g) sum_be (-1)^{al.be} Q[bpr + 2*be mod 4].
    Returns (2^g, 2^g), indices al, bpr (bit i = coord i)."""
    n = 1 << g
    V = np.zeros((n, n), complex)
    for al in range(n):
        for bpr in range(n):
            tot = 0j
            for be in range(n):
                c = sum((((bpr >> i) & 1) + 2 * ((be >> i) & 1)) % 4 << (2 * i) for i in range(g))
                tot += (-1) ** popc(al & be) * Q[c]
            V[al, bpr] = tot / n
    return V

def M_block(V, g, phase=True):
    """Same-alpha Riemann addition at period tau/2, anchored at bpr'=0:
       V'[al,0] * V'[al,bpr] = M[al,bpr] := sum_eps (-1)^{eps.bpr} V[al^eps, bpr] V[eps, bpr]
    (bilinear in the DOMAIN level-(2,2) constants, hence quadratic in Q; sign-free).
    Derivation: theta[a;b](x|s)theta[a;b'](x|s) = sum_eps theta[a+eps/2; b+b'](2x|2s)
    theta[eps/2; b-b'](0|2s) at s = tau/2, x = 0, b = 0, b' = bpr/2, plus lift phases."""
    n = 1 << g
    M = np.zeros((n, n), complex)
    for al in range(n):
        for bpr in range(n):
            tot = 0j
            for eps in range(n):
                s = (-1) ** popc(eps & bpr) if phase else 1
                tot += s * V[al ^ eps, bpr] * V[eps, bpr]
            M[al, bpr] = tot
    return M

def dup_col0(a, g):
    """D[al] = V'[al,0]^2 = sum_eps a_eps a_{al^eps} (first column of dup_pred)."""
    n = 1 << g
    return np.array([sum(a[e] * a[al ^ e] for e in range(n)) for al in range(n)], complex)
