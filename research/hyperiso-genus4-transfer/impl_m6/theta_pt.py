"""theta_pt.py -- POINT-LEVEL theta machinery at level 4, genus 4 (over C).  impl_m6 core.

CONVENTIONS (identical to impl_m5/theta_core.py, impl_fq/core/theta_maps.py):
  Theta[a;b](z|tau) = sum_n exp(pi i (n+a)^T tau (n+a) + 2 pi i (n+a)^T (z+b))
  bit i of a 4-bit int  = coordinate i ;  base-4 digit i of a code = coordinate i (LSB = coord 0).
  level-4 basis   theta_b(z) = Theta[0; b/4](z, tau/4),  b in (Z/4)^4 (code in 0..255)
  level-(2,2)     V[al,b]    = Theta[al/2; b/2](0|tau),  al in (Z/2)^4, b LIFTED in (Z/4)^4:
                  lift rule  V[al, b0+2k] = (-1)^{al.k} V[al,b0].
  (D2) Q[b]   = sum_al V[al,b]  = Theta[0;b/4](0|tau/4)      (D1) V = (1/16) signed Hadamard of Q
  Riemann relations (C-R eq.(3),(4)) with t in {0,2}^4 and chi(t) = (-1)^{<t/2, chi>}.
"""
import numpy as np, itertools, math

G = 4
N2, N4 = 16, 256

def popc(x): return bin(x).count('1')
def bits(al): return np.array([(al >> i) & 1 for i in range(G)], int)
def digs(j): return np.array([(j >> (2 * i)) & 3 for i in range(G)], int)
def code_c(c): return sum(int(c[i]) % 4 << (2 * i) for i in range(G))
def code_u(u): return sum(int(u[i]) << i for i in range(G))
def add4(a, b): return code_c(digs(a) + digs(b))
def sub4(a, b): return code_c(digs(a) - digs(b))
def neg4(a): return code_c(-digs(a))
T2 = [code_c(2 * bits(u)) for u in range(N2)]          # t = 2u  <->  u in (Z/2)^4
C4 = np.array([digs(j) for j in range(N4)], float)       # (256,4) digits of b
B2 = np.array([bits(al) for al in range(N2)], float)     # (16,4) bits of al

def sample_tau(seed, lo=1.5, hi=3.0, off=0.35):
    r = np.random.default_rng(seed); A = r.uniform(-off, off, (G, G)); X = (A + A.T) / 2
    return X + 1j * np.diag(r.uniform(lo, hi, G))

def sample_tau_real(seed, lo=1.5, hi=3.0, off=0.35):
    """pure imaginary symmetric period matrix (real structure rho: z -> conj(z))."""
    r = np.random.default_rng(seed); A = r.uniform(-off, off, (G, G)); X = (A + A.T) / 2 + np.eye(G) * 0.5
    return 1j * (X + np.diag(r.uniform(lo, hi, G)))

def N_for(om, target=110.0, margin=3):
    lam = float(np.min(np.linalg.eigvalsh(np.imag(om))))
    return int(math.ceil(math.sqrt(target / (math.pi * lam)))) + margin

class Torus:
    """theta sums for one period matrix: Theta(z|om) = sum_n exp(pi i n.om.n + 2 pi i n.z)."""
    def __init__(self, om, N=None):
        self.om = np.asarray(om, complex)
        self.N = N or N_for(self.om)
        self.grid = np.array(list(itertools.product(range(-self.N, self.N + 1), repeat=G)), float)
        self.Qg = np.einsum('ni,ij,nj->n', self.grid, self.om, self.grid)
        self.E0 = np.exp(1j * np.pi * self.Qg)
    def sum(self, Z, maxterms=2_000_0000):
        """Theta(z|om) for the columns z of Z ((g,m) complex), summed over the box in the
        COMPLETED-SQUARE form  exp(-pi i z'om^-1 z) sum_n exp(pi i (n+c)'om(n+c)), c = om^-1 z
        (no overflow for complex z with large imaginary part); column-batched."""
        Z = np.asarray(Z, complex)
        if Z.ndim == 1: Z = Z[:, None]
        c = np.linalg.solve(self.om, Z); oc = self.om @ c
        P3 = 1j * np.pi * np.sum(c * oc, axis=0); batch = max(1, int(maxterms // len(self.E0)))
        out = np.zeros(Z.shape[1], complex)
        for i0 in range(0, Z.shape[1], batch):
            ex = 1j * np.pi * self.Qg[:, None] + 2j * np.pi * (self.grid @ oc[:, i0:i0 + batch]) + P3[i0:i0 + batch]
            out[i0:i0 + batch] = np.exp(ex).sum(0)
        return np.exp(-P3) * out
    def theta(self, a, b, z):
        a = np.asarray(a, float); b = np.asarray(b, float); z = np.asarray(z, complex)
        c = np.exp(1j * np.pi * (a @ (self.om @ a)) + 2j * np.pi * (a @ (z + b)))
        return c * self.sum(z + b + self.om @ a)[0]

# ------------------------------------------------------------------ level-4 and level-(2,2) values
def lvl4_null(tau, N=None):
    """Q[b] = Theta[0; b/4](0|tau/4), b in 0..255."""
    T = Torus(tau / 4, N); return T.sum((C4 / 4).T)
def lvl4_point(tau, z, N=None):
    """theta_b(z) = Theta[0; b/4](z, tau/4) for all b."""
    T = Torus(tau / 4, N); return T.sum(z[:, None] + (C4 / 4).T)
def lvl22_const(tau, N=None):
    """V[al,b] = Theta[al/2; b/2](0|tau), lifted (Z/4)^4 second characteristic.  (16,256)"""
    T = Torus(tau, N); V = np.zeros((N2, N4), complex)
    for al in range(N2):
        a = bits(al) / 2.0
        V[al] = np.exp(1j * np.pi * (a @ (T.om @ a))) * np.exp(0.5j * np.pi * (B2[al] @ C4.T)) \
            * T.sum((T.om @ a)[:, None] + (C4 / 2).T)
    return V
def lvl22_point(tau, w, N=None):
    """f[al,b] = Theta[al/2; b/2](w|tau).  (16,256)"""
    T = Torus(tau, N); V = np.zeros((N2, N4), complex)
    for al in range(N2):
        a = bits(al) / 2.0
        V[al] = np.exp(1j * np.pi * (a @ (T.om @ a)) + 2j * np.pi * (a @ w)) \
            * np.exp(0.5j * np.pi * (B2[al] @ C4.T)) * T.sum((w + T.om @ a)[:, None] + (C4 / 2).T)
    return V
def lvl2_point(tau, x, N=None):
    """level-2 basis of A: Theta[0; j/2](x, tau/2), j in (Z/2)^4 (bit i = coord i).  (16,)"""
    T = Torus(tau / 2, N); return T.sum(x[:, None] + (B2 / 2).T)
def lvl4B_point(tau, x, N=None):
    """codomain B (period tau/2) level-4 coordinates of x: Theta[0; b/4](x, tau/8).  (256,)"""
    T = Torus(tau / 8, N); return T.sum(x[:, None] + (C4 / 4).T)

# ------------------------------------------------------------------ (D1)/(D2), (DUP)/(M)
def Q_of_V(V): return V.sum(0)
def V_of_Q(Q):
    """(D1) on lifted arrays: V[al,b] = (1/16) sum_be (-1)^{al.be} Q[b + 2 be]."""
    V = np.zeros((N2, N4), complex)
    for al in range(N2):
        for j in range(N4):
            V[al, j] = sum((-1) ** popc(al & be) * Q[add4(j, T2[be])] for be in range(N2)) / N2
    return V
def lift_consistent(V):
    ok = True
    for al in range(N2):
        for j in range(N4):
            for be in range(N2):
                if abs(V[al, add4(j, T2[be])] - (-1) ** popc(al & be) * V[al, j]) > 1e-9 * np.abs(V).max(): ok = False
    return ok
def dup(a):
    """D[al] = sum_eps a_eps a_{al xor eps}  (squares of the codomain level-2 null point)."""
    return np.array([sum(a[e] * a[al ^ e] for e in range(N2)) for al in range(N2)], complex)
def M_block(V):
    """M[al,bpr] = sum_eps V[al xor eps, bpr] V[eps, bpr]  (bpr = base-4 code with digits 0/1)."""
    M = np.zeros((N2, N2), complex)
    for al in range(N2):
        for bpr in range(N2):
            j = code_c(bits(bpr))
            M[al, bpr] = sum(V[al ^ e, j] * V[e, j] for e in range(N2))
    return M
def step_Vp(V, s):
    """codomain lifted (2,2) constants from (DUP)/(M) with anchor signs s (16, +-1): V'[al,b] = lift of M/b."""
    a = V[:, 0].copy(); D = dup(a); M = M_block(V)
    b = s * np.sqrt(D); V16 = np.zeros((N2, N2), complex)
    for al in range(N2):
        for bpr in range(N2):
            if popc(al & bpr) % 2 == 0 and abs(b[al]) > 1e-9 * np.abs(b).max():
                V16[al, bpr] = M[al, bpr] / b[al]
    Vp = np.zeros((N2, N4), complex)
    for al in range(N2):
        for j in range(N4):
            d = digs(j); bpr = code_u(d % 2); k = code_u(d // 2)
            Vp[al, j] = (-1) ** popc(al & k) * V16[al, bpr]
    return Vp

# ------------------------------------------------------------------ Riemann relations
def B_chi(X, Y, i, j, chi):
    """sum_{t in {0,2}^4} chi(t) X[i+t] Y[j+t]  (X, Y: 256-vectors of level-4 coordinates)."""
    return sum((-1) ** popc(u & chi) * X[add4(i, T2[u])] * Y[add4(j, T2[u])] for u in range(N2))
def S_chi(A, i, j, chi): return B_chi(A, A, i, j, chi)
def instance(i, j, k, m, chi):
    l = sub4(add4(m, m), add4(add4(i, j), k))
    return (i, j, k, l, sub4(m, i), sub4(m, j), sub4(m, k), sub4(m, l), chi)
def riemann3(X1, Y1, U1, V1, X2, Y2, U2, V2, inst):
    i, j, k, l, ip, jp, kp, lp, chi = inst
    return B_chi(X1, Y1, i, j, chi) * B_chi(U1, V1, k, l, chi), \
           B_chi(X2, Y2, ip, jp, chi) * B_chi(U2, V2, kp, lp, chi)
def riemann4(XY, XMY, Q0, Y, X, inst):
    """(4): [sum chi theta_{i+t}(x+y) theta_{j+t}(x-y)] [sum chi Q_{k+t} Q_{l+t}]
            = [sum chi theta_{-i'+t}(y) theta_{j'+t}(y)] [sum chi theta_{k'+t}(x) theta_{l'+t}(x)]."""
    i, j, k, l, ip, jp, kp, lp, chi = inst
    lhs = B_chi(XY, XMY, i, j, chi) * S_chi(Q0, k, l, chi)
    rhs = B_chi(Y, Y, neg4(ip), jp, chi) * B_chi(X, X, kp, lp, chi)
    return lhs, rhs
def reldev(l, r):
    return abs(l - r) / (abs(l) + abs(r))

def dev_scalar(x, y):
    """max relative deviation of y from c*x for the best scalar c (entries with |y| significant)."""
    x = np.asarray(x).flatten(); y = np.asarray(y).flatten()
    m = np.abs(y) > 1e-7 * np.abs(y).max()
    c = (x[m].conj() @ y[m]) / (x[m].conj() @ x[m])
    return np.max(np.abs(y[m] - c * x[m])) / np.max(np.abs(y))

# ------------------------------------------------------------------ Sp_8(Z) generators, Siegel action
def blocks(M): return M[:G, :G], M[:G, G:], M[G:, :G], M[G:, G:]
def siegel(M, tau):
    A, B, C, D = blocks(M); return (A @ tau + B) @ np.linalg.inv(C @ tau + D)
def SpS(): M = np.zeros((2 * G, 2 * G), int); M[:G, G:] = np.eye(G, dtype=int); M[G:, :G] = -np.eye(G, dtype=int); return M
def SpT(B): M = np.eye(2 * G, dtype=int); M[:G, G:] = np.asarray(B, int); return M
def SpD(L): L = np.asarray(L, int); M = np.zeros((2 * G, 2 * G), int); M[:G, :G] = L; M[G:, G:] = np.linalg.inv(L).round().astype(int).T; return M
