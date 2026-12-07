# impl_m4/common.py -- shared numerics for the theta STRUCTURE-CHANGE validation (genus 4).
#
# Conventions (pinned by impl_m3/isogeny_diag2.py = RESEARCH_NOTE 21(d); do not change):
#  * C-R lattice convention: A = C^4/(Omega Z^4 + Z^4); a-cycles = Omega e_i, b-cycles = e_i;
#    period matrix Omega.  Standard kernel K0 = <a_i/2> = <Omega e_i / 2>; validated Hadamard step:
#    Omega -> Omega/2 with level-2 null points  null(tau)_eps = theta[eps/2; 0](0|tau).
#  * Characteristics m = (a;b), a,b half-integral LIFTS.  Canonical reps have entries in {0,1/2}.
#    theta[a;b+beta] = e^{2 pi i a.beta} theta[a;b]  (beta integral),  theta[a+alpha;b] = theta[a;b].
#    So theta[a_lift;b_lift] = sign * theta_canon(ea,eb) with sign = exp(2 pi i (ea/2).beta),
#    beta = b_lift - eb/2  (see canon_of).
#  * Structure change = new symplectic basis [a';b'] = M[a;b], M=[[A,B],[C,D]] in Sp_8(Z):
#    new period  Omega' = (A Om + B)(C Om + D)^{-1}  (classical Siegel action), and the new
#    standard kernel is M.L0 where L0 = {(m;0)} = the m-part of F_2^8 (kernel K0 in A[2] coords).
#  * Classical transformation (T1):  theta[m](0|M.tau) = kappa(M,m) det(C tau + D)^{1/2} theta[M.m](0|tau),
#    kappa an 8th root of unity (branch of the sqrt = analytic continuation from the base tau0 = 2iI;
#    all verification is done branch-free through squares).
import numpy as np, itertools, math

G = 4
def bits(e):            # bit i = coordinate i (impl_m3 convention)
    return tuple((e >> i) & 1 for i in range(G))
BITV = np.array([bits(e) for e in range(1 << G)], dtype=float)   # eps -> 0/1 vector
Hm = np.array([[(-1) ** bin(c & e).count('1') for e in range(1 << G)] for c in range(1 << G)],
              dtype=complex)                                      # Hadamard, H.H = 16 I
EVEN = [m for m in ((bits(e), bits(f)) for e in range(16) for f in range(16))
        if sum(x*y for x, y in zip(*m)) % 2 == 0]                 # 136 even characteristics
FIRST = [(bits(e), (0,)*G) for e in range(16)]                    # first-kind m_eps = (eps/2; 0)
# Base point for kappa pinning: generic (no even constant vanishes -- unlike diagonal periods, where
# every characteristic with a coordinate (1/2;1/2) vanishes because theta_1(2i)=0), fixed once and for
# all.  sqrt(det) branch = principal at TAU0.
_X0 = np.array([[0.37, -0.21, 0.11, 0.05], [-0.21, 0.29, 0.07, -0.13],
                [0.11, 0.07, -0.33, 0.17], [0.05, -0.13, 0.17, 0.23]])
TAU0 = _X0 + 1j*np.diag([2.1, 2.4, 2.7, 3.0])

# ---------------- theta constants ----------------
def _N_for(tau, target=30.0, Nmin=7, Nmax=17):
    lam = float(np.min(np.linalg.eigvalsh(np.imag(tau))))
    return max(Nmin, min(Nmax, int(math.ceil(0.5 + math.sqrt(target/(math.pi*max(lam, 1e-6)))))))

class Period:
    """cached grid for theta evaluation at one period matrix"""
    def __init__(self, tau, N=None):
        self.tau = np.asarray(tau, complex)
        self.N = N or _N_for(self.tau)
        self.grid = np.array(list(itertools.product(range(-self.N, self.N+1), repeat=G)), dtype=float)
        self.Qg = np.einsum('ni,ij,nj->n', self.grid, self.tau, self.grid)
        self.E0 = np.exp(1j*np.pi*self.Qg)
    def lifted(self, a, b):
        """theta[a;b](0|tau), a,b arbitrary half-integral lifts (arrays or tuples, entries k/2)."""
        a = np.asarray(a, float); b = np.asarray(b, float)
        u = self.tau @ a + b
        c = np.exp(1j*np.pi*(a @ (self.tau @ a)) + 2j*np.pi*(a @ b))
        return np.sum(self.E0 * np.exp(2j*np.pi*(self.grid @ u))) * c
    def canon(self, m, N=None):
        return self.lifted(np.array(m[0], float)/2, np.array(m[1], float)/2)
    def canon_all(self, chars):
        return np.array([self.canon(m) for m in chars])

def canon_of(a_lift, b_lift):
    """theta[a_lift;b_lift] = sign * theta_canon(ea,eb).  Returns (ea, eb, sign)."""
    a = np.asarray(a_lift, float) % 1.0
    ea = tuple(int(round(2*x)) % 2 for x in a)
    b = np.asarray(b_lift, float) % 1.0
    eb = tuple(int(round(2*x)) % 2 for x in b)
    beta = np.round(np.asarray(b_lift, float) - np.array(eb, float)/2).astype(int)
    sign = np.exp(2j*np.pi*(np.array(ea, float)/2) @ beta)
    return ea, eb, sign

# ---------------- Sp_8(Z) generators ----------------
def SpS():
    M = np.zeros((8, 8), int); M[:G, G:] = np.eye(G, dtype=int); M[G:, :G] = -np.eye(G, dtype=int); return M
def SpT(B):
    M = np.eye(8, dtype=int); M[:G, G:] = np.asarray(B, int); return M
def SpD(L):
    L = np.asarray(L, int); Li = np.round(np.linalg.inv(L)).astype(int)
    M = np.zeros((8, 8), int); M[:G, :G] = L; M[G:, G:] = Li.T; return M
def blocks(M):
    return M[:G, :G], M[:G, G:], M[G:, :G], M[G:, G:]
def siegel_act(M, tau):
    A, B, C, D = blocks(M)
    return (A @ tau + B) @ np.linalg.inv(C @ tau + D)
def detCD(M, tau):
    A, B, C, D = blocks(M)
    return np.linalg.det(C @ tau + D)

def sample_tau(seed, lo=1.5, hi=3.0, Xhi=0.4):
    r = np.random.default_rng(seed)
    A = r.uniform(-Xhi, Xhi, (G, G)); X = (A + A.T)/2          # SYMMETRIC real part
    return X + 1j*np.diag(r.uniform(lo, hi, G))

def rel(x, y):
    """max relative deviation of y from a*x (best scalar a), impl_m3 style"""
    m = np.abs(x) > 1e-8*np.max(np.abs(x))
    c = (y[m] @ x.conjugate()[m])/(x[m] @ x.conjugate()[m])
    return np.max(np.abs(y[m]-c*x[m]))/np.max(np.abs(y[m]))

def mu8_dev(z):
    """distance of z to the nearest 8th root of unity, relative"""
    return abs(np.exp(1j*np.pi/4*np.round(np.angle(z)/(np.pi/4))) - z)
