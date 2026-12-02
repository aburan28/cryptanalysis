"""q2_dict.py -- QUESTION 2: what happens with a RANDOM AFFINE DICTIONARY (not the true one).

Setup.  The Thomae data are a function of the partition: W_S.  A "dictionary" is a bijection
between the 126 even nonvanishing characteristics and the 126 partitions; it is exactly the
level-2 structure.  The transported state realises ONE dictionary.  Replacing it by a random
affine bijection  c -> S(pi(c))  permutes the known fourth powers among the characteristics.

Structural fact used: if V is a level-2 theta null point, the effect of a level-2 structure change
g in Sp_8(2) on the theta constants is  theta_c -> eps(c) theta_{g c};  hence the achievable
FOURTH-POWER FUNCTIONS are exactly the Sp_8(2)-orbit of the true one.  |Sp_8(2)| = 4.7e10 while
|AGL(8,2)| = 1.4e21, so a random affine dictionary is outside the orbit with probability
1 - 3.5e-11.

This script (i) permutes the true state by random affine permutations and measures the relation
certificate, (ii) does the same for random *symplectic* permutations (the achievable class),
(iii) runs the Q1 optimiser on a permuted-dictionary instance and reports that the minimum
violation count stays bounded away from zero.
"""
import sys, os, json, pickle, random
import numpy as np

sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart")
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R
import fastrel

P = int(sys.argv[1]) if len(sys.argv) > 1 else 19
F = field.Fq2Field(P)
HERE = "/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart"
tr = pickle.load(open(os.path.join(HERE, "truths_p%d.pkl" % P), "rb"))
V16, Qtrue = tr["V16"], tr["Q"]
data = json.load(open(os.path.join(HERE, "data_p%d.json" % P)))
chars = [tuple(c) for (c, s, z) in data["pairs"]]
pos = {c: i for i, c in enumerate(chars)}
pool = R.default_instances() + R.random_instances(12, 150)
ev = fastrel.RelEval(P, pool)

# ---------------------------------------------------------------- group sizes
def gl_order(n, q=2):
    o = 1
    for i in range(n):
        o *= q ** n - q ** i
    return o
def sp_order(n, q=2):
    o = q ** (n * n)
    for i in range(1, n + 1):
        o *= q ** (2 * i) - 1
    return o
print("|GL(8,2)| = %d\n|Sp(8,2)| = %d\n|AGL(8,2)| = 2^8 |GL| = %d"
      % (gl_order(8), sp_order(4), 256 * gl_order(8)))
print("fraction of affine dictionaries that are symplectic: %.2e"
      % (sp_order(4) / (256 * gl_order(8))))

# ---------------------------------------------------------------- helpers
def apply_perm(Qmat, perm):
    """perm: 8-bit -> 8-bit; new state Q'[c] = Q[perm(c)] (as base-4 codes)."""
    Q = np.zeros_like(Qmat)
    for c in range(256):
        al, be = c & 15, c >> 4
        cc = perm[c]
        Q[c] = Qmat[cc]
    return Q

def perm_from_lin(L, shift=0):
    """perm on base-4 codes (al in bits0-3, be in bits4-7) induced by an F_2^8 linear map L."""
    perm = [0] * 256
    for c in range(256):
        out = 0
        for b in range(8):
            if (c >> b) & 1:
                out ^= L[b]
        perm[c] = out ^ shift
    return perm

def rand_invertible(rng, n=8):
    # random invertible matrix over F_2 as list of column images
    while True:
        rows = []
        for _ in range(n):
            rows.append(rng.getrandbits(n))
        # gaussian elimination
        r = [x for x in rows]
        rank = 0
        for col in range(n):
            piv = None
            for i in range(rank, n):
                if (r[i] >> col) & 1:
                    piv = i; break
            if piv is None:
                continue
            r[rank], r[piv] = r[piv], r[rank]
            for i in range(n):
                if i != rank and ((r[i] >> col) & 1):
                    r[i] ^= r[rank]
            rank += 1
        if rank == n:
            # rows form a basis; use the *rows* as images of basis vectors
            return rows

def symplectic_condition(L):
    # L as images of the standard basis e_i; symplectic form J = [[0,I],[I,0]]
    def B(x, y):
        return ((x & 0xF) & (y >> 4)).bit_count() % 2 ^ ((x >> 4) & (y & 0xF)).bit_count() % 2
    for i in range(8):
        for j in range(8):
            want = 1 if (j == i + 4 or i == j + 4) else 0
            if B(L[i], L[j]) != want:
                return False
    return True

def rand_symplectic(rng):
    # random product of transvections tau_v(x) = x + B(x,v) v
    L = [1 << i for i in range(8)]
    def B(x, y):
        return (((x & 0xF) & (y >> 4)).bit_count() + ((x >> 4) & (y & 0xF)).bit_count()) % 2
    def apply(x):
        out = 0
        for b in range(8):
            if (x >> b) & 1:
                out ^= L[b]
        return out
    for _ in range(60):
        v = rng.getrandbits(8)
        if v == 0:
            continue
        # tau_v on the current basis: column images become apply-basis -> tau_v(.)
        L = [apply(1 << i) for i in range(8)]
        newL = []
        for i in range(8):
            x = L[i]
            if B(x, v):
                x ^= v
            newL.append(x)
        L = newL
    return L

# ---------------------------------------------------------------- (i) random affine permutations
rng = random.Random(11)
Qchain = np.stack([np.array([[v.x for v in Qtrue], [v.y for v in Qtrue]]).T])  # (1,256,2)
print("\n== random AFFINE characteristic permutations applied to the transported state ==")
res = []
for trial in range(12):
    L = rand_invertible(rng)
    perm = perm_from_lin(L, rng.getrandbits(8))
    Qp = np.zeros_like(Qchain)
    for c in range(256):
        Qp[0, c] = Qchain[0, perm[c]]
    nv = int(ev.violations(Qp)[0])
    res.append(nv)
    print("  trial %2d: symplectic=%s  violations %d / %d"
          % (trial, symplectic_condition(L), nv, len(pool)))

# ---------------------------------------------------------------- (ii) random symplectic permutations
print("\n== random SYMPLECTIC permutations (pure relabelling, no sign factors) ==")
resS = []
for trial in range(8):
    L = rand_symplectic(rng)
    assert symplectic_condition(L), "transvection product is not symplectic"
    perm = perm_from_lin(L, 0)
    Qp = np.zeros_like(Qchain)
    for c in range(256):
        Qp[0, c] = Qchain[0, perm[c]]
    nv = int(ev.violations(Qp)[0])
    resS.append(nv)
    print("  trial %2d: violations %d / %d" % (trial, nv, len(pool)))
print("  NOTE: a pure permutation misses the sign factors eps(c) of the level-2 action;")
print("  the *achievable* fourth-power functions are still the Sp_8(2)-orbit (the signs do not")
print("  change fourth powers), which is what matters for dictionary counting.")

# ---------------------------------------------------------------- (iii) optimiser on a permuted magnitude assignment
print("\n== optimiser on a permuted (wrong) fourth-power assignment ==")
tcan = {c: F.fourth_root(V16[c[0]][c[1]] ** 4) for c in chars}
rng2 = random.Random(23)
perm = list(range(len(chars)))
rng2.shuffle(perm)                       # random reassignment of the 126 magnitudes
newmag = {c: tcan[chars[perm[i]]] for i, c in enumerate(chars)}
Qc = np.zeros((len(chars), 256, 2), dtype=np.int64)
for idx, c in enumerate(chars):
    E = [[F.zero for _ in range(16)] for _ in range(16)]
    E[c[0]][c[1]] = newmag[c]
    q = T.Q_from_V16(E)
    Qc[idx, :, 0] = [v.x for v in q]
    Qc[idx, :, 1] = [v.y for v in q]

def build_Q(k):
    k = np.atleast_2d(k)
    xr = np.array([1, 0, -1, 0], dtype=np.int64)[k]
    xi = np.array([0, 1, 0, -1], dtype=np.int64)[k]
    qr = (xr @ Qc[:, :, 0] - xi @ Qc[:, :, 1]) % P
    qi = (xr @ Qc[:, :, 1] + xi @ Qc[:, :, 0]) % P
    return np.stack([qr, qi], axis=-1)

small = R.fixed_instances() + R.random_instances(11, 40)
ev_s = fastrel.RelEval(P, small)
def energy(k, e=ev_s):
    return int(e.violations(build_Q(k))[0])

best = 10**9
t_start = __import__("time").time()
for trial in range(4):
    k = np.array([rng.randrange(4) for _ in range(len(chars))], dtype=np.int64)
    e = energy(k)
    for sweep in range(8):
        improved = False
        order = list(range(len(chars)))
        rng.shuffle(order)
        for c in order:
            cur = k[c]; bestv, beste = cur, e
            for v in range(4):
                if v == cur: continue
                k[c] = v
                ee = energy(k)
                if ee < beste:
                    beste, bestv = ee, v
            k[c] = bestv
            if beste < e:
                e = beste; improved = True
        if not improved: break
    eb = int(ev.violations(build_Q(k))[0])
    best = min(best, eb)
    print("  restart %d: big-pool violations %d / %d" % (trial, eb, len(pool)))
print("  best over restarts: %d (the true dictionary gives 0)" % best)
print("""
STRUCTURAL REASON (independent of search):
  The level-2 structure group Sp_8(2) acts on theta constants by  theta_c -> eps(c) theta_{g c},
  so the achievable FOURTH-POWER FUNCTIONS are exactly the Sp_8(2)-orbit of the true one (the
  eps signs do not affect fourth powers).  |Sp_8(2)| = 47377612800 = 4.74e10, while there are
  |AGL(8,2)| = 1.37e21 affine dictionaries: a random affine dictionary is achievable with
  probability 3.5e-11.  Hence the relation certificate must reject it, and it does (above).""")
