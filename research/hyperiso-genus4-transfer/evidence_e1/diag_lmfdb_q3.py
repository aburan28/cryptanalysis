# Exact count of hyperelliptic genus-4 curves over F_3 up to F_3-isomorphism (canonical branch form), vs LMFDB sum(hyp_count).
import numpy as np, csv, math
from itertools import product
q = 3
# all monic polynomials of degree 9 and 10 over F_3 as coefficient arrays (low->high), squarefree filter via numpy gcd-free method:
# squarefree iff gcd(f, f') = 1.  We implement a vectorised Euclidean algorithm with masks.
def all_monic(deg):
    n = q ** deg
    idx = np.arange(n, dtype=np.int64)
    co = np.zeros((n, deg + 1), dtype=np.int64)
    for k in range(deg):
        co[:, k] = (idx // q ** k) % q
    co[:, deg] = 1
    return co
def vgcd1(co):
    n = co.shape[0]; deg = co.shape[1] - 1
    A = co.copy()
    d = np.full(n, deg, dtype=np.int64)                     # degree of A
    B = np.zeros_like(A)
    # derivative
    for k in range(1, deg + 1): B[:, k - 1] = (A[:, k] * k) % q
    db = np.full(n, deg - 1, dtype=np.int64)
    alive = np.ones(n, dtype=bool)
    for _ in range(deg + 1):
        # make B monic where alive (B != 0), then A = A - (lc(A)/lc(B)) x^(d-db) B ; swap
        lcB = B[np.arange(n), db]
        nonzero = alive & (lcB != 0) & (B != 0).any(axis=1)
        inv = np.ones(n, dtype=np.int64); inv[nonzero] = pow(int(lcB[nonzero]), -1, q) if False else np.array([pow(int(v), -1, q) for v in lcB])
        Bm = (B * inv[:, None]) % q
        lcA = A[np.arange(n), d]
        shift = d - db
        fac = (lcA * inv) % q
        for s in range(deg + 1):
            m = nonzero & (shift == s)
            if m.any():
                A[m, s:] = (A[m, s:] - fac[m, None] * Bm[m, :deg + 1 - s]) % q
        # new degree of A: highest nonzero
        nz = (A != 0)
        dnew = np.where(nz.any(axis=1), deg - np.argmax(nz[:, ::-1], axis=1), -1)
        # if A == 0 -> gcd is B (nontrivial iff db >= 1); if dnew < db -> gcd = B
        done_zero = alive & (dnew < 0)
        done_small = alive & (dnew >= 0) & (dnew < db)
        alive &= ~(done_zero | done_small)
        if not alive.any(): break
        A, B = B, A; d, db = db, dnew
    # after loop: gcd = B (monic-ized).  squarefree iff gcd is a constant (db == 0 and B nonzero) -> check B has only constant term
    g = B.copy()
    res = ~(g[:, 1:] != 0).any(axis=1) & (g[:, 0] != 0)
    return res
res = {}
for deg in (9, 10):
    co = all_monic(deg)
    sf = vgcd1(co)
    print("deg %d: %d monic polys, %d squarefree (expected %d)" % (deg, len(co), sf.sum(), q ** deg - q ** (deg - 1)))
    res[deg] = co[sf]
# canonical branch form of degree 10
def branch_forms(co9, co10):
    F9 = np.zeros((len(co9), 11), dtype=np.int64); F9[:, :10] = co9; F9[:, 10] = 0      # Z * homogenised f (f(X/Z) Z^9)
    # careful: co is low->high in X; homogenised: sum_k c_k X^k Z^(9-k) -> degree in X = k; multiply by Z -> degree 10 in (X,Z) with Z-power 10-k
    F10 = np.zeros((len(co10), 11), dtype=np.int64); F10[:, :] = co10                   # g(X/Z) Z^10: X^k Z^(10-k)
    return np.vstack([F9, F10])
F = branch_forms(res[9], res[10])   # F[:, k] = coefficient of X^k Z^(10-k)
N = len(F)
# check on a sample that the numpy squarefree test agrees with sage
from sage.all import GF, PolynomialRing
R = PolynomialRing(GF(q), 'x'); rng = np.random.default_rng(1)
ok = True
for i in rng.integers(0, len(res[9]), size=300):
    f = R(list(res[9][i])); ok &= (f.gcd(f.derivative()).degree() == 0)
allm = all_monic(9); sfa = vgcd1(allm)
for i in rng.integers(0, len(allm), size=300):
    f = R(list(allm[i])); ok &= ((f.gcd(f.derivative()).degree() == 0) == bool(sfa[i]))
print("numpy squarefree test agrees with Sage on 600 random polys:", ok)
mats = [(a, b, c, d) for a in range(q) for b in range(q) for c in range(q) for d in range(q) if (a * d - b * c) % q != 0]
binom = [[math.comb(n, k) % q for k in range(n + 1)] for n in range(11)]
def binpow(a, b, n):        # (aX + bZ)^n as list of coeffs of X^k Z^(n-k)
    return [(binom[n][k] * pow(a, k, q) * pow(b, n - k, q)) % q for k in range(n + 1)]
best = None
codes = []
for (a, b, c, d) in mats:
    Fp = np.zeros((N, 11), dtype=np.int64)
    for k in range(11):
        u = binpow(a, b, k); v = binpow(c, d, 10 - k)      # (aX+bZ)^k (cX+dZ)^(10-k): X^k Z^(10-k) under F's term X^k Z^(10-k)
        conv = np.zeros(11, dtype=np.int64)
        for i in range(k + 1):
            for j in range(11 - k):
                conv[i + j] = (conv[i + j] + u[i] * v[j]) % q
        Fp += F[:, k][:, None] * conv[None, :]
    Fp %= q
    # normalise by the lowest-degree nonzero coefficient
    lead = np.array([next(j for j in range(11) if row[j] else 0) for row in Fp]) if False else None
    firstnz = np.argmax(Fp != 0, axis=1)
    lc = Fp[np.arange(N), firstnz]
    inv = np.array([pow(int(v), -1, q) for v in lc])
    Fn = (Fp * inv[:, None]) % q
    code = (Fn * (q ** np.arange(11))).sum(axis=1)
    codes.append(code)
codes = np.stack(codes)
canon = codes.min(axis=0)
keys, counts = np.unique(canon, return_counts=True)
print("distinct canonical branch forms (= F_3-isomorphism classes of hyperelliptic genus-4 curves):", len(keys))
# curves having an odd-degree model vs only even-degree
n_odd = len(res[9]); canon_odd = set(np.unique(canon[:n_odd])); canon_even = set(np.unique(canon[n_odd:]))
print("curves with a rational Weierstrass point (odd-degree model):", len(canon_odd), "| only even-degree models:", len(canon_even - canon_odd))
# LMFDB
rows = [r for r in csv.DictReader(open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv'), delimiter='\t') if r['g'] == '4' and r['q'] == '3']
hyp = sum(int(r['hyp_count']) for r in rows if r['hyp_count'] != '\\N'); jac = sum(int(r['jacobian_count']) for r in rows if r['jacobian_count'] != '\\N')
print("LMFDB (g=4,q=3): classes %d, sum hyp_count = %d, sum jacobian_count = %d" % (len(rows), hyp, jac))
