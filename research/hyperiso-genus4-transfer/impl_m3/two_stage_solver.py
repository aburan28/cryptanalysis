# Two-stage START sign solver over C (truth known), vectorized over candidates.
# Stage 1 (per class beta): find zeta in mu_4^8 for the nonzero constants V[al,beta] (al _|_ beta)
#   such that the PURE-CLASS instances (all indices == beta mod 2, m even, nontrivial chi) hold.
#   Expect a solution coset of size 2^(#rows) (row-sign blind).
# Stage 2: assemble Q = sum_al sigma_al * (class values) with 16 row signs sigma; the MIXED instances
#   pin sigma (2^16 brute force).  Certificate: full relations + J = 0.
exec(open("flip_test2.py").read().split("cands = []")[0])
import itertools as it
def enc(b): return sum(b[k]*4**k for k in range(4))
def digs(k4): return tuple((k4//(4**k))%4 for k in range(4))
# truth magnitudes on base (digits 0/1) entries
base = {}
for al in range(16):
    for k4 in range(256):
        d = digs(k4)
        if all(x in (0,1) for x in d):
            base[(al, sum(d[k]<<k for k in range(4)))] = V[al][d]     # (al, beta) -> complex value
def perp(al, beta): return (bin(al & beta).count('1') % 2) == 0
def liftsign(al, kdiv): return (-1)**bin(al & kdiv).count('1')
# pure-class instances (nontrivial chi, m even, all indices in class beta)
rngI = np.random.default_rng(33)
def class_instances(beta, n=120):
    out = []
    bt = tuple((beta>>k)&1 for k in range(4))
    for _ in range(n):
        m = tuple(2*int(x) for x in rngI.integers(0,2,4))
        i,j,k = (tuple((int(x) & ~1) | bt[dd] for dd, x in enumerate(rngI.integers(0,4,4))) for _ in range(3))
        l = tuple((2*m[dd]-i[dd]-j[dd]-k[dd])%4 for dd in range(4))
        chi = tuple(int(x) for x in rngI.integers(0,2,4))
        if not any(chi): continue
        ip = tuple((m[dd]-i[dd])%4 for dd in range(4)); jp = tuple((m[dd]-j[dd])%4 for dd in range(4))
        kp = tuple((m[dd]-k[dd])%4 for dd in range(4)); lp = tuple((m[dd]-l[dd])%4 for dd in range(4))
        out.append((i,j,k,l,ip,jp,kp,lp,chi))
    return out
T2t = T2
def chi_sign(t, chi): return (-1)**sum((t[k]//2)*chi[k] for k in range(4))
# ---------- Stage 1 ----------
MU4 = np.array([1, 1j, -1, -1j])
stage1 = {}     # beta -> (list of candidate zeta-vectors (8), rows list)
for beta in range(16):
    rows = [al for al in range(16) if perp(al, beta) and abs(base.get((al, beta), 0)) > 1e-9]
    if len(rows) == 0: stage1[beta] = (np.zeros((1,0)), []); continue
    mags = np.array([base[(al, beta)]/abs(base[(al, beta)]) for al in rows])   # unit phases of truth (for magnitudes only)
    mags_abs = np.array([abs(base[(al, beta)]) for al in rows])
    # candidates: zeta in mu_4^r
    r = len(rows)
    cands = np.array(list(it.product(range(2), repeat=r)))        # (2^r, r): i-bits only, signs deferred to stage 2
    vals = (1j**cands) * mags_abs[None, :]                          # (2^r, r) complex, sign +1
    # Q restricted to class beta: for each lift k4 with k4 mod 2 == beta: Q[k4] = sum_rows liftsign(al,kdiv)*val
    k4s = [k4 for k4 in range(256) if sum(((k4//(4**k))%4 & 1)<<k for k in range(4)) == beta]
    L = np.array([[liftsign(al, sum((((k4//(4**k))%4)//2)<<k for k in range(4))) for al in rows] for k4 in k4s])   # (256_beta, r)
    Qc = vals @ L.T                                                 # (4^r, #k4s)
    idx = {k4: n for n, k4 in enumerate(k4s)}
    insts = class_instances(beta)
    # keep instances non-degenerate on the truth
    good = []
    for inst in insts:
        i,j,k,l,ip,jp,kp,lp,chi = inst
        def S(Qv, a, b):          # Qv tuple-keyed (Q0)
            return sum(chi_sign(t, chi)*Qv[tuple((a[dd]+t[dd])%4 for dd in range(4))]*Qv[tuple((b[dd]+t[dd])%4 for dd in range(4))] for t in T2t)
        l0 = S(Q0, i, j)*S(Q0, k, l); r0 = S(Q0, ip, jp)*S(Q0, kp, lp)
        if abs(l0) > 1e-6 and abs(r0) > 1e-6: good.append(inst)
    def Svec(Qv, a, b):
        tot = np.zeros(Qv.shape[0], dtype=complex)
        for t in T2t:
            tot += chi_sign(t, chi)*(Qv[:, idx[enc(tuple((a[dd]+t[dd])%4 for dd in range(4)))]]*Qv[:, idx[enc(tuple((b[dd]+t[dd])%4 for dd in range(4)))]])
        return tot
    viol = np.zeros(Qc.shape[0])
    for inst in good:
        i,j,k,l,ip,jp,kp,lp,chi = inst
        lhs = Svec(Qc,i,j)*Svec(Qc,k,l); rhs = Svec(Qc,ip,jp)*Svec(Qc,kp,lp)
        viol += np.abs(lhs-rhs)**2/np.abs(lhs + 1e-30)**2
    ok = np.where(viol < 1e-12)[0]
    # truth check: the truth zeta (unit phase of truth) should be among the solutions
    truth_b = np.array([int(np.round(np.angle(base[(al,beta)]/abs(base[(al,beta)]))/(np.pi/2)))%2 for al in rows])   # i-bit of the truth
    in_ok = any((cands[t] == truth_b).all() for t in ok.tolist())
    stage1[beta] = (cands[ok] if len(ok) else np.zeros((0,r)), rows)
    print("class beta=%2d: rows %2d, %3d good inst, %5d cands, %4d solutions, truth i-bits among them: %s" % (
        beta, r, len(good), len(cands), len(ok), in_ok))
np.save("stage1.npy", stage1, allow_pickle=True)
