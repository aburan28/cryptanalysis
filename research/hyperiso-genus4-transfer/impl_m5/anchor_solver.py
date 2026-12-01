# Per-step anchor solver over C: given the TRUE domain V (random tau), compute (DUP) and (M),
# then determine the 16 anchor signs by brute force (2^16) against the codomain's quartic
# relations (correct characters, MIXED instances), using only the codomain data. Truth known.
import numpy as np, itertools as it, sys
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_m5")
from theta_core import *
def popc(x): return bin(x).count('1')
def enc(b): return sum((b[k]%4)*4**k for k in range(4))
def digs(k4): return tuple((k4//(4**k))%4 for k in range(4))
def lift_sign(al, kdiv): return (-1)**popc(al & kdiv)
tau = sample_tau(404)
Q = lvl4_null(tau, 4, N=9); V = V_full_from_Q(Q, 4)
a = V[:,0].copy()
D = dup_col0(a, 4); M = M_block(V, 4)
Vp_dir = theta22(tau/2, 4, N=8)           # ground truth
# codomain Q' as an affine function of the 16 anchor signs eps (b_al = eps_al*sqrt(D_al)):
#   V'[al,bpr] = M[al,bpr]/b_al  (even support),  Q'[k4] = sum_al lift_sign(al,kdiv) V'[al,bpr(k4)]
sqrtD = np.sqrt(D)
r_al = np.arange(16)
# matrix W[k4, al] = lift_sign(al,kdiv(k4)) * M[al,bpr(k4)]/sqrtD[al] if even support else 0
W = np.zeros((256,16), complex)
for k4 in range(256):
    bpr = sum(((k4//(4**k))%4 & 1)<<k for k in range(4)); kdiv = sum((((k4//(4**k))%4)//2)<<k for k in range(4))
    for al in range(16):
        if popc(al & bpr)%2 == 0 and abs(sqrtD[al]) > 1e-12:
            W[k4, al] = lift_sign(al, kdiv)*M[al,bpr]/sqrtD[al]
E = np.array(list(it.product([1,-1], repeat=16)))        # (65536, 16)
Qc = E @ W.T                                              # (65536, 256)
# mixed nontrivial-chi instances, non-degenerate on the TRUE codomain
Qtrue = np.zeros(256, complex)
for k4 in range(256):
    bpr = sum(((k4//(4**k))%4 & 1)<<k for k in range(4)); kdiv = sum((((k4//(4**k))%4)//2)<<k for k in range(4))
    for al in range(16): Qtrue[k4] += lift_sign(al,kdiv)*Vp_dir[al,bpr]
T2 = [enc([2*((t>>k)&1) for k in range(4)]) for t in range(16)]
def add4(x,y): return sum((((x//(4**k))%4)+((y//(4**k))%4))%4*4**k for k in range(4))
rng = np.random.default_rng(5)
def S(Qv, i, j, chi):     # vectorized over candidates (axis 0) or single
    tot = np.zeros(Qv.shape[0], complex) if Qv.ndim==2 else 0j
    for t in T2:
        sgn = (-1)**sum(((t//(4**k))%4)//2*((chi>>k)&1) for k in range(4))
        tot = tot + sgn*Qv[..., add4(i,t)]*Qv[..., add4(j,t)]
    return tot
inst = []
while len(inst) < 40:
    m = rng.integers(0,256); i = rng.integers(0,256); j = rng.integers(0,256); k = rng.integers(0,256)
    l = add4(add4(m,m), (-1)*0)  # placeholder
    # digit-wise 2m - i - j - k
    l = sum(((2*((m//(4**d))%4) - ((i//(4**d))%4) - ((j//(4**d))%4) - ((k//(4**d))%4))%4)*4**d for d in range(4))
    chi = int(rng.integers(1,16))     # NONTRIVIAL
    ip = sum((((m//(4**d))%4)-((i//(4**d))%4))%4*4**d for d in range(4)); jp = sum((((m//(4**d))%4)-((j//(4**d))%4))%4*4**d for d in range(4))
    kp = sum((((m//(4**d))%4)-((k//(4**d))%4))%4*4**d for d in range(4)); lp = sum((((m//(4**d))%4)-((l//(4**d))%4))%4*4**d for d in range(4))
    l0 = S(Qtrue,i,j,chi)*S(Qtrue,k,l,chi); r0 = S(Qtrue,ip,jp,chi)*S(Qtrue,kp,lp,chi)
    if abs(l0) > 1e-8 and abs(r0) > 1e-8: inst.append((i,j,k,l,ip,jp,kp,lp,chi))
viol = np.zeros(65536)
for (i,j,k,l,ip,jp,kp,lp,chi) in inst:
    lhs = S(Qc,i,j,chi)*S(Qc,k,l,chi); rhs = S(Qc,ip,jp,chi)*S(Qc,kp,lp,chi)
    viol += np.abs(lhs-rhs)**2/(np.abs(lhs)+np.abs(rhs)+1e-30)**2
sol = np.where(viol < 1e-10)[0]
print("instances: %d ; candidates with zero violation: %d (expect 2: the truth and its global -)" % (len(inst), len(sol)))
# the truth's sign pattern
eps_true = np.sign(Vp_dir[:,0].real/np.sqrt(D).real + 1e-300*Vp_dir[:,0].imag)
eps_true = np.array([1 if (Vp_dir[al,0]/sqrtD[al]).real > 0 else -1 for al in range(16)])
idx_true = int(np.sum((eps_true < 0)[::-1].astype(int) * 2**np.arange(16)))
print("truth pattern index among solutions:", idx_true in set(sol.tolist()), "; its violation: %.2e" % viol[idx_true])
if len(sol) <= 4:
    for s in sol: print("   solution", s, "== truth" if s == idx_true else "== -truth" if s == (65535 - idx_true) else "(other)")
# structure of the solution set: pairwise products eps_al*eps_al' constant across solutions?
S = E[sol]                      # (2048, 16) of +-1
prod_const = np.ones((16,16), bool)
for p in range(16):
    for q2 in range(16):
        pr = S[:,p]*S[:,q2]
        prod_const[p,q2] = np.all(pr == pr[0])
det_pairs = [(p,q2) for p in range(16) for q2 in range(p+1,16) if prod_const[p,q2]]
print("pairs with DETERMINED relative sign: %d of 120" % len(det_pairs))
# the determined-partition: rows connected by determined pairs
import collections
parent = list(range(16))
def find(x):
    while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
    return x
for p,q2 in det_pairs: parent[find(p)] = find(q2)
blocks = collections.defaultdict(list)
for al in range(16): blocks[find(al)].append(al)
print("blocks of rows with mutually determined relative signs:", sorted(blocks.values(), key=lambda b: b[0]))
# is the solution set a coset (closed under XOR of differences)?
diffs = set()
base = sol[0]
for s in sol: diffs.add(int(s) ^ int(base))
closed = all((d1 ^ d2) in diffs for d1 in list(diffs)[:50] for d2 in list(diffs)[:50])
print("solution set is a coset of a subgroup (checked on a sample):", closed, "; size", len(diffs))
# generators of the subgroup
gens = []
H = set([0])
for d in sorted(diffs):
    if d not in H:
        gens.append(d); H |= {h ^ d for h in list(H)}
print("subgroup generators (as bit patterns of flippable rows):", [format(g,'016b') for g in gens])
