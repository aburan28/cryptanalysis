# Finite-field walk over F_{19^2}: certified start -> standard-kernel steps, anchors solved per step
# by 2^16 brute force against the codomain's own Riemann relations (vectorized mod q).
import sys, pickle, time, itertools as it, numpy as np
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R, schottky as SCH
from step import a_from_V16, dup_Vp2, M_block
P = 19; F = field.Fq2Field(P)
st = pickle.load(open("start_F19.pkl","rb")); V16 = st["V16"]
def to_xy(v): return (v.x, v.y)                    # F_{q^2} element as int pair
def mul_xy(a, b): return ((a[0]*b[0]-a[1]*b[1]) % P, (a[0]*b[1]+a[1]*b[0]) % P)
def inv_xy(a):
    n = (a[0]*a[0]+a[1]*a[1]) % P; ni = pow(n, P-2, P); return (a[0]*ni % P, (-a[1])*ni % P)
# ---- anchor solver: candidates eps in {+-1}^16 ; Q'[k4] = sum_al eps_al * W[k4,al]
E = np.array(list(it.product([1,-1], repeat=16)), dtype=np.int64)        # (65536,16)
def solve_anchors(Wxy, insts, max_solutions=8):
    """Wxy: (256,16) pairs. Returns the list of eps-patterns (as index into E) with zero violation."""
    Wx = np.array([[w[0] for w in row] for row in Wxy], dtype=np.int64)   # (256,16)
    Wy = np.array([[w[1] for w in row] for row in Wxy], dtype=np.int64)
    Qx = (E @ Wx.T) % P; Qy = (E @ Wy.T) % P                                # (65536,256)
    def S(i, j, chi):
        sx = np.zeros(65536, dtype=np.int64); sy = np.zeros(65536, dtype=np.int64)
        for u in range(16):
            t = T.code2(u); sgn = -1 if T.dot_parity(u, chi) else 1
            ax = Qx[:, T.add4(i,t)]; ay = Qy[:, T.add4(i,t)]; bx = Qx[:, T.add4(j,t)]; by = Qy[:, T.add4(j,t)]
            px = (ax*bx - ay*by) % P; py = (ax*by + ay*bx) % P
            sx = (sx + sgn*px) % P; sy = (sy + sgn*py) % P
        return sx, sy
    viol = np.zeros(65536, dtype=bool)
    for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
        if chi == 0: continue
        ax, ay = S(i,j,chi); bx, by = S(k,l,chi); cx, cy = S(ip,jp,chi); dx, dy = S(kp,lp,chi)
        lx = (ax*bx-ay*by) % P; ly = (ax*by+ay*bx) % P
        rx = (cx*dx-cy*dy) % P; ry = (cx*dy+cy*dx) % P
        nz = (lx | ly) != 0
        viol |= (nz & ((lx != rx) | (ly != ry)))
    return np.where(~viol)[0]
def step(V16, insts):
    a = a_from_V16(V16)
    Vp2 = dup_Vp2(a); M = M_block(V16)
    # W[k4, al] = liftsign * M[al,bpr]/b_al, b_al = a chosen sqrt of Vp2[al][0]
    b = []
    for al in range(16):
        r = F.sqrt(Vp2[al][0])
        if r is None: raise ValueError("anchor square nonsquare in F_{q^2} at row %d" % al)
        b.append(r)
    W = [[None]*16 for _ in range(256)]
    for k4 in range(256):
        bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
        for al in range(16):
            if T.parity(al, bpr) == 0 and b[al] != 0:
                v = M[al][bpr] / b[al]
                W[k4][al] = to_xy(v if not T.dot_parity(al, kdiv) else -v)
            else:
                W[k4][al] = (0,0)
    sols = solve_anchors(W, insts)
    if len(sols) == 0: return None, 0
    eps = E[sols[0]]
    Vp16 = [[F.zero]*16 for _ in range(16)]
    for al in range(16):
        bal = b[al] if eps[al] == 1 else -b[al]
        for bpr in range(16):
            if T.parity(al, bpr) == 0 and b[al] != 0:
                Vp16[al][bpr] = M[al][bpr] / bal
    return Vp16, len(sols)
insts = R.random_instances(11, 60)
print("start: J == 0 ? %s" % (SCH.J_of(V16)[0] == 0))
V = V16
t0 = time.time()
for s in range(6):
    Vp, nsol = step(V, insts)
    if Vp is None:
        print("step %d: NO consistent anchor pattern" % s); break
    Qp = T.Q_from_V16(Vp)
    summ = R.checker(Qp, R.random_instances(23+s, 200))
    J = SCH.J_of(Vp)[0]
    nz = sum(1 for al in range(16) for be in range(16) if Vp[al][be] != 0)
    print("step %d: %d anchor solutions (2^%.1f); codomain relations: %d violations / %d; J == 0 ? %s ; nonzero constants %d  [%.1fs]" % (
        s+1, nsol, np.log2(max(nsol,1)), summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], J == 0, nz, time.time()-t0))
    V = Vp
