# Equivariance test with the validated step functions: flip domain row al0 (V[al0,:] -> -V[al0,:]),
# re-run (DUP)/(M) with the SAME anchor signs s_al, compare the codomain V' row by row.
import numpy as np, sys
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_m5")
from theta_core import *
def step_V(V, s_al):
    a = V[:, 0].copy()
    n = 16
    D = np.array([sum(a[e]*a[al ^ e] for e in range(n)) for al in range(n)])        # DUP at bpr=0
    M = np.array([[sum(V[(al ^ e), bpr]*V[e, bpr] for e in range(n)) for bpr in range(n)] for al in range(n)])
    b = s_al*np.sqrt(D)
    Vp = np.zeros((16,16), complex)
    for al in range(n):
        for bpr in range(n):
            if popc(al & bpr) % 2 == 0 and abs(b[al]) > 1e-8*np.max(np.abs(b)):
                Vp[al, bpr] = M[al, bpr]/b[al]
    return Vp
tau = sample_tau(303)
Q = lvl4_null(tau, 4, N=9); V = V_full_from_Q(Q, 4)
Vp_dir = theta22(tau/2, 4, N=8)
# true anchor signs from the direct codomain
a = V[:,0].copy(); D = np.array([sum(a[e]*a[al ^ e] for e in range(16)) for al in range(16)])
s_true = np.sign(Vp_dir[:,0].real/np.sqrt(D).real) if np.all(np.abs(np.sqrt(D).imag) < 1e-9) else Vp_dir[:,0]/np.sqrt(D)
s_true = s_true/np.abs(s_true)
Vp_true = step_V(V, s_true)
print("step from true domain reproduces direct codomain: dev = %.2e" % (float(np.max(np.abs(Vp_true - Vp_dir)))/float(np.max(np.abs(Vp_dir)))))
for al0 in (0, 5, 11):
    Vf = V.copy(); Vf[al0,:] = -Vf[al0,:]
    Vp_fake = step_V(Vf, s_true)
    # per-row ratio to the direct codomain
    report = []
    for al in range(16):
        idx = [bpr for bpr in range(16) if popc(al & bpr)%2 == 0 and abs(Vp_dir[al,bpr]) > 1e-6]
        if not idx: report.append("."); continue
        r = Vp_fake[al, idx]/Vp_dir[al, idx]
        r0 = r[0]/abs(r[0])
        consistent = np.max(np.abs(r - r[0]*np.ones_like(r))) < 1e-6 if abs(r[0])>1e-9 else True
        report.append(("%+.0f" % r0.real) if consistent else "X")
    print("domain row flip al0=%2d: codomain rows: %s" % (al0, " ".join(report)))
