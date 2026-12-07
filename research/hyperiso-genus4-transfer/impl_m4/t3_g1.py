# impl_m4/t3_g1.py -- genus-1 ANCHOR of the T3 pipeline (transparent sanity check of the logic).
# g=1, lattice tau Z + Z (C-R: a-cycle = tau, b = 1).  Standard kernel K0 = <tau/2> (Hadamard tau->tau/2);
# SECOND kernel K1 = <1/2>: codomain naive period Xi = -tau^{-1}/2 (symplectic basis {1/2, -tau}).
# Pipeline: S-structure change (tau -> -tau^{-1}) + Hadamard.  Predicts, with c = second-kind
# constants of the domain and kappa_d = kappa(S,(d/2;0)) = e^{-2 pi i (d/2).0} = 1:
#     (H b'^2)_chi = det(-tau) * (H c)_chi^2 ,   b' = (theta_3(-1/(2tau)), theta_2(-1/(2tau))).
import numpy as np
def th(a, b, t, N=60):
    n = np.arange(-N, N+1)
    return np.sum(np.exp(1j*np.pi*(n+a)**2*t + 2j*np.pi*(n+a)*b))
H = np.array([[1, 1], [1, -1]], complex)

print("g=1 anchor: (H b'^2)_chi = det(-tau) (H c)_chi^2   [c=(theta_3,theta_4) at tau, b' at -1/(2tau)]")
for seed in (7, 8, 9):
    r = np.random.default_rng(seed)
    t = r.uniform(-0.3, 0.3) + 1j*r.uniform(1.8, 2.6)
    c = np.array([th(0, 0, t), th(0, .5, t)])          # theta[0;0], theta[0;1/2]
    a = np.array([th(0, 0, t), th(.5, 0, t)])          # first-kind null of domain (theta_3, theta_2)
    kap = np.array([np.exp(1j*np.pi/4)]*2)             # kappa(S,(d/2;0)) = C_S(g=1) = e^{pi i/4}
                                                       # (in g=4 C_S = 1 -- validated in t1_tables.py)
    tS = -1.0/t
    aS = np.array([th(0, 0, tS), th(.5, 0, tS)])       # null(-tau^{-1}) direct
    Xi = tS/2
    bX = np.array([th(0, 0, Xi), th(.5, 0, Xi)])       # null(Xi) direct
    d = -t                                              # det(C t + D) for S, g=1
    # leg 1: T1/S at kappa level: aS = kappa * sqrt(det) * c  -> ratios aS/(kap*c) all equal
    r1 = aS/(kap*c)
    # leg 2: Hadamard at tS:  (H aS)^2 = H(bX^2)
    dev_h = np.max(np.abs((H@aS)**2 - H@(bX*bX))/np.max(np.abs(H@(bX*bX))))
    # composite (branch-free): (H bX^2) = det(-t) * (H(kap*c))^2
    lhs, rhs = H@(bX*bX), d*(H@(kap*c))**2
    dev_c = np.max(np.abs(lhs-rhs)/np.max(np.abs(lhs)))
    # control: plain Hadamard from the UNCHANGED domain (21(f) analogue) must fail
    dev_ctrl = np.max(np.abs((H@a)**2 - H@(bX*bX))/np.max(np.abs(H@(bX*bX))))
    print("seed %d: leg1 ratio spread %.1e | leg2 Hadamard dev %.1e | COMPOSITE dev %.1e | ctrl(no S-change) %.1e"
          % (seed, np.max(np.abs(r1/r1[0]-1)), dev_h, dev_c, dev_ctrl))
