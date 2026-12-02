# Theta-constant 4th-power ratios are rational (+-W_S/W_{S0}) in ANY valid normalization; compare
# the F_p step-2 state's ratios with the C series at tau_2 by matching the MULTISET of ratios.
# We compare the F_p ratios (in F_{19^4}) evaluated in C via a lift of the tower?  Instead, compare
# the multiset of ratios' field structure: the F_p ratios lie in F_{19^4}; the C ratios are +-W/W0
# (rationals).  The transport's F_p ratios should be reductions of the SAME rationals: test by
# checking that each F_p ratio is the reduction of a small rational with denominator coprime to 19.
import json, itertools as it, numpy as np, sys, pickle
sys.path.insert(0, "core"); import theta_maps as T
src = open("verify_kernel.py").read(); exec(src[:src.index("def theta_consts")])
def act(g, tp):
    A = g[:4,:4].astype(float); B = g[:4,4:].astype(float); C = g[4:,:4].astype(float); D = g[4:,4:].astype(float)
    return (A @ tp + B) @ np.linalg.inv(C @ tp + D)
words = ["T_22 T_33 T_02 Dshear03 T_13", "T_00 T_22 T_33 T_12 T_13 S"]
t = tau
for w in words: t = act(gamma_of(w.split(" ")), t) / 2
def theta_all(tp, N):
    grid = np.array(list(it.product(range(-N, N+1), repeat=4)), float)
    Q = np.einsum('ni,ij,nj->n', grid, tp, grid); out = {}
    for al in range(16):
        av = np.array([(al >> i) & 1 for i in range(4)], float)/2
        q = Q + 2*(grid @ (tp @ av)) + av @ (tp @ av)
        for be in range(16):
            if bin(al & be).count('1') % 2: continue
            bv = np.array([(be >> i) & 1 for i in range(4)], float)/2
            out[(al, be)] = np.sum(np.exp(1j*np.pi*q)*np.exp(2j*np.pi*(grid @ bv + av @ bv)))
    return out
th = theta_all(t, 18)
v = np.array([[th[(al, be)] if bin(al & be).count('1') % 2 == 0 else 0 for be in range(16)] for al in range(16)])
v0 = v[0][0]
ratios = np.sort(np.array([ (v[al][be]/v0)**4 for al in range(16) for be in range(16) if bin(al & be).count('1') % 2 == 0 and v[al][be] != 0 ]))
print("C step-2 ratios: %d values; first 5 (complex):" % len(ratios), np.round(ratios[:5], 6))
print("   all real?", np.allclose(ratios.imag, 0, atol=1e-6), " distinct:", len(set(np.round(ratios.real, 6))))
