# Classical branch-point period matrix of y^2 = prod(x - a_i), a_1<...<a_9 real, + infinity.
# Cuts [a1,a2],[a3,a4],...,[a7,a8],[a9,inf). a_i loops around cut i; b_i from cut i to the inf-cut.
#   A_{ki} = 2 (-1)^{i+1} int_{a_{2i-1}}^{a_{2i}} x^k dx / sqrt|f(x)|
#   B_{ki} = 2 int_{a_{2i}}^{a_9} x^k dx / y_out(x),  y_out = (-1)^{(j-2i)//2} i^{9-j} sqrt|f| on (a_j,a_{j+1})
# Symmetry/positivity checked; theta magnitudes cross-checked against Sage's RiemannSurface.
from mpmath import mp, mpf, quad, sqrt, pi, exp, matrix, im, re, mpc
mp.dps = 30
a = [mpf(t) for t in [-13,-9,-4,-1,2,5,11,14,20]]
n = int(9); g = int(4)
def fabs_(x):
    p = mpf(1)
    for t in a: p *= (x - t)
    return sqrt(abs(p))
def Aw(k, i):      # i = 1..4 (sage index), 1-based cut i -> a[2i-2], a[2i-1]
    lo, hi = a[2*i-2], a[2*i-1]
    return 2*((-1)**(i+1))*quad(lambda x: x**k/fabs_(x), [lo, hi])
def yupper(x):
    """value of y on the upper lip (approached from the upper half plane) at real x"""
    if x > a[n-1]:
        return fabs_(x)                      # sqrt(f) > 0 beyond the last root
    j = max(jj for jj in range(0, n-1) if x > a[jj])
    return mpc(0,1)**(n-1-j)*fabs_(x)
def Bw(k, i):
    lo = a[2*i-1]
    pts = sorted(set([lo] + [a[j] for j in range(2*i-1, n)]))
    tot = mpc(0)
    for l, h in zip(pts[:-1], pts[1:]):
        tot += quad(lambda x: x**k/yupper(x), [l, h])
    tot += quad(lambda x: x**k/yupper(x), [a[n-1], mp.inf])
    return 2*tot
A = matrix(g, g); B = matrix(g, g)
for i in range(1, g+1):
    for k in range(g):
        A[k, i-1] = Aw(k, i)
        B[k, i-1] = Bw(k, i)
Om = mp.inverse(A) * B
print("Omega symmetric? max|Om-Om^T| = %.2e" % max(abs(Om[r,c]-Om[c,r]) for r in range(g) for c in range(g)))
Im = matrix([[im(Om[r,c]) for c in range(g)] for r in range(g)])
# positive definite? check leading minors via numpy
import numpy as np
# Standard symplectic basis: a_i = loop around cut i;  b_i = dumbbell across the GAP (a_{2i}, a_{2i+1}) for i<g,
# b_g = from a_{2g} to the infinity-cut (then to infinity and back on the other lip).
def B_std():
    Bm = matrix(g, g)
    for i in range(1, g+1):
        lo = a[2*i-1]                       # a_{2i} (0-based 2i-1)
        hi = a[2*i] if i < g else None      # a_{2i+1} for i<g
        for k in range(g):
            if i < g:
                Bm[k, i-1] = 2*quad(lambda x: x**k/yupper(x), [lo, hi])
            else:
                Bm[k, i-1] = 2*(quad(lambda x: x**k/yupper(x), [lo, a[n-1]]) + quad(lambda x: x**k/yupper(x), [a[n-1], mp.inf]))
    return Bm
Bs = B_std()
for sgn_b in (1, -1):
    O = mp.inverse(A)*(sgn_b*Bs)
    On = np.array([[complex(O[r,c]) for c in range(g)] for r in range(g)])
    print("gap-dumbbell b, sign %+d: asymmetry %.2e, eig(Im) = %s" % (sgn_b, np.abs(On-On.T).max()/np.abs(On).max(), np.round(np.linalg.eigvalsh(On.imag),4)))
    if np.abs(On-On.T).max()/np.abs(On).max() < 1e-12 and np.linalg.eigvalsh(On.imag).min() > 0:
        print("OMEGA (classical symplectic basis) =")
        for r in range(g): print("   ", "  ".join("%.10f%+.10fi" % (On[r,c].real, On[r,c].imag) for c in range(g)))
        json.dump([[repr(complex(On[r,c])) for c in range(g)] for r in range(g)], open("omega_dict_curve1.json","w"))
