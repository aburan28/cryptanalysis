# Validate the g=4 Thomae dictionary against numerically computed theta constants:
#  (a) Mumford-Poor: exactly 10 of the 136 even constants vanish for a hyperelliptic genus-4 Jacobian
#  (b) the 16 Thomae fourth powers (exact rationals, branch points are integers) must match,
#      up to one common scale factor, the fourth powers of 16 of the 136 numerical constants
from fractions import Fraction
import numpy as np, itertools, json

d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
P = {int(k): Fraction(v) for k, v in d["P"].items()}

def theta(c, tau, N=12):
    a = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
    b = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    ph = np.exp(2j*np.pi*(grid @ b + a @ b))
    return np.sum(ph * np.exp(1j*np.pi*q))

even_chars = [(mp, mpp) for mp in range(16) for mpp in range(16) if bin(mp & mpp).count('1') % 2 == 0]
th = {c: theta(c, tau) for c in even_chars}
mags = np.array([abs(th[c]) for c in even_chars])
med = np.median(mags)
print("(a) even constants: %d ; |theta| median %.3e ; vanishing (<1e-8*median): %d  [Mumford-Poor predicts 10]"
      % (len(even_chars), med, int((mags < 1e-8*med).sum())))
van = [c for c in even_chars if abs(th[c]) < 1e-8*med]
non = [(c, abs(th[c])) for c in even_chars if abs(th[c]) >= 1e-8*med]
print("    vanishing characteristics (m';m''):", ["%04d;%04d" % (int(bin(c[0])[2:]), int(bin(c[1])[2:])) for c in []] if False else [(
        format(c[0],'04b'), format(c[1],'04b')) for c in van])

# (b) subset match: ratios of |P_eps/P_0| (exact) vs |theta|^4 ratios with anchor m*
r = {eps: abs(P[eps]/P[0]) for eps in P if eps != 0}   # 15 exact positive rationals
best = None
for anchor in even_chars:
    if abs(th[anchor]) < 1e-8*med: continue
    ratios = {c: abs(th[c])**4 / abs(th[anchor])**4 for c in even_chars if c != anchor and abs(th[c]) > 1e-8*med}
    # match each r_eps against the closest ratio
    matched, mapping = 0, {}
    for eps, rv in r.items():
        clos, cc = min(((abs(ratios[c]-float(rv)), c) for c in ratios))
        if clos < 1e-6*float(rv): matched += 1; mapping[eps] = cc
    if best is None or matched > best[0]: best = (matched, anchor, mapping)
matched, anchor, mapping = best
print("(b) best anchor %s : matched %d/15 of the Thomae ratios" % (format(anchor[0],'04b')+';'+format(anchor[1],'04b'), matched))
if matched == 15:
    # verify also the anchor itself: |P_0| scale = |theta[anchor]|^4 / |P_0|
    scale = abs(th[anchor])**4 / float(P[0])
    print("    common scale |theta_anchor|^4 / P_0 = %.6e ; all 16 matched eps -> characteristic:" % scale)
    for eps in sorted(mapping): print("      eps=%s -> %s   |ratio-theta/P| dev = %.2e" % (
        format(eps,'04b'), format(mapping[eps][0],'04b')+';'+format(mapping[eps][1],'04b'),
        abs(abs(th[mapping[eps]])**4/scale/float(P[eps])-1)))
else:
    print("    NOT a full match - dictionary problem or anchor set incomplete")
    print("    best partial mapping:", {format(k,'04b'): format(v[0],'04b')+';'+format(v[1],'04b') for k,v in mapping.items()})
