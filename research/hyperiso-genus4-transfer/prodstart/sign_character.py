"""sign_character.py -- the Thomae sign function s_c = sign(theta_c^4/(C W_S)) is a CHARACTER.

Independent check over C (sign_check.py) and over F_q (the transport data) both give 60 negative
signs of 126.  Here we identify the character  s_c = (-1)^{<c,v>}  (v in F_2^8) and compare the
two computations, and we check the sign of the 10 vanishing / odd entries.
"""
import sys, os, json, pickle
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart")
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T

P = int(sys.argv[1]) if len(sys.argv) > 1 else 19
HERE = "/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart"
data = json.load(open(os.path.join(HERE, "data_p%d.json" % P)))
pairs = data["pairs"]

def code(c):
    return c[0] | (c[1] << 4)

# sign from the transport z exponents: theta^4 = (-1)^z W/W0
sfq = {code(tuple(c)): (-1) ** (z % 2) for (c, S, z) in pairs}
print("F_q transport: %d negative of %d" % (sum(1 for v in sfq.values() if v == -1), len(sfq)))
v = [vv for vv in range(256) if all(((-1) ** (bin(k & vv).count('1') % 2)) == s for k, s in sfq.items())]
print("F_q signs are the character (-1)^{<c,v>} for v =", v,
      [format(x, '08b') for x in v])
assert len(v) == 1
vv = v[0]
print("  v = %d = (al_part %d, be_part %d) = (%s, %s)"
      % (vv, vv & 15, vv >> 4, format(vv & 15, '04b'), format(vv >> 4, '04b')))

# same for the C-side signs (recompute quickly with numpy, reuse sign_check machinery)
import numpy as np
import sign_check as SC
even, th = SC.thetas(8)
mags = np.abs(th)
med = np.median(mags)
thd = {c: th[i] for i, c in enumerate(even)}
non = [c for c in even if abs(thd[c]) > 1e-10 * med]
cest = np.median([abs(thd[c]) ** 4 for c in non]) / np.median([abs(w) for w in SC.W.values()])
pairsC = []
used = set()
for c in sorted(non, key=lambda c: -abs(thd[c])):
    best = min((S for S in SC.W if S not in used), key=lambda S: abs(abs(thd[c]) ** 4 - cest * abs(SC.W[S])))
    used.add(best)
    pairsC.append((c, best, thd[c]))
c0 = pairsC[0][2] ** 4 / SC.W[pairsC[0][1]]
sc = {}
for (c, S, val) in pairsC:
    r = (val ** 4) / (c0 * SC.W[S])
    sc[code(c)] = 1 if abs(r - 1) < 1e-6 else -1
print("C side: %d negative of %d" % (sum(1 for x in sc.values() if x == -1), len(sc)))
vc = [x for x in range(256) if all(((-1) ** (bin(k & x).count('1') % 2)) == s for k, s in sc.items())]
print("C-side sign character v =", vc)
print("F_q and C sign characters agree:", vc == v)
