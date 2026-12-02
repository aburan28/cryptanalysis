#!/usr/bin/env python3
"""validate_g4_fp.py -- level-12 machinery and exact F_p timings for the genus-4 step.

Reproduces the numbers of STATUS.md section 10:
  (1) level-12 translation action vs the direct theta series over C;
  (2) exact F_p linear algebra / step timings over F_109.
The end-to-end F_p instance is NOT produced here: see STATUS.md section 10.3 for the
three obstructions (gcd(3,12) != 1, the L^4/L^12 bundle mismatch, and the degree-24
field of the level-12 structure).
"""
import json, time, itertools, numpy as np
from level12 import theta12, translate12
from fp_exact import solve_fp, diff_add_fp
from thetacore import Idx

d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
print("=" * 78)
print("level-12 machinery and exact F_p timings (genus 4)")
print("=" * 78)
Q12 = theta12(tau, None, 12, N=3)
print("\n[1] level-12 null point: 20736 values, max|Q| = %.3g" % np.abs(Q12).max())
devs = []
for (a, b) in [((1, 0, 0, 0), (0, 0, 0, 0)), ((2, 1, 0, 0), (0, 0, 0, 0)),
               ((1, 0, 0, 0), (1, 0, 0, 0)), ((2, 2, 0, 1), (1, 2, 0, 0))]:
    taub = [sum(tau[i][j] * b[j] for j in range(4)) for i in range(4)]
    z = [(a[i] + taub[i]) / 3.0 for i in range(4)]
    v = theta12(tau, z, N=3)
    t = translate12(Q12, list(a), list(b))
    i0 = int(np.argmax(np.abs(v)))
    dev = np.abs(t / t[i0] - v / v[i0]).max()
    devs.append(dev)
    print("    a=%s b=%s  translation vs series: %.2e" % (a, b, dev))

p = 109
rng = np.random.default_rng(1)
print("\n[2] exact F_p arithmetic over F_%d:" % p)
A = rng.integers(0, p, size=(256, 256), dtype=np.int64)
bb = rng.integers(0, p, size=256, dtype=np.int64)
t0 = time.time(); x = solve_fp(A, bb, 256, p); dt1 = time.time() - t0
print("    256x256 solve            : %.3f s (correct: %s)" % (dt1, bool(((A @ x - bb) % p == 0).all())))
null = rng.integers(1, p, size=256, dtype=np.int64)
vx = rng.integers(1, p, size=256, dtype=np.int64)
vy = rng.integers(1, p, size=256, dtype=np.int64)
vm = rng.integers(1, p, size=256, dtype=np.int64)
t0 = time.time(); diff_add_fp(vx, vy, vm, null, p, check=False); dt2 = time.time() - t0
print("    one differential addition: %.3f s  -> 80 of them %.1f s" % (dt2, 80 * dt2))
from odd_step4 import kernel_of_F, default_F
ker = kernel_of_F(default_F(), 3, 4)
L = {c: rng.integers(1, p, size=256, dtype=np.int64) for c in itertools.product(range(3), repeat=4)}
perms = [rng.permutation(256).astype(np.int64) for _ in range(4)]
t0 = time.time(); acc = np.zeros(256, dtype=np.int64)
for t in ker:
    vec = np.ones(256, dtype=np.int64)
    for l in range(4):
        vec = (vec * L[t[l]][perms[l]]) % p
    acc = (acc + vec) % p
dt3 = time.time() - t0
print("    level-4 change-of-level sum (6561 terms): %.2f s" % dt3)
print("    => estimated full (3,3,3,3)-step over F_p: %.1f s" % (80 * dt2 + dt3))
print("\n[3] end-to-end F_p instance: not produced; see STATUS.md 10.3")
print("=" * 78)
