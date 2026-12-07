"""Validate the flip detector / path transport itself.
(1) Synthetic: sqrt-transport of f(t)=exp(2 pi i * 0.75 t) (winds 3/4 turn, crosses the
    principal cut once) must end at sigma = -1.
(2) Long path in H_4: tau0 -> tau0 + B, B = 3*(all-ones) symmetric integral (a T_B
    transform, impl_m4 T1: theta[a;b](0|tau+B) gets known phases). The anchor values
    b_al(theta22 at (tau+B)/2) are computed directly at the endpoint and compared with
    the transported ones; flips are counted (must be > 0 for a genuine exercise)."""
import numpy as np
from theta_core import sample_tau, theta_first, theta22, dup_col0

# (1) synthetic
n = 400
z = np.exp(2j * np.pi * 0.75 * np.linspace(0, 1, n + 1))
r = np.sqrt(z)                       # principal
sigma = 1.0
for k in range(1, n + 1):
    if np.real(np.conj(r[k - 1]) * r[k]) < 0:
        sigma = -sigma
cont = sigma * r[-1]                 # transported sqrt at t=1
exact = np.exp(1j * 0.75 * np.pi)    # continuous branch e^{0.75 pi i t} at t=1
print("(1) synthetic: transported = %.6f%+.6fi, exact = %.6f%+.6fi, sigma = %+.0f"
      % (cont.real, cont.imag, exact.real, exact.imag, sigma))

# (2) long path with a T-transform
tau0 = sample_tau(101)
b0 = theta22(tau0 / 2, 4, N=8)[:, 0]
D0 = dup_col0(theta_first(tau0, 4, N=5), 4)
s0 = b0 / np.sqrt(D0)
B = np.full((4, 4), 3.0)
tau1 = tau0 + B
nsteps = 800
sigma = s0.copy()
r_prev = np.sqrt(dup_col0(theta_first(tau0, 4, N=5), 4))
for k in range(1, nsteps + 1):
    t = tau0 + B * (k / nsteps)
    r = np.sqrt(dup_col0(theta_first(t, 4, N=5), 4))
    flip = np.real(np.conj(r_prev) * r) < 0
    sigma[flip] = -sigma[flip]
    r_prev = r
b_dir = theta22(tau1 / 2, 4, N=8)[:, 0]
b_tr = sigma * np.sqrt(dup_col0(theta_first(tau1, 4, N=5), 4))
nflip = int(np.sum(sigma != s0))
m = np.abs(b_dir) > 1e-8 * np.max(np.abs(b_dir))
d = np.max(np.abs(b_tr[m] - b_dir[m])) / np.max(np.abs(b_dir))
print("(2) long path tau0 -> tau0+3*ones: flips detected: %d/16 ; transported anchors "
      "vs direct: %.2e" % (nflip, d))
print("    (principal-branch-only anchors, no transport, would give dev: %.2e)"
      % (np.max(np.abs((s0 * np.sqrt(dup_col0(theta_first(tau1, 4, N=5), 4)))[m]
                       - b_dir[m])) / np.max(np.abs(b_dir))))
