import json, pickle, itertools as it, numpy as np, sys
sys.path.insert(0, "core"); import theta_maps as T
src = open("verify_kernel.py").read()
code = src[src.index("d = json.load"):src.index("def theta_consts(tp, N):")]
exec(code)
np.set_printoptions(linewidth=200, precision=3, suppress=True)
print("Re(tau) =\n", np.round(tau.real, 3)); print("2Re(tau) integral? max dev", np.abs(2 * tau.real - np.round(2 * tau.real)).max())
Kstd = [np.concatenate([np.eye(4, dtype=np.int64)[:, i], np.zeros(4, dtype=np.int64)]) for i in range(4)]
tp, Gm = quotient_period(Kstd); print("K_std Gram:\n", Gm)
if tp is not None: print("tau' for K_std (should be ~ tau/2):\n", np.round(tp.real, 3))
G = gamma_of("T_22 T_02 Dshear12".split(" ")); A, B = G[:4, :4], G[:4, 4:]
KR = [np.concatenate([A[:, i], B[:, i]]) for i in range(4)]
tp, Gm = quotient_period(KR); print("K_R Gram:\n", Gm)
