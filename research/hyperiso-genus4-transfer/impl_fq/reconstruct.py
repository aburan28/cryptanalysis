# Inverse Thomae: reconstruct the branch points of a hyperelliptic genus-4 curve from its theta constants.
# For a hyperelliptic Jacobian, |theta_c(0)|^4 = |c| * |W_S(c)|, where W_S = prod_{i<j in S} (a_i-a_j) *
# prod_{i<j in S^c} (a_i-a_j) for the 126 partitions S (|S|=4, S^c the other 5 of the 9 finite points).
# The multiset {|W_S|} determines the 10-point configuration up to PGL_2.  We fit 7 free complex branch
# points (with two points fixed at 0, 1 and the tenth at infinity) by least squares on sorted log-magnitudes.
import json, itertools as it, numpy as np, sys, time
from scipy.optimize import least_squares

def W_values(A):
    """A: 9 complex finite branch points; returns the 126 |W_S|, S a 4-subset (S^c the other 5)."""
    n = 9; out = np.empty(126)
    k = 0
    for S in it.combinations(range(n), 4):
        Sc = [i for i in range(n) if i not in S]
        w = 1.0 + 0j
        for i in range(4):
            for j in range(i + 1, 4): w *= (A[S[i]] - A[S[j]])
        for i in range(5):
            for j in range(i + 1, 5): w *= (A[Sc[i]] - A[Sc[j]])
        out[k] = abs(w); k += 1
    return out

def target_from_theta(theta):
    """theta: dict (al,be)->complex for the 136 even characteristics; returns the 126 nonzero |theta|^4, sorted."""
    vals = np.array([abs(v) ** 4 for v in theta.values()])
    mx = vals.max(); vals = vals[vals > 1e-10 * mx]
    assert len(vals) == 126, len(vals)
    return np.sort(vals)

def fit(target, restarts=300, seed=1, box=2.5, verbose=False):
    t = np.sort(target); lt = np.log(t)
    def resid(x):
        A = np.concatenate([[0.0, 1.0], x[:7] + 1j * x[7:]])
        w = W_values(A); lw = np.log(np.sort(w))
        r = lw - lt
        return r - r.mean()
    rng = np.random.default_rng(seed)
    best = None
    for trial in range(restarts):
        x0 = rng.uniform(-box, box, size=14)
        try:
            sol = least_squares(resid, x0, method="lm", max_nfev=1500, ftol=1e-14, xtol=1e-14)
        except Exception:
            continue
        cost = np.sqrt(np.mean(sol.fun ** 2))
        if best is None or cost < best[0]:
            best = (cost, sol.x)
            if verbose: print("  restart %d: cost %.3e" % (trial, cost))
        if best[0] < 1e-10: break
    return best

def config_from_x(x):
    return np.concatenate([[0.0, 1.0], x[:7] + 1j * x[7:]])

# ---------- theta constants by series (same convention as the pipeline) ----------
def theta_all(tp, N):
    grid = np.array(list(it.product(range(-N, N + 1), repeat=4)), float)
    Q = np.einsum('ni,ij,nj->n', grid, tp, grid)
    out = {}
    for al in range(16):
        av = np.array([(al >> i) & 1 for i in range(4)], float) / 2
        q = Q + 2 * (grid @ (tp @ av)) + av @ (tp @ av)
        for be in range(16):
            if bin(al & be).count('1') % 2: continue
            bv = np.array([(be >> i) & 1 for i in range(4)], float) / 2
            out[(al, be)] = np.sum(np.exp(1j * np.pi * q) * np.exp(2j * np.pi * (grid @ bv + av @ bv)))
    return out

# ---------- PGL2 invariants for comparing configurations ----------
def cross_j(a, b, c, d):
    x = (a - c) * (b - d) / ((a - d) * (b - c))
    return (x * x - x + 1) ** 3 / (x * x * (x - 1) ** 2)
def invariants(P):
    """P: 10 complex points (include inf as a large sentinel? use exact inf handling below instead)."""
    out = []
    for quad in it.combinations(range(10), 4):
        for perm in ((0, 1, 2, 3), (0, 2, 1, 3)):
            z = [P[quad[p]] for p in perm]
            if any(np.isinf(z)): continue
            try: out.append(cross_j(*z))
            except ZeroDivisionError: pass
    return np.sort_complex(np.array(out))

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "selftest"
    if mode == "selftest":
        d = json.load(open("../impl_m3/g4_data.json"))
        tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
        theta = theta_all(tau, 14)
        t0 = time.time(); target = target_from_theta(theta); print("target ready (%.1fs): 126 magnitudes, max %.3e" % (time.time() - t0, target.max()))
        cost, x = fit(target, restarts=int(sys.argv[2]) if len(sys.argv) > 2 else 300, verbose=True)
        print("BEST fit cost %.3e" % cost)
        A = config_from_x(x); print("recovered finite branch points:\n", np.round(A, 6))
        print("true curve 1 branch points: [-13,-9,-4,-1,2,5,11,14,20] + inf")
    elif mode == "quotient":
        # reuse the explicit lattice quotient machinery from verify_kernel.py
        sys.path.insert(0, "core"); import theta_maps as T
        src = open("verify_kernel.py").read()
        exec(src[:src.index("def theta_consts")])
        w = "Dshear01 T_22 S T_03 T_22"
        G = gamma_of(w.split(" ")); Gt = G.T
        KR = [np.concatenate([Gt[:4, i], Gt[4:, i]]) for i in range(4)]
        tp, Gm = quotient_period(KR); assert tp is not None
        theta = theta_all(tp, 12)
        target = target_from_theta(theta)
        print("quotient target ready: 126 magnitudes")
        cost, x = fit(target, restarts=int(sys.argv[2]) if len(sys.argv) > 2 else 300, verbose=True)
        print("BEST fit cost %.3e" % cost)
        A = config_from_x(x); print("recovered quotient branch points:\n", np.round(A, 6))
