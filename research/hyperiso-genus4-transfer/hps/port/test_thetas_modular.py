"""Load the modular example period matrix, compute theta constants, report zeros."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath
import numeric as nm
from g4theta import theta_constants, even_chars, TCharToIndex, acb_to_mpc

HERE = os.path.dirname(os.path.abspath(__file__))
DPS = 300


def load_Pi():
    rows = []
    with open(os.path.join(HERE, "..", "data", "modular_Pi.txt")) as f:
        vals = [line.split() for line in f if line.strip()]
    assert len(vals) == 32
    for k in range(4):
        rows.append([mpmath.mpc(mpmath.mpf(vals[k * 8 + j][0]), mpmath.mpf(vals[k * 8 + j][1]))
                     for j in range(8)])
    return rows


def main():
    mpmath.mp.dps = DPS
    Pi = load_Pi()
    Pi1 = [row[:4] for row in Pi]
    Pi2 = [row[4:] for row in Pi]
    tau_orig = nm.mul(nm.inv(Pi1), Pi2)
    tau_inv = nm.mul(nm.inv(Pi2), Pi1)
    for name, tau in [("Pi1^-1 Pi2", tau_orig), ("Pi2^-1 Pi1", tau_inv)]:
        print(name, "max|Re| =", max(abs(x.real) for r in tau for x in r))
        print("   Im diag:", [mpmath.nstr(x.imag, 6) for x in [tau[i][i] for i in range(4)]])
        print("   imag eigen (min):", mpmath.nstr(min(mpmath.eigsy(
            mpmath.matrix([[x.imag for x in r] for r in tau]))[0]), 6))
    tau = tau_inv
    t0 = time.time()
    th = theta_constants(tau, dps=DPS)
    print("theta constants: %.2f s" % (time.time() - t0))
    ev = even_chars(4)
    mags = sorted((abs(complex(th[TCharToIndex(c)])), TCharToIndex(c)) for c in ev)
    print("smallest |theta| over even chars:")
    for m, i in mags[:6]:
        print("   idx %3d  |theta| = %.3e" % (i, m))
    allmags = sorted((abs(complex(th[i])), i) for i in range(1, 257))
    print("smallest |theta| over all 256: %.3e (idx %d)" % (allmags[0][0], allmags[0][1]))
    print("largest  |theta|: %.6f" % allmags[-1][0])
    # sanity: theta_00^2 relation? just store for later
    import pickle
    with open(os.path.join(HERE, "..", "data", "modular_thetas.pkl"), "wb") as f:
        pickle.dump([complex(th[i]) for i in range(1, 257)], f)


if __name__ == "__main__":
    main()
