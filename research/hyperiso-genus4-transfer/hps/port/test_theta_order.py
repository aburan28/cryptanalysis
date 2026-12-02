"""Check that g4theta.theta_constants matches a brute-force Riemann theta sum,
and in particular that the FLINT<->Magma index conventions line up."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath
from g4theta import theta_constants, TCharToIndex, IndexToTChar, even_chars

mpmath.mp.dps = 40


def brute_theta(tau, cha, R=6):
    g = len(tau)
    a, b = cha
    a = [mpmath.mpf(x) / 2 for x in a]
    b = [mpmath.mpf(x) for x in b]
    tot = mpmath.mpc(0)
    rng = range(-R, R + 1)
    import itertools
    for n in itertools.product(rng, repeat=g):
        v = [mpmath.mpf(n[i]) + a[i] for i in range(g)]
        q = sum(v[i] * tau[i][j] * v[j] for i in range(g) for j in range(g))
        lin = sum(v[i] * b[i] for i in range(g))
        tot += mpmath.e ** (mpmath.pi * 1j * (q + lin))
    return tot


def test(g=2, dps=40):
    mpmath.mp.dps = dps
    tau = [[mpmath.mpc(1.13, 1.71), mpmath.mpc(-0.21, 0.43)],
           [mpmath.mpc(-0.21, 0.43), mpmath.mpc(0.87, 1.29)]][:g]
    tau = [[tau[i][j] for j in range(g)] for i in range(g)]
    th = theta_constants(tau, dps=dps)
    worst = 0
    for idx in range(2 ** (2 * g)):
        cha = IndexToTChar(idx + 1, g)
        v1 = complex(th[TCharToIndex(cha)])
        v2 = complex(brute_theta(tau, cha))
        err = abs(v1 - v2)
        worst = max(worst, err)
        if err > 1e-15:
            print("MISMATCH", cha, idx, v1, v2)
    print("g=%d worst |flint - brute| = %.3e" % (g, worst))
    # also verify the index conventions are mutually inverse
    for idx in range(1, 2 ** (2 * g) + 1):
        assert TCharToIndex(IndexToTChar(idx, g), g) == idx
    print("index conventions OK; #even chars =", len(even_chars(g)))


if __name__ == "__main__":
    test(1)
    test(2)
