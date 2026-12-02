"""Port of magma_src/rosenhain.m (Hanselman-Pieper-Schiavone).

theta constants squares -> Rosenhain invariants (for genus-4 hyperelliptic
Jacobians).  All functions keep Magma's 1-based indexing in their *interface*
(S is a set of indices 1..2g+2, eta is a list of vectors numbered 1..2(g+1)),
because the formulas are index-sensitive.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gf2
from g4theta import TCharToIndex, even_chars


def is_even_vector(v):
    g = len(v) // 2
    return sum(int(v[i]) * int(v[g + i]) for i in range(g)) % 2 == 0


def compute_gamma(v0s):
    """Magma ComputeGamma.  v0s: list of 10 characteristics [a,b] (0/1 lists)."""
    M = [[1, 0, 0, 0, 0, 0, 0, 0],
         [1, 0, 0, 0, 1, 0, 0, 0],
         [0, 1, 0, 0, 1, 0, 0, 0],
         [0, 1, 0, 0, 1, 1, 0, 0],
         [0, 0, 1, 0, 1, 1, 0, 0],
         [0, 0, 1, 0, 1, 1, 1, 0],
         [0, 0, 0, 1, 1, 1, 1, 0],
         [0, 0, 0, 1, 1, 1, 1, 1]]
    last = list(v0s[9][0]) + list(v0s[9][1])
    N = []
    for i in range(8):
        vi = list(v0s[i][0]) + list(v0s[i][1])
        N.append([(int(vi[k]) - int(last[k])) % 2 for k in range(8)])
    Minv = gf2.inv(M)
    G = gf2.matmul(Minv, N)
    return gf2.transpose(G)


def eta_function0(g):
    """Mumford's eta function, in the normalisation used by Sijsling's
    curve_reconstruction (magma/rosenhain.m) and by HPS.

    eta_{2i-1} = (e_i, P_{i-1})
    eta_{2i}   = (e_i, P_i)          i = 1..g,  P_i = e_1 + ... + e_i
    eta_{2g+1} = (0, P_g)
    eta_{2g+2} = 0

    (The literal transcription of EtaFunction0 in HPS's rosenhain.m as
    [N_i, M_i] with N=[id|0;0|triang], M=[id|0;triang|0] gives the same U but
    different vectors; it fails the parity test for the Takase quotients, see
    STATUS.md.  The pattern below reproduces Sijsling's hard-coded genus-3 eta
    and yields even characteristics for all Takase quotients.)
    """
    P = [0] * g
    out = []
    for i in range(g):
        a = [0] * g
        a[i] = 1
        out.append(a + [P[k] for k in range(g)])
        P[i] = 1
        out.append(a + [P[k] for k in range(g)])
    out.append([0] * g + [P[k] for k in range(g)])
    out.append([0] * (2 * g))
    return out


def eta_function(gamma, g):
    """Magma EtaFunction: apply gamma to each vector of EtaFunction0."""
    base = eta_function0(g)
    out = []
    for v in base:
        w = [sum(int(gamma[i][k]) * v[k] for k in range(2 * g)) for i in range(2 * g)]
        out.append(w)
    return out


def eta_value(eta, S):
    """Magma EtaValue: sum of eta[i] for i in S (1-based), split in halves."""
    g = len(eta[0]) // 2
    if len(S) == 0:
        return [[0] * g, [0] * g]
    res = [0] * (2 * g)
    for i in S:
        v = eta[i - 1]
        for k in range(2 * g):
            res[k] += int(v[k])
    return [res[:g], res[g:]]


def U_from_eta(eta, g=None):
    if g is None:
        g = len(eta[0]) // 2
    U = set(i + 1 for i in range(len(eta)) if not is_even_vector(eta[i]))
    U.add(2 * g + 2)
    return U


def eta_inner_product(e1, e2):
    g = len(e1) // 2
    return sum(int(e1[i]) * int(e2[g + i]) for i in range(g))


def log_epsilon(U, j):
    return 1 if j not in U else 0


def epsilon_KLM(eta, k, l, m, g=None):
    U = U_from_eta(eta, g)
    exp = eta_inner_product(eta[k - 1], [eta[k - 1][t] + eta[l - 1][t] + eta[m - 1][t]
                                        for t in range(len(eta[0]))]) \
        + log_epsilon(U, k) - 1
    return (-1) ** exp


def takase_quotient(thetas_sq, eta, k, l, m, g=None):
    if g is None:
        g = len(eta[0]) // 2
    U = U_from_eta(eta, g)
    Bm = set(range(1, 2 * g + 2))
    L = sorted(Bm - {k, l, m})
    V = set(L[:g - 1])
    W = set(L[g - 1:2 * (g - 1)])
    eps = epsilon_KLM(eta, k, l, m, g)

    def get(S):
        return thetas_sq[TCharToIndex(eta_value(eta, S))]

    num1 = get(U ^ (V | {k, l}))
    num2 = get(U ^ (W | {k, l}))
    den1 = get(U ^ (V | {k, m}))
    den2 = get(U ^ (W | {k, m}))
    return eps * (num1 * num2) / (den1 * den2)


def find_delta(thetas, prec=20, g=4):
    """Magma FindDelta: even characteristics where the theta constant vanishes."""
    v0s = []
    for cha in even_chars(g):
        theta = thetas[TCharToIndex(cha)]
        if abs(theta) < 10 ** (-prec):
            v0s.append(cha)
    return v0s


def rosenhain_invariants_from_theta_squares(thetas_sq, g=4, sp_trafo=True,
                                            v0s=None):
    """Magma RosenhainInvariantsFromThetaSquares."""
    if sp_trafo:
        if v0s is None:
            v0s = find_delta(thetas_sq, g=g)
        if len(v0s) != 10:
            raise ValueError("Not right number of even zero characteristics: %d" % len(v0s))
        gamma = compute_gamma(v0s)
        eta = eta_function(gamma, g)
    else:
        eta = eta_function0(g)
    return [takase_quotient(thetas_sq, eta, 1, l, 2, g)
            for l in range(3, 2 * g + 2)]


def apply_sp(thetas, gamma, g=4):
    """Transform theta constants by a symplectic matrix gamma (integer 2g x 2g),
    used only for debugging/consistency checks: theta'_{gamma cha} = +- theta."""
    n = 2 ** (2 * g)
    out = [None] * (n + 1)
    for cha in even_chars(g):
        v = list(cha[0]) + list(cha[1])
        w = [sum(int(gamma[i][k]) * v[k] for k in range(2 * g)) % 2 for i in range(2 * g)]
        out[TCharToIndex([w[:g], w[g:]])] = thetas[TCharToIndex(cha)]
    return out
