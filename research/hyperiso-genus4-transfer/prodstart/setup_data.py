"""setup_data.py -- build the exact F_q data for the production-start feasibility study.

Curve 1: y^2 = prod_{i=1..9}(x - a_i),  a = [-13,-9,-4,-1,2,5,11,14,20]  (10th point = inf).

Produces (in prodstart/):
  data_p<P>.json : for each characteristic c = (al,be) of the 126 pairs in
                   impl_m3/transport_pairs.json:  partition S (4-subset of labels 1..9),
                   W(S) mod P  (Thomae fourth power, up to the common constant),
                   zeta exponent from the complex transport (mu_8).
  truths_p<P>.pkl: the transported V16 over F_{P^2} (levels), Q = D2(V16), verified.

Run: python3 setup_data.py [P ...]
"""
import sys, json, os, pickle

CORE = "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core"
M3 = "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_m3"
sys.path.insert(0, CORE)
import field, theta_maps as T, riemann as R, thomae as TH

HERE = os.path.dirname(os.path.abspath(__file__))


def load_pairs():
    d = json.load(open(os.path.join(M3, "transport_pairs.json")))
    return [((c[0], c[1]), tuple(S), int(z)) for (c, S, z) in d["pairs"]]


def load_branch():
    return json.load(open(os.path.join(M3, "g4_data.json")))["a"]


def vand(labels, a):
    """Signed Vandermonde on 0-based indices into the 9-element branch array."""
    labs = sorted(labels)
    v = 1
    for i in range(len(labs)):
        for j in range(i + 1, len(labs)):
            v *= (a[labs[i]] - a[labs[j]])
    return v


def W_of(S4, a):
    """S4 = 4-subset of 0-based indices 0..8 (the pairs file's labels);
    complement in 0..8 is the other 5 finite points."""
    S4 = sorted(S4)
    comp = [i for i in range(9) if i not in S4]
    return vand(S4, a) * vand(comp, a)


def build(P):
    pairs = load_pairs()
    a = load_branch()
    F = field.Fq2Field(P)
    # ---- W values mod P and the transport V16 (exactly as impl_fq/transport_start.py)
    (c0, S0, z0) = pairs[0]
    W0 = W_of(S0, a)
    primes = set()
    def factor(n):
        n = abs(n); f = {}
        p = 2
        while p * p <= n:
            while n % p == 0:
                f[p] = f.get(p, 0) + 1
                n //= p
            p += 1
        if n > 1:
            f[n] = f.get(n, 0) + 1
        return f
    for (c, S, z) in pairs:
        primes |= set(factor(W_of(S, a)).keys())
    primes |= set(factor(W0).keys())
    rho = {}
    for p in primes:
        rts = F.all_roots4(F.from_int(p % P))
        assert rts, "no 4th root of %d in F_{%d^2}" % (p, P)
        rho[p] = rts[0]
    rho[-1] = F.zeta8()
    zeta8 = F.zeta8()
    V16 = [[F.zero for _ in range(16)] for _ in range(16)]
    Wmod = {}
    for (c, part, z) in pairs:
        al, be = c
        W = W_of(part, a)
        Wmod[(al, be)] = W % P
        f = factor(W)
        f0 = factor(W0)
        exps = {}
        for p in set(f) | set(f0):
            exps[p] = f.get(p, 0) - f0.get(p, 0)
        val = zeta8 ** (z % 8)
        for p, e in exps.items():
            if e >= 0:
                val = val * rho[p] ** e
            else:
                val = val * rho[p].inverse() ** (-e)
        s = (1 if W > 0 else -1) * (1 if W0 > 0 else -1)
        if s < 0:
            val = val * rho[-1]
        V16[al][be] = val
    nz = sum(1 for al in range(16) for be in range(16) if V16[al][be] != 0)
    Q = T.Q_from_V16(V16)
    summ = R.checker(Q, R.default_instances())
    print("P=%d: %d nonzero, relations %d/%d violations, %d degenerate"
          % (P, nz, summ["n_violations"], summ["n_instances"], summ["n_degenerate"]))
    assert summ["n_violations"] == 0
    # ---- theta^4 ratios vs W ratios:  theta_c^4 = (-1)^z * W_S/W_S0  (the transport's
    #      consistent place; z odd <=> a genuine sign TWIST relative to Thomae)
    W0m = W0 % P
    inv0 = pow(W0m, P - 2, P)
    ok = True
    n_odd = 0
    for (c, part, z) in pairs:
        al, be = c
        lhs = V16[al][be] ** 4
        rhs = F.from_int(Wmod[(al, be)] * inv0 % P)
        if z % 2:
            n_odd += 1
            rhs = -rhs
        if lhs != rhs:
            ok = False
            print("  mismatch at", c, part)
    print("P=%d: theta^4 == (-1)^z W/W0 for all 126: %s   (# z odd = %d)"
          % (P, ok, n_odd))
    assert ok
    data = {"P": P, "branch": a,
            "pairs": [[[c[0], c[1]], list(S), z] for (c, S, z) in pairs],
            "Wmod": {"%d,%d" % k: v for k, v in Wmod.items()}}
    json.dump(data, open(os.path.join(HERE, "data_p%d.json" % P), "w"))
    pickle.dump({"V16": V16, "Q": Q, "F": F}, open(os.path.join(HERE, "truths_p%d.pkl" % P), "wb"))
    return data


if __name__ == "__main__":
    Ps = [int(x) for x in sys.argv[1:]] or [19]
    for P in Ps:
        build(P)
