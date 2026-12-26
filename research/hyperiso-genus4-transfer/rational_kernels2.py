#!/usr/bin/env python3
# F_q-rational (2,..,2)-isogenies from a random hyperelliptic Jacobian: count Frobenius-stable maximal
# isotropic subgroups of J[2].  J[2] = even-weight vectors of F_2^(n-1), n = 2g+2 Weierstrass points.
import random, math, collections, sys, time
random.seed(20261129)
def even_vectors(m): return [v for v in range(1 << m) if bin(v).count('1') % 2 == 0]
def span(basis):
    s = {0}
    for b in basis: s |= {x ^ b for x in list(s)}
    return s
def orth(a, b): return bin(a & b).count('1') % 2 == 0
def matching_subgroups(n):
    g = (n - 2) // 2; res = set(); pts = list(range(n)); mask = (1 << (n - 1)) - 1
    def dc(a, b):
        v = (1 << a) | (1 << b)
        if (v >> (n - 1)) & 1: v ^= (1 << n) - 1
        return v & mask
    def rec(rem, gens):
        if len(gens) == g: res.add(frozenset(span(gens))); return
        a = rem[0]
        for b in rem[1:]: rec([x for x in rem if x not in (a, b)], gens + [dc(a, b)])
    rec(pts, []); return res
def poly_types(deg):
    types = []
    def rec(rem, maxpart, acc):
        if rem == 0:
            w = 1.0
            for i, mi in acc.items(): w /= (i ** mi) * math.factorial(mi)
            types.append((dict(acc), w)); return
        for p in range(min(maxpart, rem), 0, -1):
            acc2 = dict(acc); acc2[p] = acc2.get(p, 0) + 1; rec(rem - p, p, acc2)
    rec(deg, deg, {}); Z = sum(w for _, w in types); return [(t, w / Z) for t, w in types]
def sample_perm(ty, n, fixed_inf):
    cyc = []
    for L, c in ty.items(): cyc += [L] * c
    pts = list(range(n - 1)) if fixed_inf else list(range(n)); random.shuffle(pts)
    perm = list(range(n)); i = 0
    for L in cyc:
        blk = pts[i:i + L]; i += L
        for a, b in zip(blk, blk[1:] + blk[:1]): perm[a] = b
    return perm
def act_fn(n, perm):
    full = (1 << n) - 1; mask = (1 << (n - 1)) - 1
    def act(v):
        t = 0
        for i in range(n - 1):
            if (v >> i) & 1: t |= 1 << perm[i]
        if (t >> (n - 1)) & 1: t ^= full
        return t & mask
    return act
def stable_lagrangians(E, act, g):
    # recursive enumeration of sigma-stable isotropic subspaces
    res = []
    def rec(Lset, Lbasis, k):
        if k == g: res.append(frozenset(Lset)); return
        W = [w for w in E if w not in Lset and all(orth(w, b) for b in Lbasis) and (act(w) ^ w) in Lset]
        seen = set()
        for w in W:
            # canonical coset representative: skip if w + l (l in L) is a smaller element of W already used
            cos = frozenset(w ^ l for l in Lset)
            if cos in seen: continue
            seen.add(cos)
            rec(Lset | {x ^ w for x in Lset}, Lbasis + [w], k + 1)
    rec({0}, [], 0)
    return res
t0 = time.time()
for g in (2, 3, 4, 5, 6):
    n = 2 * g + 2; E = even_vectors(n - 1)
    tract = matching_subgroups(n)
    exp = math.prod(2 ** i + 1 for i in range(1, g + 1))
    for fixed_inf in (False, True):
        types = poly_types(n - 1 if fixed_inf else n)
        ns = 20000 if g <= 4 else 6000
        hist = collections.Counter(); histT = collections.Counter(); wsum = 0.0; per_type = collections.defaultdict(list)
        for _ in range(ns):
            ty, w = random.choices(types, weights=[w for _, w in types])[0]
            act = act_fn(n, sample_perm(ty, n, fixed_inf))
            S = stable_lagrangians(E, act, g)
            cT = sum(1 for L in S if L in tract)
            hist[len(S)] += w; histT[cT] += w; wsum += w
            key = ','.join(str(L) for L, c in sorted(ty.items(), reverse=True) for _ in range(c))
            per_type[key].append((len(S), cT))
        p_any = sum(c for k, c in hist.items() if k >= 1) / wsum
        p_anyT = sum(c for k, c in histT.items() if k >= 1) / wsum
        mean = sum(k * c for k, c in hist.items()) / wsum; meanT = sum(k * c for k, c in histT.items()) / wsum
        print("g=%d %-22s P(>=1 F_q-stable maximal isotropic in J[2]) = %.4f | Weierstrass-pairing (tractable) only = %.4f | mean #stable = %.3f (tractable %.3f) | #matchings-subgroups %d of %d Lagrangians [%.0fs]" % (
            g, "odd-deg (inf in F_q)" if fixed_inf else "even-deg", p_any, p_anyT, mean, meanT, len(tract), exp, time.time() - t0)); sys.stdout.flush()
        if g == 3:
            tab = {k: (sum(a for a, b in v) / len(v), sum(b for a, b in v) / len(v), len(v)) for k, v in per_type.items()}
            for k in sorted(tab, key=lambda s: -int(s.split(',')[0])):
                if tab[k][2] >= 100: print("      type (%s): mean stable all = %.2f, tractable = %.2f  [n=%d]" % (k, tab[k][0], tab[k][1], tab[k][2]))
