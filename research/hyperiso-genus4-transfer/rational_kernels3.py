#!/usr/bin/env python3
# Exact (as q->inf) probability that a random hyperelliptic genus-g curve over F_q admits an F_q-rational
# (2,..,2)-isogeny = has a Frobenius-stable maximal isotropic subgroup of J[2].  One sigma per cycle type.
import itertools, math, sys, time, collections
def even_vectors(m): return [v for v in range(1 << m) if bin(v).count('1') % 2 == 0]
def orth(a, b): return bin(a & b).count('1') % 2 == 0
def all_lagrangians(E, g):
    # subspaces stored as frozensets of their full span (0 included); candidates restricted to the orthogonal complement
    idx = {v: i for i, v in enumerate(E)}
    orthmask = [0] * len(E)
    for i, a in enumerate(E):
        msk = 0
        for j, b in enumerate(E):
            if orth(a, b): msk |= 1 << j
        orthmask[i] = msk
    cur = [frozenset([0, v]) for v in E if v]
    for k in range(2, g + 1):
        nxt = set()
        for S in cur:
            sp = set(S); bs = []
            for v in S:
                if v not in sp: bs.append(v)
            # basis of S
            sp = {0}; bs = []
            for v in sorted(S):
                if v not in sp: bs.append(v); sp |= {x ^ v for x in list(sp)}
            cm = (1 << len(E)) - 1
            for b in bs: cm &= orthmask[idx[b]]
            cm &= ~sum(1 << idx[x] for x in S)
            L = list(S)
            while cm:
                lb = cm & -cm; j = lb.bit_length() - 1; cm ^= lb
                w = E[j]
                nxt.add(frozenset(L + [x ^ w for x in L]))
        cur = list(nxt)
    return cur
def matching_subgroups(n):
    g = (n - 2) // 2; res = set(); pts = list(range(n)); mask = (1 << (n - 1)) - 1
    def dc(a, b):
        v = (1 << a) | (1 << b)
        if (v >> (n - 1)) & 1: v ^= (1 << n) - 1
        return v & mask
    def rec(rem, gens):
        if len(gens) == g:
            s = {0}
            for b in gens: s |= {x ^ b for x in list(s)}
            res.add(frozenset(s)); return
        a = rem[0]
        for b in rem[1:]: rec([x for x in rem if x not in (a, b)], gens + [dc(a, b)])
    rec(pts, []); return res
def types(deg):
    out = []
    def rec(rem, maxpart, acc):
        if rem == 0:
            w = 1.0
            for i, mi in acc.items(): w /= (i ** mi) * math.factorial(mi)
            out.append((tuple(sorted(acc.items(), reverse=True)), w)); return
        for p in range(min(maxpart, rem), 0, -1):
            acc2 = dict(acc); acc2[p] = acc2.get(p, 0) + 1; rec(rem - p, p, acc2)
    rec(deg, deg, {}); return out
def perm_of_type(ty, n, fixed_inf):
    perm = list(range(n)); i = 0
    for L, c in ty:
        for _ in range(c):
            for a in range(L - 1): perm[i + a] = i + a + 1
            perm[i + L - 1] = i; i += L
    return perm
def mk(n, perm):
    m = n - 1; mask = (1 << m) - 1
    def act(v):
        t = 0
        while v:
            b = v & -v; i = b.bit_length() - 1; t |= 1 << perm[i]; v ^= b
        if (t >> m) & 1: t ^= (1 << n) - 1
        return t & mask
    return act
t0 = time.time()
summary = []
for g in (2, 3, 4, 5):
    n = 2 * g + 2; E = even_vectors(n - 1)
    lags = all_lagrangians(E, g)
    exp = math.prod(2 ** i + 1 for i in range(1, g + 1))
    tract = matching_subgroups(n)
    bases = []
    for S in lags:
        sp = set(); bs = []
        for v in sorted(S):
            if v not in sp: bs.append(v); sp |= {x ^ v for x in list(sp)}
        bases.append(bs)
    print("g=%d: %d Lagrangians (expected %d), %d of Weierstrass-pairing type [%.0fs]" % (g, len(lags), exp, len(tract), time.time() - t0)); sys.stdout.flush()
    for fixed_inf in (False, True):
        deg = n - 1 if fixed_inf else n
        P_any = 0.0; P_pair = 0.0; mean = 0.0; mean_pair = 0.0; rows = []
        for ty, w in types(deg):
            act = mk(n, perm_of_type(ty, n, fixed_inf))
            cnt = 0; cp = 0
            for S, bs in zip(lags, bases):
                if all(act(b) in S for b in bs):
                    cnt += 1
                    if S in tract: cp += 1
            if cnt: P_any += w
            if cp: P_pair += w
            mean += w * cnt; mean_pair += w * cp
            if w >= 0.01: rows.append((ty, w, cnt, cp))
        print("g=%d %-11s P(>=1 F_q-stable maximal isotropic in J[2]) = %.4f | of Weierstrass-pairing type: %.4f | mean # = %.3f (pairing %.3f)" % (
            g, "odd-deg" if fixed_inf else "even-deg", P_any, P_pair, mean, mean_pair)); sys.stdout.flush()
        for ty, w, cnt, cp in sorted(rows, key=lambda r: -r[1])[:9]:
            print("      type %-22s prob=%.4f  stable=%d (pairing-type %d)" % ('(' + ','.join(','.join(['%d' % L] * c) for L, c in ty) + ')', w, cnt, cp))
        summary.append((g, "odd" if fixed_inf else "even", P_any, P_pair, mean))
print("SUMMARY (g, model, P(>=1 stable), P(>=1 pairing-type), mean):")
for s in summary: print("  ", s)
