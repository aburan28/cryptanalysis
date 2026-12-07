#!/usr/bin/env python3
# How many F_q-rational (2,...,2)-isogenies does a random hyperelliptic Jacobian admit?
# J[2] = even-weight vectors of F_2^(n-1) (n = 2g+2 Weierstrass points, last one normalised to 0),
# Weil pairing = dot product mod 2.  Frobenius = a permutation sigma of the Weierstrass points.
# Count Lagrangians (maximal isotropic subgroups) fixed by sigma.  Pure python; no Sage.
import itertools, random, math, collections, sys, time
random.seed(20261129)

def lagrangians(n):
    g = (n - 2) // 2; m = n - 1
    E = [v for v in range(1 << m) if bin(v).count('1') % 2 == 0]
    orth = lambda a, b: bin(a & b).count('1') % 2 == 0
    spaces = {(0,)}           # each space = tuple of basis vectors in echelon form (start with zero space)
    def canon(basis):
        # reduced row echelon form of the span, as a sorted tuple of pivots-reduced vectors
        rows = sorted(set(basis), reverse=True)
        piv = []
        for r in rows:
            for p in piv:
                lb = p.bit_length() - 1
                if (r >> lb) & 1: r ^= p
            if r: piv.append(r); piv.sort(reverse=True)
        out = []
        for r in piv:
            for p in piv:
                if p is r: continue
                if (r >> (p.bit_length() - 1)) & 1: r ^= p
            out.append(r)
        return tuple(sorted(out))
    cur = {canon([v]) for v in E if v}
    if g == 1: return [frozenset(span(s)) for s in cur]
    def span(basis):
        s = {0}
        for b in basis:
            s |= {x ^ b for x in list(s)}
        return s
    for k in range(2, g + 1):
        nxt = set()
        for s in cur:
            sp = span(s)
            for w in E:
                if w in sp or any(not orth(w, b) for b in s): continue
                nxt.add(canon(list(s) + [w]))
        cur = nxt
    return [frozenset(span(s)) for s in cur]

def matching_subgroups(n):
    g = (n - 2) // 2
    pts = list(range(n))
    res = set()
    def diff_class(a, b):      # [W_a - W_b] : even-weight vector supported on {a,b} (n-th coordinate normalised)
        v = (1 << a) | (1 << b)
        if (v >> (n - 1)) & 1: v ^= (1 << n) - 1
        v &= (1 << (n - 1)) - 1
        return v
    def rec(rem, gens):
        if len(gens) == g:
            sp = {0}
            for b in gens: sp |= {x ^ b for x in list(sp)}
            res.add(frozenset(sp)); return
        a = rem[0]
        for b in rem[1:]:
            r2 = [x for x in rem if x not in (a, b)]
            rec(r2, gens + [diff_class(a, b)])
    rec(pts, [])
    return res

def sigma_matrix(n, perm):
    # perm: tuple image of point i (0-based) ; returns function on classes
    full = (1 << n) - 1
    def act(v):
        t = 0
        for i in range(n - 1):
            if (v >> i) & 1: t |= 1 << perm[i]
        if (t >> (n - 1)) & 1: t ^= full
        return t & ((1 << (n - 1)) - 1)
    return act

def poly_types(deg):
    # factorisation types of a random monic polynomial of degree deg with weights 1/prod(i^m_i m_i!)
    types = []
    def rec(rem, maxpart, acc):
        if rem == 0:
            w = 1.0
            for i, mi in acc.items(): w /= (i ** mi) * math.factorial(mi)
            types.append((dict(acc), w)); return
        for p in range(min(maxpart, rem), 0, -1):
            acc2 = dict(acc); acc2[p] = acc2.get(p, 0) + 1
            rec(rem - p, p, acc2)
    rec(deg, deg, {})
    Z = sum(w for _, w in types)
    return [(t, w / Z) for t, w in types]

def sample_perm(ty, n, fixed_inf):
    cyc = []
    for L, c in ty.items(): cyc += [L] * c
    pts = list(range(n - 1)) if fixed_inf else list(range(n))
    random.shuffle(pts)
    perm = list(range(n))
    i = 0
    for L in cyc:
        blk = pts[i:i + L]; i += L
        for a, b in zip(blk, blk[1:] + blk[:1]): perm[a] = b
    return tuple(perm)

def study(g, fixed_inf, nsamp, lags, tract):
    n = 2 * g + 2
    deg = n - 1 if fixed_inf else n
    types = poly_types(deg)
    hist = collections.Counter(); histT = collections.Counter(); wsum = 0.0
    per_type = {}
    for _ in range(nsamp):
        ty, w = random.choices(types, weights=[w for _, w in types])[0]
        act = sigma_matrix(n, sample_perm(ty, n, fixed_inf))
        cnt = 0; cntT = 0
        for L in lags:
            ok = all(act(b) in L for b in basis_of[L])
            if ok:
                cnt += 1
                if L in tract: cntT += 1
        key = tuple(sorted(collections.Counter({L: c for L, c in ty.items()}).items()))
        per_type.setdefault(key, []).append(cnt)
        hist[cnt] += w; histT[cntT] += w; wsum += w
    p_any = sum(c for k, c in hist.items() if k >= 1) / wsum
    p_anyT = sum(c for k, c in histT.items() if k >= 1) / wsum
    mean = sum(k * c for k, c in hist.items()) / wsum
    meanT = sum(k * c for k, c in histT.items()) / wsum
    return p_any, p_anyT, mean, meanT, per_type

t0 = time.time()
for g in (2, 3, 4, 5):
    n = 2 * g + 2
    lags = lagrangians(n)
    tract = matching_subgroups(n)
    basis_of = {}
    for L in lags:
        bs = []; sp = {0}
        for v in sorted(L):
            if v not in sp:
                bs.append(v); sp |= {x ^ v for x in list(sp)}
        basis_of[L] = bs
    exp = math.prod(2 ** i + 1 for i in range(1, g + 1))
    print("g=%d n=%d: Lagrangians %d (expected %d), Weierstrass-pairing subgroups %d  [%.0fs]" % (g, n, len(lags), exp, len(tract), time.time() - t0)); sys.stdout.flush()
    for fixed_inf in (False, True):
        if g == 2 and not fixed_inf: pass
        ns = 6000 if g <= 4 else 3000
        p_any, p_anyT, mean, meanT, per_type = study(g, fixed_inf, ns, lags, tract)
        print("   model=%s: P(>=1 stable maximal isotropic)=%.4f  tractable-only=%.4f | mean #stable=%.3f (tractable %.3f)" % ("odd-deg (inf rational)" if fixed_inf else "even-deg", p_any, p_anyT, mean, meanT)); sys.stdout.flush()
        if g == 3 and not fixed_inf:
            # Smith's table: number of F_q-rational TRACTABLE subgroups by factorisation type of F (deg 8)
            tab = {}
            for key, lst in per_type.items():
                ty = '(%s)' % ','.join(str(L) for L, c in sorted(key, reverse=True) for _ in range(c))
                tab[ty] = (sum(lst) / len(lst), len(lst))
            for ty in ("(8)", "(6,2)", "(6,1,1)", "(4,2,1,1)", "(4,4)", "(4,2,2)", "(2,2,2,2)", "(2,1,1,1,1,1,1)", "(1,1,1,1,1,1,1,1)"):
                print("      type %s: mean stable (all) = %s  [n=%d]" % (ty, ("%.2f" % tab[ty][0]) if ty in tab else "n/a", tab[ty][1] if ty in tab else 0))
