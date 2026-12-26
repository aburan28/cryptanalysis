#!/usr/bin/env python3
"""Frozen explicit bivariate S6 factor-base resultant micro-benchmark."""

import argparse
import hashlib
import itertools
import json
import resource
import sys
import time
from collections import defaultdict
from pathlib import Path


CURVES = [
    (4099, 3368, 1303, 4073, (2, 1636), 11),
    (65519, 35217, 65113, 65831, (0, 23000), 17),
    (131071, 35095, 108302, 131009, (1, 58832), 19),
    (524287, 45093, 323012, 524497, (0, 415214), 24),
]
KEYS = ("M", "S", "A", "I", "legendre", "sqrt")


class Field:
    def __init__(self, p):
        self.p = p
        self.reset()

    def reset(self):
        self.counts = dict.fromkeys(KEYS, 0)

    def add(self, x, y):
        self.counts["A"] += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.counts["A"] += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.counts["M"] += 1
        return x * y % self.p

    def sq(self, x):
        self.counts["S"] += 1
        return x * x % self.p

    def exp(self, x, e):
        out = 1
        while e:
            if e & 1:
                out = self.mul(out, x)
            e >>= 1
            if e:
                x = self.sq(x)
        return out

    def inv(self, x):
        assert x % self.p
        self.counts["I"] += 1
        return self.exp(x, self.p - 2)

    def lift(self, a, b, x):
        rhs = self.add(self.add(self.mul(self.sq(x), x), self.mul(a, x)), b)
        if rhs == 0:
            return x, 0
        self.counts["legendre"] += 1
        if self.exp(rhs, (self.p - 1) // 2) != 1:
            return None
        assert self.p % 4 == 3
        self.counts["sqrt"] += 1
        y = self.exp(rhs, (self.p + 1) // 4)
        assert self.sq(y) == rhs
        return x, y if y % 2 == 0 else self.p - y


def fp(c):
    return c["M"] + c["S"] + c["A"]


def branches():
    return dict.fromkeys(("identity", "inverse", "doubling", "ordinary"), 0)


def add(F, a, P, Q, B):
    if P is None or Q is None:
        B["identity"] += 1
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if F.add(y, v) == 0:
            B["inverse"] += 1
            return None
        assert y == v and y != 0
        B["doubling"] += 1
        lam = F.mul(F.add(F.mul(3, F.sq(x)), a), F.inv(F.mul(2, y)))
    else:
        B["ordinary"] += 1
        lam = F.mul(F.sub(v, y), F.inv(F.sub(u, x)))
    z = F.sub(F.sub(F.sq(lam), x), u)
    return z, F.sub(F.mul(lam, F.sub(x, z)), y)


def neg(P, p):
    return None if P is None else (P[0], -P[1] % p)


def mul(F, a, P, k, B):
    out = None
    while k:
        if k & 1:
            out = add(F, a, out, P, B)
        k >>= 1
        if k:
            P = add(F, a, P, P, B)
    return out


def draw(mod, tag, start=0):
    limit = (1 << 256) // mod * mod
    nonce = start
    while True:
        word = int.from_bytes(hashlib.sha256(f"{tag}/{nonce}".encode()).digest(), "big")
        if word < limit:
            return word % mod, nonce
        nonce += 1




def inputs(F, a, b, r, G, n):
    base = []
    tested = 0
    offset, _ = draw(F.p, f"prime-m6-bivar-resultant/1/base-offset/{r}")
    step0, _ = draw(F.p - 1, f"prime-m6-bivar-resultant/1/base-step/{r}")
    step = step0 + 1
    for k in range(F.p):
        x = (offset + k * step) % F.p
        tested += 1
        if x == G[0]:
            continue
        P = F.lift(a, b, x)
        if P is not None:
            base.append(P)
            if len(base) == n:
                break
    assert len(base) == n and len({P[0] for P in base}) == n
    nonce = 0
    bx = {P[0] for P in base}
    while True:
        x, nonce = draw(F.p, f"prime-m6-bivar-resultant/1/Q/{r}", nonce)
        tested += 1
        Q = F.lift(a, b, x)
        if Q is not None and x not in bx and x != G[0]:
            break
        nonce += 1
    return base, Q, tested, nonce


def sources(F, a, G, Q, pin, r):
    out = []
    for i in range(8):
        nonce = 0
        F.reset()
        B = branches()
        while True:
            u0, nonce = draw(r - 1, f"prime-m6-bivar-resultant/1/source/{r}/{i}", nonce)
            u = u0 + 1
            T = add(F, a, Q, mul(F, a, G, u, B), B)
            if T is not None:
                R = add(F, a, T, neg(pin, F.p), B)
                if R is None:
                    nonce += 1
                    continue
                out.append({"T": T, "R": R, "u": u, "nonce": nonce,
                            "counts": F.counts.copy(), "branches": B})
                break
            nonce += 1
    return out


def poly_add(F, A, B):
    c = [F.add(A[i] if i < len(A) else 0,
               B[i] if i < len(B) else 0) for i in range(max(len(A), len(B)))]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def poly_sub(F, A, B):
    c = [F.sub(A[i] if i < len(A) else 0,
               B[i] if i < len(B) else 0) for i in range(max(len(A), len(B)))]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def poly_mul(F, A, B):
    c = [0] * (len(A) + len(B) - 1)
    for i, x in enumerate(A):
        for j, y in enumerate(B):
            c[i+j] = F.add(c[i+j], F.mul(x, y))
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def poly_scale(F, A, k):
    return [F.mul(x, k) for x in A]


def s3_constant(F, u, v, a, b):
    uv = F.mul(u, v)
    upv = F.add(u, v)
    A0 = F.sub(F.sq(F.sub(uv, a)), F.mul(4, F.mul(b, upv)))
    A1 = F.mul(-2, F.add(F.mul(upv, F.add(uv, a)), F.mul(2, b)))
    A2 = F.sq(F.sub(u, v))
    return ([A0], [A1], [A2])


def s3_variable(F, w, a, b):
    Y = [0, 1]
    wY = poly_scale(F, Y, w)
    wpY = poly_add(F, [w], Y)
    B0 = poly_sub(F, poly_mul(F, poly_sub(F, wY, [a]),
                                  poly_sub(F, wY, [a])),
                  poly_scale(F, wpY, F.mul(4, b)))
    B1 = poly_scale(F, poly_add(F,
                    poly_mul(F, wpY, poly_add(F, wY, [a])),
                    [F.mul(2, b)]), -2)
    B2 = poly_mul(F, poly_sub(F, [w], Y), poly_sub(F, [w], Y))
    return B0, B1, B2


def s4(F, u, v, w, a, b):
    A = s3_constant(F, u, v, a, b)
    B = s3_variable(F, w, a, b)
    # A drops to linear for u=v; the padded quadratic formula is invalid.
    if A[2][0] == 0:
        a0, a1 = A[0][0], A[1][0]
        if a1 == 0:
            return [F.sq(a0)]
        return poly_add(F,
                        poly_sub(F, poly_scale(F, B[2], F.sq(a0)),
                                 poly_scale(F, B[1], F.mul(a0, a1))),
                        poly_scale(F, B[0], F.sq(a1)))
    C = poly_sub(F, poly_scale(F, B[0], A[2][0]),
                 poly_scale(F, B[2], A[0][0]))
    D = poly_sub(F, poly_scale(F, B[1], A[2][0]),
                 poly_scale(F, B[2], A[1][0]))
    E = poly_sub(F, poly_scale(F, B[0], A[1][0]),
                 poly_scale(F, B[1], A[0][0]))
    return poly_sub(F, poly_mul(F, C, C), poly_mul(F, D, E))


def s4_formal(F, u, v, w, a, b):
    """Fixed-degree S4 polynomial; preserve projective factors on degree drops."""
    A = s3_constant(F, u, v, a, b)
    B = s3_variable(F, w, a, b)
    C = poly_sub(F, poly_scale(F, B[0], A[2][0]),
                 poly_scale(F, B[2], A[0][0]))
    D = poly_sub(F, poly_scale(F, B[1], A[2][0]),
                 poly_scale(F, B[2], A[1][0]))
    E = poly_sub(F, poly_scale(F, B[0], A[1][0]),
                 poly_scale(F, B[1], A[0][0]))
    return poly_sub(F, poly_mul(F, C, C), poly_mul(F, D, E))


def resultant(F, A, B):
    A = list(A)
    B = list(B)
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    while len(B) > 1 and B[-1] == 0:
        B.pop()
    if A == [0] or B == [0]:
        return 0
    m, n = len(A)-1, len(B)-1
    if m == 0:
        return F.exp(A[0], n)
    if n == 0:
        return F.exp(B[0], m)
    size = m+n
    rows = []
    for i in range(n):
        row = [0]*size
        row[i:i+m+1] = A[::-1]
        rows.append(row)
    for i in range(m):
        row = [0]*size
        row[i:i+n+1] = B[::-1]
        rows.append(row)
    det = 1
    for k in range(size):
        pivot = next((i for i in range(k,size) if rows[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            rows[k], rows[pivot] = rows[pivot], rows[k]
            det = F.sub(0, det)
        value = rows[k][k]
        det = F.mul(det, value)
        inverse = F.inv(value)
        for i in range(k+1,size):
            if not rows[i][k]:
                continue
            factor = F.mul(rows[i][k], inverse)
            for j in range(k+1,size):
                rows[i][j] = F.sub(rows[i][j], F.mul(factor, rows[k][j]))
    return det


def resultant_fixed4(F, A, B):
    """Formal quartic resultant, including specialized leading-degree drops."""
    assert len(A) <= 5 and len(B) <= 5
    A = (list(A) + [0]*5)[:5][::-1]
    B = (list(B) + [0]*5)[:5][::-1]
    rows = []
    for i in range(4):
        row = [0]*8
        row[i:i+5] = A
        rows.append(row)
    for i in range(4):
        row = [0]*8
        row[i:i+5] = B
        rows.append(row)
    det = 1
    for k in range(8):
        pivot = next((i for i in range(k,8) if rows[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            rows[k], rows[pivot] = rows[pivot], rows[k]
            det = F.sub(0, det)
        value = rows[k][k]
        det = F.mul(det, value)
        inverse = F.inv(value)
        for i in range(k+1,8):
            if not rows[i][k]:
                continue
            factor = F.mul(rows[i][k], inverse)
            for j in range(k+1,8):
                rows[i][j] = F.sub(rows[i][j], F.mul(factor, rows[k][j]))
    return det


def signed_sum(F, a, base, ids, mask, B):
    P = None
    for j, i in enumerate(ids):
        Q = neg(base[i], F.p) if mask & (1 << j) else base[i]
        P = add(F, a, P, Q, B)
    return P


def recover_sign(F, a, base, pin, R, ids, B):
    for mask in range(32):
        S = signed_sum(F, a, base, ids, mask, B)
        if S == R:
            T = add(F, a, pin, S, B)
            assert T is not None
            return mask
    return None


def direct23(F, a, base, sources):
    F.reset()
    B = branches()
    triples = defaultdict(list)
    for ids in itertools.combinations(range(1,len(base)),3):
        label_mask = sum(1 << i for i in ids)
        for sign_mask in range(8):
            S = signed_sum(F, a, base, ids, sign_mask, B)
            triples[S].append((ids,label_mask,sign_mask))
    pairs = []
    for ids in itertools.combinations(range(1,len(base)),2):
        label_mask = sum(1 << i for i in ids)
        for sign_mask in range(4):
            S = signed_sum(F, a, base, ids, sign_mask, B)
            pairs.append((S,ids,label_mask,sign_mask))
    setup_counts = F.counts.copy()
    rows=[]
    total_query=dict.fromkeys(KEYS,0)
    for item in sources:
        F.reset()
        R=item["R"]
        probes=overlaps=0
        found=None
        for S,ids,mask,sign_mask in pairs:
            residual=add(F,a,R,neg(S,F.p),B)
            probes += 1
            for tids,tmask,tsign in triples.get(residual,[]):
                if mask&tmask:
                    overlaps+=1
                    continue
                witness_ids=tuple(sorted(ids+tids))
                verify=add(F,a,S,signed_sum(F,a,base,tids,tsign,B),B)
                assert verify==R
                found={"pair_ids":ids,"pair_sign_mask":sign_mask,
                       "triple_ids":tids,"triple_sign_mask":tsign,
                       "five_ids":witness_ids}
                break
            if found is not None:
                break
        counts=F.counts.copy()
        for k in KEYS:
            total_query[k]+=counts[k]
        rows.append({"hit":found is not None,"witness":found,
                     "probes":probes,"label_overlaps":overlaps,"counts":counts})
    return {"triple_entries":8*__import__('math').comb(len(base)-1,3),
            "pair_entries":len(pairs),"setup_counts":setup_counts,
            "query_counts":total_query,"sources":rows,"branches":B}


def poly_eval(F, A, x):
    v = 0
    for c in reversed(A):
        v = F.add(F.mul(v, x), c)
    return v


def poly_divmod(F, A, B):
    A = list(A)
    assert B != [0]
    if len(A) < len(B):
        return [0], A
    q = [0] * (len(A) - len(B) + 1)
    inv = F.inv(B[-1])
    while A != [0] and len(A) >= len(B):
        d = len(A) - len(B)
        c = F.mul(A[-1], inv)
        q[d] = c
        for j, bj in enumerate(B):
            A[d+j] = F.sub(A[d+j], F.mul(c, bj))
        while len(A) > 1 and A[-1] == 0:
            A.pop()
    return q, A


def poly_gcd(F, A, B):
    while B != [0]:
        _, rem = poly_divmod(F, A, B)
        A, B = B, rem
    return poly_scale(F, A, F.inv(A[-1]))


def product_tree(F, polys):
    level = polys
    peak = sum(len(x) for x in level)
    while len(level) > 1:
        next_level = []
        for i in range(0, len(level), 2):
            next_level.append(poly_mul(F, level[i], level[i+1])
                              if i+1 < len(level) else level[i])
        peak = max(peak, sum(len(x) for x in level+next_level))
        level = next_level
    return level[0], peak


def lagrange_basis(F):
    basis = []
    for i in range(17):
        numerator = [1]
        denominator = 1
        for j in range(17):
            if i == j:
                continue
            numerator = poly_mul(F, numerator, [-j, 1])
            denominator = F.mul(denominator, F.sub(i, j))
        basis.append(poly_scale(F, numerator, F.inv(denominator)))
    assert all(poly_eval(F, row, j) == (i == j)
               for i, row in enumerate(basis) for j in range(17))
    return basis


def s6_value(F, a, b, x, y, jkl, rx):
    A = s4_formal(F, x, y, jkl[0], a, b)
    B = s4_formal(F, jkl[1], jkl[2], rx, a, b)
    return resultant_fixed4(F, A, B)


def interpolate_h(F, a, b, jkl, rx, basis):
    B = s4_formal(F, jkl[1], jkl[2], rx, a, b)
    values = [[resultant_fixed4(F, s4_formal(F, x, y, jkl[0], a, b), B)
               for y in range(17)] for x in range(17)]
    # Tensor interpolation: H(X,Y) = sum_i,j H(i,j)L_i(X)L_j(Y).
    temp = [[0]*17 for _ in range(17)]
    for k in range(17):
        for j in range(17):
            v = 0
            for i in range(17):
                v = F.add(v, F.mul(basis[i][k], values[i][j]))
            temp[k][j] = v
    coeff = [[0]*17 for _ in range(17)]
    for k in range(17):
        for ell in range(17):
            v = 0
            for j in range(17):
                v = F.add(v, F.mul(temp[k][j], basis[j][ell]))
            coeff[k][ell] = v
    for x, y in ((17,18),(18,17),(19,20),(20,19)):
        v = poly_eval(F, [poly_eval(F, row, y) for row in coeff], x)
        assert v == resultant_fixed4(F, s4_formal(F, x, y, jkl[0], a, b), B)
    return coeff


def specialize_x(F, coeff, y):
    out = [poly_eval(F, row, y) for row in coeff]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def specialize_y(F, coeff, x):
    out = []
    for ell in range(17):
        out.append(poly_eval(F, [coeff[k][ell] for k in range(17)], x))
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def sieve_trial(F, a, b, base, source, ids, g, basis):
    F.reset()
    branches_count = branches()
    xs = [P[0] for P in base]
    jkl = [xs[i] for i in ids]
    coeff = interpolate_h(F, a, b, jkl, source['R'][0], basis)
    factors = [specialize_x(F, coeff, x) for x in xs[1:]]
    product, peak = product_tree(F, factors)
    d = len(product)-1
    gcd_x = poly_gcd(F, product, g)
    roots_x = [i for i in range(1,len(base))
               if poly_eval(F,gcd_x,xs[i]) == 0]
    pair_candidates = overlap = false_candidates = 0
    witnesses = []
    checked = set()
    for i in roots_x:
        if i in ids:
            overlap += 1
            continue
        h_y = specialize_y(F, coeff, xs[i])
        gcd_y = g if h_y == [0] else poly_gcd(F, h_y, g)
        for j in range(1,len(base)):
            if poly_eval(F,gcd_y,xs[j]) != 0:
                continue
            if j == i or j in ids:
                overlap += 1
                continue
            labels = tuple(sorted((*ids,i,j)))
            if labels in checked:
                continue
            checked.add(labels)
            pair_candidates += 1
            found = []
            for mask in range(32):
                S = signed_sum(F,a,base,labels,mask,branches_count)
                if S == source['R']:
                    assert add(F,a,base[0],S,branches_count) == source['T']
                    found.append(mask)
            if found:
                witnesses.append({'ids':labels,'sign_masks':found})
            else:
                false_candidates += 1
    return {'triple':ids,'degree':d,'roots_x':len(roots_x),
            'pair_candidates':pair_candidates,'overlap':overlap,
            'false_candidates':false_candidates,'witnesses':witnesses,
            'peak_coefficient_slots':max(peak, 289+sum(len(x) for x in factors)+len(product)+len(g)),
            'counts':F.counts.copy(),'branches':branches_count}


def triples(r, n):
    all_ids = itertools.combinations(range(1,n),3)
    return [ids for _, ids in sorted(
        (hashlib.sha256(f'prime-m6-bivar-resultant/1/triple/{r}/{ids}'.encode()).digest(), ids)
        for ids in all_ids)[:8]]


def run_curve(spec):
    p,a,b,r,G,n = spec
    started = time.perf_counter()
    F = Field(p)
    base,Q,tested,q_nonce = inputs(F,a,b,r,G,n)
    base_counts = F.counts.copy()
    src = sources(F,a,G,Q,base[0],r)
    F.reset()
    basis = lagrange_basis(F)
    g, g_peak = product_tree(F,[[-P[0],1] for P in base[1:]])
    shared_counts = F.counts.copy()
    chosen = triples(r,n)
    trials = []
    for source_index, item in enumerate(src):
        for ids in chosen:
            row = sieve_trial(F,a,b,base,item,ids,g,basis)
            row['source_index'] = source_index
            trials.append(row)
    direct = direct23(F,a,base,src)
    return {'p':p,'a':a,'b':b,'r':r,'G':G,'N':n,'base':base,'Q':Q,
            'q_nonce':q_nonce,'x_tests':tested,'base_counts':base_counts,
            'sources':src,'triples':chosen,'shared_counts':shared_counts,
            'shared_peak_coefficient_slots':g_peak+17*17,
            'trials':trials,'direct23':direct,
            'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1024 if sys.platform.startswith('linux') else 1),
            'wall_s':time.perf_counter()-started}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',required=True)
    args=ap.parse_args()
    out={'schema':1,'mechanism':'explicit bivariate S6 split resultant','curves':[]}
    for spec in CURVES:
        row=run_curve(spec)
        out['curves'].append(row)
        print(row['r'],sum(bool(t['witnesses']) for t in row['trials']),
              max(t['degree'] for t in row['trials']),row['wall_s'],flush=True)
    path=Path(args.output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()


