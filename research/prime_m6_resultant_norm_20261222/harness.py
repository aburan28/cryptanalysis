#!/usr/bin/env python3
"""Frozen explicit symmetric-power S6 norm and signed direct 2+3 gate."""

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
    offset, _ = draw(F.p, f"prime-m6-resultant-norm/1/base-offset/{r}")
    step0, _ = draw(F.p - 1, f"prime-m6-resultant-norm/1/base-step/{r}")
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
        x, nonce = draw(F.p, f"prime-m6-resultant-norm/1/Q/{r}", nonce)
        tested += 1
        Q = F.lift(a, b, x)
        if Q is not None and x not in bx and x != G[0]:
            break
        nonce += 1
    return base, Q, tested, nonce


def sources(F, a, G, Q, pin, r):
    out = []
    for i in range(16):
        nonce = 0
        F.reset()
        B = branches()
        while True:
            u0, nonce = draw(r - 1, f"prime-m6-resultant-norm/1/source/{r}/{i}", nonce)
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


def norm_screen(F, a, b, base, source):
    assert source["R"] is not None
    F.reset()
    B = branches()
    R = source["R"]
    product = 1
    zeros = []
    false_zeros = degree_drops = 0
    triple_cache = {}
    pair_cache = {}
    n = len(base)-1
    for ids in itertools.combinations_with_replacement(range(1,len(base)),5):
        tkey, pkey = ids[:3], ids[3:]
        if tkey not in triple_cache:
            triple_cache[tkey] = s4(F, *(base[i][0] for i in tkey), a, b)
        if pkey not in pair_cache:
            pair_cache[pkey] = s4(F, base[pkey[0]][0], base[pkey[1]][0], R[0], a, b)
        A, C = triple_cache[tkey], pair_cache[pkey]
        degree_drops += (len(A) != 5 or len(C) != 5)
        v = resultant(F, A, C)
        product = F.mul(product, v)
        if v == 0:
            sign_mask = recover_sign(F, a, base, base[0], R, ids, B)
            if sign_mask is None:
                false_zeros += 1
            coeffs = {}
            if sign_mask is not None:
                for j,i in enumerate(ids):
                    coeffs[i] = coeffs.get(i,0) + (-1 if sign_mask & (1<<j) else 1)
                coeffs = {i:c for i,c in coeffs.items() if c}
            zeros.append({"ids":ids,"sign_mask":sign_mask,"coeffs":coeffs,
                          "distinct":len(set(ids))==5})
    assert (product==0)==bool(zeros)
    return {"multiset_factors":__import__('math').comb(n+4,5),
            "distinct_factors":__import__('math').comb(n,5),
            "norm_value":product,"zero_tuples":zeros,
            "false_zeros":false_zeros,"degree_drop_evaluations":degree_drops,
            "triple_cache":len(triple_cache),"pair_cache":len(pair_cache),
            "counts":F.counts.copy(),"branches":B}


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


def signed_support(F,a,base,Q,sources,r):
    F.reset()
    B=branches()
    doubles=[]
    for P in base:
        doubles.append(add(F,a,P,P,B))
    targets={item["R"] for item in sources}
    witnesses={}
    support=set()
    for ids in itertools.combinations(range(1,len(base)),5):
        S=signed_sum(F,a,base,ids,0,B)
        previous=0
        for k in range(32):
            if k:
                gray=k^(k>>1)
                bit=(gray^previous).bit_length()-1
                D=doubles[ids[bit]]
                S=add(F,a,S,neg(D,F.p) if gray&(1<<bit) else D,B)
                previous=gray
            else:
                gray=0
            support.add(S)
            if S in targets and S not in witnesses:
                witnesses[S]={"ids":ids,"sign_mask":gray}
    exclude_q=add(F,a,Q,neg(base[0],F.p),B)
    exclude_o=neg(base[0],F.p)
    eligible=support-{exclude_q,exclude_o}
    assert len(eligible)<=r-2
    return {"support_size":len(support),"eligible_size":len(eligible),
            "p_rel_num":len(eligible),"p_rel_den":r-2,
            "source_witnesses":{str(i):witnesses.get(item["R"]) for i,item in enumerate(sources)},
            "counts":F.counts.copy(),"branches":B}


def run_curve(spec):
    p,a,b,r,G,n=spec
    started=time.perf_counter()
    F=Field(p)
    base,Q,tested,q_nonce=inputs(F,a,b,r,G,n)
    base_counts=F.counts.copy()
    src=sources(F,a,G,Q,base[0],r)
    candidate=norm_screen(F,a,b,base,src[0])
    direct=direct23(F,a,base,src)
    assert direct["sources"][0]["hit"] == any(z["distinct"] and z["sign_mask"] is not None for z in candidate["zero_tuples"])
    one_source_fp=fp(base_counts)+fp(src[0]["counts"])+fp(candidate["counts"])
    direct_cold=fp(base_counts)+sum(fp(x["counts"]) for x in src)+fp(direct["setup_counts"])+fp(direct["query_counts"])
    return {"p":p,"a":a,"b":b,"r":r,"G":G,"N":n,"base":base,
            "Q":Q,"q_nonce":q_nonce,"x_tests":tested,"base_counts":base_counts,
            "sources":src,"norm_source_index":0,"norm":candidate,
            "direct23":direct,"one_source_cold_fp":one_source_fp,
            "direct23_cold_16_fp":direct_cold,
            "peak_rss_bytes":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1024 if sys.platform.startswith('linux') else 1),
            "wall_s":time.perf_counter()-started}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',required=True)
    args=ap.parse_args()
    out={"schema":1,"mechanism":"explicit symmetric-power S6 norm","curves":[]}
    for spec in CURVES:
        row=run_curve(spec)
        out['curves'].append(row)
        print(row['r'],row['norm']['multiset_factors'],
              len(row['norm']['zero_tuples']),row['one_source_cold_fp'],flush=True)
    path=Path(args.output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
