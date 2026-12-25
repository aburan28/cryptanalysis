#!/usr/bin/env python3
"""Independent multiset support, affine witness, and same-Q rho audit."""

import hashlib
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path


HERE = Path(__file__).parent


class Meter:
    def __init__(self, p):
        self.p = p
        self.M = self.S = self.A = self.I = 0

    def mul(self, x, y):
        self.M += 1
        return x * y % self.p

    def sq(self, x):
        self.S += 1
        return x * x % self.p

    def add(self, x, y):
        self.A += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.A += 1
        return (x - y) % self.p

    def power(self, x, n):
        y = 1
        while n:
            if n & 1:
                y = self.mul(y, x)
            n >>= 1
            if n:
                x = self.sq(x)
        return y

    def inv(self, x):
        self.I += 1
        assert x % self.p
        return self.power(x, self.p - 2)

    @property
    def fp(self):
        return self.M + self.S + self.A


def plus(C, a, U, V):
    if U is None:
        return V
    if V is None:
        return U
    x, y = U
    z, w = V
    if x == z:
        if C.add(y, w) == 0:
            return None
        assert U == V and y != 0
        lam = C.mul(C.add(C.mul(3, C.sq(x)), a), C.inv(C.mul(2, y)))
    else:
        lam = C.mul(C.sub(w, y), C.inv(C.sub(z, x)))
    xx = C.sub(C.sub(C.sq(lam), x), z)
    yy = C.sub(C.mul(lam, C.sub(x, xx)), y)
    return xx, yy


def minus(P, p):
    return None if P is None else (P[0], -P[1] % p)


def scale(C, a, P, n):
    R = None
    while n:
        if n & 1:
            R = plus(C, a, R, P)
        n //= 2
        if n:
            P = plus(C, a, P, P)
    return R


def lift(C, a, b, x):
    rhs = (x * x * x + a * x + b) % C.p
    if rhs == 0:
        return (x, 0)
    if pow(rhs, (C.p - 1) // 2, C.p) != 1:
        return None
    y = pow(rhs, (C.p + 1) // 4, C.p)
    assert y * y % C.p == rhs
    return (x, y if y % 2 == 0 else C.p - y)


def draw(mod, tag, nonce=0):
    cutoff = (1 << 256) // mod * mod
    while True:
        h = int.from_bytes(hashlib.sha256(f"{tag}/{nonce}".encode()).digest(), "big")
        if h < cutoff:
            return h % mod, nonce
        nonce += 1


def rebuild(row):
    p,a,b,r,n=(row[k] for k in ("p","a","b","r","N"))
    C=Meter(p)
    G=tuple(row["G"])
    assert (G[1]*G[1]-G[0]**3-a*G[0]-b)%p==0
    assert scale(C,a,G,r) is None
    offset,_=draw(p,f"prime-m6-resultant-norm/1/base-offset/{r}")
    step0,_=draw(p-1,f"prime-m6-resultant-norm/1/base-step/{r}")
    step=step0+1
    base=[]
    for k in range(p):
        x=(offset+k*step)%p
        if x==G[0]:
            continue
        P=lift(C,a,b,x)
        if P is not None:
            base.append(P)
            if len(base)==n: break
    assert [list(P) for P in base]==row["base"]
    bx={P[0] for P in base}
    nonce=0
    while True:
        x,nonce=draw(p,f"prime-m6-resultant-norm/1/Q/{r}",nonce)
        Q=lift(C,a,b,x)
        if Q is not None and x not in bx and x!=G[0]: break
        nonce+=1
    assert Q==tuple(row["Q"]) and nonce==row["q_nonce"]
    assert scale(C,a,Q,r) is None
    return C,G,Q,base


def rho(C, a, G, Q, r):
    """Fresh 16-way plain rho, including jumps, retries and verification."""
    initial = C.fp
    initial_inversions = C.I
    total_steps = 0
    for salt in range(16):
        jump = []
        for j in range(16):
            h = hashlib.sha256(f"prime-m6-resultant-norm/1/rho/{r}/{salt}/{j}".encode()).digest()
            u = 1 + int.from_bytes(h[:16], "big") % (r - 1)
            v = 1 + int.from_bytes(h[16:], "big") % (r - 1)
            R = plus(C, a, scale(C, a, G, u), scale(C, a, Q, v))
            jump.append((R, u, v))

        def step(S):
            X, u, v = S
            j = 0 if X is None else (X[0] ^ X[1] ^ salt) % 16
            J, du, dv = jump[j]
            Y = plus(C, a, X, J)
            uu, vv = (u + du) % r, (v + dv) % r
            return Y, uu, vv

        tortoise = step((None, 0, 0))
        hare = step(tortoise)
        cap = 30 * math.isqrt(r) + 100
        for _ in range(cap):
            total_steps += 1
            if tortoise[0] == hare[0]:
                den = (hare[2] - tortoise[2]) % r
                if den:
                    d = (tortoise[1] - hare[1]) * pow(den, -1, r) % r
                    if scale(C, a, G, d) == Q:
                        return {"scalar": d, "fp_ops": C.fp - initial,
                                "inversions": C.I - initial_inversions,
                                "floyd_iterations": total_steps,
                                "restarts": salt}
                break
            tortoise = step(tortoise)
            hare = step(step(hare))
    raise AssertionError(f"rho failed for r={r}")


def exceptional_controls():
    C = Meter(101)
    a, b = 2, 98
    T = (1, 0)
    assert (T[1] ** 2 - T[0] ** 3 - a * T[0] - b) % 101 == 0
    assert plus(C, a, T, T) is None
    P = (2, 3)
    assert (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % 101 == 0
    assert plus(C, a, P, minus(P, 101)) is None
    assert plus(C, a, P, P) is not None
    assert scale(C, a, P, 3) == plus(C, a, plus(C, a, P, P), P)
    assert plus(C, a, None, P) == P
    return {"p": 101, "fid": 101, "two_torsion": True,
            "inverse_same_x": True, "all_equal_triple": True,
            "projective_infinity": True}


def direct33(p, a, base, sources, expected_hits, common_fp):
    C = Meter(p)
    table = defaultdict(list)
    triples = []
    for ids in itertools.combinations(range(len(base)), 3):
        P = None
        for i in ids:
            P = plus(C, a, P, base[i])
        row = (P, sum(1 << i for i in ids), ids)
        triples.append(row)
        table[P].append(row)
    setup_fp = C.fp
    probes = 0
    hits = []
    for source in sources:
        T = tuple(source["T"])
        found = False
        for P, mask, ids in triples:
            residual = plus(C, a, T, minus(P, p))
            probes += 1
            for Q, qmask, qids in table.get(residual, []):
                if mask & qmask:
                    continue
                check = None
                for label in ids + qids:
                    check = plus(C, a, check, base[label])
                assert check == T
                found = True
                break
            if found:
                break
        hits.append(found)
    assert hits == expected_hits
    return {"triple_entries": len(triples), "setup_fp": setup_fp,
            "query_fp": C.fp-setup_fp, "cold_fp": common_fp+C.fp,
            "probes": probes, "hits": sum(hits)}


def bsgs_logs(C,a,G,points,r):
    m=math.isqrt(r)+1
    baby={}
    S=None
    for j in range(m):
        baby.setdefault(S,j)
        S=plus(C,a,S,G)
    giant=minus(scale(C,a,G,m),C.p)
    out=[]
    for target in points:
        V=target
        for i in range(m+1):
            if V in baby:
                d=(i*m+baby[V])%r
                assert scale(C,a,G,d)==target
                out.append(d)
                break
            V=plus(C,a,V,giant)
        else:
            raise AssertionError('BSGS failed')
    return out


def scalar_support(logs,r):
    distinct=set()
    raw=set()
    counts={"distinct_rows":0,"multiset_rows":0}
    for ids in itertools.combinations_with_replacement(range(1,len(logs)),5):
        for mask in range(32):
            value=sum((-1 if mask&(1<<j) else 1)*logs[i]
                      for j,i in enumerate(ids))%r
            raw.add(value)
            counts["multiset_rows"]+=1
            if len(set(ids))==5:
                distinct.add(value)
                counts["distinct_rows"]+=1
    return distinct,raw,counts


def witness_scalar(obj,logs,r):
    pair=sum((-1 if obj['pair_sign_mask']&(1<<j) else 1)*logs[i]
             for j,i in enumerate(obj['pair_ids']))
    triple=sum((-1 if obj['triple_sign_mask']&(1<<j) else 1)*logs[i]
               for j,i in enumerate(obj['triple_ids']))
    return (logs[0]+pair+triple)%r


def main():
    raw=(HERE/'candidate-v2.json').read_bytes()
    freeze=json.loads((HERE/'candidate-v2-freeze.json').read_text())
    assert hashlib.sha256(raw).hexdigest()==freeze['candidate_sha256']
    data=json.loads(raw)
    audits=[]
    for row in data['curves']:
        C,G,Q,base=rebuild(row)
        p,a,r=row['p'],row['a'],row['r']
        logs=bsgs_logs(C,a,G,base+[Q],r)
        base_logs,qlog=logs[:-1],logs[-1]
        distinct,raw_support,counts=scalar_support(base_logs,r)
        exclude_q=(qlog-base_logs[0])%r
        exclude_o=(-base_logs[0])%r
        elig_dist=distinct-{exclude_q,exclude_o}
        elig_raw=raw_support-{exclude_q,exclude_o}
        assert counts['distinct_rows']==32*math.comb(row['N']-1,5)
        assert counts['multiset_rows']==32*math.comb(row['N']+3,5)
        hits=raw_hits=duplicate_only=0
        for i,item in enumerate(row['sources']):
            nonce=0
            while True:
                u0,nonce=draw(r-1,f'prime-m6-resultant-norm/1/source/{r}/{i}',nonce)
                u=u0+1
                T=plus(C,a,Q,scale(C,a,G,u))
                R=plus(C,a,T,minus(base[0],p)) if T is not None else None
                if T is not None and R is not None: break
                nonce+=1
            assert item['u']==u and item['nonce']==nonce
            assert item['T']==list(T) and item['R']==list(R)
            residual=(qlog+u-base_logs[0])%r
            truth=residual in distinct
            raw_truth=residual in raw_support
            got=row['direct23']['sources'][i]
            assert got['hit']==truth
            if truth:
                hits+=1
                W=got['witness']
                ids=tuple(W['pair_ids']+W['triple_ids'])
                assert len(set(ids))==5 and 0 not in ids
                assert witness_scalar(W,base_logs,r)==(qlog+u)%r
                wrong=(witness_scalar(W,base_logs,r)-2*base_logs[W['pair_ids'][0]])%r
                assert wrong!=(qlog+u)%r
                assert witness_scalar(W,base_logs,r)!=(qlog+u+1)%r
            else: assert got['witness'] is None
            raw_hits+=raw_truth
            duplicate_only+=raw_truth and not truth
        cand=row['norm']
        chosen=row['sources'][row['norm_source_index']]
        residual=(qlog+chosen['u']-base_logs[0])%r
        assert (cand['norm_value']==0)==(residual in raw_support)
        for z in cand['zero_tuples']:
            ids=tuple(z['ids'])
            assert len(ids)==5 and 0 not in ids
            assert z['distinct']==(len(set(ids))==5)
            mask=z['sign_mask']
            if mask is not None:
                val=sum((-1 if mask&(1<<j) else 1)*base_logs[k]
                        for j,k in enumerate(ids))%r
                assert val==residual
                coeffs={}
                for j,k in enumerate(ids):
                    coeffs[k]=coeffs.get(k,0)+(-1 if mask&(1<<j) else 1)
                assert {str(k):v for k,v in coeffs.items() if v}==z['coeffs']
        rr=rho(C,a,G,Q,r)
        assert rr['scalar']==qlog
        audits.append({'p':p,'r':r,'N':row['N'],'base_logs_after_freeze':base_logs,
                       'Q_log_after_freeze':qlog,'distinct_support_size':len(distinct),
                       'raw_support_size':len(raw_support),'eligible_distinct':len(elig_dist),
                       'eligible_raw':len(elig_raw),'p_rel_den':r-2,
                       'source_hits':hits,'raw_source_hits':raw_hits,
                       'duplicate_only_sources':duplicate_only,
                       'signed_tuple_rows':counts,'norm_zeros':len(cand['zero_tuples']),
                       'rho':rr})
    out={'schema':'prime-m6-resultant-norm-audit/1',
         'candidate_sha256':freeze['candidate_sha256'],
         'rows':audits,'exceptional_controls':exceptional_controls()}
    (HERE/'audit.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('audit passed',len(audits),'rungs',sum(x['source_hits'] for x in audits),'distinct hits')


if __name__=='__main__':
    main()
