#!/usr/bin/env python3
"""Independent quadratic-tree, support-bitset and cold-rho audit."""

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


def rho(C, a, G, Q, r):
    """Fresh 16-way plain rho, including jumps, retries and verification."""
    initial = C.fp
    initial_inversions = C.I
    total_steps = 0
    for salt in range(16):
        jump = []
        for j in range(16):
            h = hashlib.sha256(f"prime-m6-quadratic-tree/1/rho/{r}/{salt}/{j}".encode()).digest()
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


def is_good_d(leaves,d,p):
    return all((t-d)%p != 0 and pow((t-d)%p,(p-1)//2,p)==1
               for t in leaves)


def even_root(z,p):
    y=pow(z,(p+1)//4,p)
    assert y*y%p==z
    return y if y%2==0 else p-y


def rebuild_tree(row):
    p,a,b,r,G=(row[k] for k in ('p','a','b','r','G'))
    G=tuple(G)
    C=Meter(p)
    root,_=draw(p,f'prime-m6-quadratic-tree/1/root/{r}')
    assert root==row['tree']['root']
    leaves=[root]
    density=[]
    maps=[]
    final_base=None
    for stage in row['tree']['stages']:
        level=stage['level']
        assert len(leaves)==stage['input_leaves']
        assert not is_good_d(leaves,leaves[0],p)
        offset,_=draw(p,f'prime-m6-quadratic-tree/1/d-offset/{r}/{level}')
        step0,_=draw(p-1,f'prime-m6-quadratic-tree/1/d-step/{r}/{level}')
        step=step0+1
        good=sum(is_good_d(leaves,d,p) for d in range(p))
        density.append({'level':level,'input_leaves':len(leaves),
                        'good_d':good,'denominator':p})
        limit=min(p,262144)
        assert 1<=stage['attempts']<=limit
        # Reconstruct only the tested permutation prefix; no candidate is
        # allowed to skip a lower-cost valid shift.
        for nonce in range(stage['attempts']-1):
            assert not is_good_d(leaves,(offset+step*nonce)%p,p)
        if not stage['success']:
            assert stage['attempts']==limit
            continue
        d=(offset+step*(stage['attempts']-1))%p
        assert d==stage['d'] and is_good_d(leaves,d,p)
        roots=[even_root((t-d)%p,p) for t in leaves]
        if level==row['depth']:
            choices=[]
            for j in range(64):
                c,_=draw(p,f'prime-m6-quadratic-tree/1/final-c/{r}/{j}')
                xs=[(c+z)%p for q in roots for z in (q,(-q)%p)]
                assert len(xs)==len(set(xs))
                base=[P for x in xs if x!=G[0]
                      if (P:=lift(C,a,b,x)) is not None]
                choices.append((len(base),-j,c,xs,base))
            _,negative_index,c,leaves,final_base=max(choices,key=lambda v:(v[0],v[1]))
            assert stage['selected_c_index']==-negative_index
        else:
            c,_=draw(p,f'prime-m6-quadratic-tree/1/c/{r}/{level}')
            leaves=[(c+z)%p for q in roots for z in (q,(-q)%p)]
        assert (c,d)==tuple(row['tree']['maps'][level-1])
        assert c==stage['c'] and len(leaves)==stage['output_leaves']
        maps.append((c,d))
    assert [list(x) for x in maps]==row['tree']['maps']
    assert leaves==row['tree']['leaves']
    if final_base is None:
        final_base=[P for x in leaves if x!=G[0]
                    if (P:=lift(C,a,b,x)) is not None]
    assert [list(P) for P in final_base]==row['tree']['base']
    for x in leaves:
        y=x
        for c,d in reversed(maps):y=((y-c)**2+d)%p
        assert y==root
    assert len({P[0] for P in final_base})==len(final_base)
    return C,G,final_base,density


def support_bitset(logs,r):
    mask=(1<<r)-1
    dp=[0]*7
    dp[0]=1
    def rot(v,n):
        if n==0:return v
        return ((v<<n)|(v>>(r-n)))&mask
    for value in logs:
        for k in range(6,0,-1):
            dp[k]|=rot(dp[k-1],value)|rot(dp[k-1],(-value)%r)
    return dp[6]


def witness_value(w,base_logs,r):
    value=0
    for ids,mask in ((w['first_ids'],w['first_mask']),
                     (w['second_ids'],w['second_mask'])):
        value+=sum((-1 if mask&(1<<j) else 1)*base_logs[i]
                   for j,i in enumerate(ids))
    return value%r


def main():
    raw=(HERE/'candidate.json').read_bytes()
    freeze=json.loads((HERE/'candidate-freeze.json').read_text())
    assert hashlib.sha256(raw).hexdigest()==freeze['candidate_sha256']
    data=json.loads(raw)
    audits=[]
    for row in data['curves']:
        C,G,base,density=rebuild_tree(row)
        p,a,b,r=(row[k] for k in ('p','a','b','r'))
        Q=tuple(row['Q'])
        assert scale(C,a,G,r) is None and scale(C,a,Q,r) is None
        nonce=0
        while True:
            x,nonce=draw(p,f'prime-m6-quadratic-tree/1/Q/{r}',nonce)
            check=lift(C,a,b,x)
            if check is not None and x not in {P[0] for P in base}|{G[0]}:
                break
            nonce+=1
        assert check==Q and nonce==row['q_nonce']
        logs=bsgs_logs(C,a,G,base+[Q],r)
        base_logs,qlog=logs[:-1],logs[-1]
        assert plus(C,a,Q,scale(C,a,G,(-qlog)%r)) is None
        bits=support_bitset(base_logs,r)
        support=bits.bit_count()-((bits>>qlog)&1)-(bits&1)
        assert 0<=support<=r-2
        hits=0
        for i,src in enumerate(row['sources']):
            nonce=0
            while True:
                u0,nonce=draw(r-1,f'prime-m6-quadratic-tree/1/source/{r}/{i}',nonce)
                u=u0+1
                T=plus(C,a,Q,scale(C,a,G,u))
                if T is not None:break
                nonce+=1
            assert src['u']==u and src['nonce']==nonce and src['T']==list(T)
            residual=(qlog+u)%r
            expected=bool((bits>>residual)&1)
            got=row['direct33']['sources'][i]
            assert got['hit']==expected
            if expected:
                hits+=1
                w=got['witness']
                assert len(set(w['six_ids']))==6
                assert witness_value(w,base_logs,r)==residual
                wrong=(residual-2*base_logs[w['first_ids'][0]])%r
                assert wrong!=residual and residual!=(residual+1)%r
            else:assert got['witness'] is None
        rho_result=rho(Meter(p),a,G,Q,r)
        assert rho_result['scalar']==qlog
        n=row['N']
        cold=row['cold_fp_8']
        projected=cold/8*(r-2)/support*n if support else None
        construction_fp=sum(row['tree']['counts'][k] for k in ('M','S','A'))
        audits.append({'r':r,'N':n,'depth_built':row['tree']['depth_built'],
                       'target_log':qlog,'base_logs':base_logs,
                       'stage_densities':density,'support_num':support,
                       'support_den':r-2,'observed_hits':hits,
                       'cold_fp_8':cold,'cold_fp_per_trial':cold/8,
                       'projected_n_rows_fp':projected,
                       'construction_fp':construction_fp,
                       'optimistic_free_query_floor_fp':construction_fp+n,
                       'sha256_draws':row['tree']['hash_draws']+row['q_nonce']+1+
                                      sum(s['nonce']+1 for s in row['sources']),
                       'sqrt_r':math.sqrt(r),'rho_cold':rho_result,
                       'peak_rss_bytes':row['peak_rss_bytes']})
    (HERE/'audit.json').write_text(json.dumps({'schema':1,'audits':audits,
        'exceptional_group_controls':exceptional_controls()},indent=2,sort_keys=True)+'\n')
    for x in audits:
        print(x['r'],x['N'],x['stage_densities'][-1],x['support_num'],
              x['projected_n_rows_fp'],x['rho_cold']['fp_ops'],flush=True)


if __name__=='__main__':main()


