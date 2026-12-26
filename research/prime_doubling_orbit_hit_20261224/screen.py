#!/usr/bin/env python3
"""Toy-only charged screen for doubling-orbit hits in a known-log factor base."""
import argparse
import hashlib
import json
import random
import resource
import sys
from collections import defaultdict

SEED = 20261224
DEV = ((1031, 2, 2, 971), (2029, 1, 1, 2083), (4099, 2, 13, 4021))
FINAL = ((8191, 1, 5, 8053), (10007, 3, 6, 10039))
DEPTHS = (1, 2, 4, 8, 16)
O = None


def child_seed(label):
    return int.from_bytes(hashlib.sha256(f'prime-doubling-orbit-hit-v1|{SEED}|{label}'.encode()).digest(), 'big')


class Ops:
    def __init__(self, p):
        self.p = p
        self.c = defaultdict(int)
        self.tonelli = None

    def add(self, a, b):
        self.c['A'] += 1
        return (a + b) % self.p

    def sub(self, a, b):
        self.c['A'] += 1
        return (a - b) % self.p

    def mul(self, a, b):
        self.c['M'] += 1
        return a * b % self.p

    def sq(self, a):
        self.c['S'] += 1
        return a * a % self.p

    def power(self, a, e):
        out = 1
        while e:
            if e & 1:
                out = self.mul(out, a)
            e >>= 1
            if e:
                a = self.sq(a)
        return out

    def inv(self, a):
        assert a % self.p
        self.c['I'] += 1
        return self.power(a, self.p - 2)

    def sqrt(self, a):
        a %= self.p
        if a == 0:
            return 0
        if self.power(a, (self.p - 1) // 2) != 1:
            return None
        if self.p % 4 == 3:
            root = self.power(a, (self.p + 1) // 4)
        else:
            if self.tonelli is None:
                q, s = self.p - 1, 0
                while q % 2 == 0:
                    q //= 2
                    s += 1
                z = 2
                while self.power(z, (self.p - 1) // 2) != self.p - 1:
                    z += 1
                self.tonelli = (q, s, self.power(z, q))
            q, m, c = self.tonelli
            root = self.power(a, (q + 1) // 2)
            t = self.power(a, q)
            while t != 1:
                probe, i = t, 0
                while probe != 1:
                    probe = self.sq(probe)
                    i += 1
                b = self.power(c, 1 << (m - i - 1))
                root = self.mul(root, b)
                b2 = self.sq(b)
                t = self.mul(t, b2)
                c, m = b2, i
        assert self.sq(root) == a
        return root

    def point_add(self, P, Q, a):
        if P is O:
            return Q
        if Q is O:
            return P
        x, y = P
        u, v = Q
        if x == u:
            if self.add(y, v) == 0:
                return O
            slope = self.mul(self.add(self.mul(3, self.sq(x)), a), self.inv(self.mul(2, y)))
        else:
            slope = self.mul(self.sub(v, y), self.inv(self.sub(u, x)))
        z = self.sub(self.sub(self.sq(slope), x), u)
        return z, self.sub(self.mul(slope, self.sub(x, z)), y)

    def scalar(self, P, n, a):
        out = O
        while n:
            if n & 1:
                out = self.point_add(out, P, a)
            n >>= 1
            if n:
                P = self.point_add(P, P, a)
        return out

    def price(self):
        return self.c['A'] + self.c['M'] + self.c['S']


def count_points(p, a, b):
    squares = {y * y % p for y in range(p)}
    return 1 + sum(1 if (z := (x*x*x + a*x + b) % p) == 0 else 2 if z in squares else 0 for x in range(p))


def generator(op, a, b):
    for x in range(op.p):
        rhs = op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)
        y = op.sqrt(rhs)
        if y is not None:
            return x, min(y, op.p-y)
    raise AssertionError('no generator')


def base_setup(p, a, b, r):
    op = Ops(p)
    G = generator(op, a, b)
    B = round(r ** (1/3))
    rng = random.Random(child_seed(f'base:{p}'))
    base = {}
    used = set()
    rejected = 0
    while len(base) < B:
        s = rng.randrange(r)
        if s == 0 or s in used:
            rejected += 1
            continue
        used.add(s)
        point = op.scalar(G, s, a)
        assert point is not O and point not in base
        base[point] = s
    assert op.scalar(G, r, a) is O
    return G, base, op.price(), dict(op.c), rejected


def select_target(p, a, b, base):
    op = Ops(p)
    rng = random.Random(child_seed(f'target:{p}'))
    rejected = 0
    while True:
        x = rng.randrange(p)
        rhs = op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)
        y = op.sqrt(rhs)
        if y is not None:
            Q = x, min(y, p-y)
            if Q not in base:
                return Q, op.price(), rejected
        rejected += 1


def support(base, r, t):
    scalars = {0}
    for j in range(t):
        inv = pow(2, -j, r)
        scalars.update(s * inv % r for s in base.values())
    return len(scalars)


def trial(op, fr, G, Q, a_curve, r, base, t, alpha, beta):
    assert 0 <= alpha < r and 0 < beta < r
    S = op.point_add(op.scalar(G, alpha, a_curve), op.scalar(Q, beta, a_curve), a_curve)
    for j in range(t):
        op.c['lookup'] += 1
        if S is O or S in base:
            if S is O:
                numerator = fr.sub(0, alpha)
            else:
                numerator = fr.sub(fr.mul(fr.inv(fr.power(2, j)), base[S]), alpha)
            k = fr.mul(numerator, fr.inv(beta))
            assert op.scalar(G, k, a_curve) == Q
            return {'hit': True, 'j': j, 'base_log': None if S is O else base[S], 'log': k,
                    'fp_ops': op.price(), 'fr_ops': fr.price(), 'lookups': op.c['lookup']}
        if j + 1 < t:
            S = op.point_add(S, S, a_curve)
    return {'hit': False, 'j': None, 'base_log': None, 'log': None,
            'fp_ops': op.price(), 'fr_ops': fr.price(), 'lookups': op.c['lookup']}


def rho_neg(op, fr, G, Q, a_curve, r, seed):
    rng = random.Random(seed)
    jumps = []
    for _ in range(16):
        u, v = rng.randrange(r), rng.randrange(r)
        jumps.append((op.point_add(op.scalar(G,u,a_curve), op.scalar(Q,v,a_curve),a_curve),u,v))

    def canonical(state):
        P, u, v = state
        if P is not O and P[1] > op.p - P[1]:
            return (P[0],op.sub(0,P[1])),fr.sub(0,u),fr.sub(0,v)
        return state

    def step(state):
        P,u,v = state
        bucket = 0 if P is O else (P[0]+3*P[1]) % len(jumps)
        J,ju,jv = jumps[bucket]
        return canonical((op.point_add(P,J,a_curve),fr.add(u,ju),fr.add(v,jv)))

    for _ in range(30):
        u,v = rng.randrange(r),rng.randrange(r)
        start = canonical((op.point_add(op.scalar(G,u,a_curve),op.scalar(Q,v,a_curve),a_curve),u,v))
        slow,fast = step(start),step(step(start))
        for _ in range(4*r):
            if slow[0] == fast[0]:
                den = fr.sub(fast[2],slow[2])
                if den:
                    k = fr.mul(fr.sub(slow[1],fast[1]),fr.inv(den))
                    if op.scalar(G,k,a_curve) == Q:
                        return k
                break
            slow,fast = step(slow),step(step(fast))
    raise RuntimeError('neg rho restart cap')


def rho_plain(op, fr, G, Q, a_curve, r, seed):
    rng = random.Random(seed)

    def step(state):
        P,u,v = state
        bucket = 0 if P is O else P[0] % 3
        if bucket == 0:
            return op.point_add(P,G,a_curve),fr.add(u,1),v
        if bucket == 1:
            return op.point_add(P,Q,a_curve),u,fr.add(v,1)
        return op.point_add(P,P,a_curve),fr.mul(2,u),fr.mul(2,v)

    for _ in range(30):
        u,v = rng.randrange(r),rng.randrange(r)
        start = (op.point_add(op.scalar(G,u,a_curve),op.scalar(Q,v,a_curve),a_curve),u,v)
        slow,fast = step(start),step(step(start))
        for _ in range(4*r):
            if slow[0] == fast[0]:
                den = fr.sub(fast[2],slow[2])
                if den:
                    k = fr.mul(fr.sub(slow[1],fast[1]),fr.inv(den))
                    if op.scalar(G,k,a_curve) == Q:
                        return k
                break
            slow,fast = step(slow),step(step(fast))
    raise RuntimeError('plain rho restart cap')


def cold_rho(fn, p, a, G, Q, r, label):
    op,fr = Ops(p),Ops(r)
    for attempt in range(32):
        try:
            k = fn(op,fr,G,Q,a,r,child_seed(label)+attempt)
            return {'log': k, 'fp_ops': op.price(), 'fr_ops': fr.price(), 'counts': dict(op.c)}
        except RuntimeError:
            pass
    raise RuntimeError('rho fresh-walk cap')


def screen_curve(curve, stage, raw):
    p,a,b,r = curve
    assert (4*a*a*a+27*b*b) % p and count_points(p,a,b) == r and r not in (p,p+1)
    G,base,setup_fp,setup_counts,rejected = base_setup(p,a,b,r)
    Q,target_select_fp,target_rejected = select_target(p,a,b,base)
    out = {'p':p,'a':a,'b':b,'r':r,'G':G,'Q':Q,'B':len(base),
           'base_scalars':list(base.values()),'base_points':list(base.keys()),
           'setup_fp_ops':setup_fp,'setup_counts':setup_counts,'rejected_base':rejected,
           'target_selection_fp_ops':target_select_fp,'target_rejections':target_rejected,
           'arms':[]}
    if stage == 'development':
        for t in DEPTHS:
            rng = random.Random(child_seed(f'trial:{p}'))
            hits = fp_total = fr_total = lookup_total = 0
            for i in range(256):
                alpha,beta = rng.randrange(r),rng.randrange(1,r)
                res = trial(Ops(p),Ops(r),G,Q,a,r,base,t,alpha,beta)
                hits += int(res['hit']); fp_total += res['fp_ops']; fr_total += res['fr_ops']
                lookup_total += res['lookups']
                raw.write(json.dumps({'stage':stage,'p':p,'Q':Q,'t':t,'trial':i,'alpha':alpha,'beta':beta,**res},sort_keys=True)+'\n')
            u = support(base,r,t)
            out['arms'].append({'t':t,'trials':256,'hits':hits,'p_rel_exact':u/r,
                                'support_size':u,'support_cap':1+t*len(base),
                                'observed_hit_fraction':hits/256,'mean_trial_fp_ops':fp_total/256,
                                'mean_trial_fr_ops':fr_total/256,'mean_lookups':lookup_total/256,
                                'projected_one_hit_fp_ops':setup_fp+(fp_total/256)*r/u,
                                'projected_one_hit_fr_ops':(fr_total/256)*r/u})
    else:
        t=8
        cap=4*((r+t*len(base)-1)//(t*len(base)))
        rng=random.Random(child_seed(f'final:{p}'))
        fp_total=fr_total=0
        found=None
        for i in range(cap):
            alpha,beta=rng.randrange(r),rng.randrange(1,r)
            res=trial(Ops(p),Ops(r),G,Q,a,r,base,t,alpha,beta)
            fp_total+=res['fp_ops'];fr_total+=res['fr_ops']
            raw.write(json.dumps({'stage':stage,'p':p,'Q':Q,'t':t,'trial':i,'alpha':alpha,'beta':beta,**res},sort_keys=True)+'\n')
            if res['hit']:
                found=res['log']
                break
        out['candidate']={'t':t,'cap':cap,'trials':i+1,'hit':found is not None,'log':found,
                          'fp_ops':setup_fp+fp_total,'fr_ops':fr_total,'support_size':support(base,r,t)}
    plain=cold_rho(rho_plain,p,a,G,Q,r,f'rho_plain:{p}')
    neg=cold_rho(rho_neg,p,a,G,Q,r,f'rho_neg:{p}')
    assert plain['log']==neg['log']
    out['rho_plain']=plain;out['rho_neg']=neg
    if stage=='final':
        if out['candidate']['hit']:
            assert out['candidate']['log']==plain['log']
            out['candidate']['total_fp_with_fallback']=out['candidate']['fp_ops']
        else:
            fallback=cold_rho(rho_neg,p,a,G,Q,r,f'fallback:{p}')
            assert fallback['log']==plain['log']
            out['candidate']['fallback']=fallback
            out['candidate']['total_fp_with_fallback']=out['candidate']['fp_ops']+fallback['fp_ops']
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--stage',choices=('development','final'),required=True)
    parser.add_argument('--raw',required=True)
    args=parser.parse_args()
    curves=DEV if args.stage=='development' else FINAL
    with open(args.raw,'w',encoding='utf-8') as raw:
        data={'schema':'prime-doubling-orbit-hit/v1','stage':args.stage,'seed':SEED,
              'curves':[screen_curve(c,args.stage,raw) for c in curves]}
    print(f'peak_rss_bytes={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}',file=sys.stderr)
    print(json.dumps(data,indent=2))


if __name__=='__main__':
    main()
