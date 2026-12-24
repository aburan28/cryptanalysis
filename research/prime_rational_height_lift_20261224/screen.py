#!/usr/bin/env python3
"""Toy-only charged polynomial-height rational lift screen."""
import argparse
import hashlib
import itertools
import json
import math
import random
from collections import defaultdict
O = None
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


DEV = ((4421, -13, 4, 4297), (8713, -12, 25, 8779),
       (10009, 14, 1, 10093))
FINAL = ((20011, 42, 55, 19979), (40009, 51, 71, 40111))


def child_seed(label):
    return int.from_bytes(hashlib.sha256(
        f'prime-rational-height-lift-v1|20261224|{label}'.encode()).digest(), 'big')


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def rhs(op, x, a, b):
    return op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)


class IntOps:
    def __init__(self):
        self.c = defaultdict(int)

    def add(self, x, y):
        self.c['A'] += 1
        return x+y

    def mul(self, x, y):
        self.c['M'] += 1
        return x*y

    def sq(self, x):
        self.c['S'] += 1
        return x*x

    def le(self, x, y):
        self.c['C'] += 1
        return x <= y

    def rem(self, x, y):
        self.c['D'] += 1
        return x % y

    def gcd(self, x, y):
        x = abs(x)
        while y:
            x, y = y, self.rem(x, y)
        return x

    def sqrt(self, z):
        self.c['root_calls'] += 1
        if not self.le(0, z):
            return None
        lo, hi = 0, 1 << ((z.bit_length()+1)//2)
        while lo < hi:
            mid = self.add(lo, hi+1)//2
            self.c['A'] += 1
            self.c['root_iterations'] += 1
            if self.le(self.sq(mid), z):
                lo = mid
            else:
                hi = mid-1
                self.c['A'] += 1
        return lo

    def fourth_root(self, z):
        lo, hi = 0, 1 << ((z.bit_length()+3)//4)
        while lo < hi:
            mid = self.add(lo, hi+1)//2
            self.c['A'] += 1
            self.c['fourth_root_iterations'] += 1
            mid2 = self.sq(mid)
            if self.le(self.sq(mid2), z):
                lo = mid
            else:
                hi = mid-1
                self.c['A'] += 1
        return lo

    def price(self):
        return sum(self.c[k] for k in ('A','M','S','C','D'))


def cubic_rational(io, u, v2, v4, v6, a, b):
    return io.add(io.add(io.mul(io.sq(u),u), io.mul(a,io.mul(u,v4))),
                  io.mul(b,v6))


def centered(z, p, io):
    if io.le(z,p//2):
        return z
    io.c['A'] += 1
    return z-p


def setup(p, a, b, r):
    assert a and b and (4*a*a*a+27*b*b)%p
    assert count_points(p,a,b) == r and r != p
    io, op = IntOps(), Ops(p)
    D = io.fourth_root(p)
    U = io.mul(2,io.sq(D))
    W = io.mul(4,io.mul(io.sq(D),D))
    assert U < p//2 and W < p//2
    n = math.ceil(2.1*r**(1/6))
    found = []
    rejected_negative = rejected_gcd = rejected_nonsquare = rejected_height = 0
    checked = 0
    powers = []
    for v in range(1,D+1):
        v2 = io.sq(v)
        v3 = io.mul(v2,v)
        v4 = io.sq(v2)
        v6 = io.mul(v4,v2)
        inv = op.inv(v)
        inv2 = op.sq(inv)
        inv3 = op.mul(inv2,inv)
        powers.append((op.sq(v),op.mul(op.sq(v),v)))
        for u in range(-U,U+1):
            checked += 1
            if io.gcd(u,v) != 1:
                rejected_gcd += 1
                continue
            z = cubic_rational(io,u,v2,v4,v6,a,b)
            if z < 0:
                io.c['C'] += 1
                rejected_negative += 1
                continue
            w = io.sqrt(z)
            if io.sq(w) != z:
                io.c['C'] += 1
                rejected_nonsquare += 1
                continue
            if not io.le(w,W):
                rejected_height += 1
                continue
            P = op.mul(u%p,inv2),op.mul(w%p,inv3)
            assert op.sq(P[1]) == rhs(op,P[0],a,b)
            found.append((0 if v>1 else 1,v,abs(u),u,w,P))
    found.sort(key=lambda row:row[:5])
    base, representations = [], []
    used = set()
    collisions = 0
    for _,v,_,u,w,P in found:
        if P in used or neg(P,p) in used:
            collisions += 1
            continue
        used.add(P)
        if len(base) < n:
            base.append(P)
            representations.append((u,v,w))
    return base, powers, {'target_n':n,'actual_b':len(base),'D':D,'U':U,'W':W,
                          'candidates_checked':checked,'accepted_rational':len(found),
                          'reduction_collisions':collisions,
                          'rejected_gcd':rejected_gcd,
                          'rejected_negative':rejected_negative,
                          'rejected_nonsquare':rejected_nonsquare,
                          'rejected_height':rejected_height,
                          'base_representations':representations,
                          'fp_ops':op.price(),'fp_counts':dict(op.c),
                          'int_ops':io.price(),'int_counts':dict(io.c)}


def lift_test(p,a,b,Q,powers,D,U,W):
    io,op = IntOps(),Ops(p)
    assert op.sq(Q[1]) == rhs(op,Q[0],a,b)
    for v in range(1,D+1):
        v2,v3 = powers[v-1]
        u = centered(op.mul(Q[0],v2),p,io)
        w = centered(op.mul(Q[1],v3),p,io)
        if not io.le(abs(u),U) or not io.le(abs(w),W):
            continue
        if io.gcd(u,v) != 1:
            continue
        v4=io.sq(v2)
        v6=io.mul(v4,v2)
        z=cubic_rational(io,u,v2,v4,v6,a,b)
        if io.sq(w) == z:
            io.c['C'] += 1
            return (u,v,w),op.price(),io.price(),dict(op.c),dict(io.c),v
        io.c['C'] += 1
    return None,op.price(),io.price(),dict(op.c),dict(io.c),D


def eligible_points(p,a,b,base):
    roots=defaultdict(list)
    for y in range(p):
        roots[y*y%p].append(y)
    forbidden=set(base)|{neg(P,p) for P in base}
    for x in range(p):
        for y in roots[(x*x*x+a*x+b)%p]:
            Q=x,y
            if Q not in forbidden:
                yield Q


def exact_support(p,a,base):
    op=Ops(p)
    table=defaultdict(list)
    for I in itertools.combinations(range(len(base)),6):
        S=None
        for j in I:
            S=op.point_add(S,base[j],a)
        table[S].append(I)
    return table


def development(p,a,b,r,out):
    base,powers,setup_cost=setup(p,a,b,r)
    support=exact_support(p,a,base)
    eligible=true=passed=useful=fp_total=int_total=den_total=0
    first_miss=first_false_pass=None
    for Q in eligible_points(p,a,b,base):
        lift,fp,integer,fpc,ic,den=lift_test(p,a,b,Q,powers,setup_cost['D'],
                                             setup_cost['U'],setup_cost['W'])
        flag=lift is not None
        truth=Q in support
        eligible+=1;true+=truth;passed+=flag;useful+=truth and flag
        fp_total+=fp;int_total+=integer;den_total+=den
        if truth:
            verify=Ops(p)
            for I in support[Q]:
                S=None
                for j in I:S=verify.point_add(S,base[j],a)
                assert S==Q and len(set(I))==6
        if truth and not flag and first_miss is None:
            first_miss={'Q':Q,'witness':support[Q][0]}
        if flag and not truth and first_false_pass is None:
            first_false_pass={'Q':Q,'lift':lift}
        out.write(json.dumps({'p':p,'Q':Q,'truth':truth,'flag':flag,'lift':lift,
                              'fp_ops':fp,'int_ops':integer,'denominators_tested':den,
                              'fp_counts':fpc,'int_counts':ic},sort_keys=True)+'\n')
    n=setup_cost['target_n']
    setup_total=setup_cost['fp_ops']+setup_cost['int_ops']
    total=fp_total+int_total
    return {'p':p,'a':a,'b':b,'r':r,'setup':setup_cost,
            'eligible':eligible,'true':true,'passed':passed,'useful':useful,
            'p_true':true/eligible,'p_pass':passed/eligible,
            'p_useful':useful/eligible,'mean_fp_ops':fp_total/eligible,
            'mean_int_ops':int_total/eligible,
            'mean_denominators':den_total/eligible,
            'screen_floor_proxy_ops':setup_total+n*total/useful if useful else None,
            'perfect_selector_floor_proxy_ops':setup_total+n*total/true if true else None,
            'first_miss':first_miss,'first_false_pass':first_false_pass}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--stage',choices=('development',),required=True)
    parser.add_argument('--rows',required=True)
    parser.add_argument('--summary',required=True)
    args=parser.parse_args()
    summaries=[]
    with open(args.rows,'w') as out:
        for p,a,b,r in DEV:summaries.append(development(p,a,b,r,out))
    with open(args.summary,'w') as out:
        json.dump({'stage':args.stage,'curves':summaries},out,indent=2,sort_keys=True)
        out.write('\n')


if __name__=='__main__':
    main()
