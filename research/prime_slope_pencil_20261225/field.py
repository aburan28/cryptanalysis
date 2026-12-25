#!/usr/bin/env python3
"""Counted reciprocal-x paired six-summand relation microbenchmark."""
import argparse,hashlib,itertools,json,math,random,sys,tracemalloc
from collections import defaultdict
SEED=bytes.fromhex('6fe018791d5ac14887944c7808de5577')
def seed(label):return int.from_bytes(hashlib.sha256(SEED+b'|'+label.encode()).digest(),'big')
def stream(domain,p):return random.Random(int.from_bytes(hashlib.sha256(SEED+b'|'+domain.encode()+b'|'+str(p).encode()).digest(),'big'))
def neg(P,p):return None if P is None else (P[0],-P[1]%p)

class Ops:
    def __init__(self,p):self.p=p;self.c=defaultdict(int)
    def A(self,x,y):self.c['A']+=1;return (x+y)%self.p
    def D(self,x,y):self.c['A']+=1;return (x-y)%self.p
    def M(self,x,y):self.c['M']+=1;return x*y%self.p
    def S(self,x):self.c['S']+=1;return x*x%self.p
    def P(self,x,e):
        z=1
        while e:
            if e&1:z=self.M(z,x)
            e>>=1
            if e:x=self.S(x)
        return z
    def I(self,x):
        assert x%self.p;self.c['I']+=1
        return self.P(x,self.p-2)
    def sqrt(self,x):
        self.c['root_calls']+=1
        if x==0:return 0
        if self.P(x,(self.p-1)//2)!=1:return None
        if self.p%4==3:y=self.P(x,(self.p+1)//4)
        else:
            q=self.p-1;s=0
            while q%2==0:q//=2;s+=1
            z=2
            while self.P(z,(self.p-1)//2)!=self.p-1:z+=1
            c=self.P(z,q);t=self.P(x,q);y=self.P(x,(q+1)//2);m=s
            while t!=1:
                i=1;v=self.S(t)
                while v!=1:v=self.S(v);i+=1
                assert i<m
                d=self.P(c,1<<(m-i-1))
                y=self.M(y,d);c=self.S(d);t=self.M(t,c);m=i
                self.c['root_iterations']+=1
        assert self.S(y)==x
        return y
    def add(self,P,Q,a):
        self.c['point_add_calls']+=1
        if P is None:return Q
        if Q is None:return P
        u,v=P;x,y=Q;self.c['comparisons']+=1
        if u==x:
            self.c['comparisons']+=1
            if self.A(v,y)==0:return None
            lam=self.M(self.A(self.M(3,self.S(u)),a),self.I(self.A(v,v)))
        else:lam=self.M(self.D(y,v),self.I(self.D(x,u)))
        z=self.D(self.D(self.S(lam),u),x)
        return z,self.D(self.M(lam,self.D(u,z)),v)
    def scalar(self,P,k,a):
        R=None
        while k:
            if k&1:R=self.add(R,P,a)
            P=self.add(P,P,a);k>>=1
        return R
    def fp(self):return sum(self.c[k] for k in ('A','M','S'))
    def snap(self):return dict(self.c)

def rhs(op,x,a,b):return op.A(op.A(op.M(op.S(x),x),op.M(a,x)),b)

def order(p,a,b):
    sq=[0]*p
    for y in range(p):sq[y*y%p]+=1
    return 1+sum(sq[(x*x*x+a*x+b)%p] for x in range(p))


def generator(op,a,b):
    for x in range(op.p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is not None and y!=0:return x,min(y,op.p-y)
    raise AssertionError('no generator')

