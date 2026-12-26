#!/usr/bin/env python3
"""Counted Fp arithmetic and exact low-degree rational-root recovery."""
import hashlib
from collections import Counter

class Fp:
    def __init__(self,p):self.p=p;self.c=Counter()
    def add(self,x,y):self.c['A']+=1;return (x+y)%self.p
    def sub(self,x,y):self.c['A']+=1;return (x-y)%self.p
    def mul(self,x,y):self.c['M']+=1;return x*y%self.p
    def sq(self,x):self.c['S']+=1;return x*x%self.p
    def inv(self,x):
        self.c['I']+=1
        if x%self.p==0:raise ZeroDivisionError
        return pow(x,-1,self.p)
    def div(self,x,y):return self.mul(x,self.inv(y))

def trim(a):
    a=list(a)
    while a and a[-1]==0:a.pop()
    return a

def add(a,b,F,subtract=False):
    out=[]
    for i in range(max(len(a),len(b))):
        x=a[i] if i<len(a) else 0;y=b[i] if i<len(b) else 0
        out.append(F.sub(x,y) if subtract else F.add(x,y))
    return trim(out)

def mul(a,b,F):
    if not a or not b:return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:out[i+j]=F.add(out[i+j],F.mul(x,y))
    return trim(out)

def divmod_poly(a,b,F):
    a=trim(a);b=trim(b)
    if not b:raise ZeroDivisionError('polynomial division by zero')
    if len(a)<len(b):return [],a
    inv=F.inv(b[-1]);q=[0]*(len(a)-len(b)+1)
    while len(a)>=len(b):
        k=len(a)-len(b);c=F.mul(a[-1],inv);q[k]=c
        for j,v in enumerate(b):
            a[j+k]=F.sub(a[j+k],F.mul(c,v))
        a=trim(a)
    return trim(q),a

def mod(a,b,F):return divmod_poly(a,b,F)[1]

def monic(a,F):
    a=trim(a)
    if not a:return []
    inv=F.inv(a[-1])
    return trim([F.mul(x,inv) for x in a])

def gcd(a,b,F):
    a=trim(a);b=trim(b)
    while b:
        a,b=b,mod(a,b,F)
    return monic(a,F)

def powmod(a,n,m,F):
    if not m:raise ZeroDivisionError('modulus zero')
    a=mod(a,m,F);v=[1]
    while n:
        if n&1:v=mod(mul(v,a,F),m,F)
        n>>=1
        if n:a=mod(mul(a,a,F),m,F)
    return v

def derivative(a,F):return trim([F.mul(i,a[i]) for i in range(1,len(a))])

def evalp(a,x,F):
    v=0
    for c in reversed(a):v=F.add(F.mul(v,x),c)
    return v

def fppow(a,n,F):
    v=1
    while n:
        if n&1:v=F.mul(v,a)
        n>>=1
        if n:a=F.sq(a)
    return v

def sqrt(a,F):
    p=F.p;a%=p
    if not a:return [0]
    if fppow(a,(p-1)//2,F)!=1:return []
    if p%4==3:
        y=fppow(a,(p+1)//4,F)
        assert F.sq(y)==a
        return sorted({y,(-y)%p})
    q=p-1;s=0
    while q%2==0:q//=2;s+=1
    z=2
    while fppow(z,(p-1)//2,F)!=p-1:z+=1
    c=fppow(z,q,F);t=fppow(a,q,F);y=fppow(a,(q+1)//2,F);m=s
    while t!=1:
        i=0;u=t
        while u!=1:
            u=F.sq(u);i+=1
            if i>=m:raise ArithmeticError('Tonelli-Shanks failed')
        e=m-i-1;h=c
        for _ in range(e):h=F.sq(h)
        y=F.mul(y,h);h2=F.sq(h);t=F.mul(t,h2);c=h2;m=i
    assert F.sq(y)==a
    return sorted({y,(-y)%p})

def split_linear(c,F,label,depth=0):
    c=monic(c,F)
    if len(c)<=1:return [],0
    if len(c)==2:return [F.sub(0,F.div(c[0],c[1]))],0
    attempts=0
    for j in range(4096):
        attempts+=1
        a=int.from_bytes(hashlib.sha256(f'{label}/{depth}/{j}'.encode()).digest(),'big')%F.p
        h=[a,1]
        g0=gcd(c,h,F)
        if 1<len(g0)<len(c):
            q,rem=divmod_poly(c,g0,F);assert not rem
            x,n=split_linear(g0,F,label,depth+1);y,m=split_linear(q,F,label,depth+2)
            return x+y,attempts+n+m
        z=powmod(h,(F.p-1)//2,c,F)
        g=gcd(c,add(z,[1],F,subtract=True),F)
        if 1<len(g)<len(c):
            q,rem=divmod_poly(c,g,F);assert not rem
            x,n=split_linear(g,F,label,depth+1);y,m=split_linear(q,F,label,depth+2)
            return x+y,attempts+n+m
    raise RuntimeError('linear-root split exhausted')

def roots(a,F,label):
    a=trim(a)
    if len(a)<=1:return [],dict(split_attempts=0,repeated_degree=0)
    repeated=gcd(a,derivative(a,F),F)
    xp=powmod([0,1],F.p,a,F)
    linear=gcd(a,add(xp,[0,1],F,subtract=True),F)
    ans,attempts=split_linear(linear,F,label)
    ans=sorted(set(ans))
    assert all(evalp(a,x,F)==0 for x in ans)
    return ans,dict(split_attempts=attempts,repeated_degree=max(0,len(repeated)-1))

def norm(A,B,a,b,F):
    aa=mul(A,A,F);bb=mul(B,B,F)
    return add(aa,mul(bb,[b,a,0,1],F),F,subtract=True)
