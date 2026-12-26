#!/usr/bin/env python3
"""Implicit rational moment of elliptic pair kernel, counted microbench."""
import argparse,hashlib,itertools,json,random,sys
from collections import defaultdict
DEV=((5003,15,9,5011),(10009,16,237,10093))
FINAL=((20011,17,137,19979),(40009,18,501,40111))
PREFIX='implicit-displacement-v1|20261225|'

def seed(label):return int(hashlib.sha256((PREFIX+label).encode()).hexdigest(),16)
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

def base_size(r):
    B=6
    while B**6<3**6*r:B+=1
    return B

def base_build(p,a,b,r):
    op=Ops(p);base=[];rejected=0
    for x in range(p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:rejected+=1;continue
        y=min(y,p-y)
        if seed(f'base|{p}|{x}')&1:y=-y%p
        base.append((x,y))
        if len(base)==base_size(r):break
    assert len(base)==base_size(r)
    return base,{'fp_ops':op.fp(),'counts':op.snap(),'rejected_x':rejected}

def pair_build(p,a,base):
    op=Ops(p);pairs=[];by_point=defaultdict(list)
    for I in itertools.combinations(range(len(base)),2):
        S=op.add(base[I[0]],base[I[1]],a);idx=len(pairs)
        pairs.append((I,S));by_point[S].append(idx)
    bytes_=sys.getsizeof(pairs)+sum(sys.getsizeof(x) for x in pairs)+sys.getsizeof(by_point)
    bytes_+=sum(sys.getsizeof(k)+sys.getsizeof(v)+sum(sys.getsizeof(i) for i in v) for k,v in by_point.items())
    return pairs,by_point,{'fp_ops':op.fp(),'counts':op.snap(),'entries':len(pairs),
                           'buckets':len(by_point),'retained_bytes':bytes_}

def batch_inv(op,xs):
    if not xs:return []
    prefix=[1]
    for x in xs:prefix.append(op.M(prefix[-1],x))
    y=op.I(prefix[-1]);out=[0]*len(xs)
    for i in range(len(xs)-1,-1,-1):
        out[i]=op.M(y,prefix[i]);y=op.M(y,xs[i])
    return out

# Coefficient lists are low degree first. Karatsuba multiplication and Newton
# division keep the implicit moment genuinely subquadratic in field operations.
def trim(a):
    while len(a)>1 and a[-1]==0:a.pop()
    return a

def padd(op,a,b,minus=False):
    n=max(len(a),len(b));z=[]
    for i in range(n):
        x=a[i] if i<len(a) else 0;y=b[i] if i<len(b) else 0
        z.append(op.D(x,y) if minus else op.A(x,y))
    return trim(z)

def pmul(op,a,b):
    if a==[0] or b==[0]:return [0]
    if min(len(a),len(b))<=8:
        z=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):z[i+j]=op.A(z[i+j],op.M(x,y))
        return trim(z)
    k=max(len(a),len(b))//2
    a0,a1=a[:k],a[k:] or [0];b0,b1=b[:k],b[k:] or [0]
    z0=pmul(op,a0,b0);z2=pmul(op,a1,b1)
    z1=padd(op,padd(op,pmul(op,padd(op,a0,a1),padd(op,b0,b1)),z0,True),z2,True)
    z=[0]*(len(a)+len(b)-1)
    for offset,part in ((0,z0),(k,z1),(2*k,z2)):
        for i,x in enumerate(part):
            if offset+i<len(z):z[offset+i]=op.A(z[offset+i],x)
    return trim(z)

def pinv_series(op,f,n):
    assert f[0]
    g=[1] if f[0]==1 else [op.I(f[0])]
    while len(g)<n:
        m=min(2*len(g),n)
        h=pmul(op,f[:m],g)[:m]
        h=[op.D(2,h[0])]+[op.D(0,x) for x in h[1:]]
        g=pmul(op,g,h)[:m]
        g+=([0]*(m-len(g)))
    return g[:n]

def prem(op,a,d):
    a=trim(a[:]);d=trim(d[:])
    if len(a)<len(d):return a
    if len(d)==1:return [0]
    n=len(a)-len(d)+1
    qr=pmul(op,a[::-1][:n],pinv_series(op,d[::-1],n))[:n]
    q=(qr+[0]*(n-len(qr)))[::-1]
    r=padd(op,a,pmul(op,q,d),True)
    assert not any(r[len(d)-1:]),'polynomial remainder did not cancel'
    return trim(r[:len(d)-1] or [0])

def derivative(op,a):return [op.M(i,a[i]) for i in range(1,len(a))] or [0]

def product_tree(op,xs):
    if len(xs)==1:return ([op.D(0,xs[0]),1],None,None)
    m=len(xs)//2;left=product_tree(op,xs[:m]);right=product_tree(op,xs[m:])
    return pmul(op,left[0],right[0]),left,right

def rational_numerator(op,tree,cs,offset=0):
    d,left,right=tree
    if left is None:return [cs[offset]]
    m=(len(left[0])-1)
    a=rational_numerator(op,left,cs,offset)
    b=rational_numerator(op,right,cs,offset+m)
    return padd(op,pmul(op,a,right[0]),pmul(op,b,left[0]))

def multipoint(op,f,tree):
    d,left,right=tree
    if left is None:return [prem(op,f,d)[0]]
    return multipoint(op,prem(op,f,left[0]),left)+multipoint(op,prem(op,f,right[0]),right)

def fast_moments(op,rows,cols,weights,a):
    # Exceptional cells are evaluated directly; the rational formula is only
    # used where both points are finite and their abscissae differ.
    finite=[j for j,C in enumerate(cols) if C is not None]
    regular=[i for i,A in enumerate(rows) if A is not None and
             all(A[0]!=cols[j][0] for j in finite)]
    exceptional=set(range(len(rows)))-set(regular)
    out=[None]*len(rows)
    for i in exceptional:
        out[i]=0
        for j,C in enumerate(cols):
            T=op.add(rows[i],C,a)
            out[i]=op.A(out[i],op.M(weights[j],0 if T is None else T[0]))
    if not finite:return [0 if v is None else v for v in out]
    xs=[cols[j][0] for j in finite];ys=[cols[j][1] for j in finite]
    tree=product_tree(op,xs);D=tree[0];Dp=derivative(op,D)
    row_tree=product_tree(op,[rows[i][0] for i in regular]) if regular else None
    sums=[]
    for power in range(3):
        cs=[]
        for j,y in zip(finite,ys):
            v=weights[j]
            for _ in range(power):v=op.M(v,y)
            cs.append(v)
        A=rational_numerator(op,tree,cs);Ap=derivative(op,A)
        if row_tree:
            av=multipoint(op,A,row_tree);apv=multipoint(op,Ap,row_tree)
            if power==0:
                dv=multipoint(op,D,row_tree);dpv=multipoint(op,Dp,row_tree)
                invs=batch_inv(op,[op.S(x) for x in dv])
            sums.append([op.M(op.D(op.M(av[k],dpv[k]),op.M(apv[k],dv[k])),invs[k])
                         for k in range(len(regular))])
    sw=0;swx=0
    for j in finite:
        sw=op.A(sw,weights[j]);swx=op.A(swx,op.M(weights[j],cols[j][0]))
    for k,i in enumerate(regular):
        u,v=rows[i]
        val=op.D(op.D(op.A(op.D(op.M(op.S(v),sums[0][k]),
                         op.M(op.M(2,v),sums[1][k])),sums[2][k]),op.M(u,sw)),swx)
        for j,C in enumerate(cols):
            if C is None:val=op.A(val,op.M(weights[j],u))
        out[i]=val
    return out

def direct_moments(op,rows,cols,weights,a):
    out=[]
    for A in rows:
        v=0
        for C,w in zip(cols,weights):
            T=op.add(A,C,a)
            v=op.A(v,op.M(w,0 if T is None else T[0]))
        out.append(v)
    return out
