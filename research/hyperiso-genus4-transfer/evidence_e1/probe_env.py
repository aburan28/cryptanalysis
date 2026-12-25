import time, numpy as np
from sage.all import *
print("numpy", np.__version__, "sage", version())
# finite field implementations
for Q in [5**4, 7**4, 7**8, 5**8]:
    t0=time.time(); K = GF(Q, 'a'); t1=time.time()
    g = K.multiplicative_generator()
    n = 20000 if Q < 10**6 else 5000
    x = K.one(); t2=time.time()
    for k in range(n):
        x = x*g
    t3=time.time()
    for k in range(n):
        L = x.polynomial().list()
    t4=time.time()
    try:
        for k in range(n):
            z = x.integer_representation()
        z = 'ok'
    except Exception as e:
        z = repr(e)[:60]
    t5=time.time()
    print("Q=%d impl=%s build=%.2fs mul=%.2fus poly.list=%.2fus intrep=%s %.2fus modulus=%s" % (Q, type(K).__name__, t1-t0, 1e6*(t3-t2)/n, 1e6*(t4-t3)/n, z, 1e6*(t5-t4)/n, K.modulus()))
# Groebner / dimension speed for the smoothness test
q=5
R4 = PolynomialRing(GF(q), 'x,y,z,t'); X,Y,Z,W = R4.gens()
Qd = X*Y + W**2
t0=time.time()
for trial in range(5):
    C = R4(0)
    for e in [(3,0,0,0),(0,3,0,0),(0,0,3,0),(0,0,0,3),(2,1,0,0),(1,0,1,1),(0,1,1,1),(1,1,0,1)]:
        C = C + GF(q)(trial+1)*X**e[0]*Y**e[1]*Z**e[2]*W**e[3]
    Jc = matrix(R4, 2, 4, [Qd.gradient(), C.gradient()])
    mins = [Jc.minors(2)[k] for k in range(6)]
    I = R4.ideal([Qd, C] + mins)
    d = I.dimension()
t1=time.time()
print("dimension() per curve: %.1f ms  last dim=%d" % (1000*(t1-t0)/5, d))
t0=time.time()
for trial in range(5):
    C = R4(0)
    for e in [(3,0,0,0),(0,3,0,0),(0,0,3,0),(0,0,0,3),(2,1,0,0),(1,0,1,1),(0,1,1,1),(1,1,0,1)]:
        C = C + GF(q)(trial+1)*X**e[0]*Y**e[1]*Z**e[2]*W**e[3]
    Jc = matrix(R4, 2, 4, [Qd.gradient(), C.gradient()])
    mins = [Jc.minors(2)[k] for k in range(6)]
    I = R4.ideal([Qd, C] + mins)
    gb = I.groebner_basis()
t1=time.time()
print("groebner_basis() per curve: %.1f ms" % (1000*(t1-t0)/5))
# pari speed for root finding over GF(2401)
K = GF(7**4,'a'); P = PolynomialRing(K,'mu'); mu = P.gen()
t0=time.time()
for k in range(200):
    g = K.random_element()*(mu**3) + K.random_element()*mu**2 + K.random_element()*mu + K.random_element()
    r = g.roots(multiplicities=False)
print("roots() of cubic over GF(7^4): %.1f us" % (1e6*(time.time()-t0)/200))
