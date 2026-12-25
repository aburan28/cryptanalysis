import time, numpy as np
from sage.all import *
from sage.libs.pari import pari
pari.allocatemem(2<<30)
for (q,i) in [(7,4),(7,6),(7,8)]:
    Q = q**i
    t0=time.time()
    v = pari("my(Q=%d, g=ffgen(Q, 'a), v=vector(Q-1), x=g^0); for(k=1, Q-1, v[k]=subst(lift(x.pol), a, %d); x=x*g); v" % (Q, q))
    t1=time.time()
    t2=time.time()
    L = list(v)
    t3=time.time()
    arr = np.array(L, dtype=np.int64)
    t4=time.time()
    srt = np.sort(arr)
    ok = bool(np.all(srt == np.arange(1, Q)))
    print("Q=%d gp-loop %.1fs list() %.1fs np.array %.1fs perm_ok=%s" % (Q, t1-t0, t3-t2, t4-t3, ok))
    if i == 4:
        g = pari("ffgen(%d, 'a)" % Q)
        x = g^0; okc = True
        for k in range(1, 200):
            x = x*g
            enc = int(pari("subst(lift((%s).pol), a, %d)" % (x, q)))
            if enc != arr[k-1]: okc = False; break
        print("  consistency of first 200 entries:", okc, arr[:5])
