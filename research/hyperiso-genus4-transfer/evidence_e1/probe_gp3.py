import time, numpy as np
from sage.all import *
from sage.libs.pari import pari
pari.allocatemem(3<<30)
for (q,i) in [(7,8),(5,8)]:
    Q = q**i
    t0=time.time()
    v = pari("my(Q=%d, g=ffprimroot(ffgen(Q, 'a)), v=vector(Q-1), x=g^0); for(k=1, Q-1, v[k]=subst(lift(x.pol), a, %d); x=x*g); v" % (Q, q))
    t1=time.time()
    w = v.Vecsmall()
    t2=time.time()
    L = w.python_list_small()
    t3=time.time()
    arr = np.array(L, dtype=np.int64)
    t4=time.time()
    srt = np.sort(arr); ok = bool(np.all(srt == np.arange(1, Q)))
    print("Q=%d gp %.1fs vecsmall %.1fs pylist %.1fs np %.1fs perm_ok=%s" % (Q, t1-t0, t2-t1, t3-t2, t4-t3, ok))
