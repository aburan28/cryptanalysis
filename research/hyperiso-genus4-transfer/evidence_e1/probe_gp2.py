import time, numpy as np
from sage.all import *
from sage.libs.pari import pari
pari.allocatemem(2<<30)
Q = 7**4
v = pari("my(Q=%d, g=ffgen(Q, 'a), v=vector(Q-1), x=g^0); for(k=1, Q-1, v[k]=subst(lift(x.pol), a, 7); x=x*g); v" % Q)
print(type(v), v.type() if hasattr(v,'type') else '')
try:
    print("len", len(v))
except Exception as e: print("len err", e)
try:
    L = list(v); print("list type", type(L), len(L) if hasattr(L,'__len__') else L)
except Exception as e: print("list err", e)
try:
    it = v.__iter__(); z = [next(it), next(it)]; print("iter ok", z)
except Exception as e: print("iter err", e)
print([m for m in dir(v) if 'num' in m.lower() or 'list' in m.lower() or 'vec' in m.lower() or 'array' in m.lower()])
print([m for m in dir(pari) if 'num' in m.lower() or 'list' in m.lower() or 'array' in m.lower()][:40])
t0=time.time(); s = str(v); t1=time.time(); print("str len", len(s), "%.2fs" % (t1-t0))
t0=time.time(); a = np.array(s[1:-1].split(','), dtype=np.int64); t1=time.time(); print("parse %.2fs" % (t1-t0), a[:5], len(a))
