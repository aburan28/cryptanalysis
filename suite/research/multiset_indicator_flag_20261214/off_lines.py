from test_indicator_flag import *
triples = list(words(range(13),3))
points = [((a+b+c)%13,(a*b+a*c+b*c)%13,a*b*c%13) for a,b,c in triples]
fibers = [{p for s,p in zip(triples,points) if not sylvester(s,t)} for t in range(13)]
union = set.union(*fibers)
off = sorted(union-set.union(*lines(union,fibers)))
counts = Counter(sum(1<<t for t,s in enumerate(fibers) if p in s) for p in off)
from functools import lru_cache
@lru_cache(None)
def ways(mask):
    if not mask:
        return 1
    return sum(k*ways(mask^m) for m,k in counts.items() if m&-mask&mask and m&mask==m)
print(len(off),counts,ways(8191))
