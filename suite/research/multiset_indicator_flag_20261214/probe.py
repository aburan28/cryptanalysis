from incidence import *
from itertools import combinations_with_replacement as words
sys.path.insert(0,str(Path('../multiset_cubic_width_20261214').resolve()))
from construct import Space, upto


def columns(points):
    pool = {():bytes([1])*len(points)}
    cols = list(zip(*points))
    for u in upto(3,12):
        if u:
            pool[u] = bytes(x*y%13 for x,y in zip(pool[u[:-1]],cols[u[-1]]))
        yield pool[u]


if __name__=='__main__':
    masks,sizes = incidence(Path(sys.argv[1]))
    print([(tuple(i for i in range(13) if m>>i&1),k) for m,k in sorted(Counter(masks.values()).items()) if m.bit_count()>=2])
    for j in sorted(set([1]+sizes[:-1])):
        active = sum(1<<i for i,n in enumerate(sizes) if n>j)
        pts = sorted(p for p,m in masks.items() if m&active)
        if not pts:
            continue
        s = Space()
        it = columns(pts)
        h = []
        for d in range(13):
            for _ in words(range(3),d):
                s.insert(next(it))
            h.append(len(s.p))
        print(j,len(pts),h)
