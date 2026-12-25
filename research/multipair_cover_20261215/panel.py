"""Generate deterministic combinatorial evidence on standard output."""
import itertools as it
import json
import sys
from dataclasses import dataclass
from typing import NamedTuple


class Triple(NamedTuple):
    x: int
    y: int
    z: int


@dataclass(frozen=True)
class Guard:
    slots: tuple[int, int]
    points: frozenset[tuple[int, int]]

    def hits(self, t):
        i, j = self.slots
        return (t[i], t[j]) in self.points

    def legal(self, h):
        return len({(x % h, y % h) for x, y in self.points}) == len(self.points)


def normalize(i, j, k, B):
    if not 0 <= i < j < k < B:
        raise ValueError("unordered")
    return Triple(i, j-1, k-2)


def rank(rows):
    basis = {}
    for r in rows:
        while r:
            i = r.bit_length()
            if i not in basis:
                basis[i] = r
                break
            r ^= basis[i]
    return len(basis)


def tile_panel(B, h):
    width = B-2
    n = (width+h-1)//h
    ts = [normalize(*t, B) for t in it.combinations(range(B), 3)]
    assert ts == list(it.combinations_with_replacement(range(width), 3))
    try:
        normalize(1, 0, 2, B)
    except ValueError:
        pass
    else:
        raise AssertionError("reversed index")
    assert not Guard((0,1), frozenset([(0,0),(h,h)])).legal(h)
    search = []
    # Permute wire positions, preserving the logical middle cut.
    for perm in it.permutations(range(3)):
        u, v, w = map(perm.index, range(3))
        for cut in range(n+1):
            keys = set()
            for t in ts:
                q = [t[i]//h for i in perm]
                i,j = (u,v) if q[v] < cut else (v,w)
                keys.add((i,j,q[i],q[j]))
            search.append((len(keys), cut, perm))
    size, cut, perm = min(search)
    assert size == (n+1)**2//4
    assert perm == (0,1,2)
    guards = []
    for a,b in it.combinations_with_replacement(range(n),2):
        for slots in ([(0,1)] if b < cut else []) + ([(1,2)] if a >= cut else []):
            points = frozenset((i,j) for i in range(a*h,min(width,(a+1)*h))
                               for j in range(b*h,min(width,(b+1)*h)) if i <= j)
            guards.append(Guard(slots, points))
    assert len(guards) == size and all(g.legal(h) for g in guards)
    rows = [sum(int(g.hits(t)) << i for i,t in enumerate(ts)) for g in guards]
    assert sum(r.bit_count() for r in rows) == len(ts)
    assert all(sum(g.hits(t) for g in guards) == 1 for t in ts)
    assert any(not any(g.hits(t) for g in guards[1:]) for t in ts)
    # Compare three complete partitions on the same XY pair universe.
    families = []
    pairs = list(it.combinations_with_replacement(range(width), 2))
    for offset in (lambda x,y: 0, lambda x,y: x, lambda x,y: x*y):
        buckets = {}
        for x,y in pairs:
            label = (x//h, (y//h-offset(x%h,y%h)) % n)
            buckets.setdefault(label, set()).add((x,y))
        arm = [Guard((0,1), frozenset(s)) for s in buckets.values()]
        assert all(g.legal(h) for g in arm)
        assert all(sum(g.hits(t) for g in arm) == 1 for t in ts)
        families.append([len(arm), max(len(g.points) for g in arm)])
    return dict(B=B,h=h,triples=len(ts),n=n,cut=cut,guards=size,
                tiles=[[g.slots[0],min(g.points)[0]//h,min(g.points)[1]//h] for g in guards],
                arms=families,cut_costs=[s for s,_,_ in search[:n+1]],
                singleton=(width+1)**2//4,row=width,unrestricted=1,
                setup_triples=len(ts),search_projections=len(ts)*len(search),
                extraction_pairs=sum(len(g.points) for g in guards),
                verification_incidences=len(ts)*size,rank=rank(rows),
                degree=max(size,len(ts)),arity=2,index_bits=(B-1).bit_length(),
                matrix_bits=size*len(ts),mutations=3)


def add(P,Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x,y = P
    a,b = Q
    if x == a and (y+b)%7 == 0:
        return None
    d,e = (3*x*x,2*y) if P==Q else (b-y,a-x)
    m = d*pow(e,-1,7)%7
    t = (m*m-x-a)%7
    return t,(m*(x-t)-y)%7


def tiny_field(B):
    pts = [(x,y) for x in range(7) for y in range(7) if (y*y-x**3-3)%7==0]
    witnesses = {p: [] for p in pts}
    for i,j,k in it.combinations(range(B),3):
        for mask in range(8):
            a,b,c = (pts[2*t+((mask>>l)&1)] for l,t in enumerate((i,j,k)))
            s = add(add(a,b),c)
            assert s == add(a,add(b,c)) == add(add(a,c),b)
            if s is not None:
                witnesses[s].append([i,j,k,mask])
    return dict(B=B,targets=[[list(p),v] for p,v in witnesses.items()])


if __name__ == "__main__":
    tiny = sys.argv[1] == "tiny"
    if sys.argv[1] not in {"tiny","fresh"} or not __debug__:
        raise SystemExit("require tiny or fresh and enabled assertions")
    cases = it.product(range(3,10),range(1,5)) if tiny else [(13,2),(19,3),(27,4)]
    print(json.dumps(dict(panel=sys.argv[1], rows=[tile_panel(*t) for t in cases],
                          field=[tiny_field(b) for b in range(3,7)] if tiny else []),
                     separators=(",",":")))
