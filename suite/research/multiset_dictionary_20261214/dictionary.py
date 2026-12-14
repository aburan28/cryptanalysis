"""Assign 58 colors to quotient components and interpolate the selected columns."""
from collections import defaultdict, Counter
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path('../multiset_indicator_flag_20261214').resolve()))
from incidence import incidence
from color import bits, interpolate, upto


def palette(masks):
    buckets = defaultdict(list)
    for p in sorted(masks,reverse=True):
        buckets[masks[p]].append(p)
    colors = [dict() for _ in range(58)]

    def put(j,*members):
        p = buckets[bits(*members)].pop()
        for t in members:
            assert t not in colors[j]
            colors[j][t] = p

    # Each four-fiber group uses 4 whole blocks, 39 triples and 15
    # pair matchings. Attach the 7 incidences before filling singletons.
    for pivot,rest in [(0,[1,5,12]),(10,[4,8,11])]:
        group = {pivot,*rest}
        j = 0
        for _ in range(4):
            put(j,*group)
            j += 1
        for i in [pivot,*rest]:
            for k in range(9 if i==pivot else 10):
                triple = sorted(group-{i})
                if pivot==0 and i and k<4:
                    triple.append(7)
                put(j,*triple)
                j += 1
        for i in rest:
            for k in range(5):
                if k<4:
                    put(j,pivot,i)
                pair = sorted(group-{pivot,i})
                if pivot==0 and k<3:
                    pair.append(7)
                put(j,*pair)
                j += 1
        assert j==58
        for t in sorted(group):
            for key in ([t,7],[t]):
                for j,c in enumerate(colors):
                    if not buckets[bits(*key)]:
                        break
                    if not set(c).intersection(key):
                        put(j,*key)
                assert not buckets[bits(*key)]

    free = [j for j,c in enumerate(colors) if 7 not in c]
    assert len(free)==27
    for k,j in enumerate(free):
        if k<6:
            put(j,3,6,7)
        elif k<10:
            put(j,3 if k<8 else 6,7)
            put(j,6 if k<8 else 3)
        elif k<16:
            put(j,3,6)
        else:
            put(j,3)
            put(j,6)
    put(free[10],7)
    other = [j for j in range(58) if j not in free]
    for k,j in enumerate(other[:26]):
        if k<12:
            put(j,2,9)
        else:
            put(j,2)
            put(j,9)
    assert not any(buckets.values())
    return colors


def main(dest):
    masks,sizes = incidence(dest)
    colors = palette(masks)
    picks = []
    for t,n in enumerate(sizes):
        used = [j for j,c in enumerate(colors) if t in c]
        assert len(used)==n
        picks.append(used[1:])
    active = defaultdict(list)
    for j in range(1,58):
        scope = bits(*(t for t,s in enumerate(picks) if j in s))
        assert scope
        active[scope].append(j)
    forms = {}
    mons = upto(3,12)
    for scope,keys in active.items():
        pts = sorted(p for p,m in masks.items() if m&scope)
        targets = [set(colors[j].values()) for j in keys]
        for j,v in zip(keys,interpolate(pts,targets),strict=True):
            forms[j] = v
        print(scope,len(pts),keys,[len(mons[len(forms[j])-1]) for j in keys])
    print(Counter(len(mons[len(v)-1]) for v in forms.values()))
    out = dict(forms=[forms[j] for j in range(1,58)],picks=picks,
               classes=[sorted(set(c.values())) for c in colors])
    (dest/'dictionary.json').write_text(json.dumps(out,separators=(',',':'))+'\n')


if __name__=='__main__':
    main(Path(sys.argv[1]))
