"""Construct simultaneous degree-two completions from multiplication actions."""
from collections import Counter
import csv
import hashlib
from itertools import combinations, permutations
import json
from pathlib import Path
import sys

parent = Path(__file__).resolve().parent.parent/'multiset_seven_20261214'
sys.path.insert(0,str(parent))
import seven
from seven import scan


def starts(cases):
    grids = [seven.Grid(c) for c in cases]
    pool = scan.search.monomials(4)
    with (parent/'extensions.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    for i,row in enumerate(rows):
        seq = tuple(row[k] for k in 'xyz')
        bases = {t:grids[t].start(seq) for t in seven.SQUARE}
        if any(p.count(None)>27 for p in bases.values()):
            continue
        free = [w for w in pool if w not in seq and len(w)>=3]
        for x,y in combinations(free,2):
            five = seq+(x,y)
            if not grids[7].full(five):
                continue
            piv = {t:grids[t].add(grids[t].add(bases[t],seq,x),seq+(x,),y)
                   for t in seven.SQUARE}
            if any(p.count(None)>10 for p in piv.values()):
                continue
            for z in free:
                if z in five or not all(None not in grids[t].add(piv[t],five,z)
                                        for t in seven.SQUARE):
                    continue
                six = five+(z,)
                last = {t:grids[t].start(six) for t in seven.LAST}
                for w in pool:
                    if w not in six and all(None not in grids[t].add(last[t],six,w)
                                            for t in seven.LAST):
                        yield i,six+(w,)
                        yield i,seq+(y,x,z,w)
    print('starts work',sum(g.calls for g in grids),sum(g.probes for g in grids))


class Completion:
    def __init__(self,cases):
        self.cases = cases
        self.pool = scan.search.monomials(6)
        assert all(c.h[1]==4 for c in cases)
        self.cols = [{w:bytes(c.vector(w)[4:]) for w in self.pool} for c in cases]
        self.probes = 0

    def initialize(self,seq):
        pivots = []
        ranks = []
        for c in self.cases:
            piv = [None]*(c.n-4)
            for p in seq:
                scan.insert(piv,bytes(c.coeff(p)[4:]))
            pivots.append(piv)
            ranks.append(c.n-piv.count(None))
        return pivots,ranks

    def extend(self,bases,seed):
        pool = self.pool.copy()
        if seed:
            pool.sort(key=lambda w:(len(w),hashlib.sha256(f'{seed}/{w}'.encode()).digest()))
        tail = []
        for k in range(8,54):
            active = [t for t,c in enumerate(self.cases) if c.n>=k+4]
            cap = max(next(e for e,n in enumerate(self.cases[t].h) if n>=k+4)
                      for t in active)
            cap = max(cap,4 if k<=17 else 5 if k<=20 else 6)
            for w in pool:
                if len(w)>cap:
                    break
                update = bases.copy()
                for t in active:
                    update[t] = bases[t].copy()
                    self.probes += 1
                    if not scan.insert(update[t],self.cols[t][w]):
                        break
                else:
                    bases = update
                    tail.append(w)
                    pool.remove(w)
                    break
            else:
                break
            if len(tail)!=k-7:
                break
        return tail


def run(dest):
    cases = seven.nested.inputs(dest)
    starts_list = sorted(starts(cases))
    assert len(starts_list)==len(set(starts_list))==1818
    comp = Completion(cases)
    groups = {}
    counts = Counter()
    def get(seq):
        key = tuple(sorted(tuple(sorted(p.items())) for p in seq))
        if key not in groups:
            bases,ranks = comp.initialize(seq)
            tail = []
            seed = -1
            if min(ranks)==11:
                for seed in range(10):
                    trial = comp.extend(bases,seed)
                    if len(trial)>len(tail):
                        tail = trial
                    if len(tail)==46:
                        break
            groups[key] = (len(groups),ranks,tail,seed)
        return groups[key]
    with (dest/'classes.csv').open('w') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow(['triple',*range(1,8),'group'])
        for i,seq in starts_list:
            j,ranks,tail,seed = get([{w:1} for w in seq])
            writer.writerow([i,*seq,j])
            counts[len(tail) if min(ranks)==11 else -1] += 1
    fixed = json.loads((parent/'selected.json').read_text())
    for name in ['6','8','deg22','deg23']:
        j,ranks,tail,seed = get(fixed[name])
        print('fixed',name,j,ranks,len(tail),seed,tail)
    print('groups',len(groups),Counter((min(r),len(t)) for _,r,t,_ in groups.values()))
    print('counts',counts,'probes',comp.probes,flush=True)
    seven.nested.save(dest,'groups.json',list(groups.values()))


if __name__=='__main__':
    run(Path(sys.argv[1]))
