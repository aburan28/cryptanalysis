from test_indicator_flag import *
triples = list(words(range(13),3))
points = [((a+b+c)%13,(a*b+a*c+b*c)%13,a*b*c%13) for a,b,c in triples]
fibers = [{p for s,p in zip(triples,points) if not sylvester(s,t)} for t in range(13)]
union = set.union(*fibers)
off = sorted(union-set.union(*lines(union,fibers)))
counts = Counter(sum(1<<t for t,s in enumerate(fibers) if p in s) for p in off)
from probe import Space, columns
pool = sorted(union)
s = Space()
for i,v in enumerate(columns(pool)):
    if i==comb(14,3):
        break
    s.insert(bytes(21)+v,21)
free = sorted(set(range(len(pool)))-{i-21 for i in s.p})
assert len(free)==21
for j,i in enumerate(free):
    s.insert(bytes(j)+b'\1'+bytes(len(free)-j-1)+bytes(i)+b'\1'+bytes(len(pool)-1-i),len(free))
synd = {p:s.insert(bytes(len(free))+bytes(q==p for q in pool),len(free)) for p in off}
masks = {p:sum(1<<t for t,s in enumerate(fibers) if p in s) for p in off}
def covers(left,chosen):
    if not left:
        yield chosen
    for p,m in masks.items():
        if m&-left&left and m&left==m:
            yield from covers(left^m,chosen+[p])
allcovers = list(covers(8191,[]))
ok = [c for c in allcovers if all(sum(s)%13==0 for s in zip(*(synd[p] for p in c)))]
print(len(allcovers),len(ok),Counter(tuple(sorted(masks[p] for p in c)) for c in ok).most_common(8))
print('union',sorted(Counter(masks[p] for p in set().union(*ok)).items()))
