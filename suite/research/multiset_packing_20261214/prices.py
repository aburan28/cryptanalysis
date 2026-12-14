"""Find additive prices on large-fiber memberships and missed selections."""
from pathlib import Path
import sys,itertools
from collections import Counter,defaultdict
from ortools.linear_solver import pywraplp
root=Path(sys.argv[1])
m=list(map(int,(root/'masks').read_text().split()))
L=7475
def bits(s):
    return [1<<t for t in range(13) if s>>t&1]
def lines(s):
    for line in (root/str(s)).read_text().splitlines()[:-1]:
        yield list(map(int,line.split()))

special=set(range(len(m)))
def name(i,b):
    return (i if i in special else -m[i],b)
s=pywraplp.Solver.CreateSolver('GLOP')
var={}
def price(i):
    if i not in var:
        var[i]=s.NumVar(-100,100,str(i))
    return var[i]
obj=s.Objective()
for b in bits(L):
    counts=Counter(name(i,b) for i in range(len(m)) if m[i]&b)
    for j,n in counts.items():
        x=price(j)
        obj.SetCoefficient(x,n)
        s.Add(x>=0)
    obj.SetCoefficient(price(('miss',b)),58-sum(counts.values()))
vals=defaultdict(list)
for group in (4131,3344):
    g=price(('group',group))
    obj.SetCoefficient(g,57)
    for sub in range(8192):
        if sub&~group:continue
        # Dynamic programming over partial covers, ignoring heavy constraints.
        val={0:0}
        for u in range(1,sub+1):
            if u&~sub:continue
            v=val[u]=s.NumVar(-100,100,'')
            seen=set()
            for i,r in enumerate(m):
                if not (r&(u&-u)) or r&sub&~u:continue
                key=tuple(name(i,b) for b in bits(r&sub))
                if key in seen:continue
                seen.add(key)
                s.Add(v<=val[u^(r&sub)]+sum(price(j) for j in key))
        vals[group].append((4-sub.bit_count(),g+val[sub]+sum(price(('miss',b)) for b in bits(group^sub))))
for a,x in vals[4131]:
    for b,y in vals[3344]:
        s.Add(x+y>=int(a+b>=2))
for miss in [0]+bits(L):
    sub=L^miss
    seen=set()
    for row in lines(sub):
        key=tuple(sorted(name(i,b) for i in row for b in bits(m[i]&sub)))
        if key in seen:continue
        seen.add(key)
        s.Add(sum(price(j) for j in key)+sum(price(('miss',b)) for b in bits(miss))+price(('group',4131))+price(('group',3344))>=1)
obj.SetMinimization()
print(s.Solve(),obj.Value(),obj.Value())
for j,v in var.items():
    if abs(v.solution_value())>1e-6:print(*j,round(v.solution_value(),6))
