"""Select disjoint low and high supports as a starting point for completion."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path('../multiset_packing_20261214').resolve()))
from pin import *
from ortools.sat.python import cp_model
k,j,seed=map(int,sys.argv[2:5])
random.seed(seed)
random.shuffle(low)
z=len(low)
def high():
    seen=set()
    for f in ['high4-128','high512-128']:
        for line in (root/f).read_text().splitlines():
            s,*v=map(int,line.split())
            if sum(m[p] for p in v)!=s:continue
            if s!=8191:continue
            key=tuple(sorted(v))
            if key not in seen:
                seen.add(key)
                yield set(v)
low.extend(high())
model=cp_model.CpModel()
x=[model.new_bool_var('') for c in low]
by=[[] for _ in m]
for c,v in zip(low,x):
    for p in c:by[p].append(v)
for row in by:
    if row:model.add_at_most_one(row)
for t in range(13):
    b=1<<t
    model.add(sum(v for c,v in zip(low,x) if not union(c)&b)<=58-sum(bool(a&b) for a in m))
for g,pivot in [(4131,1),(3344,1024)]:
    def rem(mask):
        return sum(1-sum(by[i]) for i,a in enumerate(m) if a&g==mask)
    for t in range(13):
        b=1<<t
        if b&(g^pivot):
            model.add(rem(pivot|b)<=rem(g^pivot^b))

model.add(sum(x[:z])==k)
model.add(sum(x[z:])==j)
model.add(sum(v for c,v in zip(low[z:],x[z:]) if union(c)==8191)>=1)
def merit(c):
    s=union(c)
    if s==8191:
        # Price the paired sites with few compatible mixed covers.
        return 7*int(bool(c&{129,157,36,7,62,35,160,266}))+random.randrange(4)
    return (10*int((s&7475)==7475)+12*int(bool(s&128))
            +9*(s&588).bit_count()+random.randrange(3))
model.maximize(sum(merit(c)*v for c,v in zip(low,x)))
solver=cp_model.CpSolver()
solver.parameters.num_workers=2
solver.parameters.max_time_in_seconds=22
solver.parameters.random_seed=seed
solver.parameters.relative_gap_limit=0.03
res=solver.solve(model)
print(solver.status_name(res),solver.objective_value,solver.best_objective_bound,flush=True)
assert res in (cp_model.OPTIMAL,cp_model.FEASIBLE)
with (Path(sys.argv[5])/f'joint{k}-{j}-{seed}').open('w') as f:
    for c,v in zip(low,x):
        if solver.value(v):
            print(*sorted(c),file=f)
            print(union(c),[m[p] for p in c])
