"""Pack the scarce large-fiber columns carrying fibers 2, 7 and 9."""
from pathlib import Path
import sys,random
from ortools.sat.python import cp_model
root=Path(sys.argv[1])
m=list(map(int,(root/'masks').read_text().split()))
rows=[list(map(int,line.split()))[1:] for line in Path(sys.argv[2]).read_text().splitlines()]
n=int(sys.argv[3])
fixed=rows[:n]
used=set(sum(fixed,[]))
free=set(range(len(m)))-used
supply=lambda b: sum(bool(m[p]&b) for p in free)
options=[]
for line in Path(sys.argv[4]).read_text().splitlines():
    if not line.startswith('8119 '):break
    s,*v=map(int,line.split())
    options.append(v)
model=cp_model.CpModel()
x=[model.new_bool_var('') for _ in options]
by={p:[] for p in free}
for c,a in zip(options,x):
    for p in c:by[p].append(a)
for v in by.values():
    if v:model.add_at_most_one(v)
for g,pivot in [(4131,1),(3344,1024)]:
    def rem(mask):
        return sum(1-sum(by[i]) for i in free if m[i]&g==mask)
    for t in range(13):
        b=1<<t
        if b&(g^pivot):
            model.add(rem(pivot|b)<=rem(g^pivot^b))
count=sum(x)
model.add(count<=58-n-max(supply(8),supply(64)))
model.maximize(count)
solver=cp_model.CpSolver()
solver.parameters.num_workers=3
solver.parameters.max_time_in_seconds=15
res=solver.solve(model)
print(solver.status_name(res),solver.objective_value,solver.best_objective_bound,[supply(1<<t) for t in range(13)],flush=True)
out=fixed[1:]+[v for v,a in zip(options,x) if solver.value(a)]+fixed[:1]
for c in out[n-1:-1]:print(c)
with Path(sys.argv[5]).open('w') as f:
    for c in out:print(*c,file=f)
