"""Maximum properly colored packing of low supports missing at most one large fiber."""
from pin import *
from ortools.sat.python import cp_model
model=cp_model.CpModel()
x=[model.new_bool_var('') for c in low]
by=[[] for _ in m]
for c,v in zip(low,x):
    for p in c:by[p].append(v)
for row in by:
    if row:model.add_at_most_one(row)
for t in range(13):
    b=1<<t
    if b&7475:model.add(sum(v for c,v in zip(low,x) if not union(c)&b)<=58-sum(bool(a&b) for a in m))
for g,pivot in [(4131,1),(3344,1024)]:
    def rem(mask):
        return sum(1-sum(by[i]) for i,a in enumerate(m) if a&g==mask)
    for t in range(13):
        b=1<<t
        if b&(g^pivot):
            model.add(rem(pivot|b)<=rem(g^pivot^b))
model.maximize(sum(x))
solver=cp_model.CpSolver()
solver.parameters.num_workers=4
solver.parameters.max_time_in_seconds=45
res=solver.solve(model)
print(solver.status_name(res),solver.objective_value,solver.best_objective_bound,flush=True)
with (root/'fixed').open('w') as f:
    for c,v in zip(low,x):
        if solver.value(v):
            print(*sorted(c),file=f)
            print(union(c),[m[p] for p in c])
