from pathlib import Path
import sys,random
from collections import defaultdict,Counter
from ortools.sat.python import cp_model

root=Path(sys.argv[1])
m=list(map(int,(root/'masks').read_text().split()))
folder=Path(sys.argv[2])
key=sys.argv[3]
seed=int(sys.argv[4])
random.seed(seed)
fixed=[list(map(int,line.split()))[1:] for line in (folder/f'head{key}').read_text().splitlines()[:17]]
free=set(range(len(m)))-set(sum(fixed,[]))
left={b:sum(bool(m[i]&b) for i in free) for b in (4,8,64,128,512)}
single={a:[i for i in free if m[i]==a and i not in (50,146)] for a in (4,512)}
pairs=defaultdict(list)
options=[]
for line in (folder/f'pool{key}').read_text().splitlines():
    s,*c=map(int,line.split())
    if any(m[i]==4 for i in c) and not {50,146}.intersection(c):
        pairs[tuple(i for i in c if m[i] not in single)].append(tuple(i for i in c if m[i] in single))
    elif random.random()<0.045 or any(m[i]==516 and i not in (184,195,208,275) for i in c):
        options.append((s,c,False))
for c,v in pairs.items():
    if len(set(v))==len(single[4])*len(single[512]):
        options.append((8119,list(c),True))
    else:
        for a in v:options.append((8119,list(c)+list(a),False))
seen=set()
for line in (root/'high4-128').read_text().splitlines():
    s,*c=map(int,line.split())
    if s&8119!=8119 or not set(c)<=free or sum(m[i] for i in c)!=s:continue
    if s!=8191 and random.random()>.45:continue
    options.append((s,c,False))
print(key,Counter((s,w) for s,c,w in options),left,flush=True)
model=cp_model.CpModel()
x=[model.new_bool_var('') for _ in options]
by=defaultdict(list)
for v,(s,c,w) in zip(x,options):
    for p in c:by[p].append(v)
for r in by.values():model.add_at_most_one(r)
count=sum(x)
demand=sum(v for v,(_,_,w) in zip(x,options) if w)
for a in single:
    model.add(demand+sum(v for i in single[a] for v in by[i])<=len(single[a]))
for b in left:
    selected=sum(v for v,(s,c,w) in zip(x,options) if s&b)
    model.add(selected<=left[b])
    model.add(count-selected<=41-left[b])
for g,pivot in [(4131,1),(3344,1024)]:
    def rem(mask):
        return sum(1-sum(by[i]) for i in free if m[i]&g==mask)
    for t in range(13):
        b=1<<t
        if b&(g^pivot):model.add(rem(pivot|b)<=rem(g^pivot^b))
model.add(count>=int(sys.argv[5]))
model.add(count==int(sys.argv[5]))
solver=cp_model.CpSolver()
solver.parameters.num_workers=3
solver.parameters.max_time_in_seconds=28
solver.parameters.random_seed=seed
res=solver.solve(model)
print(solver.status_name(res),solver.objective_value,solver.best_objective_bound,flush=True)
if res not in (cp_model.OPTIMAL,cp_model.FEASIBLE):sys.exit(0)
chosen=[r for r,v in zip(options,x) if solver.value(v)]
used=set(i for _,c,_ in chosen for i in c)
free-=used
singles={a:[i for i in free if m[i]==a and i not in (50,146)] for a in (4,512)}
for s,c,w in chosen:
    if w:
        c.extend(v.pop() for v in singles.values())
    assert sum(m[i] for i in c)==s
    fixed.append(c)
print(len(fixed),Counter(s for s,c,w in chosen))
with (folder/f'pack{key}-{seed}').open('w') as f:
    for c in fixed:print(*c,file=f)
