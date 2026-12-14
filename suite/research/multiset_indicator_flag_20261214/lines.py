from incidence import *
from itertools import combinations
masks,sizes=incidence(Path(sys.argv[1]))
for a,b in combinations(sorted(masks),2):
    if not any(y-x==1 for x,y in zip(a,b) if x!=y):
        continue
    line=[tuple((x+i*(y-x))%13 for x,y in zip(a,b)) for i in range(13)]
    if line==sorted(line) and all(p in masks for p in line):
        print(hex(masks[a]),[hex(masks[p]) for p in line])
