#!/usr/bin/env python3
# A/B wall measurement with integer-count fingerprint parity check.
import json, subprocess, sys, hashlib, statistics as st
BIN, INVOCATIONS, REPEATS, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
ARGS=[BIN,"run","secp256k1","--bits","20","--factor-base","prime-abscissa:size=256",
      "--oracle","mitm","--repeats",str(REPEATS),"--rho-runs","0","--seed",SEED,"--json"]
# integer-count fingerprint: every int leaf except wall/time fields
SKIP=('wall','ns','seconds','elapsed','_s','rho_s','nanos','time')
def intleaves(o,p=''):
    if isinstance(o,dict):
        for k,v in o.items():
            if any(t in k for t in SKIP): continue
            yield from intleaves(v,p+'/'+k)
    elif isinstance(o,list):
        for i,v in enumerate(o): yield from intleaves(v,f'{p}[{i}]')
    elif isinstance(o,bool): yield p,('b',o)
    elif isinstance(o,int): yield p,('i',o)
    elif isinstance(o,str): yield p,('s',o)
setup=[]; wall=[]; fps=set(); verified=True
for _ in range(INVOCATIONS):
    out=subprocess.run(ARGS,capture_output=True,text=True)
    d=json.loads(out.stdout)
    verified = verified and bool(d.get("verified"))
    reps=d["result"]["reports"]
    fp=hashlib.sha256(repr(sorted(intleaves(reps))).encode()).hexdigest()[:16]
    fps.add(fp)
    for r in reps:
        setup.append(r["decomposition"]["setup"]["wall_ns"])
        wall.append(r["wall_seconds"])
def stat(x): return dict(n=len(x),min=min(x),median=st.median(x),mean=round(st.mean(x),1))
print(json.dumps(dict(bin=BIN,verified=verified,fingerprints=sorted(fps),
    setup_ns=stat(setup),wall_s=stat(wall)),indent=2))
