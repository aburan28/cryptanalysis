#!/usr/bin/env python3
"""Deterministically select the first nonspecial ordinary prime-order toy curve per frozen rung."""
import hashlib
import hmac
import json
import subprocess
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
ROOT=Path(__file__).parent
seed=json.loads((ROOT/'SEEDS.json').read_text())
master=bytes.fromhex(seed['master_hex'])

def child(j,phase,i):
    msg=f'prime-m6-plucker-incidence-20261221/v1|rung={j}|phase={phase}|case={i}'.encode()
    return hmac.digest(master,msg,'sha256')

def draw(n,key,counter):
    limit=(1<<256)-((1<<256)%n)
    while True:
        z=int.from_bytes(hmac.digest(key,counter.to_bytes(8,'big'),'sha256'),'big')
        counter+=1
        if z<limit:return z%n,counter

def count_curve(p,a,b):
    total=p+1
    for x in range(p):
        rhs=(x*x*x+a*x+b)%p
        if rhs:
            ls=pow(rhs,(p-1)//2,p)
            total+=1 if ls==1 else -1
    return total

def fdb(n):
    url='https://factordb.com/api?query='+urllib.parse.quote(str(n))
    d=json.loads(subprocess.run(["curl","-fsS",url],check=True,capture_output=True,text=True).stdout)
    if 'id' not in d or 'status' not in d:raise RuntimeError(f'invalid FactorDB response for {n}: {d}')
    return {'fid':d['id'],'status':d['status'],'factors':d.get('factors',[]),'fetched_utc':datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}

panel=[];trace=[]
for j,rung in enumerate(seed['rungs']):
    p=rung['p'];n=rung['n'];assert p%4==3
    for i in range(1000):
        key=child(j,'curve',i);ctr=0;a,ctr=draw(p,key,ctr);b,ctr=draw(p,key,ctr)
        if a==0 or b==0 or (4*a*a*a+27*b*b)%p==0:
            trace.append({'rung':j,'case':i,'p':p,'a':a,'b':b,'reason':'special-or-singular'});continue
        order=count_curve(p,a,b);record=fdb(order)
        entry={'rung':j,'case':i,'p':p,'a':a,'b':b,'r':order,'n':n,**record}
        trace.append(entry)
        print(f'rung={j} case={i} p={p} a={a} b={b} r={order} fid={record["fid"]} status={record["status"]}',flush=True)
        if record['status']=='P' and order!=p and order>63:
            panel.append(entry);break
    else:raise RuntimeError(f'no eligible curve on rung {j}')
(ROOT/'PANEL.json').write_text(json.dumps({'schema':'prime-m6-plucker-panel/v1','seed_manifest_sha256':hashlib.sha256((ROOT/'SEEDS.json').read_bytes()).hexdigest(),'curves':panel,'selection_trace':trace},indent=2,sort_keys=True)+'\n')
