"""Independent full Python replay of the multiplication-pullback word census."""
import csv
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
panel = json.loads((ROOT/'PANEL.json').read_text())
raw = list(csv.DictReader((ROOT/'raw.csv').open()))

def neg(q,p):
    return None if q is None else (q[0],-q[1]%p)

def add(q,t,p,a):
    if q is None: return t
    if t is None: return q
    x,y=q; u,v=t
    if x==u and (y+v)%p==0: return None
    slope=((3*x*x+a)*pow(2*y,-1,p) if x==u else (v-y)*pow(u-x,-1,p))%p
    z=(slope*slope-x-u)%p
    return (z,(slope*(x-z)-y)%p)

def scalar(m,q,p,a):
    out=None
    for _ in range(m): out=add(out,q,p,a)
    return out

def point_at_x(x,p,a,b):
    rhs=(x*x*x+a*x+b)%p
    if rhs and pow(rhs,(p-1)//2,p)!=1: return None
    y=pow(rhs,(p+1)//4,p)
    if y%2: y=p-y
    assert y*y%p==rhs
    return (x,y)

def row(q,p):
    x,y=q
    return [1,x,y,x*x%p,x*y%p,x*x*x%p,x*x*y%p]

def kernel(rows,p):
    a=[r[:] for r in rows]
    piv=[]
    rank=0
    for j in range(7):
        k=next((i for i in range(rank,len(a)) if a[i][j]),None)
        if k is None: continue
        a[rank],a[k]=a[k],a[rank]
        scale=pow(a[rank][j],-1,p)
        a[rank]=[x*scale%p for x in a[rank]]
        for i in range(len(a)):
            if i!=rank:
                factor=a[i][j]
                a[i]=[(x-factor*y)%p for x,y in zip(a[i],a[rank])]
        piv.append(j); rank+=1
    assert rank==6
    free=next(j for j in range(7) if j not in piv)
    vec=[0]*7; vec[free]=1
    for i,j in enumerate(piv): vec[j]=-a[i][free]%p
    return vec

out=[]
for idx,c in enumerate(panel['curves']):
    p,a,b,r,n=(c[k] for k in ('p','a','b','r','n_base'))
    first=next(q for x in range(p) if (q:=point_at_x(x,p,a,b)) is not None)
    base=[]
    for x in range(p//3):
        q=point_at_x(x,p,a,b)
        if q is not None and q!=first: base.append(q)
        if len(base)==n: break
    assert len(base)==n
    arms={}
    for m in (2,3):
        mf=[scalar(m,q,p,a) for q in base]
        arms[m]={'mf':mf,'exceptional':{None,*(neg(q,p) for q in base),*mf},
                 'captured':set(),'tested':0,'skipped':0,'max_matches':0}
    sources=set()
    for six in itertools.combinations(base,6):
        target=None
        for q in six: target=add(target,q,p,a)
        sources.add(target)
        for m,arm in arms.items():
            if target in arm['exceptional']:
                arm['skipped']+=1
                continue
            arm['tested']+=1
            nr=neg(target,p)
            coeff=kernel([row(q,p) for q in six+(nr,)],p)
            ratios=Counter(); common_zero=0
            for q,mq in zip(base+[nr],arm['mf']+[scalar(m,nr,p,a)]):
                shifted=add(mq,nr,p,a)
                assert shifted is not None
                received=shifted[0]
                value=sum(v*z for v,z in zip(row(q,p),coeff))%p
                if not value and not received: common_zero+=1
                elif value and received: ratios[received*pow(value,-1,p)%p]+=1
            matches=common_zero+max(ratios.values(),default=0)
            arm['max_matches']=max(arm['max_matches'],matches)
            h=int(raw[2*idx+(m-2)]['h'])
            if matches>=h: arm['captured'].add(target)
    assert len(sources)==c['distinct_six_support']
    for m,arm in arms.items():
        datum=raw[2*idx+(m-2)]
        generic=len(sources-arm['exceptional'])
        observed={'p':p,'r':r,'m':m,'support':len(sources),'generic_support':generic,
                  'generic_witnesses':arm['tested'],'skipped_witnesses':arm['skipped'],
                  'max_witness_matches':arm['max_matches'],'captured_sources':len(arm['captured'])}
        for key in ('support','generic_support','generic_witnesses','skipped_witnesses','max_witness_matches','captured_sources'):
            assert observed[key]==int(datum[key]),(idx,m,key,observed[key],datum[key])
        out.append(observed)
    print(f'audited p={p}',flush=True)
result={'schema':'prime-m6-lattes-word-audit/v1','raw_sha256':hashlib.sha256((ROOT/'raw.csv').read_bytes()).hexdigest(),
        'rows':out,'status':'PASS'}
(ROOT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS all eight arms',flush=True)
