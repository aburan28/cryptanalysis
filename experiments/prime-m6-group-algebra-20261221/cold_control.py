#!/usr/bin/env python3
"""Frozen coordinate-only cold index vs negation-aware Pollard rho control."""
import gc,hashlib,json,math,resource,sys
from collections import Counter
from pathlib import Path
from run import CURVES,Field,add,neg,cold_index
ROOT=Path(__file__).resolve().parent
SEED=json.loads((ROOT/'COLD_SEEDS.json').read_text());MASTER=bytes.fromhex(SEED['master_hex'])
DIAG=json.load(open(sys.argv[1]))

def word(ci,domain,k):
    z=MASTER+b'\0'+SEED['study'].encode()+b'\0'+str(ci).encode()+b'\0'+domain.encode()+b'\0'+k.to_bytes(8,'big')
    return int.from_bytes(hashlib.sha256(z).digest()[:8],'big')

def scalar(f,a,k,P):
    out=None;cur=P
    while k:
        if k&1:out=add(f,a,out,cur)
        k>>=1
        if k:cur=add(f,a,cur,cur)
    return out

def canonical(f,P,u,v,r):
    if P is not None and P[1]&1:
        f.c['rho_negate']+=1
        return neg(f,P),(-u)%r,(-v)%r
    return P,u,v

def choose_holdouts(f,a,b,p,ci,used):
    lo=(2*p+2)//3; width=p-lo;out=[];attempts=[];k=0
    while len(out)<2:
        x=lo+word(ci,'holdout',k)%width;k+=1
        f.c['x_candidate']+=1
        rhs=f.a(f.a(f.m(f.s(x),x),f.m(a,x)),b)
        y=f.root(rhs)
        why='accepted'
        if x in used:why='duplicate_x'
        elif y is None:why='nonsquare'
        else:used.add(x);out.append((x,y))
        attempts.append([x,why])
    return out,attempts

def partition(P):
    if P is None:return 0
    payload=P[0].to_bytes(8,'big')+P[1].to_bytes(8,'big')
    return int.from_bytes(hashlib.sha256(payload).digest()[:2],'big')%32

def rho(f,a,G,Q,r,ci,ti):
    jumps=[];precomp_total=Counter()
    def step(state):
        P,u,v=state
        i=partition(P);f.c['rho_hash_step']+=1
        R,du,dv=jumps[i]
        P=add(f,a,P,R)
        f.c['r_add']+=2
        return canonical(f,P,(u+du)%r,(v+dv)%r,r)
    cap=40*math.isqrt(r)+40
    restarts=[];seen={}
    def observe(state):
        P,u,v=state
        f.c['rho_collision_lookup']+=1
        prior=seen.get(P)
        if prior is None:
            seen[P]=(u,v);f.c['rho_table_insert']+=1
            return None,False
        den=(prior[1]-v)%r
        if den:
            f.c['r_inv']+=1
            return ((u-prior[0])*pow(den,-1,r))%r,True
        return None,True
    def table_stats():
        return {'entries':len(seen),'estimated_python_bytes':sys.getsizeof(seen)+sum(sys.getsizeof(P)+sys.getsizeof(z) for P,z in seen.items())}
    for restart in range(64):
        jumps=[]
        for j in range(32):
            z=(ti*64+restart)*32+j
            ju=word(ci,'rho/jump/a',z)%r
            jv=word(ci,'rho/jump/b',z)%r
            if ju==0 and jv==0:ju=1
            R=add(f,a,scalar(f,a,ju,G),scalar(f,a,jv,Q))
            jumps.append((R,ju,jv))
        jump_cost=dict(f.c);precomp_total.update(jump_cost);f.c.clear()
        u=word(ci,'rho/start/u',ti*64+restart)%r
        v=word(ci,'rho/start/v',ti*64+restart)%r
        start=canonical(f,add(f,a,scalar(f,a,u,G),scalar(f,a,v,Q)),u,v,r)
        start_cost=dict(f.c);f.c.clear()
        found,_=observe(start)
        power=lam=1;tortoise=start;hare=start;steps=0
        status='limit'
        while steps<cap and found is None:
            hare=step(hare);steps+=1
            found,duplicate=observe(hare)
            if found is not None:
                status='solved';break
            if duplicate or tortoise[0]==hare[0]:
                status='fruitless';break
            if power==lam:
                tortoise=hare;power*=2;lam=0
            lam+=1
        walk_cost=dict(f.c);f.c.clear()
        if found is not None:
            check=scalar(f,a,found,G)
            assert check==Q
            verify_cost=dict(f.c);f.c.clear()
            restarts.append({'restart':restart,'steps':steps,'status':status,'jump_cost':jump_cost,'start_cost':start_cost,'walk_cost':walk_cost,'verify_cost':verify_cost})
            return found,dict(precomp_total),restarts,table_stats()
        restarts.append({'restart':restart,'steps':steps,'status':status,'jump_cost':jump_cost,'start_cost':start_cost,'walk_cost':walk_cost,'verify_cost':{}})
    return None,dict(precomp_total),restarts,table_stats()

def main():
    out={'study':SEED['study'],'seed_sha256':hashlib.sha256((ROOT/'COLD_SEEDS.json').read_bytes()).hexdigest(),'original_raw_sha256':hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest(),'curves':[]}
    for ci,spec in enumerate(CURVES):
        p,a,b,r,n=spec;old=DIAG['curves'][ci]
        assert (p,a,b,r,n)==tuple(old[k] for k in ('p','a','b','r','N'))
        G=tuple(old['generator']);used={P[0] for P in old['base']+old['targets']}
        fsel=Field(p);holdouts,attempts=choose_holdouts(fsel,a,b,p,ci,used)
        row={'p':p,'a':a,'b':b,'r':r,'N':n,'G':G,'holdout_attempts':attempts,'holdouts':holdouts,'selection_cost':dict(fsel.c),'targets':[]}
        for ti,Q in enumerate(holdouts):
            fi=Field(p)
            table,digest=cold_index(fi,a,G,r)
            idx_cost=dict(fi.c);fi.c.clear()
            d=table[Q];del table;gc.collect()
            assert scalar(fi,a,d,G)==Q
            idx_verify=dict(fi.c);fi.c.clear()
            fr=Field(p)
            dr,precomp,restarts,rho_table=rho(fr,a,G,Q,r,ci,ti)
            if dr is None or dr!=d:raise AssertionError(f'rho failed r={r} target={ti}: {restarts}')
            row['targets'].append({'Q':Q,'index_log':d,'rho_log':dr,'index_digest':digest,'index_cost':idx_cost,'index_verify_cost':idx_verify,'rho_precomp_cost':precomp,'rho_restarts':restarts,'rho_table':rho_table,'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
            print(f'r={r} target={ti} rho_steps={sum(x["steps"] for x in restarts)} index_adds={idx_cost["ec_add"]}',file=sys.stderr)
        out['curves'].append(row)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
