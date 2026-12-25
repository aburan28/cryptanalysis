import json, random, subprocess, time, sys
from fpylll import IntegerMatrix, LLL
RSA_N=10941738641570527421809707322040357612003732945449205990913842131476349984288934784717997257891267332497625752899781833797076537244027146743531593354333897
RSA_P=102639592829741105772054196573991675900716567808038066803341933521790711307779
def mr(n):
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in [2,3,5,7,11,13,17,19,23,29,31,37]:
        x=pow(a,d,n)
        if x in(1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def prime(bits,rng):
    while True:
        c=rng.getrandbits(bits)|(1<<(bits-1))|1
        if mr(c):return c
def lattice(N,phigh,u,m):
    t=m; D=m+t+1; a=phigh<<u
    def lp(e):
        poly=[1]
        for _ in range(e):
            nx=[0]*(len(poly)+1)
            for k,c in enumerate(poly):
                nx[k]+=c*a; nx[k+1]+=c
            poly=nx
        return poly
    rows=[]
    def scaled(poly,shift):
        row=[0]*D
        for k,c in enumerate(poly): row[k+shift]=c<<(u*(k+shift))
        return row
    for i in range(m+1): rows.append(scaled([c*N**(m-i) for c in lp(i)],0))
    fm=lp(m)
    for j in range(1,m+1): rows.append(scaled(fm,j))
    return rows
def syn(bits,seed):
    rng=random.Random(seed); p=prime(bits//2,rng); q=prime(bits//2,rng); p,q=min(p,q),max(p,q); return p*q,p
cases=[]
for m in (3,4,5): cases.append((f"RSA-155 m={m} u=112",RSA_N,RSA_P,112,m))
for bits,u,ms in ((1024,200,(4,)),(2048,440,(4,5)),(512,100,(10,))):
    N,p=syn(bits,7)
    for m in ms: cases.append((f"synthetic {bits}-bit m={m} u={u}",N,p,u,m))
out=[]
for name,N,p,u,m in cases:
    rows=lattice(N,p>>u,u,m)
    f=f"/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/h3_lat.txt"
    open(f,'w').write('\n'.join(' '.join(map(str,r)) for r in rows))
    res={"case":name,"dim":len(rows),"max_bits":max(abs(x).bit_length() for r in rows for x in r),"fplll":[],"compress":[]}
    for rep in range(5):
        order=["F1","F2","C"] if rep%2==0 else ["C","F2","F1"]
        for o in order:
            if o.startswith("F"):
                A=IntegerMatrix.from_matrix(rows); t=time.perf_counter(); c=time.process_time()
                LLL.reduction(A)
                res["fplll"].append((o,time.perf_counter()-t,time.process_time()-c))
            else:
                t=time.perf_counter()
                r=subprocess.run(["/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/compress_runner",f],capture_output=True,text=True,timeout=900)
                j=json.loads(r.stdout); res["compress"].append((j["wall_s"],j["ok"],j["reduced"]))
    out.append(res); print(json.dumps(res),flush=True)
json.dump(out,open("/home/user/cryptanalysis/research/rsa_classical_leads_20261129/coprsa/h3_fplll.json","w"),indent=1)
