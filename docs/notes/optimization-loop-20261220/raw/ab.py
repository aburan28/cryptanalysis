import subprocess,sys,time,statistics
# ab.py N -- base_cmd... ++ new_cmd...
a=sys.argv[1:]; N=int(a[0]); i=a.index('++'); b=a[1:i]; n=a[i+1:]
tb=[];tn=[]
for k in range(N):
    for lst,c in ((tb,b),(tn,n)) if k%2==0 else ((tn,n),(tb,b)):
        t0=time.perf_counter();subprocess.run(c,capture_output=True);lst.append(time.perf_counter()-t0)
f=lambda x:'med %.4f min %.4f max %.4f'%(statistics.median(x),min(x),max(x))
print('base',f(tb));print('new ',f(tn));print('ratio new/base median %.3f'%(statistics.median(tn)/statistics.median(tb)))
print('base',[round(x,4) for x in tb]);print('new',[round(x,4) for x in tn])
