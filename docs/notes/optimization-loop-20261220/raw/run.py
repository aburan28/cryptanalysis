import subprocess,sys,time,re,hashlib,statistics,json
# usage: run.py label build_dir reps
label,bd,reps=sys.argv[1],sys.argv[2],int(sys.argv[3]); MB=sys.argv[4]
S="/tmp/claude-0/s/566102080974/scratchpad"
def strip(out):
    # drop timing columns: keep rows with seconds/Mops removed
    lines=[]
    for l in out.splitlines():
        if l.startswith('|') and not l.startswith('|--') and not l.startswith('| grp'):
            c=[x.strip() for x in l.strip('|').split('|')]
            if 'gen' in cur or True: pass
        lines.append(l)
    return lines
jobs={
 'ops':[bd+'/ca_bench','ops'],
 'generic':[bd+'/ca_bench','generic','--bits','24,28,32','--reps','3','--threads','1'],
 'generic40':[bd+'/ca_bench','generic','--bits','40,44','--reps','3','--threads','1'],
 'precomp':[bd+'/ca_bench','precomp','--bits','24,28,32','--reps','3','--threads','1'],
 'precomp40':[bd+'/ca_bench','precomp','--bits','36,40','--reps','3','--threads','1'],
 'mb_dense':[MB,'dense'],
 'mb_inv':[MB,'inv'],
}
res={}
for name,cmd in jobs.items():
    ts=[];hs=set()
    for r in range(reps):
        t0=time.perf_counter();o=subprocess.run(cmd,capture_output=True,text=True).stdout;t=time.perf_counter()-t0
        ts.append(t)
        # deterministic part: remove float timing fields by keeping only columns that are not seconds / Mops/ns
        det=[]
        for l in o.splitlines():
            if name.startswith('mb_dense'):
                if l.startswith('HASH'): det.append(l)
            elif name.startswith('mb_inv'):
                if l.startswith('HASH'): det.append(l)
            elif name=='ops': pass
            else:
                c=[x.strip() for x in l.strip('|').split('|')]
                if l.startswith('| ec') or l.startswith('| zp'):
                    if name.startswith('generic'): det.append('|'.join(c[:4]+c[6:]))  # grp,bits,alg,S ; drop seconds,mops
                    else: det.append('|'.join(c[:6]+c[7:]))
        hs.add(hashlib.sha256('\n'.join(det).encode()).hexdigest()[:16])
    res[name]=dict(times=ts,med=statistics.median(ts),min=min(ts),max=max(ts),hashes=sorted(hs))
    print(label,name,'med %.4f min %.4f max %.4f'%(res[name]['med'],res[name]['min'],res[name]['max']),res[name]['hashes'],flush=True)
json.dump(res,open(f'{S}/{label}.json','w'),indent=1)
