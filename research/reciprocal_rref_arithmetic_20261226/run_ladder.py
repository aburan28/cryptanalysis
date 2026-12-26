#!/usr/bin/env python3
"""Frozen batched-residual orchestration; arithmetic stays in Rust."""
import argparse,hashlib,json,os,platform,resource,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];STUDY=ROOT/'research/reciprocal_rref_arithmetic_20261226';BITS=[12,14,16,18,20,22,24,26];SEEDS=[11,23,37];ARMS=['d0bc','p8bc','d0br','p8br']
def sha256(path):
 d=hashlib.sha256()
 with path.open('rb') as h:
  for chunk in iter(lambda:h.read(1<<20),b''):d.update(chunk)
 return d.hexdigest()
def invoke(command,timeout,log_path):
 started=time.monotonic();cpu_started=os.times()
 def limits():resource.setrlimit(resource.RLIMIT_CPU,(timeout,timeout+1));resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:
  r=subprocess.run(command,cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=timeout,check=False,preexec_fn=limits);out={'command':command,'exit_code':r.returncode,'stdout':r.stdout,'stderr':r.stderr,'timed_out':False}
 except subprocess.TimeoutExpired as e:out={'command':command,'exit_code':None,'stdout':(e.stdout or b'').decode() if isinstance(e.stdout,bytes) else (e.stdout or ''),'stderr':(e.stderr or b'').decode() if isinstance(e.stderr,bytes) else (e.stderr or ''),'timed_out':True}
 cpu=os.times();out['wall_s']=time.monotonic()-started;out['cpu_s']=cpu.children_user+cpu.children_system-cpu_started.children_user-cpu_started.children_system;out['peak_rss_kib']=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss;log_path.write_text(json.dumps(out,indent=2,sort_keys=True));return out
def hardware():
 cpuinfo=Path('/proc/cpuinfo').read_text() if Path('/proc/cpuinfo').exists() else '';model=next((x.split(':',1)[1].strip() for x in cpuinfo.splitlines() if x.startswith('model name')),'unknown');mem=Path('/proc/meminfo');memory=None
 if mem.exists():
  for line in mem.read_text().splitlines():
   if line.startswith('MemTotal:'):memory=int(line.split()[1]);break
 cgroup=Path('/sys/fs/cgroup/memory.max');return {'python':sys.version,'platform':platform.platform(),'machine':platform.machine(),'processor':platform.processor(),'cpu_model':model,'cpu_count':os.cpu_count(),'allowed_cpus':sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None,'memory_kib':memory,'memory_technology':'unknown','cgroup_memory_max':cgroup.read_text().strip() if cgroup.exists() else 'unknown','isolation_tier':'algorithmic diagnostic; no isolated timing claim'}
def main():
 p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,default=ROOT/'suite/target/release/examples/dense_2lp_relations');p.add_argument('--out',type=Path,required=True);p.add_argument('--bits',type=int,nargs='+',default=BITS);p.add_argument('--arms',nargs='+',default=ARMS);p.add_argument('--seed',type=int,action='append');p.add_argument('--repeat',action='store_true');p.add_argument('--resume',action='store_true');p.add_argument('--timeout',type=int,default=120);a=p.parse_args()
 completed=set();previous=None
 if a.resume:
  previous=json.loads((a.out/'manifest.json').read_text())
  if previous['binary_sha256']!=sha256(a.binary) or previous['protocol_sha256']!=sha256(STUDY/'PROTOCOL.md') or previous['seeds_sha256']!=sha256(STUDY/'SEEDS.json') or previous['repeatability']!=bool(a.repeat):raise SystemExit('resume requires the same binary, protocol, seeds, and repeat policy')
  with (a.out/'rows.jsonl').open() as h:
   for line in h:
    row=json.loads(line);runs=row['runs'];key=(row['cell']['bits'],row['cell']['seed'],row['cell']['arm'])
    if len(runs)!=2 or any(r['report'] is None or r['exit_code']!=0 or r['timed_out'] for r in runs):raise SystemExit(f'incomplete cell requires a fresh output path: {key}')
    completed.add(key)
 elif a.out.exists() and any(a.out.iterdir()):raise SystemExit('output directory must be empty; every rerun gets a new path')
 if a.resume:
  for bits in a.bits:
   for seed in a.seed or SEEDS:
    for arm in a.arms:
     if (bits,seed,arm) in completed:continue
     tag=f'b{bits}-s{seed}-{arm}';collisions=[a.out/f'{tag}{suffix}' for suffix in ('.log','.replay.json','.repeat.log','.repeat.replay.json') if (a.out/f'{tag}{suffix}').exists()]
     if collisions:raise SystemExit(f'pending-cell artifacts must be preserved before resume: {collisions}')
 subprocess.run(['scripts/checkpoint.sh','gate'],cwd=ROOT,check=True);a.out.mkdir(parents=True,exist_ok=True);rows_path=a.out/'rows.jsonl'
 if previous:
  manifest=previous;manifest['resume_count']=previous.get('resume_count',0)+1;manifest['last_resume_git_head']=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip();manifest['resumed_from_incomplete']=True
 else:
  manifest={'schema':'reciprocal-rref-arithmetic-run/v1','study':'RECIPROCAL-RREF-ARITHMETIC-20261226','git_head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'binary':str(a.binary),'binary_sha256':sha256(a.binary),'protocol_sha256':sha256(STUDY/'PROTOCOL.md'),'seeds_sha256':sha256(STUDY/'SEEDS.json'),'repeatability':bool(a.repeat),**hardware(),'started_unix':time.time()}
 (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True))
 for bits in a.bits:
  for seed in a.seed or SEEDS:
   for arm in a.arms:
    if (bits,seed,arm) in completed:continue
    tag=f'b{bits}-s{seed}-{arm}';replay=a.out/f'{tag}.replay.json';command=[str(a.binary),'cell',str(bits),str(seed),arm,str(replay)];outcome=invoke(command,a.timeout,a.out/f'{tag}.log')
    if sha256(a.binary)!=manifest['binary_sha256']:raise SystemExit('binary changed during run; preserve as mixed and do not fit')
    reports=[outcome]
    if a.repeat:
     rr=a.out/f'{tag}.repeat.replay.json';reports.append(invoke([str(a.binary),'cell',str(bits),str(seed),arm,str(rr)],a.timeout,a.out/f'{tag}.repeat.log'))
    row={'cell':{'bits':bits,'seed':seed,'arm':arm},'runs':[]}
    for index,current in enumerate(reports):
     entry={'repeat_index':index,'exit_code':current['exit_code'],'timed_out':current['timed_out'],'wall_s':current['wall_s'],'cpu_s':current['cpu_s'],'peak_rss_kib':current['peak_rss_kib'],'stderr':current['stderr']}
     try:entry['report']=json.loads(current['stdout'])
     except (json.JSONDecodeError,TypeError):entry['report']=None;entry['stdout']=current['stdout']
     row['runs'].append(entry)
    if len(reports)==2 and all(x['report'] is not None for x in row['runs']):
     row['mathematical_json_equal']=reports[0]['stdout']==reports[1]['stdout'];row['replay_json_equal']=replay.read_bytes()==(a.out/f'{tag}.repeat.replay.json').read_bytes()
    with rows_path.open('a') as h:h.write(json.dumps(row,sort_keys=True)+'\n')
    report=row['runs'][0]['report']
    if report is None:print(f"{tag}: no report exit={row['runs'][0]['exit_code']} timeout={row['runs'][0]['timed_out']}",flush=True)
    else:print(f"{tag}: rank={report['rank']}/{report['b']+1} complete={report['complete']} work={report['complete_work']} producer_inv={report['producer_work']['fp_inv']} batches={report['candidate_batches']}",flush=True)
 manifest['finished_unix']=time.time();(a.out/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True))
if __name__=='__main__':main()
