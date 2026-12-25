#!/usr/bin/env python3
"""Frozen cold public M31 known-log MITM versus archived rho panel."""
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import resource
import statistics
import subprocess
import sys
import tempfile
import time

sys.dont_write_bytecode=True
from verify import check_known

ROOT=Path(__file__).resolve().parents[3]
HERE=Path(__file__).resolve().parent
TARGETS=[(1767503692,244402461),(686106551,2137700595),
         (949616523,2050168716),(1568678311,615355077),
         (2146214436,1536824028)]
SEEDS=[8600855961047975968,1761285094805258281,5169935865818653456]
ORDER_SEED=2470822780541965160
RHO_PATH='experiments/prime-field-auxiliary-ic/snapshot/comparison/'
RHO_HASHES={
    'common.hpp':'7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e',
    'compare_rho.cpp':'430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2',
}
SOURCES=[HERE/'knownlog.rs',HERE/'run.py',HERE/'verify.py',HERE/'PROTOCOL.md',
         ROOT/'crates/prime-field-auxiliary-ic/src/pair_index.rs',
         ROOT/'crates/prime-field-auxiliary-ic/src/circuit.rs',
         ROOT/'crates/prime-field-auxiliary-ic/src/field.rs']

def command(args,**kw):
    return subprocess.run([str(x) for x in args],check=True,capture_output=True,text=True,**kw)

def usage():
    r=resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime+r.ru_stime

def timed_known(binary,q,seed,columns):
    before=usage(); start=time.perf_counter_ns()
    try:
        p=subprocess.run([str(binary),str(q[0]),str(q[1]),str(seed),str(columns),'64'],
                         cwd=ROOT,capture_output=True,text=True,timeout=12)
        result={'stdout':p.stdout.strip(),'stderr':p.stderr.strip(),
                'returncode':p.returncode,'timeout':False}
    except subprocess.TimeoutExpired as exc:
        result={'stdout':str(exc.stdout),'stderr':str(exc.stderr),
                'returncode':None,'timeout':True}
    result.update(wall_ns=time.perf_counter_ns()-start,
                  cpu_ns=round((usage()-before)*1e9))
    return result

def timed_rho(binary,tmp,q,seed,t,s):
    before=usage(); start=time.perf_counter_ns()
    with tempfile.TemporaryDirectory(prefix=f't{t}-s{s}-',dir=tmp) as wd:
        wd=Path(wd)
        (wd/'public.txt').write_text(
            f'2147483647 2147505293 2 14\n1 814455902 {q[0]} {q[1]}\n0\n')
        try:
            p=subprocess.run([str(binary),str(seed)],cwd=wd,
                             capture_output=True,text=True,timeout=12)
            result={'stdout':p.stdout.strip(),'stderr':p.stderr.strip(),
                    'returncode':p.returncode,'timeout':False}
        except subprocess.TimeoutExpired as exc:
            result={'stdout':str(exc.stdout),'stderr':str(exc.stderr),
                    'returncode':None,'timeout':True}
        result['metrics']=json.loads((wd/'metrics.json').read_text()) if (wd/'metrics.json').exists() else None
    result.update(wall_ns=time.perf_counter_ns()-start,
                  cpu_ns=round((usage()-before)*1e9))
    return result

def main():
    if command(['git','status','--porcelain'],cwd=ROOT).stdout.strip():
        raise SystemExit('commit frozen source and protocol before timing')
    if (HERE/'RAW.jsonl').exists() or (HERE/'MANIFEST.json').exists():
        raise SystemExit('frozen outputs already exist')
    commit=command(['git','rev-parse','HEAD'],cwd=ROOT).stdout.strip()
    blocks=[(t,s) for t in range(5) for s in range(3)]
    random.Random(ORDER_SEED).shuffle(blocks)
    arms=['B195','B256','rho']
    schedule=[{'target':t,'seed_index':s,'arms':arms[i%3:]+arms[:i%3]}
              for i,(t,s) in enumerate(blocks)]
    manifest={'schema':'m31-knownlog-panel-manifest/v1','commit':commit,
              'master_seed_hex':'2fa2110cc762880468e45fb36303afe5',
              'targets':TARGETS,'seeds':SEEDS,'order_seed':ORDER_SEED,
              'schedule':schedule,'host':platform.platform(),
              'python':platform.python_version(),
              'rustc':command(['rustc','--version']).stdout.strip(),
              'cxx':command(['c++','--version']).stdout.splitlines()[0],
              'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in SOURCES},
              'rho_source_sha256':RHO_HASHES}
    (HERE/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with tempfile.TemporaryDirectory(prefix='m31-knownlog-panel-') as td:
        td=Path(td)
        lib=td/'libprime_field_auxiliary_ic.rlib'
        known=td/'knownlog'; rho=td/'compare_rho'
        command(['rustc','--edition','2021','--crate-type','lib','--crate-name','prime_field_auxiliary_ic','-O',
                 ROOT/'crates/prime-field-auxiliary-ic/src/lib.rs','-o',lib],cwd=ROOT)
        command(['rustc','--edition','2021','-O',HERE/'knownlog.rs','--extern',
                 f'prime_field_auxiliary_ic={lib}','-o',known],cwd=ROOT)
        for name,expected in RHO_HASHES.items():
            data=command(['git','show',f'HEAD:{RHO_PATH}{name}'],cwd=ROOT).stdout.encode()
            assert hashlib.sha256(data).hexdigest()==expected,name
            (td/name).write_bytes(data)
        command(['c++','-std=c++17','-O3','-DFIELD_BITS=31',td/'compare_rho.cpp','-o',rho])
        manifest['binary_sha256']={'knownlog':hashlib.sha256(known.read_bytes()).hexdigest(),
                                   'rho':hashlib.sha256(rho.read_bytes()).hexdigest()}
        (HERE/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
        admission=[]
        for columns in (195,256):
            result=timed_known(known,TARGETS[0],20261128,columns)
            admission.append({'columns':columns,**result})
        (HERE/'ADMISSION.jsonl').write_text(''.join(json.dumps(x,sort_keys=True)+'\n' for x in admission))
        for row in admission:
            if row['returncode']!=0 or row['timeout']:
                raise SystemExit('known-log admission failed')
            check_known(json.loads(row['stdout']))
        with (HERE/'RAW.jsonl').open('x') as stream:
            for block in schedule:
                t,s=block['target'],block['seed_index']
                q=TARGETS[t]; seed=SEEDS[s]
                for arm in block['arms']:
                    result=(timed_rho(rho,td,q,seed,t,s) if arm=='rho'
                            else timed_known(known,q,seed,int(arm[1:])))
                    row={'target':t,'seed_index':s,'seed':seed,'Q':q,'arm':arm,**result}
                    stream.write(json.dumps(row,sort_keys=True)+'\n')
                    stream.flush(); os.fsync(stream.fileno())
    rows=[json.loads(x) for x in (HERE/'RAW.jsonl').read_text().splitlines()]
    pairs=[]
    for t,s in blocks:
        pair={x['arm']:x for x in rows if x['target']==t and x['seed_index']==s}
        if set(pair)!=set(arms) or any(x['returncode']!=0 for x in pair.values()):
            continue
        pairs.append({'target':t,'seed_index':s,
                      **{m:{'wall_ratio':pair['rho']['wall_ns']/pair[m]['wall_ns'],
                            'cpu_ratio':pair['rho']['cpu_ns']/pair[m]['cpu_ns']}
                         for m in ('B195','B256')}})
    summary={'schema':'m31-knownlog-panel-summary/v1','arms':len(rows),
             'valid_blocks':len(pairs),'candidates':{},'pairs':pairs}
    for m in ('B195','B256'):
        ratios=[x[m] for x in pairs]
        summary['candidates'][m]={
            'median_wall_ratio':statistics.median(x['wall_ratio'] for x in ratios) if ratios else None,
            'median_cpu_ratio':statistics.median(x['cpu_ratio'] for x in ratios) if ratios else None,
            'wall_wins':sum(x['wall_ratio']>1 for x in ratios),
            'cpu_wins':sum(x['cpu_ratio']>1 for x in ratios)}
    (HERE/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary))

if __name__=='__main__': main()
