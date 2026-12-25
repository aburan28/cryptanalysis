#!/usr/bin/env python3
"""Frozen cold B256 versus batched BSGS and archived rho comparison."""
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import tempfile
import time
import resource

from run import (HERE,ROOT,TARGETS,RHO_HASHES,RHO_PATH,command,
                 timed_known,timed_rho)

SEEDS=[5144460546973054960,4000205780899124779,3558417963048252169]
ORDER_SEED=2973064547203708726
SOURCES=[HERE/'knownlog.rs',HERE/'bsgs.rs',HERE/'run.py',HERE/'bsgs_panel.py',
         HERE/'verify.py',HERE/'bsgs_verify.py',HERE/'BSGS_PROTOCOL.md',
         ROOT/'crates/prime-field-auxiliary-ic/src/pair_index.rs',
         ROOT/'crates/prime-field-auxiliary-ic/src/circuit.rs',
         ROOT/'crates/prime-field-auxiliary-ic/src/field.rs']

def timed_bsgs(binary,q):
    u=resource.getrusage(resource.RUSAGE_CHILDREN)
    before=u.ru_utime+u.ru_stime
    start=time.perf_counter_ns()
    try:
        p=subprocess.run([str(binary),str(q[0]),str(q[1])],cwd=ROOT,
                         capture_output=True,text=True,timeout=12)
        result={'stdout':p.stdout.strip(),'stderr':p.stderr.strip(),
                'returncode':p.returncode,'timeout':False}
    except subprocess.TimeoutExpired as exc:
        result={'stdout':str(exc.stdout),'stderr':str(exc.stderr),
                'returncode':None,'timeout':True}
    u=resource.getrusage(resource.RUSAGE_CHILDREN)
    result.update(wall_ns=time.perf_counter_ns()-start,
                  cpu_ns=round((u.ru_utime+u.ru_stime-before)*1e9))
    return result

def main():
    if command(['git','status','--porcelain'],cwd=ROOT).stdout.strip():
        raise SystemExit('commit confirmation protocol and source before timing')
    if (HERE/'BSGS_RAW.jsonl').exists() or (HERE/'BSGS_MANIFEST.json').exists():
        raise SystemExit('frozen BSGS outputs already exist')
    original=json.loads((HERE/'MANIFEST.json').read_text())
    code_key=str((HERE/'knownlog.rs').relative_to(ROOT))
    code_hash=hashlib.sha256((HERE/'knownlog.rs').read_bytes()).hexdigest()
    assert code_hash==original['source_sha256'][code_key]
    commit=command(['git','rev-parse','HEAD'],cwd=ROOT).stdout.strip()
    blocks=[(t,s) for t in range(5) for s in range(3)]
    random.Random(ORDER_SEED).shuffle(blocks)
    arms=['B256','bsgs','rho']
    schedule=[{'target':t,'seed_index':s,
               'arms':arms[i%3:]+arms[:i%3]}
              for i,(t,s) in enumerate(blocks)]
    manifest={'schema':'m31-knownlog-bsgs-manifest/v1','commit':commit,
              'first_panel_commit':original['commit'],
              'master_seed_hex':'e6d660d03a85f1ba71a955a0530d0718',
              'knownlog_source_sha256':code_hash,'targets':TARGETS,
              'seeds':SEEDS,'order_seed':ORDER_SEED,'schedule':schedule,
              'host':platform.platform(),
              'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in SOURCES},
              'rho_source_sha256':RHO_HASHES}
    (HERE/'BSGS_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with tempfile.TemporaryDirectory(prefix='m31-knownlog-bsgs-') as td:
        td=Path(td); lib=td/'libprime_field_auxiliary_ic.rlib'
        known=td/'knownlog'; bsgs=td/'bsgs'; rho=td/'compare_rho'
        command(['rustc','--edition','2021','--crate-type','lib','--crate-name','prime_field_auxiliary_ic','-O',
                 ROOT/'crates/prime-field-auxiliary-ic/src/lib.rs','-o',lib],cwd=ROOT)
        command(['rustc','--edition','2021','-O',HERE/'knownlog.rs','--extern',
                 f'prime_field_auxiliary_ic={lib}','-o',known],cwd=ROOT)
        command(['rustc','--edition','2021','-O',HERE/'bsgs.rs','--extern',
                 f'prime_field_auxiliary_ic={lib}','-o',bsgs],cwd=ROOT)
        for name,expected in RHO_HASHES.items():
            data=subprocess.check_output(['git','show',f'HEAD:{RHO_PATH}{name}'],cwd=ROOT)
            assert hashlib.sha256(data).hexdigest()==expected,name
            (td/name).write_bytes(data)
        command(['c++','-std=c++17','-O3','-DFIELD_BITS=31',td/'compare_rho.cpp','-o',rho])
        manifest['binary_sha256']={'knownlog':hashlib.sha256(known.read_bytes()).hexdigest(),
                                   'bsgs':hashlib.sha256(bsgs.read_bytes()).hexdigest(),
                                   'rho':hashlib.sha256(rho.read_bytes()).hexdigest()}
        (HERE/'BSGS_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
        with (HERE/'BSGS_RAW.jsonl').open('x') as stream:
            for block in schedule:
                t,s=block['target'],block['seed_index']
                q=TARGETS[t]; seed=SEEDS[s]
                for arm in block['arms']:
                    result=(timed_rho(rho,td,q,seed,t,s) if arm=='rho'
                            else timed_bsgs(bsgs,q) if arm=='bsgs'
                            else timed_known(known,q,seed,256))
                    row={'target':t,'seed_index':s,'seed':seed,'Q':q,'arm':arm,**result}
                    stream.write(json.dumps(row,sort_keys=True)+'\n')
                    stream.flush(); os.fsync(stream.fileno())
    rows=[json.loads(x) for x in (HERE/'BSGS_RAW.jsonl').read_text().splitlines()]
    pairs=[]
    for t,s in blocks:
        pair={x['arm']:x for x in rows if x['target']==t and x['seed_index']==s}
        if set(pair)!=set(arms) or any(x['returncode']!=0 for x in pair.values()):
            continue
        pairs.append({'target':t,'seed_index':s,
                      'wall_ratio':pair['bsgs']['wall_ns']/pair['B256']['wall_ns'],
                      'cpu_ratio':pair['bsgs']['cpu_ns']/pair['B256']['cpu_ns'],
                      'rho_wall_ratio':pair['rho']['wall_ns']/pair['B256']['wall_ns']})
    summary={'schema':'m31-knownlog-bsgs-summary/v1','arms':len(rows),
             'valid_pairs':len(pairs),'pairs':pairs,
             'median_wall_ratio':statistics.median(x['wall_ratio'] for x in pairs) if pairs else None,
             'median_cpu_ratio':statistics.median(x['cpu_ratio'] for x in pairs) if pairs else None,
             'wall_wins':sum(x['wall_ratio']>1 for x in pairs),
             'cpu_wins':sum(x['cpu_ratio']>1 for x in pairs)}
    (HERE/'BSGS_SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary))

if __name__=='__main__': main()
