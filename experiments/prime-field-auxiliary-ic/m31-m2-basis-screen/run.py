#!/usr/bin/env python3
"""Cold same-target B384 interval, torus and random M31 m2 comparison."""
import hashlib
import json
import os
import platform
import random
import resource
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PUBLIC = ROOT / 'experiments/prime-field-auxiliary-ic/m31-integrated-local-screen/fresh-public.json'
P = 2_147_483_647
G = (1, 814_455_902)


def seed(target, rep):
    return int.from_bytes(hashlib.sha256(f'm31-m2-basis/v1:{target}:{rep}'.encode()).digest()[:8], 'big')


def add(a, b):
    if a is None: return b
    if b is None: return a
    if a[0] == b[0] and (a[1] + b[1]) % P == 0: return None
    if a == b: m = ((3*a[0]*a[0]+2) * pow(2*a[1], -1, P)) % P
    else: m = ((b[1]-a[1]) * pow((b[0]-a[0]) % P, -1, P)) % P
    x = (m*m-a[0]-b[0]) % P
    return (x,(m*(a[0]-x)-a[1]) % P)


def mul(k):
    acc, point = None, G
    while k:
        if k & 1: acc = add(acc, point)
        point = add(point, point)
        k >>= 1
    return acc


def cpu():
    r=resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime+r.ru_stime


def main():
    assert not (HERE/'RAW.jsonl').exists()
    assert not subprocess.check_output(['git','status','--porcelain'],cwd=ROOT).strip()
    public_bytes=PUBLIC.read_bytes()
    public=json.loads(public_bytes)
    assert (public['p'],public['n'],public['a'],public['b'],tuple(public['G'])) == (P,2_147_505_293,2,14,G)
    targets=[tuple(item['Q']) for item in public['targets']]
    assert len(targets)==5
    sources=[HERE/'PROTOCOL.md',HERE/'run.py',ROOT/'crates/prime-field-auxiliary-ic/src/bin/m31-fast.rs']
    sources += [ROOT/f'crates/prime-field-auxiliary-ic/src/{x}' for x in ('field.rs','pair_index.rs','solve.rs','circuit.rs','graph.rs')]
    manifest={'schema':'m31-m2-basis-manifest/v1',
              'commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
              'host':platform.platform(),
              'public_sha256':hashlib.sha256(public_bytes).hexdigest(),
              'source_sha256':{str(s.relative_to(ROOT)):hashlib.sha256(s.read_bytes()).hexdigest() for s in sources},
              'rustc':subprocess.check_output(['rustc','--version'],text=True).strip()}
    with tempfile.TemporaryDirectory(prefix='m31-m2-basis-') as temp:
        temp=Path(temp)
        env=os.environ.copy()
        env['CARGO_TARGET_DIR']=str(temp/'target')
        subprocess.run(['cargo','build','--release','--offline','--manifest-path',
                        str(ROOT/'crates/prime-field-auxiliary-ic/Cargo.toml'),
                        '--bin','m31-fast'],cwd=ROOT,env=env,check=True)
        binary=temp/'target/release/m31-fast'
        manifest['binary_sha256']=hashlib.sha256(binary.read_bytes()).hexdigest()
        (HERE/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
        blocks=[(t,r) for t in range(5) for r in range(3)]
        random.Random(311284).shuffle(blocks)
        modes=['interval','torus','random']
        with (HERE/'RAW.jsonl').open('x') as stream:
            for t,r in blocks:
                qx,qy=targets[t]
                offset=(t+r)%3
                for base in modes[offset:]+modes[:offset]:
                    cmd=[str(binary),'--qx',str(qx),'--qy',str(qy),'--seed',str(seed(t,r)),
                         '--columns','384','--summands','2','--method','indexed',
                         '--base',base,'--base-seed','42','--lanes','64','--chunk','64',
                         '--max-queries','4000000','--max-ms','5000']
                    before=cpu();start=time.perf_counter_ns()
                    try:
                        proc=subprocess.run(cmd,cwd=ROOT,capture_output=True,text=True,timeout=12)
                        row={'returncode':proc.returncode,'timeout':False,
                             'stdout_sha256':hashlib.sha256(proc.stdout.encode()).hexdigest(),
                             'stderr':proc.stderr.strip()}
                        result=json.loads(proc.stdout) if proc.stdout else None
                    except subprocess.TimeoutExpired as exc:
                        row={'returncode':None,'timeout':True,'stdout_sha256':None,
                             'stderr':str(exc.stderr)}
                        result=None
                    if result:
                        row['result']=result
                        if result['status']=='solved':
                            row['independent_answer_valid']=mul(result['scalar'])==(qx,qy)
                            if not row['independent_answer_valid']:raise ValueError('bad answer')
                    row.update(target=t,replicate=r,base=base,seed=seed(t,r),q=[qx,qy],
                               wall_ns=time.perf_counter_ns()-start,
                               cpu_ns=round((cpu()-before)*1e9))
                    stream.write(json.dumps(row)+'\n');stream.flush();os.fsync(stream.fileno())
    print('panel complete')


if __name__=='__main__':main()
