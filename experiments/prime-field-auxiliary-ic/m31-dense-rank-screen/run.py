#!/usr/bin/env python3
import hashlib
import json
import os
import random
import resource
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WIDTHS = [195, 384, 512, 768, 1024]
P = 2_147_483_647
G = (1, 814_455_902)
Q = (1_767_503_692, 244_402_461)


def seed(rep):
    return int.from_bytes(hashlib.sha256(f'm31-dense-rank/v1:{rep}'.encode()).digest()[:8], 'big')


def add(a, b):
    if a is None: return b
    if b is None: return a
    if a[0] == b[0] and (a[1] + b[1]) % P == 0: return None
    if a == b:
        m = ((3*a[0]*a[0]+2) * pow(2*a[1], -1, P)) % P
    else:
        m = ((b[1]-a[1]) * pow((b[0]-a[0]) % P, -1, P)) % P
    x = (m*m-a[0]-b[0]) % P
    return (x, (m*(a[0]-x)-a[1]) % P)


def mul(k):
    acc, point = None, G
    while k:
        if k & 1: acc = add(acc, point)
        point = add(point, point)
        k >>= 1
    return acc


def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def main():
    assert not (HERE / 'RAW.jsonl').exists()
    assert not subprocess.check_output(['git','status','--porcelain'], cwd=ROOT).strip()
    sources = [HERE / x for x in ('PROTOCOL.md','dense.rs','run.py')]
    sources += [ROOT / f'crates/prime-field-auxiliary-ic/src/{x}'
                for x in ('field.rs','pair_index.rs','solve.rs')]
    manifest = {'commit': subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
                'source_sha256': {str(s.relative_to(ROOT)):hashlib.sha256(s.read_bytes()).hexdigest() for s in sources},
                'rustc':subprocess.check_output(['rustc','--version'],text=True).strip(),
                'compile_env':{'M31_PAIRED_FILTER':'1'}}
    with tempfile.TemporaryDirectory(prefix='m31-dense-rank-') as tmp:
        tmp = Path(tmp)
        lib, binary = tmp / 'libprime_field_auxiliary_ic.rlib', tmp / 'dense'
        env = os.environ.copy(); env['M31_PAIRED_FILTER'] = '1'
        subprocess.run(['rustc','--edition','2021','--crate-type','lib','--crate-name','prime_field_auxiliary_ic','-O',
                        str(ROOT/'crates/prime-field-auxiliary-ic/src/lib.rs'),'-o',str(lib)],
                       cwd=ROOT,env=env,check=True)
        subprocess.run(['rustc','--edition','2021','-O',str(HERE/'dense.rs'),'--extern',
                        f'prime_field_auxiliary_ic={lib}','-o',str(binary)],cwd=ROOT,env=env,check=True)
        manifest['binary_sha256'] = hashlib.sha256(binary.read_bytes()).hexdigest()
        (HERE / 'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
        blocks = [(rep,width) for rep in range(3) for width in WIDTHS]
        random.Random(311728).shuffle(blocks)
        with (HERE / 'RAW.jsonl').open('x') as stream:
            for rep,width in blocks:
                before=cpu(); started=time.perf_counter_ns()
                try:
                    proc=subprocess.run([str(binary),str(width),str(seed(rep))],cwd=ROOT,
                                        capture_output=True,text=True,timeout=18)
                    row={'returncode':proc.returncode,'timeout':False,'stdout':proc.stdout.strip(),
                         'stderr':proc.stderr.strip()}
                except subprocess.TimeoutExpired as exc:
                    row={'returncode':None,'timeout':True,'stdout':str(exc.stdout),'stderr':str(exc.stderr)}
                row.update(width=width,replicate=rep,seed=seed(rep),
                           wall_ns=time.perf_counter_ns()-started,
                           cpu_ns=round((cpu()-before)*1e9))
                if row['returncode']==0:
                    row['result']=json.loads(row['stdout'])
                    if row['result']['status']=='solved':
                        row['independent_answer_valid']=mul(row['result']['scalar'])==Q
                        if not row['independent_answer_valid']:raise ValueError('answer invalid')
                stream.write(json.dumps(row)+'\n');stream.flush();os.fsync(stream.fileno())
    print('screen complete')


if __name__=='__main__':main()
