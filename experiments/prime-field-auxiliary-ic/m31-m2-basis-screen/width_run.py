#!/usr/bin/env python3
"""Fresh-process M31 m2 width screen with matched public rho."""
import hashlib
import importlib.util
import json
import os
import platform
import random
import resource
import subprocess
import tempfile
import time
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
spec=importlib.util.spec_from_file_location('basis_run',HERE/'run.py')
basis=importlib.util.module_from_spec(spec);spec.loader.exec_module(basis)
PUBLIC=basis.PUBLIC
SOURCE=ROOT/'experiments/prime-field-auxiliary-ic/snapshot/comparison'
HASHES={'common.hpp':'7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e',
        'compare_rho.cpp':'430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2'}
WIDTHS=[320,384,448,512,640,768]


def seed(target,rep):
    return int.from_bytes(hashlib.sha256(f'm31-m2-width/v1:{target}:{rep}'.encode()).digest()[:8],'big')


def cpu():
    r=resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime+r.ru_stime


def main():
    assert not (HERE/'WIDTH_RAW.jsonl').exists()
    assert not subprocess.check_output(['git','status','--porcelain'],cwd=ROOT).strip()
    public=json.loads(PUBLIC.read_bytes())
    targets=[tuple(x['Q']) for x in public['targets']]
    assert len(targets)==5 and tuple(public['G'])==basis.G
    for name,digest in HASHES.items():
        assert hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()==digest
    sources=[HERE/'WIDTH_PROTOCOL.md',HERE/'width_run.py',HERE/'run.py',
             ROOT/'crates/prime-field-auxiliary-ic/src/bin/m31-fast.rs']
    sources += [ROOT/f'crates/prime-field-auxiliary-ic/src/{x}' for x in ('field.rs','pair_index.rs','solve.rs','circuit.rs','graph.rs')]
    manifest={'schema':'m31-m2-width-manifest/v1',
              'commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
              'host':platform.platform(),
              'public_sha256':hashlib.sha256(PUBLIC.read_bytes()).hexdigest(),
              'rho_source_sha256':HASHES,
              'source_sha256':{str(x.relative_to(ROOT)):hashlib.sha256(x.read_bytes()).hexdigest() for x in sources}}
    with tempfile.TemporaryDirectory(prefix='m31-m2-width-') as temp:
        temp=Path(temp)
        env=os.environ.copy();env['CARGO_TARGET_DIR']=str(temp/'target')
        subprocess.run(['cargo','build','--release','--offline','--manifest-path',
                        str(ROOT/'crates/prime-field-auxiliary-ic/Cargo.toml'),
                        '--bin','m31-fast'],cwd=ROOT,env=env,check=True)
        ic=temp/'target/release/m31-fast'
        rho=temp/'compare_rho'
        subprocess.run(['c++','-std=c++17','-O3','-DFIELD_BITS=31',
                        str(SOURCE/'compare_rho.cpp'),'-o',str(rho)],check=True)
        manifest['ic_binary_sha256']=hashlib.sha256(ic.read_bytes()).hexdigest()
        manifest['rho_binary_sha256']=hashlib.sha256(rho.read_bytes()).hexdigest()
        (HERE/'WIDTH_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
        blocks=[(t,r) for t in range(5) for r in range(3)]
        random.Random(311285).shuffle(blocks)
        labels=[str(b) for b in WIDTHS]+['rho']
        with (HERE/'WIDTH_RAW.jsonl').open('x') as stream:
            for t,r in blocks:
                qx,qy=targets[t]
                offset=(t+r)%7
                for label in labels[offset:]+labels[:offset]:
                    work=temp/f't{t}-r{r}-{label}'
                    work.mkdir()
                    if label=='rho':
                        cmd=[str(rho),str(seed(t,r))]
                    else:
                        cmd=[str(ic),'--qx',str(qx),'--qy',str(qy),'--seed',str(seed(t,r)),
                             '--columns',label,'--summands','2','--method','indexed',
                             '--base','interval','--lanes','64','--chunk','64',
                             '--max-queries','4000000','--max-ms','5000']
                    before=cpu();start=time.perf_counter_ns()
                    if label=='rho':
                        (work/'public.txt').write_text(f'2147483647 2147505293 2 14\n1 814455902 {qx} {qy}\n0\n')
                    try:
                        proc=subprocess.run(cmd,cwd=work if label=='rho' else ROOT,
                                            capture_output=True,text=True,timeout=12)
                        row={'returncode':proc.returncode,'timeout':False,
                             'stdout_sha256':hashlib.sha256(proc.stdout.encode()).hexdigest(),
                             'stderr':proc.stderr.strip()}
                        if label=='rho':
                            result=json.loads((work/'metrics.json').read_text()) if (work/'metrics.json').exists() else None
                        else:
                            result=json.loads(proc.stdout) if proc.stdout else None
                    except subprocess.TimeoutExpired as exc:
                        row={'returncode':None,'timeout':True,'stdout_sha256':None,'stderr':str(exc.stderr)}
                        result=None
                    if result:
                        row['result']=result
                        scalar=result['recovered'] if label=='rho' else result.get('scalar')
                        if scalar is not None:
                            row['independent_answer_valid']=basis.mul(scalar)==(qx,qy)
                            if not row['independent_answer_valid']:raise ValueError('bad scalar')
                    row.update(target=t,replicate=r,arm=label,seed=seed(t,r),q=[qx,qy],
                               wall_ns=time.perf_counter_ns()-start,
                               cpu_ns=round((cpu()-before)*1e9))
                    stream.write(json.dumps(row)+'\n');stream.flush();os.fsync(stream.fileno())
    print('width panel complete')


if __name__=='__main__':main()
