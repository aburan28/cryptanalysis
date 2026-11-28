#!/usr/bin/env python3
"""Cold same-target public M31 shifted four-term graph basis panel."""
import gzip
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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PRIOR = HERE.parent / 'm31-m2-basis-screen'
spec = importlib.util.spec_from_file_location('prior', PRIOR / 'run.py')
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)
PUBLIC = HERE.parent / 'm31-integrated-local-screen/fresh-public.json'
RHO = HERE.parent / 'snapshot/comparison'
BSGS = 'experiments/prime-field-auxiliary-ic/m31-knownlog-mitm/bsgs.rs'
ARMS = ['shift160', 'shift192', 'shift224', 'grouped2', 'rho', 'bsgs']
ORDER = 2_147_505_293

def sha(data):
    return hashlib.sha256(data).hexdigest()

def seed(t, r):
    return int.from_bytes(hashlib.sha256(f'm31-graph4shift/v1:{t}:{r}'.encode()).digest()[:8], 'big')

def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime

def check_graph_rows(report):
    rows = report['certificate']['relations'][:report['seed_relations']]
    assert len(rows) == (report['columns'] - report['graph_roots'] if report['base_kind'] == 'graph4shift' else report['columns'] - 1)
    points = [tuple(p) for p in report['base_points']]
    for row in rows:
        assert row['b'] == 0 and len(row['terms']) == (4 if report['base_kind'] == 'graph4shift' else 2)
        total = None
        for term in row['terms']:
            point = points[term['column']]
            assert term['sign'] in (-1, 1)
            if term['sign'] == -1:
                point = (point[0], -point[1] % prior.P)
            total = prior.add(total, point)
        assert total == prior.mul(row['a'])
    return len(rows)

def main():
    assert not (HERE / 'RAW.jsonl').exists() and not (HERE / 'RAW.jsonl.gz').exists()
    assert not subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT).strip()
    public = json.loads(PUBLIC.read_bytes())
    targets = [tuple(x['Q']) for x in public['targets']]
    assert len(targets) == 5 and tuple(public['G']) == prior.G
    bsgs_source = subprocess.check_output(['git', 'show', f'HEAD:{BSGS}'], cwd=ROOT)
    sources = [HERE / 'PROTOCOL.md', HERE / 'run.py', PRIOR / 'run.py',
               ROOT / 'crates/prime-field-auxiliary-ic/src/bin/m31-fast.rs']
    sources += [ROOT / f'crates/prime-field-auxiliary-ic/src/{name}' for name in
                ('field.rs', 'pair_index.rs', 'solve.rs', 'circuit.rs', 'graph.rs')]
    manifest = {'schema':'m31-graph4shift-manifest/v1', 'commit':subprocess.check_output(
        ['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'host':platform.platform(), 'public_sha256':sha(PUBLIC.read_bytes()),
        'bsgs_source_sha256':sha(bsgs_source),
        'rho_source_sha256':{n:sha((RHO / n).read_bytes()) for n in ('common.hpp','compare_rho.cpp')},
        'source_sha256':{str(p.relative_to(ROOT)):sha(p.read_bytes()) for p in sources}}
    with tempfile.TemporaryDirectory(prefix='m31-graph4shift-') as temp:
        temp = Path(temp)
        env = os.environ.copy()
        env['CARGO_TARGET_DIR'] = str(temp / 'target')
        subprocess.run(['cargo','build','--release','--offline','--manifest-path',
                        str(ROOT/'crates/prime-field-auxiliary-ic/Cargo.toml'),'--bin','m31-fast'],
                       cwd=ROOT,env=env,check=True)
        ic = temp/'target/release/m31-fast'
        lib = temp/'libprime_field_auxiliary_ic.rlib'
        bsgs_file = temp/'bsgs.rs'
        bsgs_file.write_bytes(bsgs_source)
        bsgs = temp/'bsgs'
        subprocess.run(['rustc','--edition','2021','--crate-type','lib','--crate-name',
                        'prime_field_auxiliary_ic','-O',str(ROOT/'crates/prime-field-auxiliary-ic/src/lib.rs'),
                        '-o',str(lib)],cwd=ROOT,check=True)
        subprocess.run(['rustc','--edition','2021','-O',str(bsgs_file),'--extern',
                        f'prime_field_auxiliary_ic={lib}','-o',str(bsgs)],cwd=ROOT,check=True)
        rho = temp/'compare_rho'
        subprocess.run(['c++','-std=c++17','-O3','-DFIELD_BITS=31',str(RHO/'compare_rho.cpp'),'-o',str(rho)],check=True)
        manifest['binary_sha256'] = {name:sha(path.read_bytes()) for name,path in
                                     (('ic',ic),('bsgs',bsgs),('rho',rho))}
        (HERE/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
        blocks = [(t,r) for t in range(5) for r in range(3)]
        random.Random(312831).shuffle(blocks)
        with (HERE/'RAW.jsonl').open('x') as stream:
            for t,r in blocks:
                qx,qy = targets[t]
                shift = (t+r)%len(ARMS)
                for arm in ARMS[shift:]+ARMS[:shift]:
                    work = temp/f't{t}-r{r}-{arm}'
                    work.mkdir()
                    if arm == 'rho':
                        cmd = [str(rho),str(seed(t,r))]
                    elif arm == 'bsgs':
                        cmd = [str(bsgs),str(qx),str(qy)]
                    else:
                        cmd = [str(ic),'--qx',str(qx),'--qy',str(qy),'--seed',str(seed(t,r)),
                               '--columns','384' if arm=='grouped2' else arm[5:],'--summands','2' if arm=='grouped2' else '4',
                               '--method','indexed','--lanes','64','--chunk','256','--bitmap-bits','22',
                               '--max-queries','4000000','--max-ms','5000']
                        cmd += (['--base','grouped','--group-size','384'] if arm=='grouped2' else
                                ['--base','graph4shift','--graph-roots','4'])
                    before = cpu()
                    start = time.perf_counter_ns()
                    if arm == 'rho':
                        (work/'public.txt').write_text(
                            f'2147483647 2147505293 2 14\n1 814455902 {qx} {qy}\n0\n')
                    try:
                        proc = subprocess.run(cmd,cwd=work if arm=='rho' else ROOT,
                                              capture_output=True,text=True,timeout=12)
                        report = (json.loads((work/'metrics.json').read_text()) if arm=='rho' and
                                  (work/'metrics.json').exists() else
                                  json.loads(proc.stdout) if arm!='rho' and proc.stdout else None)
                        row = {'returncode':proc.returncode,'timeout':False,
                               'stdout_sha256':sha(proc.stdout.encode()),'stderr':proc.stderr.strip()}
                    except subprocess.TimeoutExpired as exc:
                        report = None
                        row = {'returncode':None,'timeout':True,'stdout_sha256':None,'stderr':str(exc.stderr)}
                    if report:
                        row['result'] = report
                        scalar = report['recovered'] if arm=='rho' else report.get('scalar')
                        if scalar is not None:
                            row['independent_answer_valid'] = prior.mul(scalar)==(qx,qy)
                            if not row['independent_answer_valid']:
                                raise ValueError('bad scalar')
                        if arm=='bsgs' and report.get('status')=='solved':
                            assert (report['giant_index']*46342+report['baby_index'])%ORDER==scalar
                    row.update(target=t,replicate=r,arm=arm,seed=seed(t,r),q=[qx,qy],
                               wall_ns=time.perf_counter_ns()-start,cpu_ns=round((cpu()-before)*1e9))
                    if arm.startswith('shift') or arm=='grouped2':
                        if report and report.get('status')=='solved':
                            row['independent_seed_rows_valid'] = check_graph_rows(report)
                    stream.write(json.dumps(row)+'\n')
                    stream.flush()
                    os.fsync(stream.fileno())
    raw = HERE/'RAW.jsonl'
    manifest['raw_sha256'] = sha(raw.read_bytes())
    compressed = HERE/'RAW.jsonl.gz'
    with raw.open('rb') as source, compressed.open('wb') as target:
        with gzip.GzipFile(fileobj=target, mode='wb', filename='', mtime=0, compresslevel=9) as archive:
            while data := source.read(1 << 20):
                archive.write(data)
    manifest['compressed_sha256'] = sha(compressed.read_bytes())
    (HERE/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    raw.unlink()
    print('graph4shift panel complete')

if __name__=='__main__':
    main()
