#!/usr/bin/env python3
"""Frozen cold public M31 seeded-graph, rho, and batched BSGS panel."""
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
PUBLIC = prior.PUBLIC
RHO = HERE.parent / 'snapshot/comparison'
BSGS_PATH = 'experiments/prime-field-auxiliary-ic/m31-knownlog-mitm/bsgs.rs'
RHO_HASHES = {
    'common.hpp': '7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e',
    'compare_rho.cpp': '430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2',
}
ARMS = ['interval', 'group16', 'group64', 'group384', 'rho', 'bsgs']
ORDER = 2_147_505_293

def digest(data):
    return hashlib.sha256(data).hexdigest()

def seed(t, r):
    return int.from_bytes(hashlib.sha256(f'm31-seeded-graph/v1:{t}:{r}'.encode()).digest()[:8], 'big')

def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime

def check_seed_rows(report):
    rows = report['certificate']['relations']
    count = report['seed_relations']
    points = [tuple(p) for p in report['base_points']]
    assert count == len(points) - len(points) // report['group_size']
    for row in rows[:count]:
        assert row['b'] == 0 and len(row['terms']) == 2
        total = None
        for term in row['terms']:
            point = points[term['column']]
            if term['sign'] == -1:
                point = (point[0], (-point[1]) % prior.P)
            else:
                assert term['sign'] == 1
            total = prior.add(total, point)
        assert total == prior.mul(row['a'])
    return count

def main():
    assert not (HERE / 'RAW.jsonl').exists()
    assert not subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT).strip()
    public = json.loads(PUBLIC.read_bytes())
    targets = [tuple(x['Q']) for x in public['targets']]
    assert len(targets) == 5 and tuple(public['G']) == prior.G
    for name, expected in RHO_HASHES.items():
        assert digest((RHO / name).read_bytes()) == expected
    bsgs_source = subprocess.check_output(['git', 'show', f'HEAD:{BSGS_PATH}'], cwd=ROOT)
    sources = [HERE / 'PROTOCOL.md', HERE / 'run.py', PRIOR / 'run.py',
               ROOT / 'crates/prime-field-auxiliary-ic/src/bin/m31-fast.rs']
    sources += [ROOT / f'crates/prime-field-auxiliary-ic/src/{name}' for name in
                ('field.rs', 'pair_index.rs', 'solve.rs', 'circuit.rs', 'graph.rs')]
    manifest = {
        'schema': 'm31-seeded-graph-manifest/v1',
        'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'host': platform.platform(),
        'public_sha256': digest(PUBLIC.read_bytes()),
        'bsgs_source_sha256': digest(bsgs_source),
        'rho_source_sha256': RHO_HASHES,
        'source_sha256': {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in sources},
    }
    with tempfile.TemporaryDirectory(prefix='m31-seeded-graph-') as temp:
        temp = Path(temp)
        env = os.environ.copy()
        env['CARGO_TARGET_DIR'] = str(temp / 'target')
        subprocess.run(['cargo', 'build', '--release', '--offline', '--manifest-path',
                        str(ROOT / 'crates/prime-field-auxiliary-ic/Cargo.toml'),
                        '--bin', 'm31-fast'], cwd=ROOT, env=env, check=True)
        ic = temp / 'target/release/m31-fast'
        lib = temp / 'libprime_field_auxiliary_ic.rlib'
        bsgs_rs = temp / 'bsgs.rs'
        bsgs_rs.write_bytes(bsgs_source)
        bsgs = temp / 'bsgs'
        subprocess.run(['rustc', '--edition', '2021', '--crate-type', 'lib',
                        '--crate-name', 'prime_field_auxiliary_ic', '-O',
                        str(ROOT / 'crates/prime-field-auxiliary-ic/src/lib.rs'), '-o', str(lib)],
                       cwd=ROOT, check=True)
        subprocess.run(['rustc', '--edition', '2021', '-O', str(bsgs_rs),
                        '--extern', f'prime_field_auxiliary_ic={lib}', '-o', str(bsgs)],
                       cwd=ROOT, check=True)
        rho = temp / 'compare_rho'
        subprocess.run(['c++', '-std=c++17', '-O3', '-DFIELD_BITS=31',
                        str(RHO / 'compare_rho.cpp'), '-o', str(rho)], check=True)
        manifest['binary_sha256'] = {name: digest(path.read_bytes()) for name, path in
                                     (('ic', ic), ('bsgs', bsgs), ('rho', rho))}
        (HERE / 'MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        blocks = [(t, r) for t in range(5) for r in range(3)]
        random.Random(312829).shuffle(blocks)
        with (HERE / 'RAW.jsonl').open('x') as stream:
            for t, r in blocks:
                qx, qy = targets[t]
                shift = (t + r) % len(ARMS)
                for arm in ARMS[shift:] + ARMS[:shift]:
                    work = temp / f't{t}-r{r}-{arm}'
                    work.mkdir()
                    if arm == 'rho':
                        cmd = [str(rho), str(seed(t, r))]
                    elif arm == 'bsgs':
                        cmd = [str(bsgs), str(qx), str(qy)]
                    else:
                        cmd = [str(ic), '--qx', str(qx), '--qy', str(qy), '--seed', str(seed(t, r)),
                               '--columns', '384', '--summands', '2', '--method', 'indexed',
                               '--lanes', '64', '--chunk', '64', '--bitmap-bits', '22',
                               '--max-queries', '4000000', '--max-ms', '5000']
                        cmd += ['--base', 'interval'] if arm == 'interval' else ['--base', 'grouped', '--group-size', arm[5:]]
                    before = cpu()
                    start = time.perf_counter_ns()
                    if arm == 'rho':
                        (work / 'public.txt').write_text(
                            f'2147483647 2147505293 2 14\n1 814455902 {qx} {qy}\n0\n')
                    try:
                        proc = subprocess.run(cmd, cwd=work if arm == 'rho' else ROOT,
                                              capture_output=True, text=True, timeout=12)
                        report = json.loads((work / 'metrics.json').read_text()) if arm == 'rho' and (work / 'metrics.json').exists() else (json.loads(proc.stdout) if arm != 'rho' and proc.stdout else None)
                        row = {'returncode': proc.returncode, 'timeout': False,
                               'stdout_sha256': digest(proc.stdout.encode()),
                               'stderr': proc.stderr.strip()}
                    except subprocess.TimeoutExpired as exc:
                        report = None
                        row = {'returncode': None, 'timeout': True,
                               'stdout_sha256': None, 'stderr': str(exc.stderr)}
                    if report:
                        row['result'] = report
                        scalar = report['recovered'] if arm == 'rho' else report.get('scalar')
                        if scalar is not None:
                            row['independent_answer_valid'] = prior.mul(scalar) == (qx, qy)
                            if not row['independent_answer_valid']:
                                raise ValueError('bad scalar')
                        if arm == 'bsgs' and report.get('status') == 'solved':
                            assert (report['giant_index'] * 46342 + report['baby_index']) % ORDER == scalar
                    row.update(target=t, replicate=r, arm=arm, seed=seed(t, r), q=[qx, qy],
                               wall_ns=time.perf_counter_ns() - start,
                               cpu_ns=round((cpu() - before) * 1e9))
                    if arm.startswith('group') and report and report.get('status') == 'solved':
                        row['independent_seed_rows_valid'] = check_seed_rows(report)
                    stream.write(json.dumps(row) + '\n')
                    stream.flush()
                    os.fsync(stream.fileno())
    print('seeded graph panel complete')

if __name__ == '__main__':
    main()
