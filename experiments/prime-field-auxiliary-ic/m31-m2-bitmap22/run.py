#!/usr/bin/env python3
"""Frozen cold M31 m2 x-bitmap width comparison."""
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
spec = importlib.util.spec_from_file_location('basis_run', PRIOR / 'run.py')
basis = importlib.util.module_from_spec(spec)
spec.loader.exec_module(basis)
PUBLIC = basis.PUBLIC
SOURCE = ROOT / 'experiments/prime-field-auxiliary-ic/snapshot/comparison'
HASHES = {
    'common.hpp': '7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e',
    'compare_rho.cpp': '430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2',
}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def seed(target, replicate):
    key = f'm31-m2-bitmap22/v1:{target}:{replicate}'.encode()
    return int.from_bytes(hashlib.sha256(key).digest()[:8], 'big')

def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime

def main():
    assert not (HERE / 'RAW.jsonl').exists()
    assert not subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT).strip()
    public = json.loads(PUBLIC.read_bytes())
    targets = [tuple(t['Q']) for t in public['targets']]
    assert len(targets) == 5 and tuple(public['G']) == basis.G
    for name, expected in HASHES.items():
        assert digest(SOURCE / name) == expected
    sources = [HERE / 'PROTOCOL.md', HERE / 'run.py', PRIOR / 'run.py',
               ROOT / 'crates/prime-field-auxiliary-ic/src/bin/m31-fast.rs']
    sources += [ROOT / f'crates/prime-field-auxiliary-ic/src/{name}' for name in
                ('field.rs', 'pair_index.rs', 'solve.rs', 'circuit.rs', 'graph.rs')]
    manifest = {
        'schema': 'm31-m2-bitmap22-manifest/v1',
        'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'host': platform.platform(),
        'public_sha256': digest(PUBLIC),
        'rho_source_sha256': HASHES,
        'source_sha256': {str(p.relative_to(ROOT)): digest(p) for p in sources},
    }
    with tempfile.TemporaryDirectory(prefix='m31-m2-bitmap22-') as tmp:
        tmp = Path(tmp)
        env = os.environ.copy()
        env['CARGO_TARGET_DIR'] = str(tmp / 'target')
        subprocess.run(['cargo', 'build', '--release', '--offline', '--manifest-path',
                        str(ROOT / 'crates/prime-field-auxiliary-ic/Cargo.toml'),
                        '--bin', 'm31-fast'], cwd=ROOT, env=env, check=True)
        ic = tmp / 'target/release/m31-fast'
        rho = tmp / 'compare_rho'
        subprocess.run(['c++', '-std=c++17', '-O3', '-DFIELD_BITS=31',
                        str(SOURCE / 'compare_rho.cpp'), '-o', str(rho)], check=True)
        manifest['ic_binary_sha256'] = digest(ic)
        manifest['rho_binary_sha256'] = digest(rho)
        (HERE / 'MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        blocks = [(t, r) for t in range(5) for r in range(3)]
        random.Random(312028).shuffle(blocks)
        labels = ['20', '22', 'rho']
        with (HERE / 'RAW.jsonl').open('x') as stream:
            for t, r in blocks:
                qx, qy = targets[t]
                shift = (t + r) % 3
                for arm in labels[shift:] + labels[:shift]:
                    work = tmp / f't{t}-r{r}-{arm}'
                    work.mkdir()
                    if arm == 'rho':
                        cmd = [str(rho), str(seed(t, r))]
                    else:
                        cmd = [str(ic), '--qx', str(qx), '--qy', str(qy), '--seed', str(seed(t, r)),
                               '--columns', '384', '--summands', '2', '--method', 'indexed',
                               '--base', 'interval', '--lanes', '64', '--chunk', '64',
                               '--bitmap-bits', arm, '--max-queries', '4000000', '--max-ms', '5000']
                    before = cpu()
                    start = time.perf_counter_ns()
                    if arm == 'rho':
                        (work / 'public.txt').write_text(
                            f'2147483647 2147505293 2 14\n1 814455902 {qx} {qy}\n0\n')
                    try:
                        proc = subprocess.run(cmd, cwd=work if arm == 'rho' else ROOT,
                                              capture_output=True, text=True, timeout=12)
                        result = json.loads((work / 'metrics.json').read_text()) if arm == 'rho' and (work / 'metrics.json').exists() else (json.loads(proc.stdout) if arm != 'rho' and proc.stdout else None)
                        row = {'returncode': proc.returncode, 'timeout': False,
                               'stdout_sha256': hashlib.sha256(proc.stdout.encode()).hexdigest(),
                               'stderr': proc.stderr.strip()}
                    except subprocess.TimeoutExpired as exc:
                        result = None
                        row = {'returncode': None, 'timeout': True, 'stdout_sha256': None,
                               'stderr': str(exc.stderr)}
                    if result:
                        row['result'] = result
                        scalar = result['recovered'] if arm == 'rho' else result.get('scalar')
                        if scalar is not None:
                            row['independent_answer_valid'] = basis.mul(scalar) == (qx, qy)
                            if not row['independent_answer_valid']:
                                raise ValueError('bad scalar')
                    row.update(target=t, replicate=r, arm=arm, seed=seed(t, r), q=[qx, qy],
                               wall_ns=time.perf_counter_ns() - start,
                               cpu_ns=round((cpu() - before) * 1e9))
                    stream.write(json.dumps(row) + '\n')
                    stream.flush()
                    os.fsync(stream.fileno())
    print('bitmap width panel complete')

if __name__ == '__main__':
    main()
