#!/usr/bin/env python3
"""Frozen cold full-pipeline M31 paired-x filter comparison."""
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import resource
import statistics
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
METAL = HERE.parent / 'm31-metal-four-sum'
RHO_PATH = 'experiments/prime-field-auxiliary-ic/snapshot/comparison/'
RHO_HASHES = {'common.hpp': '7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e',
              'compare_rho.cpp': '430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2'}
TARGETS = [[1767503692, 244402461], [686106551, 2137700595],
           [949616523, 2050168716], [1568678311, 615355077],
           [2146214436, 1536824028]]
SEEDS = [8049941987401493471, 4248811806857678601, 3493992451959027317]
ORDER_SEED = 8731221683392747787
MASTER = bytes.fromhex('93b487ab09651039e6d420b315afc827')


def command(args, **kw):
    return subprocess.run([str(x) for x in args], check=True,
                          capture_output=True, text=True, **kw)


def cpu():
    u = resource.getrusage(resource.RUSAGE_CHILDREN)
    return u.ru_utime + u.ru_stime


def timed(binary, q, seed, arm, tmp, target, seed_index):
    before = cpu()
    start = time.perf_counter_ns()
    if arm == 'rho':
        with tempfile.TemporaryDirectory(prefix=f'm31-t{target}-s{seed_index}-', dir=tmp) as wd:
            wd = Path(wd)
            (wd / 'public.txt').write_text(
                f'2147483647 2147505293 2 14\n1 814455902 {q[0]} {q[1]}\n0\n')
            record = execute([str(binary), str(seed)], wd)
            record['metrics'] = json.loads((wd / 'metrics.json').read_text()) if (wd / 'metrics.json').exists() else None
    else:
        record = execute([str(binary), 'cpu', str(q[0]), str(q[1]), str(seed)], ROOT)
    record['wall_ns'] = time.perf_counter_ns() - start
    record['cpu_ns'] = round((cpu() - before) * 1e9)
    return record


def execute(args, cwd):
    try:
        p = subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=12)
        return {'returncode': p.returncode, 'stdout': p.stdout.strip(),
                'stderr': p.stderr.strip(), 'timeout': False}
    except subprocess.TimeoutExpired as exc:
        return {'returncode': None, 'stdout': str(exc.stdout),
                'stderr': str(exc.stderr), 'timeout': True}


def main():
    assert not command(['git', 'status', '--porcelain'], cwd=ROOT).stdout.strip(), 'commit source and protocol first'
    assert not (HERE / 'RAW.jsonl').exists(), 'do not overwrite frozen arms'
    for i, label in enumerate(('walk0', 'walk1', 'walk2', 'order')):
        digest = hashlib.sha256(b'm31-paired-filter/v1\0' + MASTER + b'\0' + label.encode()).digest()
        expected = (SEEDS + [ORDER_SEED])[i]
        assert int.from_bytes(digest[:8], 'big') & ((1 << 63) - 1) == expected
    blocks = [(t, s) for t in range(5) for s in range(3)]
    random.Random(ORDER_SEED).shuffle(blocks)
    arms = ['control', 'paired', 'rho']
    schedule = [{'target': t, 'seed_index': s, 'arms': arms[i % 3:] + arms[:i % 3]}
                for i, (t, s) in enumerate(blocks)]
    sources = [HERE / 'PROTOCOL.md', HERE / 'run.py', HERE / 'verify.py',
               METAL / 'full.rs', METAL / 'gpu_ffi.swift',
               ROOT / 'crates/prime-field-auxiliary-ic/src/pair_index.rs',
               ROOT / 'crates/prime-field-auxiliary-ic/src/field.rs',
               ROOT / 'crates/prime-field-auxiliary-ic/src/solve.rs']
    manifest = {'schema': 'm31-paired-filter-manifest/v1',
                'commit': command(['git', 'rev-parse', 'HEAD'], cwd=ROOT).stdout.strip(),
                'master_seed_hex': MASTER.hex(), 'seeds': SEEDS,
                'order_seed': ORDER_SEED, 'schedule': schedule, 'targets': TARGETS,
                'host': platform.platform(), 'python': platform.python_version(),
                'rustc': command(['rustc', '--version']).stdout.strip(),
                'swiftc': command(['swiftc', '--version']).stdout.strip(),
                'source_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in sources}, 'rho_source_sha256': RHO_HASHES}
    with tempfile.TemporaryDirectory(prefix='m31-paired-filter-') as tmp:
        tmp = Path(tmp)
        dylib = tmp / 'libm31metal.dylib'
        command(['swiftc', '-O', '-emit-library', METAL / 'gpu_ffi.swift', '-o', dylib], cwd=ROOT)
        binaries = {}
        for arm in ('control', 'paired'):
            lib = tmp / f'lib{arm}.rlib'
            binary = tmp / arm
            env = os.environ.copy()
            env.pop('M31_PAIRED_FILTER', None)
            if arm == 'paired':
                env['M31_PAIRED_FILTER'] = '1'
            command(['rustc', '--edition', '2021', '--crate-type', 'lib',
                     '--crate-name', 'prime_field_auxiliary_ic', '-O',
                     ROOT / 'crates/prime-field-auxiliary-ic/src/lib.rs', '-o', lib], cwd=ROOT, env=env)
            command(['rustc', '--edition', '2021', '-O', METAL / 'full.rs',
                     '--extern', f'prime_field_auxiliary_ic={lib}', '-L', f'native={tmp}',
                     '-C', f'link-arg=-Wl,-rpath,{tmp}', '-o', binary], cwd=ROOT, env=env)
            binaries[arm] = binary
        for name, expected in RHO_HASHES.items():
            raw = subprocess.check_output(['git', 'show', f'HEAD:{RHO_PATH}{name}'], cwd=ROOT)
            assert hashlib.sha256(raw).hexdigest() == expected, name
            (tmp / name).write_bytes(raw)
        rho = tmp / 'rho'
        command(['c++', '-std=c++17', '-O3', '-DFIELD_BITS=31', tmp / 'compare_rho.cpp', '-o', rho], cwd=ROOT)
        binaries['rho'] = rho
        manifest['binary_sha256'] = {k: hashlib.sha256(v.read_bytes()).hexdigest()
                                     for k, v in binaries.items()}
        admission = []
        for arm in ('control', 'paired'):
            row = {'arm': arm, 'Q': TARGETS[0], 'seed': SEEDS[0],
                   **timed(binaries[arm], TARGETS[0], SEEDS[0], arm, tmp, 0, 0)}
            assert row['returncode'] == 0, row['stderr']
            admission.append(row)
        a, b = [json.loads(row['stdout']) for row in admission]
        for key in ('scalar', 'certificate_digest', 'queries', 'relations', 'rank',
                    'generated_candidates', 'lookups'):
            assert a[key] == b[key], (key, a[key], b[key])
        (HERE / 'ADMISSION.json').write_text(json.dumps(admission, indent=2) + '\n')
        (HERE / 'MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        with (HERE / 'RAW.jsonl').open('x') as stream:
            for block in schedule:
                t, s = block['target'], block['seed_index']
                q = TARGETS[t]
                seed = SEEDS[s]
                for arm in block['arms']:
                    row = {'target': t, 'seed_index': s, 'seed': seed, 'arm': arm, 'Q': q,
                           **timed(binaries[arm], q, seed, arm, tmp, t, s)}
                    stream.write(json.dumps(row, sort_keys=True) + '\n')
                    stream.flush()
                    os.fsync(stream.fileno())
    rows = [json.loads(line) for line in (HERE / 'RAW.jsonl').read_text().splitlines()]
    pairs = []
    for t, s in blocks:
        pair = {r['arm']: r for r in rows if r['target'] == t and r['seed_index'] == s}
        if set(pair) != set(arms) or any(r['returncode'] != 0 or r['timeout'] for r in pair.values()):
            continue
        a, b = [json.loads(pair[arm]['stdout']) for arm in ('control', 'paired')]
        if any(a[key] != b[key] for key in ('scalar', 'certificate_digest', 'queries', 'relations', 'rank')):
            continue
        pairs.append({'target': t, 'seed_index': s,
                      'wall_ratio': pair['control']['wall_ns'] / pair['paired']['wall_ns'],
                      'cpu_ratio': pair['control']['cpu_ns'] / pair['paired']['cpu_ns'],
                      'paired_rho_wall': pair['paired']['wall_ns'] / pair['rho']['wall_ns'],
                      'paired_rho_cpu': pair['paired']['cpu_ns'] / pair['rho']['cpu_ns']})
    summary = {'schema': 'm31-paired-filter-summary/v1', 'arms': len(rows),
               'valid_pairs': len(pairs), 'pairs': pairs,
               'wall_ratio_median': statistics.median(p['wall_ratio'] for p in pairs) if pairs else None,
               'cpu_ratio_median': statistics.median(p['cpu_ratio'] for p in pairs) if pairs else None,
               'wall_wins': sum(p['wall_ratio'] > 1 for p in pairs),
               'cpu_wins': sum(p['cpu_ratio'] > 1 for p in pairs),
               'paired_rho_wall_median': statistics.median(p['paired_rho_wall'] for p in pairs) if pairs else None,
               'paired_rho_cpu_median': statistics.median(p['paired_rho_cpu'] for p in pairs) if pairs else None}
    (HERE / 'SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'pairs'}))


if __name__ == '__main__':
    main()
