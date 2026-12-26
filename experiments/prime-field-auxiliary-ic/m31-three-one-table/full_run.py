#!/usr/bin/env python3
"""Frozen same-target, setup-charged M31 3+1 versus paired-index replay."""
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
N = 2_147_505_293
P = 2_147_483_647
G = (1, 814_455_902)
TARGETS = [(1_767_503_692, 244_402_461), (686_106_551, 2_137_700_595),
           (949_616_523, 2_050_168_716), (1_568_678_311, 615_355_077),
           (2_146_214_436, 1_536_824_028)]


def seed_for(target, replicate):
    data = f'm31-three-one-full/v1:{target}:{replicate}'.encode()
    return int.from_bytes(hashlib.sha256(data).digest()[:8], 'big')


def add(a, b):
    if a is None: return b
    if b is None: return a
    if a[0] == b[0] and (a[1] + b[1]) % P == 0: return None
    if a == b:
        slope = ((3 * a[0] * a[0] + 2) * pow(2 * a[1], -1, P)) % P
    else:
        slope = ((b[1] - a[1]) * pow((b[0] - a[0]) % P, -1, P)) % P
    x = (slope * slope - a[0] - b[0]) % P
    return (x, (slope * (a[0] - x) - a[1]) % P)


def multiply(scalar):
    acc, point = None, G
    while scalar:
        if scalar & 1: acc = add(acc, point)
        point = add(point, point)
        scalar >>= 1
    return acc


def child_cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def run_arm(binary, target, replicate, mode):
    q = TARGETS[target]
    seed = seed_for(target, replicate)
    command = [str(binary), mode, str(q[0]), str(q[1]), str(seed)]
    before = child_cpu()
    started = time.perf_counter_ns()
    try:
        proc = subprocess.run(command, cwd=ROOT, text=True, capture_output=True, timeout=12)
        row = {'returncode': proc.returncode, 'stdout': proc.stdout.strip(),
               'stderr': proc.stderr.strip(), 'timeout': False}
    except subprocess.TimeoutExpired as exc:
        row = {'returncode': None, 'stdout': str(exc.stdout),
               'stderr': str(exc.stderr), 'timeout': True}
    row.update(target=target, replicate=replicate, mode=mode, q=q, seed=seed,
               wall_ns=time.perf_counter_ns() - started,
               cpu_ns=round((child_cpu() - before) * 1e9))
    if row['returncode'] == 0:
        out = json.loads(row['stdout'])
        row['result'] = out
        if out['status'] == 'solved':
            row['independent_answer_valid'] = multiply(out['scalar']) == q
            if not row['independent_answer_valid']:
                raise ValueError('independent target multiplication failed')
    return row


def main():
    assert not (HERE / 'FULL_RAW.jsonl').exists(), 'preserve prior raw panel'
    assert not subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT).strip(), 'commit source before timing'
    sources = [HERE / 'full.rs', HERE / 'full_run.py', HERE / 'FULL_PROTOCOL.md',
               ROOT / 'crates/prime-field-auxiliary-ic/src/solve.rs',
               ROOT / 'crates/prime-field-auxiliary-ic/src/field.rs',
               ROOT / 'crates/prime-field-auxiliary-ic/src/pair_index.rs']
    manifest = {'schema': 'm31-three-one-full-manifest/v1',
                'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
                'host': platform.platform(),
                'rustc': subprocess.check_output(['rustc', '--version'], text=True).strip(),
                'source_sha256': {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                                  for path in sources},
                'compile_env': {'M31_PAIRED_FILTER': '1'}}
    with tempfile.TemporaryDirectory(prefix='m31-three-one-full-') as temp:
        temp = Path(temp)
        lib = temp / 'libprime_field_auxiliary_ic.rlib'
        binary = temp / 'full'
        env = os.environ.copy()
        env['M31_PAIRED_FILTER'] = '1'
        subprocess.run(['rustc', '--edition', '2021', '--crate-type', 'lib',
                        '--crate-name', 'prime_field_auxiliary_ic', '-O',
                        str(ROOT / 'crates/prime-field-auxiliary-ic/src/lib.rs'), '-o', str(lib)],
                       cwd=ROOT, env=env, check=True)
        subprocess.run(['rustc', '--edition', '2021', '-O', str(HERE / 'full.rs'),
                        '--extern', f'prime_field_auxiliary_ic={lib}', '-o', str(binary)],
                       cwd=ROOT, env=env, check=True)
        manifest['binary_sha256'] = hashlib.sha256(binary.read_bytes()).hexdigest()
        (HERE / 'FULL_MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        admission = [run_arm(binary, 0, 0, mode) for mode in ('control', 'three_one')]
        (HERE / 'FULL_ADMISSION.json').write_text(json.dumps(admission, indent=2) + '\n')
        if not all(row.get('independent_answer_valid') for row in admission):
            raise ValueError('admission failed; panel not launched')
        blocks = [(target, replicate) for target in range(5) for replicate in range(3)]
        random.Random(31_011_728).shuffle(blocks)
        with (HERE / 'FULL_RAW.jsonl').open('w') as out:
            for target, replicate in blocks:
                order = ('control', 'three_one') if replicate % 2 else ('three_one', 'control')
                for mode in order:
                    row = run_arm(binary, target, replicate, mode)
                    out.write(json.dumps(row) + '\n')
                    out.flush()
    print('panel complete')


if __name__ == '__main__': main()
