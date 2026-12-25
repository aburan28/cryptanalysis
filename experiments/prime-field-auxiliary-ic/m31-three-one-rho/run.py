#!/usr/bin/env python3
"""Cold archived rho distance check on the exact 3+1 panel targets and seeds."""
import hashlib
import importlib.util
import json
import os
import platform
import resource
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TABLE = ROOT / 'experiments/prime-field-auxiliary-ic/m31-three-one-table'
SNAPSHOT = ROOT / 'experiments/prime-field-auxiliary-ic/snapshot/comparison'
HASHES = {'common.hpp': '7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e',
          'compare_rho.cpp': '430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2'}
spec = importlib.util.spec_from_file_location('m31_full_run', TABLE / 'full_run.py')
full = importlib.util.module_from_spec(spec)
spec.loader.exec_module(full)


def child_cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def main():
    assert not (HERE / 'RAW.jsonl').exists(), 'preserve prior rho panel'
    assert not subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT).strip(), 'commit source before timing'
    ic_rows = [json.loads(s) for s in (TABLE / 'FULL_RAW.jsonl').read_text().splitlines()]
    candidate = {(r['target'], r['replicate']): r for r in ic_rows if r['mode'] == 'three_one'}
    assert len(candidate) == 15
    for target in range(5):
        for replicate in range(3):
            row = candidate[(target, replicate)]
            assert row['q'] == list(full.TARGETS[target])
            assert row['seed'] == full.seed_for(target, replicate)
            assert row['independent_answer_valid']
    for name, digest in HASHES.items():
        assert hashlib.sha256((SNAPSHOT / name).read_bytes()).hexdigest() == digest
    manifest = {'schema': 'm31-three-one-rho-manifest/v1',
                'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
                'host': platform.platform(),
                'ic_raw_sha256': hashlib.sha256((TABLE / 'FULL_RAW.jsonl').read_bytes()).hexdigest(),
                'source_sha256': HASHES,
                'runner_sha256': hashlib.sha256((HERE / 'run.py').read_bytes()).hexdigest(),
                'protocol_sha256': hashlib.sha256((HERE / 'PROTOCOL.md').read_bytes()).hexdigest()}
    with tempfile.TemporaryDirectory(prefix='m31-three-one-rho-') as temp:
        temp = Path(temp)
        binary = temp / 'compare_rho'
        subprocess.run(['c++', '-std=c++17', '-O3', '-DFIELD_BITS=31',
                        str(SNAPSHOT / 'compare_rho.cpp'), '-o', str(binary)], check=True)
        manifest['binary_sha256'] = hashlib.sha256(binary.read_bytes()).hexdigest()
        (HERE / 'MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        with (HERE / 'RAW.jsonl').open('x') as stream:
            for target in range(5):
                for replicate in range(3):
                    prior = candidate[(target, replicate)]
                    qx, qy = prior['q']
                    seed = prior['seed']
                    with tempfile.TemporaryDirectory(prefix=f't{target}-r{replicate}-', dir=temp) as wd:
                        wd = Path(wd)
                        before = child_cpu()
                        started = time.perf_counter_ns()
                        (wd / 'public.txt').write_text(f'2147483647 2147505293 2 14\n1 814455902 {qx} {qy}\n0\n')
                        try:
                            proc = subprocess.run([str(binary), str(seed)], cwd=wd,
                                                  capture_output=True, text=True, timeout=12)
                            row = {'returncode': proc.returncode, 'timeout': False,
                                   'stdout': proc.stdout.strip(), 'stderr': proc.stderr.strip()}
                        except subprocess.TimeoutExpired as exc:
                            row = {'returncode': None, 'timeout': True,
                                   'stdout': str(exc.stdout), 'stderr': str(exc.stderr)}
                        row['wall_ns'] = time.perf_counter_ns() - started
                        row['cpu_ns'] = round((child_cpu() - before) * 1e9)
                        row['metrics'] = json.loads((wd / 'metrics.json').read_text()) if (wd / 'metrics.json').exists() else None
                    row.update(target=target, replicate=replicate, q=[qx, qy], seed=seed)
                    if row['metrics']:
                        row['independent_answer_valid'] = full.multiply(row['metrics']['recovered']) == (qx, qy)
                        if not row['independent_answer_valid']:
                            raise ValueError('rho answer failed independent group multiplication')
                    stream.write(json.dumps(row) + '\n')
                    stream.flush()
                    os.fsync(stream.fileno())
    print('rho panel complete')


if __name__ == '__main__': main()
