#!/usr/bin/env python3
"""Frozen setup-charged comparison of full-point and x-only M31 BSGS."""
import hashlib
import json
import platform
import resource
import statistics
import subprocess
import tempfile
import time
from pathlib import Path

from replay import check

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CONTROL = HERE.parent / 'm31-knownlog-mitm' / 'bsgs.rs'
SOURCE = HERE / 'xonly.rs'
TARGETS = [(1767503692, 244402461), (686106551, 2137700595),
           (949616523, 2050168716), (1568678311, 615355077),
           (2146214436, 1536824028)]


def command(*args):
    return subprocess.run([str(x) for x in args], cwd=ROOT, check=True,
                          capture_output=True, text=True).stdout.strip()


def cpu():
    u = resource.getrusage(resource.RUSAGE_CHILDREN)
    return u.ru_utime + u.ru_stime


def timed(binary, q):
    before = cpu()
    start = time.perf_counter_ns()
    try:
        p = subprocess.run([str(binary), str(q[0]), str(q[1])], cwd=ROOT,
                           capture_output=True, text=True, timeout=12)
        result = {'returncode': p.returncode, 'timeout': False,
                  'stdout': p.stdout.strip(), 'stderr': p.stderr.strip()}
    except subprocess.TimeoutExpired as exc:
        result = {'returncode': None, 'timeout': True,
                  'stdout': str(exc.stdout), 'stderr': str(exc.stderr)}
    result['wall_ns'] = time.perf_counter_ns() - start
    result['cpu_ns'] = round((cpu() - before) * 1e9)
    return result


def main():
    assert not command('git', 'status', '--porcelain'), 'commit source and protocol first'
    assert not (HERE / 'RAW.jsonl').exists(), 'do not overwrite raw observations'
    sources = [SOURCE, CONTROL, HERE / 'PROTOCOL.md', HERE / 'run.py',
               HERE / 'replay.py', ROOT / 'crates/prime-field-auxiliary-ic/src/field.rs']
    manifest = {'schema': 'm31-xonly-bsgs-manifest/v1',
                'commit': command('git', 'rev-parse', 'HEAD'),
                'targets': TARGETS, 'prng': None,
                'order': 'target 0..4, repeat 0..3, alternate AB/BA',
                'host': platform.platform(), 'python': platform.python_version(),
                'rustc': command('rustc', '--version'),
                'source_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in sources}}
    with tempfile.TemporaryDirectory(prefix='m31-xonly-bsgs-') as tmp:
        tmp = Path(tmp)
        lib = tmp / 'libprime_field_auxiliary_ic.rlib'
        control = tmp / 'control'
        candidate = tmp / 'xonly'
        command('rustc', '--edition', '2021', '--crate-type', 'lib', '--crate-name',
                'prime_field_auxiliary_ic', '-O',
                ROOT / 'crates/prime-field-auxiliary-ic/src/lib.rs', '-o', lib)
        for source, binary in ((CONTROL, control), (SOURCE, candidate)):
            command('rustc', '--edition', '2021', '-O', source, '--extern',
                    f'prime_field_auxiliary_ic={lib}', '-o', binary)
        manifest['binary_sha256'] = {name: hashlib.sha256(path.read_bytes()).hexdigest()
                                     for name, path in (('control', control), ('xonly', candidate))}
        admission = []
        for arm, binary in (('control', control), ('xonly', candidate)):
            row = {'target': 0, 'repeat': -1, 'arm': arm, 'Q': TARGETS[0],
                   **timed(binary, TARGETS[0])}
            check(row)
            admission.append(row)
        assert json.loads(admission[0]['stdout'])['scalar'] == json.loads(admission[1]['stdout'])['scalar']
        (HERE / 'ADMISSION.json').write_text(json.dumps(admission, indent=2) + '\n')
        (HERE / 'MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        with (HERE / 'RAW.jsonl').open('x') as stream:
            for target, q in enumerate(TARGETS):
                for repeat in range(4):
                    order = (('control', control), ('xonly', candidate))
                    if repeat & 1:
                        order = order[::-1]
                    for arm, binary in order:
                        row = {'target': target, 'repeat': repeat, 'arm': arm, 'Q': q,
                               **timed(binary, q)}
                        stream.write(json.dumps(row, sort_keys=True) + '\n')
                        stream.flush()
    rows = [json.loads(line) for line in (HERE / 'RAW.jsonl').read_text().splitlines()]
    pairs = []
    for target in range(5):
        for repeat in range(4):
            pair = {r['arm']: r for r in rows if r['target'] == target and r['repeat'] == repeat}
            assert set(pair) == {'control', 'xonly'}
            pairs.append({'target': target, 'repeat': repeat,
                          'wall_ratio': pair['control']['wall_ns'] / pair['xonly']['wall_ns'],
                          'cpu_ratio': pair['control']['cpu_ns'] / pair['xonly']['cpu_ns']})
    summary = {'schema': 'm31-xonly-bsgs-summary/v1', 'arms': len(rows), 'pairs': pairs,
               'wall_ratio_median': statistics.median(x['wall_ratio'] for x in pairs),
               'cpu_ratio_median': statistics.median(x['cpu_ratio'] for x in pairs),
               'wall_wins': sum(x['wall_ratio'] > 1 for x in pairs),
               'cpu_wins': sum(x['cpu_ratio'] > 1 for x in pairs)}
    (HERE / 'SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'pairs'}))


if __name__ == '__main__':
    main()
