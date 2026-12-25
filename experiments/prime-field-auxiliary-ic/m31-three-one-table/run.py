#!/usr/bin/env python3
"""One frozen cold 3+1 table cost admission on public M31 coordinates."""
import hashlib
import json
import platform
import resource
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def command(args, **kw):
    return subprocess.run([str(a) for a in args], cwd=ROOT,
                          check=True, capture_output=True, text=True, **kw)


def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def main():
    assert not command(['git', 'status', '--porcelain']).stdout.strip(), 'freeze source first'
    assert not (HERE / 'RAW.json').exists(), 'do not overwrite raw result'
    sources = [HERE / 'PROTOCOL.md', HERE / 'pilot.rs', HERE / 'run.py',
               ROOT / 'crates/prime-field-auxiliary-ic/src/field.rs']
    manifest = {'schema': 'm31-three-one-table-manifest/v1',
                'commit': command(['git', 'rev-parse', 'HEAD']).stdout.strip(),
                'host': platform.platform(), 'rustc': command(['rustc', '--version']).stdout.strip(),
                'python': platform.python_version(), 'prng': None,
                'source_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in sources}}
    with tempfile.TemporaryDirectory(prefix='m31-three-one-table-') as tmp:
        tmp = Path(tmp)
        lib = tmp / 'libprime_field_auxiliary_ic.rlib'
        binary = tmp / 'pilot'
        command(['rustc', '--edition', '2021', '--crate-type', 'lib',
                 '--crate-name', 'prime_field_auxiliary_ic', '-O',
                 ROOT / 'crates/prime-field-auxiliary-ic/src/lib.rs', '-o', lib])
        command(['rustc', '--edition', '2021', '-O', HERE / 'pilot.rs',
                 '--extern', f'prime_field_auxiliary_ic={lib}', '-o', binary])
        manifest['binary_sha256'] = hashlib.sha256(binary.read_bytes()).hexdigest()
        (HERE / 'MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        before = cpu()
        start = time.perf_counter_ns()
        try:
            result = subprocess.run(['/usr/bin/time', '-l', str(binary)], cwd=ROOT,
                                    capture_output=True, text=True, timeout=60)
            row = {'returncode': result.returncode, 'timeout': False,
                   'stdout': result.stdout.strip(), 'stderr': result.stderr.strip()}
        except subprocess.TimeoutExpired as exc:
            row = {'returncode': None, 'timeout': True,
                   'stdout': str(exc.stdout), 'stderr': str(exc.stderr)}
        row['wall_ns'] = time.perf_counter_ns() - start
        row['cpu_ns'] = round((cpu() - before) * 1e9)
        (HERE / 'RAW.json').write_text(json.dumps(row, indent=2) + '\n')
    if row['returncode'] != 0 or row['timeout']:
        print(json.dumps({'status': 'failed', 'returncode': row['returncode'],
                          'timeout': row['timeout']}))
        return
    out = json.loads(row['stdout'])
    assert out['schema'] == 'm31-three-one-pilot/v1' and out['queries'] == 320
    mean_probe_ns = out['probe_ns'] / 320
    projected_ns = out['build_ns'] + 517 * mean_probe_ns
    summary = {'schema': 'm31-three-one-table-summary/v1',
               'build_ms': out['build_ns'] / 1e6,
               'probe_total_ms': out['probe_ns'] / 1e6,
               'probe_mean_us': mean_probe_ns / 1e3,
               'projected_517_ms': projected_ns / 1e6,
               'process_wall_ms': row['wall_ns'] / 1e6,
               'process_cpu_ms': row['cpu_ns'] / 1e6,
               'attempted': out['attempted'], 'entries': out['entries'],
               'hits': out['hits'],
               'cost_gate': out['build_ns'] < 180_000_000 and projected_ns < 220_000_000}
    (HERE / 'SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
