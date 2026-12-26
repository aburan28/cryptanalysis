#!/usr/bin/env python3
"""Frozen three-arm x-only BSGS confirmation with an A/A control."""
import hashlib
import json
import platform
import statistics
import tempfile
from pathlib import Path

from replay import G, N, check, mul
from run import CONTROL, HERE, ROOT, SOURCE, TARGETS, command, timed


def main():
    assert not command('git', 'status', '--porcelain'), 'commit protocol and code first'
    assert not (HERE / 'CONFIRM_RAW.jsonl').exists(), 'do not overwrite confirmation'
    sources = [CONTROL, SOURCE, HERE / 'CONFIRM_PROTOCOL.md', HERE / 'confirm.py',
               HERE / 'replay.py', ROOT / 'crates/prime-field-auxiliary-ic/src/field.rs']
    manifest = {'schema': 'm31-xonly-bsgs-confirm-manifest/v1',
                'commit': command('git', 'rev-parse', 'HEAD'), 'targets': TARGETS,
                'prng': None, 'order': 'target 0..4, repeat 0..5, cyclic ABC/BCA/CAB',
                'host': platform.platform(),
                'source_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in sources}}
    with tempfile.TemporaryDirectory(prefix='m31-xonly-confirm-') as tmp:
        tmp = Path(tmp)
        lib = tmp / 'libprime_field_auxiliary_ic.rlib'
        control = tmp / 'control'
        xonly = tmp / 'xonly'
        command('rustc', '--edition', '2021', '--crate-type', 'lib', '--crate-name',
                'prime_field_auxiliary_ic', '-O',
                ROOT / 'crates/prime-field-auxiliary-ic/src/lib.rs', '-o', lib)
        for source, binary in ((CONTROL, control), (SOURCE, xonly)):
            command('rustc', '--edition', '2021', '-O', source, '--extern',
                    f'prime_field_auxiliary_ic={lib}', '-o', binary)
        manifest['binary_sha256'] = {arm: hashlib.sha256(path.read_bytes()).hexdigest()
                                     for arm, path in (('control', control), ('xonly', xonly))}
        q_neg = mul(N - 5, G)
        assert q_neg is not None
        negative = []
        for arm, binary in (('control', control), ('xonly', xonly)):
            row = {'target': 'negative-admission', 'repeat': -1, 'arm': arm,
                   'Q': q_neg, **timed(binary, q_neg)}
            assert check(row) == N - 5
            negative.append(row)
        assert json.loads(negative[1]['stdout'])['baby_sign'] == -1
        (HERE / 'NEGATIVE_ADMISSION.json').write_text(json.dumps(negative, indent=2) + '\n')
        (HERE / 'CONFIRM_MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        arms = [('control_a', control), ('control_b', control), ('xonly', xonly)]
        with (HERE / 'CONFIRM_RAW.jsonl').open('x') as stream:
            for target, q in enumerate(TARGETS):
                for repeat in range(6):
                    ordered = arms[repeat % 3:] + arms[:repeat % 3]
                    for arm, binary in ordered:
                        row = {'target': target, 'repeat': repeat, 'arm': arm,
                               'Q': q, **timed(binary, q)}
                        stream.write(json.dumps(row, sort_keys=True) + '\n')
                        stream.flush()
    rows = [json.loads(line) for line in (HERE / 'CONFIRM_RAW.jsonl').read_text().splitlines()]
    pairs = []
    for target in range(5):
        for repeat in range(6):
            pair = {r['arm']: r for r in rows if r['target'] == target and r['repeat'] == repeat}
            assert set(pair) == {'control_a', 'control_b', 'xonly'}
            pairs.append({'target': target, 'repeat': repeat,
                          'wall_ratio': pair['control_a']['wall_ns'] / pair['xonly']['wall_ns'],
                          'cpu_ratio': pair['control_a']['cpu_ns'] / pair['xonly']['cpu_ns'],
                          'aa_wall_ratio': pair['control_a']['wall_ns'] / pair['control_b']['wall_ns'],
                          'aa_cpu_ratio': pair['control_a']['cpu_ns'] / pair['control_b']['cpu_ns']})
    summary = {'schema': 'm31-xonly-bsgs-confirm-summary/v1', 'arms': len(rows), 'pairs': pairs}
    for key in ('wall_ratio', 'cpu_ratio', 'aa_wall_ratio', 'aa_cpu_ratio'):
        summary[key + '_median'] = statistics.median(p[key] for p in pairs)
    for key in ('wall_ratio', 'cpu_ratio'):
        summary[key + '_wins'] = sum(p[key] > 1 for p in pairs)
    (HERE / 'CONFIRM_SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'pairs'}))


if __name__ == '__main__':
    main()
