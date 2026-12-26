#!/usr/bin/env python3
"""Independent affine public-answer replay for the paired M31 collector panel."""
import json
from pathlib import Path

P = 2_147_483_647
N = 2_147_505_293
G = (1, 814_455_902)
HERE = Path(__file__).resolve().parent


def add(p, q):
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    u, v = q
    if x == u and (y + v) % P == 0:
        return None
    slope = ((3 * x * x + 2) * pow(2 * y, -1, P) if p == q
             else (v - y) * pow(u - x, -1, P)) % P
    z = (slope * slope - x - u) % P
    return z, (slope * (x - z) - y) % P


def mul(k, p):
    r = None
    while k:
        if k & 1:
            r = add(r, p)
        p = add(p, p)
        k >>= 1
    return r


def main():
    manifest = json.loads((HERE / 'MANIFEST.json').read_text())
    rows = [json.loads(x) for x in (HERE / 'RAW.jsonl').read_text().splitlines()]
    assert len(rows) == 45
    blocks = {}
    for row in rows:
        assert row['returncode'] == 0 and not row['timeout'], row
        assert row['Q'] == manifest['targets'][row['target']]
        if row['arm'] == 'rho':
            scalar = row['metrics']['recovered']
        else:
            out = json.loads(row['stdout'])
            assert out['status'] == 'solved' and out['Q'] == row['Q']
            assert out['seed'] == row['seed']
            scalar = out['scalar']
        assert 0 <= scalar < N and mul(scalar, G) == tuple(row['Q'])
        blocks.setdefault((row['target'], row['seed_index']), {})[row['arm']] = (scalar, row)
    assert len(blocks) == 15
    for key, block in blocks.items():
        assert set(block) == {'control', 'paired', 'rho'}, key
        assert len({v[0] for v in block.values()}) == 1, key
        a = json.loads(block['control'][1]['stdout'])
        b = json.loads(block['paired'][1]['stdout'])
        for field in ('certificate_digest', 'queries', 'relations', 'rank',
                      'generated_candidates', 'lookups'):
            assert a[field] == b[field], (key, field)
    print(json.dumps({'status': 'pass', 'arms': len(rows), 'blocks': len(blocks),
                      'public_scalar_checks': len(rows), 'matching_certificates': len(blocks)}))


if __name__ == '__main__':
    main()
