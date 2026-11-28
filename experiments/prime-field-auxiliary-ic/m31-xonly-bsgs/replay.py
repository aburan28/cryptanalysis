#!/usr/bin/env python3
"""Independent affine replay of the public x-only BSGS panel."""
import json
import sys
from pathlib import Path

P = 2_147_483_647
N = 2_147_505_293
M = 46_342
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


def check(row):
    assert row['returncode'] == 0 and not row['timeout'], row
    out = json.loads(row['stdout'])
    assert tuple(out['Q']) == tuple(row['Q']) and out['status'] == 'solved'
    i, j = out['giant_index'], out['baby_index']
    assert 0 <= i < M and 0 <= j < M
    sign = out.get('baby_sign', 1)
    assert sign in (-1, 1)
    assert out['scalar'] == (i * M + sign * j) % N
    q = tuple(row['Q'])
    assert mul(out['scalar'], G) == q
    residual = add(q, mul((-i * M) % N, G))
    assert residual == mul((sign * j) % N, G)
    return out['scalar']


def main():
    confirming = len(sys.argv) == 2 and sys.argv[1] == 'confirm'
    source = 'CONFIRM_RAW.jsonl' if confirming else 'RAW.jsonl'
    rows = [json.loads(line) for line in (HERE / source).read_text().splitlines()]
    assert len(rows) == (90 if confirming else 40)
    blocks = {}
    for row in rows:
        scalar = check(row)
        blocks.setdefault((row['target'], row['repeat']), {})[row['arm']] = scalar
    assert len(blocks) == (30 if confirming else 20)
    expected = {'control_a', 'control_b', 'xonly'} if confirming else {'control', 'xonly'}
    assert all(set(v) == expected and len(set(v.values())) == 1
               for v in blocks.values())
    print(json.dumps({'status': 'pass', 'arms': len(rows), 'matched_blocks': len(blocks)}))


if __name__ == '__main__':
    main()
