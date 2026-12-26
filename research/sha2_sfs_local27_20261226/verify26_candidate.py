#!/usr/bin/env python3
"""Independent SHA-256 compression check of the 26-step SFS candidate."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'sha256-38step-verification-20261130'))
from sha256_reduced import F, M32, rotr, selftest


def parse_words(s, n):
    assert len(s) == n * 8
    return [int(s[8*i:8*i+8], 16) for i in range(n)]


def schedule(m, r):
    w = list(m)
    for t in range(16, r):
        s0 = rotr(w[t-15], 7) ^ rotr(w[t-15], 18) ^ (w[t-15] >> 3)
        s1 = rotr(w[t-2], 17) ^ rotr(w[t-2], 19) ^ (w[t-2] >> 10)
        w.append((w[t-16] + s0 + w[t-7] + s1) & M32)
    return w


def test_sha256_26_sfs_candidate():
    selftest()
    path = Path(__file__).parent / 'runs/gc13_e45_equal/stdout.jsonl'
    row = json.loads(path.read_text().splitlines()[-1])
    assert row['label'] == 'target_13_e45_equal' and row['outcome'] == 'Pair'
    p = row['pair']
    h1 = parse_words(p['chaining1'], 8)
    h2 = parse_words(p['chaining2'], 8)
    m1 = parse_words(p['m1'], 16)
    m2 = parse_words(p['m2'], 16)
    w1, w2 = schedule(m1, 27), schedule(m2, 27)
    support = [t for t in range(16) if m1[t] != m2[t]]
    checks = {
        'shared_chaining': h1 == h2,
        'distinct_read_messages': m1[:13] != m2[:13],
        'support_3_11_12': support == [3, 11, 12],
        'w3_pair_0_1': (m1[3], m2[3]) == (0, 1),
        'd11': ((m2[11] - m1[11]) & M32) == ((-0x02004000) & M32),
        'd12': ((m2[12] - m1[12]) & M32) == M32,
        'schedule_equal_13_25': all(w1[t] == w2[t] for t in range(13, 26)),
        'schedule_diff_26': w1[26] != w2[26],
        'collision_13': F(h1, m1, 13) == F(h1, m2, 13),
        'collision_26': F(h1, m1, 26) == F(h1, m2, 26),
        'divergence_27': F(h1, m1, 27) != F(h1, m2, 27),
    }
    result = {
        'schema': 'sha256-sfs-26-independent-verification/v1',
        'checks': checks,
        'all_pass': all(checks.values()),
        'w26': [f'{w1[26]:08x}', f'{w2[26]:08x}'],
        'compression_26': [''.join(f'{v:08x}' for v in F(h1, m, 26)) for m in (m1, m2)],
        'compression_27': [''.join(f'{v:08x}' for v in F(h1, m, 27)) for m in (m1, m2)],
    }
    assert result['all_pass'], result
    return result


if __name__ == '__main__':
    print(json.dumps(test_sha256_26_sfs_candidate(), sort_keys=True))
