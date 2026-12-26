#!/usr/bin/env python3
"""Exact bit-vector check of a retained SHA-256 phase-3 characteristic."""
import json
import resource
import sys
import time
from pathlib import Path

import z3

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sha256-38step-verification-20261130"))
from sha256_reduced import F, K, selftest as sha256_selftest

MASK = (1 << 32) - 1
BV = lambda x: z3.BitVecVal(x, 32)


def trace(h, w, n):
    a, b, c, d, e, f, g, hh = h
    out = []
    for t in range(n):
        s1 = z3.RotateRight(e, 6) ^ z3.RotateRight(e, 11) ^ z3.RotateRight(e, 25)
        ch = (e & f) ^ (~e & g)
        t1 = hh + s1 + ch + BV(K[t]) + w[t]
        s0 = z3.RotateRight(a, 2) ^ z3.RotateRight(a, 13) ^ z3.RotateRight(a, 22)
        maj = (a & b) ^ (a & c) ^ (b & c)
        t2 = s0 + maj
        a, b, c, d, e, f, g, hh = t1 + t2, a, b, c, d + t1, e, f, g
        out.append((a, e))
    return out


def word_condition(x, y, pattern):
    assert len(pattern) == 32
    clauses = []
    for bit, c in enumerate(reversed(pattern)):
        xb = z3.Extract(bit, bit, x)
        yb = z3.Extract(bit, bit, y)
        if c == '-': clauses.append(xb == yb)
        elif c == 'x': clauses.append(xb != yb)
        elif c == 'u': clauses.extend((xb == 0, yb == 1))
        elif c == 'n': clauses.extend((xb == 1, yb == 0))
        elif c == '0': clauses.extend((xb == 0, yb == 0))
        elif c == '1': clauses.extend((xb == 1, yb == 1))
        elif c != '?': raise ValueError(f"unknown GC {c!r}")
    return z3.And(*clauses)


def parse_primary(path):
    out = {}
    for line in path.read_text().splitlines():
        tok = line.split()
        if tok and tok[0].lstrip('-').isdigit():
            t = int(tok[0])
            if t >= 0:
                assert len(tok) == 4, (t, tok)
                out[t] = tok[1:]
    assert sorted(out) == list(range(14))
    return out


def main():
    sha256_selftest()
    control = json.loads((Path(__file__).parent / 'runs/gc14_delta2/stdout.jsonl').read_text().splitlines()[0])['pair']
    h0 = [int(control['chaining1'][i:i+8], 16) for i in range(0, 64, 8)]
    m0 = [int(control['m1'][i:i+8], 16) for i in range(0, 128, 8)]
    m1 = [int(control['m2'][i:i+8], 16) for i in range(0, 128, 8)]
    assert m0 != m1 and F(h0, m0, 9) == F(h0, m1, 9)
    print(json.dumps({'label': 'positive_9', 'direct': True, 'z3': z3.get_version_string()}), flush=True)

    primary = parse_primary(Path(sys.argv[1]))
    h = [z3.BitVec(f'h{i}', 32) for i in range(8)]
    w1 = [z3.BitVec(f'w{t}', 32) for t in range(14)]
    w2 = list(w1)
    w2[4] = BV(1)
    w1[4] = BV(0)
    w2[12] = w1[12] - BV(0x02004000)
    w2[13] = w1[13] - BV(1)
    x, y = trace(h, w1, 14), trace(h, w2, 14)
    solver = z3.Solver()
    solver.set(timeout=30000, random_seed=1, unsat_core=True)
    for t in range(14):
        for name, lhs, rhs, pat in (
            (f'A{t}', x[t][0], y[t][0], primary[t][0]),
            (f'E{t}', x[t][1], y[t][1], primary[t][1]),
            (f'W{t}', w1[t], w2[t], primary[t][2]),
        ):
            solver.assert_and_track(word_condition(lhs, rhs, pat), z3.Bool(name))
    for name, a, b in [('A4', x[4][0], y[4][0]), ('A5', x[5][0], y[5][0]),
                       ('E4', x[4][1], y[4][1]), ('E9', x[9][1], y[9][1])]:
        solver.assert_and_track(b == a + BV(1), z3.Bool('mod' + name))
    started = time.monotonic()
    result = solver.check()
    row = {'label': 'phase3_z3_core', 'result': str(result), 'seconds': time.monotonic() - started,
           'maxrss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
           'reason_unknown': solver.reason_unknown() if result == z3.unknown else None,
           'core': sorted(str(x) for x in solver.unsat_core()) if result == z3.unsat else None,
           'z3': z3.get_version_string(), 'timeout_ms': 30000, 'random_seed': 1}
    if result == z3.sat:
        model = solver.model()
        hv = [model.eval(z, model_completion=True).as_long() for z in h]
        u = [model.eval(z, model_completion=True).as_long() for z in w1] + [0, 0]
        v = [model.eval(z, model_completion=True).as_long() for z in w2] + [0, 0]
        row['checks'] = {'collision_14': F(hv, u, 14) == F(hv, v, 14)}
    print(json.dumps(row), flush=True)


if __name__ == '__main__':
    assert len(sys.argv) == 2
    main()
