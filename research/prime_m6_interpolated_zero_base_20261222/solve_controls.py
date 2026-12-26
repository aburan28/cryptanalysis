#!/usr/bin/env python3
"""Cold BSGS and negation-aware rho on every frozen coordinate-only Q."""
import json
import math
import resource
from pathlib import Path

import polys
import screen

HERE = Path(__file__).resolve().parent


def negate(P, F):
    return None if P is None else (P[0], F.sub(0, P[1]))


def bsgs(row, target):
    p, a, r = row['p'], row['a'], row['r']
    G, Q = tuple(row['G']), tuple(target)
    F = polys.Fp(p)
    m = math.isqrt(r) + 1
    table = {}
    P = None
    for j in range(m):
        table.setdefault(P, j)
        P = screen.ec_add(P, G, a, F)
    stride = negate(screen.ec_mul(m, G, a, F), F)
    R = Q
    for i in range(m + 1):
        if R in table:
            k = (i * m + table[R]) % r
            assert screen.ec_mul(k, G, a, F) == Q
            return dict(log=k, giant_steps=i, table_entries=len(table),
                        ops=dict(F.c), peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        R = screen.ec_add(R, stride, a, F)
    raise RuntimeError('BSGS failed')


def rho32(row, target, tid):
    p, a, r = row['p'], row['a'], row['r']
    G, Q = tuple(row['G']), tuple(target)
    F = polys.Fp(p)
    calls = 0

    def canon(st):
        P, u, v = st
        if P is not None and P[1] > p // 2:
            return negate(P, F), (-u) % r, (-v) % r
        return st

    for retry in range(1024):
        jumps = []
        for j in range(32):
            du = screen.H(f'rho32/a/{p}/{tid}/{retry}/{j}') % r
            dv = screen.H(f'rho32/b/{p}/{tid}/{retry}/{j}') % r
            J = screen.ec_add(screen.ec_mul(du, G, a, F),
                              screen.ec_mul(dv, Q, a, F), a, F)
            jumps.append((J, du, dv))

        def step(st):
            P, u, v = st
            bucket = screen.H(f'partition/{p}/{P[0]}/{P[1]}') % 32 if P else 0
            J, du, dv = jumps[bucket]
            return canon((screen.ec_add(P, J, a, F), (u + du) % r, (v + dv) % r))

        u = screen.H(f'rho32/start/a/{p}/{tid}/{retry}') % r
        v = screen.H(f'rho32/start/b/{p}/{tid}/{retry}') % r
        start = canon((screen.ec_add(screen.ec_mul(u, G, a, F),
                                     screen.ec_mul(v, Q, a, F), a, F), u, v))
        tort = step(start)
        hare = step(step(start))
        calls += 3
        for _ in range(80 * math.isqrt(r) + 100):
            if tort[0] == hare[0]:
                den = (tort[2] - hare[2]) % r
                if den:
                    k = (hare[1] - tort[1]) * pow(den, -1, r) % r
                    if screen.ec_mul(k, G, a, F) == Q:
                        return dict(log=k, retry=retry, walk_step_calls=calls,
                                    ops=dict(F.c), peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
                break
            tort = step(tort)
            hare = step(step(hare))
            calls += 3
    raise RuntimeError('rho32 failed')


def main():
    rows = json.loads((HERE / 'curve-selection.json').read_text())['chosen']
    assert (HERE / 'candidate-dev.json').exists()
    assert (HERE / 'candidate-holdout.json').exists()
    out = []
    for row in rows:
        for tid, target in enumerate(row['targets']):
            exact = bsgs(row, target)
            rho = rho32(row, target, tid)
            assert exact['log'] == rho['log']
            out.append(dict(p=row['p'], r=row['r'], target_index=tid,
                            target=target, bsgs=exact, rho32=rho))
            print(json.dumps(dict(p=row['p'], target_index=tid,
                                  log=exact['log'], bsgs_steps=exact['giant_steps'],
                                  rho_calls=rho['walk_step_calls'])), flush=True)
    (HERE / 'controls.json').write_text(json.dumps(out, indent=2) + '\n')


if __name__ == '__main__':
    main()
